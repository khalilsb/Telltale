"""Verify the envelope e^N amplification against independent references.

The references are in envelope_reference.py, written separately from the
native code: a transcription of XFOIL's DAMPL, a closed form for power-law
edges and a tight-tolerance march on smooth edges.

    python envelope.py path/to/aero-verify [--plot figures/]
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.checks import check, order
from aeroflow.parallel import workers
import envelope_reference as ref
from similarity import similarity

KINDS = ref.KINDS
N_CRIT = 9.


def native(exe, **data):
    proc = subprocess.run([str(exe),"--envelope"],input=json.dumps(data),text=True,capture_output=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    return json.loads(proc.stdout)


def closures(exe):
    """The rate and the shape lookups, point by point."""
    rng = np.random.default_rng(16)
    h = np.r_[np.linspace(2.05,4.05,41),rng.uniform(2.1,4.0,60)]
    rt = np.r_[np.geomspace(1,1e5,41),rng.uniform(1,3000,60)]
    theta = np.r_[np.full(41,1e-3),rng.uniform(1e-5,1e-2,60)]
    # Put points inside the ramp, where the cubic switch is active.
    g = ref.critical(h[-20:])
    rt[-20:] = 10**(g+rng.uniform(-ref.DGR,ref.DGR,20))
    points = [[a,b,c] for a,b,c in zip(h,theta,rt)]
    got = np.array(native(exe,rates=points)["rates"])
    want = ref.dampl(h,theta,rt)
    on = want>0
    check("DAMPL rate against the independent transcription, relative",
          np.max(abs(got[on]/want[on]-1)),below=1e-12)
    check("DAMPL rate zero where the transcription is zero",np.max(abs(got[~on])),below=1e-300)
    check("points inside the onset ramp",np.count_nonzero((rt[-20:]>0)&(want[-20:]>0)),above=10)
    lam = np.r_[np.linspace(-0.12,0.12,481),ref.LAMBDA_THWAITES[::7],ref.LAMBDA_EXACT[::7]]
    for kind in KINDS:
        out = native(exe,**{"lambda":lam.tolist(),"amplification_shape":kind})
        check(f"{kind}: shape lookup against np.interp",np.max(abs(np.array(out["shape"])-ref.shape(lam,kind))),
              below=1e-13)


def edge(n, end, speed, shift=0.):
    """n intervals on [0, end]; shift moves the interior stations by part of a spacing."""
    s = np.linspace(0,end,n+1)
    s[1:-1] += shift*end/n
    return s,speed(s)


def exact_edges(exe):
    """Flat plate and stagnation flow: Thwaites is exact for linear speed."""
    for m in (0.,1.):
        for kind in KINDS:
            c = ref.closed_form(m,kind)
            nu = 0.5**(1+m)/c["re_x_tr"]          # onset at s = 0.5
            for n,shift in ((200,0.),(800,0.5)):
                s,u = edge(n,1.,lambda s: s**m if m else np.ones_like(s),shift)
                probe = [0.6,0.8,1.]
                out = native(exe,stations=s.tolist(),speed=u.tolist(),kinematic_viscosity=nu,
                             amplification_shape=kind,at=probe)
                onset = out["s_critical"]**(1+m)/nu
                check(f"m = {m:g}, {kind}, {n} intervals: onset Re_x against the closed form, relative",
                      onset/c["re_x_tr"]-1,below=1e-9)
                want = [ref.closed_form_n(m,x**(1+m)/nu,kind) for x in probe]
                check(f"m = {m:g}, {kind}, {n} intervals: N above the ramp, worst error",
                      np.max(abs(np.array(out["at"])-want)),below=1e-9)


HOWARTH_SEPARATION = 1-2.2**(-1/6)
SMOOTH = {"cylinder U = 2 sin s, nu = 3e-9": (lambda s: 2*np.sin(s),lambda s: 2*np.cos(s),3e-9,1.2),
          "U = s exp(-s), nu = 2e-8": (lambda s: s*np.exp(-s),lambda s: (1-s)*np.exp(-s),2e-8,1.2)}
SMOOTH_KINDS = ("thwaites_fit","falkner_skan_wedge")


def reference(key):
    """One case's reference march, and on Howarth's edge N at separation by quadrature: a pool task.
    The marches take most of this script's time and need nothing from the native code."""
    if key[0]=="howarth":
        _,nu,kind = key
        return (ref.reference_march(lambda s: 1-s,lambda s: -1.,nu,0.2,kind),
                ref._howarth_n(nu,kind,HOWARTH_SEPARATION))
    _,name,kind = key
    U,dU,nu,end = SMOOTH[name]
    return ref.reference_march(lambda s: float(U(s)),lambda s: float(dU(s)),nu,end,kind),None


def references(pool):
    """Start every reference march in pool, by key."""
    keys = [("howarth",nu,kind) for nu in (1e-6,1e-7) for kind in KINDS]
    keys += [("smooth",name,kind) for name in SMOOTH for kind in SMOOTH_KINDS]
    return {key: pool.submit(reference,key) for key in keys}


def howarth(exe, refs):
    """U = 1 - s is linear, so Thwaites is exact; it separates at 1 - 2.2^(-1/6)."""
    s_sep = HOWARTH_SEPARATION
    rows = []
    for nu in (1e-6,1e-7):
        for kind in KINDS:
            r,n_sep = refs["howarth",nu,kind].result()
            for n in (300,1200):
                s,u = edge(n,0.3,lambda s: 1-s)
                out = native(exe,stations=s.tolist(),speed=u.tolist(),kinematic_viscosity=nu,amplification_shape=kind)
                label = f"Howarth, nu = {nu:g}, {kind}, {n} intervals"
                check(f"{label}: separation point",out["states"][-1]["s"]-s_sep,below=1e-12)
                check(f"{label}: N at separation against quadrature",out["n_end"]-n_sep,below=1e-8)
                if r["s_critical"] is None:
                    check(f"{label}: no onset before separation",out["s_critical"] is not None,below=.5)
                else:
                    check(f"{label}: onset against the reference march, relative",
                          out["s_critical"]/r["s_critical"]-1,below=1e-8)
            rows.append((nu,kind,r))
    return rows


def smooth_edges(exe, refs):
    """Order of accuracy on curved edges, where piecewise-linear speed is an approximation.

    The order is measured on the largest N error at 40 points from 0.3 of the
    onset to the onset. A single point, such as the onset itself, can sit
    where the error changes sign, so only its size is checked. With Thwaites'
    smooth shape fit the order must be at least 1.8. The table shapes add
    kinks to H(lambda) at every row, which makes the convergence irregular,
    so for them the order is recorded and the size of the error checked.
    """
    cases = SMOOTH
    counts = [400,800,1600,3200,6400]
    results = {}
    for name,(U,dU,nu,end) in cases.items():
        for kind in SMOOTH_KINDS:
            r = refs["smooth",name,kind].result()[0]
            assert r["s_critical"] is not None, name
            probes = np.linspace(0.3,1,40)*r["s_critical"]
            want = r["N"](probes)
            onset,amp = [],[]
            for n in counts:
                s,u = edge(n,end,U)
                out = native(exe,stations=s.tolist(),speed=u.tolist(),kinematic_viscosity=nu,
                             amplification_shape=kind,at=probes.tolist())
                onset.append(out["s_critical"]-r["s_critical"])
                amp.append(np.max(abs(np.array(out["at"])-want)))
            label = f"{name}, {kind}"
            order(f"{label}: largest N error",counts,amp,above=1.8 if kind=="thwaites_fit" else None)
            check(f"{label}: onset error at {counts[-1]} intervals, relative",
                  abs(onset[-1])/r["s_critical"],below=1e-7)
            check(f"{label}: largest N error at {counts[-1]} intervals",amp[-1],below=1e-5)
            results[label] = (counts,np.abs(onset),np.abs(amp),r["s_critical"])
    return results


def onset_re_x(m, c2, h, n_crit=N_CRIT):
    """Re_x at N = n_crit on U = C s^m for a layer with Re_theta^2 = c2 Re_x and fixed H."""
    scale = 2/((1+m)*c2)
    g = float(ref.critical(h))
    r0,r1 = 10**(g-ref.DGR),10**(g+ref.DGR)
    ramp = scale*quad(lambda R: float(ref.dampl(h,1.,R)),r0,r1,epsabs=1e-14,epsrel=1e-13)[0]
    k = scale*float(ref.dampl(h,1.,10*r1))
    if ramp>=n_crit:
        R = brentq(lambda R: scale*quad(lambda x: float(ref.dampl(h,1.,x)),r0,R)[0]-n_crit,r0,r1)
    else:
        R = r1+(n_crit-ramp)/k
    return R*R/c2


def finite_difference_layer(exe):
    """The finite-difference layer on power-law edges U = s^m, against the closed form with the
    exact Falkner–Skan theta and H (#45). The plate and stagnation flow are similar from the
    start. For other m the piecewise-linear edge starts as stagnation flow on its first
    interval, and the layer relaxes to the wedge downstream."""
    for m in (0., 1., .1, .3, .6):
        theta,_,h,_ = similarity(m,16.)
        exact = onset_re_x(m,theta**2,h)
        nu = 0.5**(1+m)/exact                     # onset at s = 0.5
        for n in (200,800):
            s,u = edge(n,1.,lambda s: s**m if m else np.ones_like(s))
            out = native(exe,stations=s.tolist(),speed=u.tolist(),kinematic_viscosity=nu,
                         amplification_shape="finite_difference")
            onset = out["s_critical"]**(1+m)/nu
            last = out["difference"][-1]
            label = f"finite_difference, m = {m:g}, {n} intervals"
            check(f"{label}: onset Re_x against the exact Falkner–Skan profile, relative",onset/exact-1,
                  below=2e-3 if m in (0.,1.) else 1e-2)
            check(f"{label}: H at s = 1 less the Falkner–Skan H",last["shape"]-h,below=2e-3)


def wedges():
    """Model error: Thwaites' layer with each shape against exact Falkner–Skan profiles."""
    betas = np.array([-0.19,-0.18,-0.16,-0.14,-0.12,-0.10,-0.07,-0.05,-0.025,0.,0.05,0.1,0.2,0.3,0.5,0.75,1.])
    ratios = {kind: [] for kind in KINDS}
    for beta in betas:
        m = beta/(2-beta)
        theta,_,h_exact,_ = similarity(m,16.)
        exact = onset_re_x(m,theta**2,h_exact)
        c2 = 0.45/(1+5*m)
        for kind in KINDS:
            ratios[kind].append(onset_re_x(m,c2,float(ref.shape(c2*m,kind)))/exact)
    for kind in KINDS:
        r = np.array(ratios[kind])
        check(f"{kind}: wedge onset Re_x over exact Falkner–Skan, smallest",r.min())
        check(f"{kind}: wedge onset Re_x over exact Falkner–Skan, largest",r.max())
    return betas,{k: np.array(v) for k,v in ratios.items()}


def flat_plate():
    """Consistency with Schubauer and Skramstad's plate; recorded, with no limit."""
    rows = {}
    for kind in KINDS:
        c = ref.closed_form(0.,kind)
        check(f"flat plate, {kind}: onset Re_x at N = 9",c["re_x_tr"])
        rows[kind] = c
    for re_x,van_ingen in ((2.8e6,8.22),(3.9e6,10.30)):
        check(f"flat plate, default shape: N at Re_x = {re_x:.2g} (van Ingen's full e^N: {van_ingen})",
              ref.closed_form_n(0.,re_x))
    for n_crit in (7.2,11.):
        check(f"flat plate, default shape: onset Re_x at N = {n_crit:g}",ref.closed_form(0.,n_crit=n_crit)["re_x_tr"])
    return rows


LABELS = {"falkner_skan_wedge": "Falkner–Skan H of the matching wedge (default)",
          "falkner_skan_lambda": "Falkner–Skan H at the same λ",
          "thwaites_fit": "Thwaites' shape fit"}


def plot_model(path):
    plt = plotting.pyplot()
    fig,axes = plt.subplots(1,3,figsize=(13,4.2),layout="constrained")
    h = np.linspace(2.1,4.1,400)
    hmi = 1/(h-1)
    arg = 3.87*hmi-2.52
    ax = axes[0]
    ax.semilogy(h,10**ref.critical(h),color=plotting.BLUE)
    ax.set(xlabel="Shape factor H",ylabel="Critical Reθ",title="Growth starts above a critical Reθ")
    ax = axes[1]
    ax.plot(h,0.028*(h-1)-0.0345*np.exp(-arg**2),color=plotting.BLUE,label="dN/dReθ")
    ax.plot(h,(-0.05+2.7*hmi-5.5*hmi**2+3*hmi**3)/10,color=plotting.ORANGE,label="A(H)/10, converts to dN/ds")
    ax.set(xlabel="Shape factor H",title="Growth rate once unstable")
    ax.legend(frameon=False)
    for a in axes[:2]:
        for value,text in ((2.5911,"Blasius 2.591"),(2.61,"Thwaites 2.61")):
            a.axvline(value,color=plotting.MUTED,lw=.8,ls=":" if value>2.6 else "--")
        a.grid()
    axes[0].annotate("Blasius 2.591, Thwaites' fit 2.61",(2.6,10**ref.critical(2.6)),(2.9,2e3),
                     arrowprops=dict(arrowstyle="-",color=plotting.MUTED),fontsize=9)
    ax = axes[2]
    lam = np.linspace(-0.1,0.1,801)
    for kind,color in zip(KINDS,plotting.SERIES):
        ax.plot(lam,ref.shape(lam,kind),color=color,label=LABELS[kind])
    ax.axvline(-0.09,color=plotting.MUTED,lw=.8,ls="--")
    ax.text(-0.088,2.2,"Thwaites\nseparation",fontsize=8,color=plotting.MUTED,va="bottom")
    ax.set(xlabel="Thwaites λ = θ²U′/ν",ylabel="H fed to the rate",title="Three choices of H")
    ax.legend(frameon=False,fontsize=8,loc="upper right")
    ax.grid()
    fig.suptitle("Envelope e^N method: XFOIL's DAMPL correlations and the shape factor fed to them")
    plotting.save(fig,path)


def plot_plate(rows, betas, ratios, path):
    plt = plotting.pyplot()
    fig,axes = plt.subplots(1,2,figsize=(12.5,4.4),layout="constrained")
    ax = axes[0]
    re_x = np.geomspace(5e4,6e6,400)
    ax.axvspan(2.8e6,3.9e6,color=plotting.GRID,lw=0,label="Schubauer–Skramstad transition region")
    for kind,color in zip(KINDS,plotting.SERIES):
        ax.plot(re_x,[ref.closed_form_n(0.,x,kind) for x in re_x],color=color,label=LABELS[kind])
    ax.plot([2.8e6,3.9e6],[8.22,10.30],"o",ms=8,mfc="white",mec=plotting.INK,mew=1.5,
            label="van Ingen's full e^N (not envelope)")
    ax.axhline(N_CRIT,color=plotting.MUTED,lw=.8,ls="--")
    ax.text(6e4,9.2,"N = 9",color=plotting.MUTED,fontsize=9)
    ax.set(xscale="log",xlabel="Reₓ",ylabel="N",ylim=(0,14),title="Flat plate")
    ax.legend(frameon=False,fontsize=8,loc="upper left")
    ax.grid()
    ax = axes[1]
    for kind,color in zip(KINDS,plotting.SERIES):
        ax.plot(betas,ratios[kind],"o-",color=color,ms=5,label=LABELS[kind])
    ax.axhline(1,color=plotting.INK,lw=.8)
    ax.set(xlabel="Falkner–Skan β (adverse < 0 < favourable)",ylabel="Onset Reₓ / exact Falkner–Skan",
           title="Wedge flows: model error of Thwaites' layer with each H")
    ax.legend(frameon=False,fontsize=8)
    ax.grid()
    fig.suptitle("Onset at N = 9 from the closed form for power-law edges")
    plotting.save(fig,path)


def plot_checks(howarth_rows, smooth, path):
    plt = plotting.pyplot()
    fig,axes = plt.subplots(1,2,figsize=(12.5,4.4),layout="constrained")
    ax = axes[0]
    s_sep = 1-2.2**(-1/6)
    for (nu,kind,r),color in zip([x for x in howarth_rows if x[0]==1e-7],plotting.SERIES):
        s = np.linspace(0,s_sep,600)
        ax.plot(s,r["N"](s),color=color,label=LABELS[kind])
    # lambda = -0.075((1 - s)^-6 - 1) on this edge; the default H is held
    # constant once lambda falls below the table's separation row.
    clamp = 1-(1-ref.LAMBDA_THWAITES[0]/0.075)**(-1/6)
    ax.axvspan(clamp,s_sep,color=plotting.GRID,lw=0,label="Default H held at its separation value")
    ax.axhline(N_CRIT,color=plotting.MUTED,lw=.8,ls="--")
    ax.axvline(s_sep,color=plotting.INK,lw=1)
    ax.text(s_sep-0.002,1,"λ = −0.09",ha="right",fontsize=8)
    ax.set(xlabel="s",ylabel="N",xlim=(0.04,0.126),title="Howarth U = 1 − s, ν = 10⁻⁷ (reference march)")
    ax.legend(frameon=False,fontsize=8,loc="upper left")
    ax.grid()
    ax = axes[1]
    for (name,(counts,onset,amp,_)),color in zip(smooth.items(),plotting.SERIES):
        short = name.split(",")[0].replace(" U = "," ").split(", nu")[0]
        shape = "fit" if "thwaites_fit" in name else "default"
        ax.loglog(counts,amp,"o-" if shape=="fit" else "s--",color=color,mfc=None if shape=="fit" else "white",
                  label=f"{short}, {shape} H")
    c = np.array(counts,dtype=float)
    ax.loglog(c,2e-4*(c[0]/c)**2,color=plotting.MUTED,lw=.8,label="second order")
    ax.set(xlabel="Intervals",ylabel="Largest N error before the onset",title="Curved edges: piecewise-linear speed")
    ax.legend(frameon=False,fontsize=7)
    ax.grid(which="both")
    fig.suptitle("Native envelope march against independent references")
    plotting.save(fig,path)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("verify",type=Path)
    parser.add_argument("--plot",type=Path,help="folder for the figures")
    args = parser.parse_args()
    exe = args.verify.resolve()
    with ProcessPoolExecutor(workers(10)) as pool:
        refs = references(pool)          # they run while the native checks before them do
        closures(exe)
        exact_edges(exe)
        howarth_rows = howarth(exe,refs)
        finite_difference_layer(exe)
        smooth = smooth_edges(exe,refs)
    betas,ratios = wedges()
    plate = flat_plate()
    for name,(counts,onset,amp,s_crit) in smooth.items():
        print(f"{name}: onset s = {s_crit:.6f}; errors {onset[0]:.2e} at {counts[0]} -> {onset[-1]:.2e} at {counts[-1]}")
    for kind in KINDS:
        print(f"{kind:20s} plate Re_x,tr {plate[kind]['re_x_tr']:.5g}; wedge ratios {ratios[kind].min():.3f} to {ratios[kind].max():.3f}")
    if args.plot:
        args.plot.mkdir(parents=True,exist_ok=True)
        plot_model(args.plot/"envelope-model.png")
        plot_plate(plate,betas,ratios,args.plot/"envelope-plate.png")
        plot_checks(howarth_rows,smooth,args.plot/"envelope-checks.png")
