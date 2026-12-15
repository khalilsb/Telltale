"""Compare the native laminar layer with independent Falkner–Skan profiles."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import simpson, solve_bvp

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.checks import check


def similarity(m, limit):
    beta = 2*m/(m+1)

    def equation(_, y):
        f,u,shear = y
        return np.vstack((u,shear,-f*shear-beta*(1-u*u)))

    def boundary(left,right):
        return np.array([left[0],left[1],right[1]-1])

    eta = np.linspace(0,limit,201)
    decay = np.exp(-eta)
    solution = solve_bvp(equation,boundary,eta,[eta+decay-1,1-decay,decay],
                         tol=1e-9,max_nodes=10000)
    assert solution.success, solution.message
    eta = np.linspace(0,limit,4097)
    _,u,shear = solution.sol(eta)
    assert shear[0]>0 and min(np.diff(u))>-1e-10
    scale = np.sqrt(2/(1+m))
    theta = scale*simpson(u*(1-u),x=eta)
    delta = scale*simpson(1-u,x=eta)
    friction = 2*shear[0]/scale
    # Momentum integral at x = U = 1, in similarity units.
    np.testing.assert_allclose(friction,(1+3*m)*theta+2*m*delta,atol=2e-8,rtol=0)
    return np.array([theta,delta,delta/theta,friction])


def native(exe,m,n):
    nu = 1.e-6
    if m in (0.,1.):
        s = np.linspace(0.,1.,n+1)
        u = s**m
    else:
        # Replace the singular nose interval by a constant-speed segment
        # with exactly the same integral of U^5. Evaluate only at x=1.
        x = np.geomspace(.01,1.,n+1)
        s = np.r_[0.,x-x[0]+x[0]/(1+5*m)]
        u = np.r_[x[0]**m,x**m]
    data = dict(stations=s.tolist(),speed=u.tolist(),kinematic_viscosity=nu)
    proc = subprocess.run([exe,"--thwaites"],input=json.dumps(data),text=True,capture_output=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    result = json.loads(proc.stdout)
    assert not result["separated"] and len(result["states"])==len(s)
    p = result["states"][-1]
    return np.array([p["theta"]/np.sqrt(nu),p["delta_star"]/np.sqrt(nu),
                     p["delta_star"]/p["theta"],p["cf"]/np.sqrt(nu)])


def campaign(exe):
    rows = []
    for m in (-.05,0.,.2,1.):
        ref = similarity(m,16.)
        np.testing.assert_allclose(ref,similarity(m,12.),atol=1e-7,rtol=0)
        if m==0:
            np.testing.assert_allclose(ref[[0,1,3]],[.664115,1.720788,.664115],atol=2e-6,rtol=0)
        values = np.array([native(exe,m,n) for n in (128,512,2048)])
        theta = np.sqrt(.45/(1+5*m))
        # Verify the numerical march against its own continuous power-law
        # limit. The remaining difference to Falkner–Skan is model error.
        lam = m*theta**2
        shape = 2.088+.0731/(lam+.14) if m<0 else 2.61-3.75*lam+5.24*lam**2
        limit = [theta,theta*shape,shape,(1+3*m)*theta+2*m*theta*shape]
        check(f"m={m:+.2f}: theta against the continuous march, relative", values[-1,0]/theta-1, below=1e-6)
        check(f"m={m:+.2f}: worst closure value, relative", np.max(abs(values[-1]/limit-1)), below=1.e-3)
        if m not in (0.,1.):
            assert np.all(np.diff(abs(values[:,0]-theta))<0)
        err = 100*(values[-1]/ref-1)
        print(f"m={m:+.2f}   similarity {ref.round(6)}   signed error (%) {err.round(4)}",flush=True)
        for label,e in zip(("theta","delta*","H","cf"),err):
            check(f"m={m:+.2f}: {label} model error against Falkner–Skan (%)", e)
        rows.append(err)
    return np.array(rows)


def plot(errors, path):
    plt = plotting.pyplot()

    fig,ax = plt.subplots(figsize=(9,4.8),layout="constrained")
    ax.set_title("Laminar model error against Falkner–Skan similarity solutions",pad=13)
    colors = [plotting.BLUE,plotting.TEAL,plotting.ORANGE,plotting.PURPLE]
    for i,label in enumerate(["Momentum thickness","Displacement thickness","Shape factor","Skin friction"]):
        bars=ax.bar(np.arange(4)+(i-1.5)*.2,errors[:,i],width=.18,color=colors[i],label=label)
        ax.bar_label(bars,fmt="%.2f",fontsize=8,padding=2)
    ax.axhline(0,color=".3",lw=.8)
    ax.set_xticks(range(4),["Adverse\nm = −0.05","Flat plate\nm = 0","Favorable\nm = 0.2","Stagnation\nm = 1"])
    ax.set_ylabel("Signed difference (%)")
    ax.margins(y=.2)
    fig.legend(loc="outside lower center",ncol=4,frameon=False,fontsize=9)
    plotting.save(fig,path)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verify",type=Path)
    parser.add_argument("--plot",type=Path)
    args=parser.parse_args()
    errors=campaign(args.verify.resolve())
    if args.plot:
        plot(errors,args.plot)
