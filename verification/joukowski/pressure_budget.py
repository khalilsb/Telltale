"""Locate pressure-force errors using exact and solved Joukowski potentials."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon
from aeroflow.airfoil import records
from transition_feedback import check_convergence


def panel_forces(vertices,cp,alpha,area):
    """Resolve inward pressure forces on a CCW polygon along and across the flow."""
    return 1j*np.diff(vertices)*cp*np.exp(-1j*alpha)/area


def column(rows,name):
    return np.array([float(row[name]) for row in rows])


def converged_step(path):
    history = json.loads((path/"history.json").read_text())
    assert history["status"]=="criteria_met" and history["width_cells"]==0
    check_convergence(history)
    return path/f'step-{history["history"][-1]["step"]:02d}'


def analyze(root,replay,n,placement,solve,coupled_cubic):
    prefix = f"{placement}-{n}"
    path = root/f"wake-surface{n}"/f"{prefix}-w0"
    first = path/"step-00"
    final = converged_step(path)
    source = first.with_suffix(".json")
    case = json.loads(source.read_text())
    assert case["grid"]["cells"]==[n,n]
    assert "wall_normal_speed" not in case and not any(case["wake"]["displacement"]["normal_speed"])
    dest = replay/prefix
    cubic = replay/(prefix+"-cubic")
    trial = dict(case,solver=dict(case["solver"],wall_velocity_fit="cubic_nose"))
    if solve:
        cfg = cubic.with_suffix(".json")
        cfg.write_text(json.dumps(trial,indent=2))
        for inp,out in ((source,dest),(cfg,cubic)):
            subprocess.run([solve,"--case",inp,"--out",out,"--check-reconstruction"],check=True)
    replayed = records(dest/"surface.csv")
    fit = records(dest/"reconstruction.csv")
    vertices = np.asarray(polygon(case))
    mid = (vertices[1:]+vertices[:-1])/2
    x = (mid.real-vertices.real.min())/case["reference"]["length"]
    alpha = np.deg2rad(case["freestream"]["angle_of_attack_deg"])
    area = case["reference"]["area"]
    theta = column(replayed,"theta_rad")
    np.testing.assert_array_equal(theta,column(fit,"theta_rad"))
    # Evaluate the analytic edge speed directly in circle coordinates.
    offset = case["geometry"]["circle_offset"]
    zeta = (1+offset)*np.exp(1j*theta)-offset
    exact = 1-(2*(np.sin(theta-alpha)+np.sin(alpha))/abs(1-zeta**-2))**2
    np.testing.assert_allclose(exact,column(replayed,"analytic_cp"),atol=2.e-12,rtol=0)
    def force(cp):
        return panel_forces(vertices,cp,alpha,area)
    forces = dict(analytic=force(exact),reconstructed=force(column(fit,"exact_field_cp")))
    cubic_fit = records(cubic/"reconstruction.csv")
    np.testing.assert_array_equal(theta,column(cubic_fit,"theta_rad"))
    forces["cubic_reconstructed"] = force(column(cubic_fit,"exact_field_cp"))
    stages = dict(inviscid=first,coupled=final,cubic=cubic)
    if coupled_cubic and n==320:
        test = root/"wake-cubic320"/f"{prefix}-w0"
        assert json.loads((test/"step-00.json").read_text())==trial
        stages["cubic_coupled"] = converged_step(test)
    for name,step in stages.items():
        surface = records(step/"surface.csv")
        np.testing.assert_array_equal(theta,column(surface,"theta_rad"))
        cp = column(surface,"cp")
        if step==first:
            np.testing.assert_allclose(cp,column(replayed,"cp"),atol=1.e-12,rtol=0)
        result = json.loads((step/"result.json").read_text())
        assert result["status"]=="converged"
        coeff = result["coefficients"]
        forces[name] = force(cp)
        np.testing.assert_allclose(sum(forces[name]),complex(coeff["drag_pressure"],coeff["lift"]),
                                   atol=1.e-13,rtol=0)
    np.testing.assert_array_equal(forces["inviscid"][x>=.1],forces["cubic"][x>=.1])
    # Pair upper and lower panels at the same x, starting at the nose.
    half = len(x)//2
    np.testing.assert_allclose(x[:half][::-1],x[half:],atol=1.e-14,rtol=0)
    return x[half:],{k:v[:half][::-1]+v[half:] for k,v in forces.items()}


def summarize(x,forces,n,placement):
    rows = []
    for state,f in forces.items():
        row = dict(grid=n,placement=placement,state=state,lift=f.sum().imag,
                   drag=f.sum().real,nose=f.real[x<=.05].sum(),
                   middle=f.real[(x>.05)&(x<.95)].sum(),tail=f.real[x>=.95].sum())
        rows.append(row)
        print(n,placement,state,*(f'{row[k]*1.e6:.3f}' for k in ("drag","nose","middle","tail")))
    return rows


def plot(x,curves,path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig,axes = plt.subplots(2,2,figsize=(10.6,7.1),layout="constrained")
    fig.suptitle("Leading-edge pressure recovery   •   Joukowski at 1°",weight="bold",fontsize=15)
    colors = ("#275d87","#c35620","#228372","#714e8e")
    for ax,side in zip(axes[0],("centered","shifted")):
        data = curves[320,side]
        for (k,label,style),color in zip((("inviscid","Current fit","-"),("reconstructed","Current fit, exact field","--"),
                                          ("cubic","Cubic fit","-"),("cubic_reconstructed","Cubic fit, exact field","--")),colors):
            err = (data[k]-data["analytic"]).real
            ax.plot(x,1.e3*err.cumsum(),style,lw=2,color=color,label=label)
        ax.axvline(.05,lw=1,ls=":",color=".35")
        ax.set(title=f"{side.capitalize()} grid, 320²",xlabel="Chord position  x/c",xlim=(0,.15),ylim=(-.4,5.7))
    axes[0,0].set_ylabel("Cumulative inviscid drag error  × 10³")
    axes[0,1].legend(loc="lower right",fontsize=8,frameon=False)
    grids = [240,320,400]
    for k,label,color in (("inviscid","Current",colors[0]),("cubic","Cubic",colors[2])):
        for side,style in (("centered","o-"),("shifted","s--")):
            values = [curves[n,side][k].sum().real for n in grids]
            axes[1,0].plot(grids,np.array(values)*1.e3,style,label=f"{label}, {side}",color=color)
    axes[1,0].set(title="Integrated inviscid pressure drag",xticks=grids,xlabel="Cells per direction",
                  ylabel="Pressure drag coefficient  × 10³",ylim=(0,8))
    axes[1,0].legend(frameon=False,fontsize=8)
    for (k,label),color in zip((("inviscid","Current, inviscid"),("coupled","Current, coupled"),
                               ("cubic","Cubic, inviscid"),("cubic_coupled","Cubic, coupled")),colors):
        if k in curves[320,"centered"]:
            diff = curves[320,"shifted"][k]-curves[320,"centered"][k]
            axes[1,1].plot(x,1.e6*diff.real.cumsum(),label=label,color=color,lw=1.8)
    axes[1,1].set(title="Grid placement effect at 320²",xlabel="Chord position  x/c",
                  ylabel="Cumulative drag, shifted − centered  × 10⁶",xlim=(0,1))
    axes[1,1].legend(frameon=False,fontsize=8,loc="upper right")
    for ax in axes.flat:
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.25)
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,dpi=155)
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("--solve",type=Path,help="generate fresh exact-field replays")
    parser.add_argument("--replay",type=Path,help="directory for exact-field replays")
    parser.add_argument("--csv",type=Path,required=True)
    parser.add_argument("--plot",type=Path)
    parser.add_argument("--coupled-cubic",action="store_true")
    args = parser.parse_args()
    replay = args.replay or args.build/"pressure-replay-cubic"
    if args.solve:
        replay.mkdir(parents=True)
    rows = []
    curves = {}
    for n in (240,320,400):
        for side in ("centered","shifted"):
            x,forces = analyze(args.build,replay,n,side,args.solve,args.coupled_cubic)
            curves[n,side] = forces
            rows.extend(summarize(x,forces,n,side))
    args.csv.parent.mkdir(parents=True,exist_ok=True)
    with args.csv.open("w",newline="") as out:
        writer = csv.DictWriter(out,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    if args.plot:
        plot(x,curves,args.plot)
