"""Replay leading-edge fits on the same exact and computed potential samples."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

import numpy as np

from pressure_budget import panel_forces, polygon
import _aeroflow  # noqa: F401
from aeroflow.airfoil import baseline


def configurations():
    placements = {"centered":[0,0],"shifted":[.37,-.23]}
    for n in (240,320,400):
        for side,offset in placements.items():
            yield n,side,offset
    # Hold each axis fixed in turn, then check another pair of offsets.
    yield 320,"x_only",[.37,0]
    yield 320,"y_only",[0,-.23]
    yield 320,"diagonal",[-.27,.41]
    yield 320,"near_seam",[.16,.04]


def generate(solve,root):
    root.mkdir(parents=True)
    for n,side,offset in configurations():
        case = baseline()
        case["grid"].update(cells=[n,n],translation_fraction=offset)
        case["case_id"] = f"{side}-{n}"
        case["boundary_layer"]["transition_length_over_c"] = .01
        case["solver"]["wall_velocity_fit"] = "constrained_cubic_nose"
        out = root/case["case_id"]
        cfg = out.with_suffix(".json")
        cfg.write_text(json.dumps(case,indent=2))
        subprocess.run([solve,"--case",cfg,"--out",out,"--check-reconstruction"],check=True)


FITS = ("quadratic","cubic","weighted","constrained","combined")


def operator(basis,weights,columns):
    """Return the slope row via SVD, independently of the native normal equations."""
    scale = np.sqrt(weights)
    matrix = scale[:,None]*basis[:,columns]
    u,s,vh = np.linalg.svd(matrix,full_matrices=False)
    assert len(s)==len(columns) and s[-1]>s[0]*1.e-12
    return ((vh[:,1]/s)@u.T)*scale,s[0]/s[-1]


def replay_panel(block,blend,fit):
    _,_,t,n,native_weight,phi,exact,fraction = block.T
    ratio = 1+blend*(fraction-1)
    weights = native_weight if fit in ("weighted","combined") else native_weight/ratio
    basis = np.column_stack((np.ones_like(t),t,t*t-n*n,t*n,t*(t*t-3*n*n)))
    low,condition = operator(basis,weights,[0,1,2,3])
    if fit=="quadratic":
        slope = low
    else:
        cols = [0,1,2,4] if fit in ("constrained","combined") else [0,1,2,3,4]
        high,condition = operator(basis,weights,cols)
        slope = (1-blend)*low+blend*high
    return slope@np.column_stack((phi,exact)),condition,np.linalg.norm(slope)


def replay(root,n,side,offset):
    path = root/f"{side}-{n}"
    case = json.loads(path.with_suffix(".json").read_text())
    diag = json.loads((path/"diagnostics.json").read_text())
    result = json.loads((path/"result.json").read_text())
    assert result["status"]=="converged" and diag["wall_velocity_fit"]=="constrained_cubic_nose"
    assert case["grid"]["translation_fraction"]==offset and diag["cells"]==[n,n]
    assert "wall_normal_speed" not in case and "displacement" not in case["wake"]
    vertices = np.asarray(polygon(case))
    x = ((vertices[1:]+vertices[:-1]).real/2-vertices.real.min())/case["reference"]["length"]
    speed = case["freestream"]["speed"]
    h = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/n
    area = case["reference"]["area"]
    alpha = np.radians(case["freestream"]["angle_of_attack_deg"])
    cl = 2*diag["analytic_circulation"]/(area*speed)
    values = np.loadtxt(path/"leading_stencils.csv",skiprows=1,delimiter=",")
    panels,first,counts = np.unique(values[:,0].astype(int),return_index=True,return_counts=True)
    np.testing.assert_array_equal(panels,np.flatnonzero(x<.1))
    ut,cp,analytic = np.loadtxt(path/"surface.csv",skiprows=1,delimiter=",",usecols=(4,5,6)).T
    exact_fit = np.loadtxt(path/"reconstruction.csv",skiprows=1,delimiter=",",usecols=3)
    blocks = np.split(values,first[1:])
    blend = np.clip((.1-x[panels])/.05,0.,1.)
    blend = blend**2*(3-2*blend)
    rows = []
    for fit in FITS:
        predictions = [replay_panel(block,b,fit) for block,b in zip(blocks,blend,strict=True)]
        velocities,conditions,gains = map(np.asarray,zip(*predictions))
        velocities /= h
        field = np.column_stack((cp,exact_fit))
        field[panels] = 1-(velocities/speed)**2
        loads = panel_forces(vertices,1.,alpha,area)@field
        if fit=="combined":
            np.testing.assert_allclose(velocities[:,0],ut[panels],rtol=0,atol=1.e-10)
            np.testing.assert_allclose(field[:,1],exact_fit,rtol=0,atol=1.e-10)
            native = result["coefficients"]
            np.testing.assert_allclose(loads[0],complex(native["drag_pressure"],native["lift"]),
                                       rtol=0,atol=1.e-11)
        rms = np.sqrt(np.average((field[:,0]-analytic)**2,weights=abs(np.diff(vertices))))
        inner = x[panels]<=.05
        rows.append(dict(grid=n,placement=side,fit=fit,panels=len(panels),
                         min_samples=min(counts[inner]),max_samples=max(counts[inner]),
                         max_condition=max(conditions[inner]),max_gain=max(gains[inner]),
                         pressure_drag=loads[0].real,lift_error=loads[0].imag-cl,cp_rms=rms,
                         exact_drag=loads[1].real,exact_lift_error=loads[1].imag-cl))
    return rows


def plot(rows,path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig,axes = plt.subplots(2,2,figsize=(11,7.2))
    fig.subplots_adjust(left=.085,right=.985,bottom=.11,top=.81,wspace=.22,hspace=.45)
    fig.suptitle("Leading-edge reconstruction under grid translation",fontsize=16,weight="bold",y=.98)
    labels = ("Quadratic","Cubic","Row weights only","Constraint only","Both changes")
    colors = ("#657188","#b34328","#bd7b0d","#4263a5","#007568")
    offsets = ("Centered","Shifted","x only","y only","Diagonal","Near seam")
    for ax,(key,title) in zip(axes[0],(("max_condition","Largest condition number"),
                                       ("max_gain","Largest slope sensitivity"))):
        for i,fit in enumerate(FITS):
            values = [r[key] for r in rows if r["grid"]==320 and r["fit"]==fit]
            ax.vlines(i,min(values),max(values),color=colors[i],lw=2)
            ax.scatter([i]*len(values),values,facecolors="white",edgecolors=colors[i],lw=1.6,s=38,zorder=3)
        ax.set_xticks(range(5),["Quadratic","Cubic","Weights","Constraint","Both"])
        ax.set(title=title+"   •   first 5% chord",xlim=(-.55,4.55))
        ax.set_ylim(bottom=0)
    for ax,(key,title) in zip(axes[1],(("pressure_drag","Inviscid pressure drag"),
                                       ("lift_error","Lift error against analytic circulation"))):
        ax.axhline(0,color=".45",lw=.8)
        for i,(fit,label,color) in enumerate(zip(FITS,labels,colors)):
            values = [r[key]*1.e3 for r in rows if r["grid"]==320 and r["fit"]==fit]
            ax.scatter(np.arange(6)+.13*(i-2),values,color=color,label=label,s=34,zorder=3)
        ax.set_xticks(range(6),offsets,rotation=18,ha="right")
        ax.set_title(title+"  × 10³")
    for ax in axes.flat:
        ax.grid(axis="y",alpha=.22)
        ax.spines[["top","right"]].set_visible(False)
    fig.legend(*axes[1,0].get_legend_handles_labels(),loc="upper center",bbox_to_anchor=(.5,.935),
               ncol=5,frameon=False,columnspacing=1.,handletextpad=.3)
    fig.text(.5,.867,"Joukowski at 1°   •   320 × 320 cells   •   Six positions per fit",ha="center",color="#455164")
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,dpi=145)
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--solve",type=Path,help="generate fresh C++ traces in a new directory")
    parser.add_argument("--csv",type=Path,required=True)
    parser.add_argument("--plot",type=Path)
    args = parser.parse_args()
    if args.solve:
        generate(args.solve,args.root)
    rows = [row for config in configurations() for row in replay(args.root,*config)]
    args.csv.parent.mkdir(parents=True,exist_ok=True)
    with args.csv.open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    if args.plot:
        plot(rows,args.plot)
