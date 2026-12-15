"""Compare aligned and straight viscous wakes on matched grid placements."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from downstream_wake import audit
from sensitivity import matched_drag
from transition_feedback import check_convergence


def compare(build,n):
    aligned = build/f"wake-aligned{n}"
    control = build/f"wake-surface{n}"
    for data in audit(aligned):
        side = data["placement"]
        directory = f"{side}-{n}-w0"
        root = control/directory
        base = json.loads((root/"history.json").read_text())
        assert base["status"]=="criteria_met" and base["width_cells"]==0
        check_convergence(base)
        for key in ("anderson_depth","weight","grid","placement","wake_intervals","wake_length_over_c"):
            assert data[key]==base[key]
        assert data["coupling_tolerance"]==base.get("coupling_tolerance",1.e-4)
        case = json.loads((root/"step-00.json").read_text())
        case["wake"]["displacement"]["y_over_c"] = [0.]*data["wake_intervals"]
        assert case==data["initial_case"]
        last,ref = data["history"][-1],base["history"][-1]
        step = root/f'step-{ref["step"]:02d}'
        report = json.loads((step/"viscous_wake.json").read_text())
        stations = report["downstream"]["stations"]
        coeff = json.loads((step/"result.json").read_text())["coefficients"]
        assert coeff["lift"]==ref["lift"]
        chord = case["reference"]["length"]
        straight = dict(s=[p["s"]/chord for p in stations],drag=[p["drag_extrapolated"] for p in stations])
        cd0,cd = matched_drag(straight,.25),matched_drag(data["profile"],.25)
        final = aligned/directory/f'step-{last["step"]:02d}'
        x,y,u,v,target = np.loadtxt(final/"wake_path.csv",delimiter=",",skiprows=1).T
        s = np.asarray(data["profile"]["s"])
        row = dict(grid=n,placement=side,updates=last["step"],straight_updates=ref["step"],
                   exit_x_over_c=x[-1],exit_y_over_c=y[-1],path_peak=last["path_peak"],
                   body_peak=last["raw_peak"],wake_peak=last["wake_peak"],
                   lift=last["lift"],straight_lift=ref["lift"],delta_lift=last["lift"]-ref["lift"],
                   drag_quarter=cd,straight_drag_quarter=cd0,delta_drag_quarter=cd-cd0,
                   pressure_drag=data["pressure_drag"],straight_pressure_drag=coeff["drag_pressure"],
                   mass_gap=last["combined_mass_gap"],global_mass_imbalance=last["global_mass_imbalance"])
        # The path export omits the fixed trailing-edge point at s = y = 0.
        yield row,(s,np.r_[0.,y],data["history"])


def plot(rows,curves,path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    fig,axes = plt.subplots(2,2,figsize=(11.2,7.6))
    fig.subplots_adjust(left=.09,right=.98,bottom=.1,top=.818,hspace=.48,wspace=.27)
    fig.text(.07,.935,"Viscous wake alignment",fontsize=20,weight="bold",color="#112f41")
    fig.text(.07,.888,"Joukowski at 1°    /    Re = 4 million    /    changes relative to the straight wake on each grid",
             color="#476174",fontsize=11)
    path_ax,residual = axes[0]
    grids = sorted({r["grid"] for r in rows})
    for side,color,marker in (("centered","#116687","o"),("shifted","#bd5124","s")):
        s,y,history = curves[320,side]
        path_ax.plot(s,100*y,lw=2,color=color,marker=marker,markevery=(0 if side=="centered" else 2,4),
                     ms=5,mfc="white",label=side.capitalize())
        residual.semilogy([r["step"] for r in history],[r["path_peak"] for r in history],
                          lw=1.7,color=color,marker=marker,ms=4)
        group = [r for r in rows if r["placement"]==side]
        for ax,key,scale in zip(axes[1],("delta_lift","delta_drag_quarter"),(1.e6,1.e8)):
            ax.plot([r["grid"] for r in group],[r[key]*scale for r in group],
                    lw=1.8,marker=marker,color=color,ms=6)
    path_ax.axvline(.25,ls=":",color=".45")
    path_ax.set(title="Converged path · 320²",xlabel="Arc length from trailing edge / chord",
                ylabel="Height above straight wake (% chord)",xlim=(0,.5),ylim=(0,.38))
    path_ax.legend(frameon=False,loc="upper left")
    residual.axhline(1.e-6,ls="--",color=".45")
    residual.text(.98,1.5e-6,"Path tolerance",transform=residual.get_yaxis_transform(),ha="right",color=".35")
    residual.set(title="Path convergence · 320²",xlabel="Feedback update",ylabel="Peak height mismatch / chord")
    residual.xaxis.set_major_locator(MaxNLocator(integer=True))
    axes[1,0].set(title="Lift change",ylabel=r"$\Delta C_L$  × 10⁶")
    axes[1,1].set(title="Wake drag change at s/c = 0.25",ylabel=r"$\Delta C_D$  × 10⁸")
    for ax in axes[1]:
        ax.set(xticks=grids,xlabel="Cells per direction")
        ax.axhline(0,lw=.9,color=".55")
        ax.margins(y=.12)
    for ax in axes.flat:
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.22)
    path.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(path,dpi=155)
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("--csv",required=True,type=Path)
    parser.add_argument("--plot",required=True,type=Path)
    args = parser.parse_args()
    rows,curves = [],{}
    for n in (240,320,400):
        for row,curve in compare(args.build,n):
            rows.append(row)
            curves[n,row["placement"]] = curve
    args.csv.parent.mkdir(parents=True,exist_ok=True)
    with args.csv.open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    plot(rows,curves,args.plot)
