"""Compare matched surface and wake transport runs at fixed cell and wake spacing.

The study exists for two wall-speed fits. Each has its own control and four
variations, saved in `build`.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

from downstream_wake import audit
import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import baseline


def matched_drag(profile,distance):
    """Require an actual sample, even when the comparison point is the last station."""
    indices = np.flatnonzero(np.isclose(profile["s"],distance,atol=1.e-13,rtol=0))
    if len(indices)!=1:
        raise ValueError(f"Expected one sample at s/c = {distance}")
    return profile["drag"][indices[0]]


def check_inputs(data,variant,fit):
    """Specify the intended perturbations independently of the feedback driver."""
    case = baseline()
    case["case_id"] = "step-00"
    if data["placement"]=="shifted":
        case["grid"]["translation_fraction"] = [.37,-.23]
    if variant=="domain":
        case["domain"].update(lower=[-6.25]*2,upper=[6.25]*2)
        case["grid"]["cells"] = [400]*2
    stride = 2 if variant=="stride" else 1
    case["boundary_layer"].update(station_stride=stride,transition_length_over_c=.01,
                                  turbulent_model="energy_shear_lag")
    n = 16 if variant=="short" else 32
    case["wake"]["displacement"] = dict(length_over_c=n/64,normal_speed=[0.]*n,
                                        method="energy_shear_lag",shear_initialization="surface_match")
    case["solver"]["wall_velocity_fit"] = fit
    assert data["initial_case"]==case,variant
    assert data.get("coupling_tolerance",1.e-4)==(1.e-6 if variant=="tight" else 1.e-4)
    assert data["weight"]==.5 and data["anderson_depth"]==16


FOLDERS = {"tapered_shared_nose":("wake-surface320","wake-sensitivity-"),
           "focal_nose":("wake-focal320","focal-sensitivity-")}


def compare(build,fit="tapered_shared_nose"):
    rows = []
    controls = {}
    control,prefix = FOLDERS[fit]
    for variant in ("control","stride","domain","tight","short"):
        folder = control if variant=="control" else prefix+variant
        for data in audit(build/folder):
            check_inputs(data,variant,fit)
            final = data["history"][-1]
            placement = data["placement"]
            row = dict(fit=fit,case=variant,placement=placement,updates=final["step"],
                       lift=final["lift"],pressure_drag=data["pressure_drag"],
                       drag_quarter=matched_drag(data["profile"],.25),
                       exit_s_over_c=data["profile"]["s"][-1],exit_drag=final["wake_exit_drag"],
                       mass_gap=final["combined_mass_gap"],body_peak=final["raw_peak"],
                       wake_peak=final["wake_peak"])
            if variant=="control":
                controls[placement] = row
            for key in ("lift","pressure_drag","drag_quarter","exit_drag"):
                row["delta_"+key] = row[key]-controls[placement][key]
            rows.append(row)
    return rows


def plot(rows,path):
    plt = plotting.pyplot()

    fig,axes = plt.subplots(1,4,figsize=(11.4,4.9),sharey=True)
    fig.subplots_adjust(left=.18,right=.98,top=.70,bottom=.21,wspace=.16)
    fig.suptitle("Which settings change the coupled loads?",fontsize=16,weight="bold",y=.97)
    labels = ["BL station stride 2","25% wider domain","Residual limit 10⁻⁶","Wake cut to 0.25c"]
    cols = [("delta_lift","Lift"),("delta_pressure_drag","Pressure drag"),
            ("delta_drag_quarter","Wake drag at 0.25c"),("delta_exit_drag","Wake drag at exit")]
    for ax,(key,title) in zip(axes,cols):
        ax.set_title(title,fontsize=11,weight="bold",pad=10)
        for i in (0,2):
            ax.axhspan(i-.5,i+.5,color="#eff4f7",zorder=0)
        styles = ((fit,side,dy,mark,color,filled) for fit,dy0,color in
                  (("tapered_shared_nose",-.17,plotting.MUTED),("focal_nose",.17,plotting.BLUE))
                  for side,dy,mark,filled in (("centered",dy0-.06,"o",True),("shifted",dy0+.06,"D",False)))
        for fit,side,dy,mark,color,filled in styles:
            changes = [abs(r[key]) for r in rows if r["placement"]==side and r["case"]!="control" and r["fit"]==fit]
            if not changes:
                continue
            name = ("Quadratic fit" if fit=="tapered_shared_nose" else "Square-root fit")+f", {side}"
            ax.scatter(changes,np.arange(4)+dy,s=34,marker=mark,label=name,zorder=3,
                       color=color if filled else "white",edgecolors=color,linewidths=1.4)
        ax.set(xscale="log",xlim=(1.e-10,1.e-4),ylim=(3.5,-.5))
        ax.set_xticks([1.e-9,1.e-7,1.e-5])
        ax.set_yticks(range(4),labels)
        ax.tick_params(axis="both",which="both",length=0,pad=6)
        ax.grid(axis="x",alpha=.35)
        ax.spines[:].set_visible(False)
    fig.legend(*axes[0].get_legend_handles_labels(),loc="upper center",bbox_to_anchor=(.5,.915),
               ncol=2,frameon=False)
    fig.text(.58,.086,"Absolute change in coefficient relative to the same grid placement  (log scale)",
             ha="center",fontsize=10)
    fig.text(.58,.028,"The exit is at 0.5c for all runs except the short wake. Only the 0.25c column holds the sampling distance fixed.",
             ha="center",fontsize=9,color="#425260")
    plotting.save(fig,path)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("--csv",type=Path,required=True)
    parser.add_argument("--plot",type=Path)
    parser.add_argument("--fits",nargs="+",default=list(FOLDERS),choices=list(FOLDERS))
    args = parser.parse_args()
    rows = [row for fit in args.fits for row in compare(args.build,fit)]
    args.csv.parent.mkdir(parents=True,exist_ok=True)
    with args.csv.open("w",newline="") as out:
        writer = csv.DictWriter(out,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    if args.plot:
        plot(rows,args.plot)
