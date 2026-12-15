"""Audit surface shear transfer and isolate surface-model and wake-inlet effects."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from downstream_wake import audit


def comparison(head,reset,matched):
    groups = []
    for root,model,initial in ((head,"head","joined_equilibrium"),
                               (reset,"energy_shear_lag","joined_equilibrium"),
                               (matched,"energy_shear_lag","surface_match")):
        runs = audit(root)
        for run in runs:
            path = root/f'{run["placement"]}-{run["grid"]}-w0'
            case = json.loads((path/"step-00.json").read_text())
            assert case["boundary_layer"].pop("turbulent_model","head")==model
            assert case["wake"]["displacement"].pop("shear_initialization","joined_equilibrium")==initial
            run["inputs"] = case
            last = path/f'step-{run["history"][-1]["step"]:02d}'
            wake = json.loads((last/"viscous_wake.json").read_text())
            assert wake["downstream"]["shear_initialization"]==initial
            run["wake_shear"] = np.array([p["shear_coefficient"] for p in
                                         [wake["inlet"],*wake["downstream"]["stations"]]])
            with (last/"boundary_layer.csv").open(newline="") as stream:
                run["surface"] = list(csv.DictReader(stream))
        groups.append(runs)
    for base,control,joined in zip(*groups):
        assert base["inputs"]==control["inputs"]==joined["inputs"]
        assert base["profile"]["s"]==control["profile"]["s"]==joined["profile"]["s"]
        d = [r["history"][-1]["wake_exit_drag"] for r in (base,control,joined)]
        print(joined["placement"],"surface and matching changes in CD",np.diff(d))
    return groups


def plot(groups,path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    base,reset,matched = groups
    ref = matched[0]
    chord = ref["inputs"]["reference"]["length"]
    angle = ref["inputs"]["freestream"]["angle_of_attack_deg"]
    fig,((skin,shear),(surface_delta,wake_delta)) = plt.subplots(
        2,2,figsize=(11,7.6),layout="constrained")
    fig.suptitle(f'Surface and wake shear   •   Joukowski at {angle:g}°   •   {ref["grid"]}²',weight="bold")
    for side,color in (("upper","#216395"),("lower","#b85c21")):
        for r,style in ((base[0],"--"),(ref,"-")):
            branch = [p for p in r["surface"] if p["branch"]==side and p["cf"]]
            s = np.array([float(p["s"])/chord for p in branch])
            visible = s>=.05  # Exclude the stagnation singularity in local Cf.
            skin.plot(s[visible],1.e3*np.array([float(p["cf"]) for p in branch])[visible],style,color=color,
                      lw=1.6,label=side.capitalize() if style=="-" else None)
            if style=="-":
                ct = [float(p["shear_coefficient"] or "nan") for p in branch]
                aft = s-s[-1]>=-.46
                shear.plot(s[aft]-s[-1],1e3*np.array(ct)[aft],color=color,lw=2)
    skin.set(title="Surface friction on the centered grid",ylabel="Cf × 1,000",
             xlabel="Distance from stagnation / chord",xlim=(.05,1.04))
    skin.plot([],[],"--",color=".4",label="Head control")
    skin.legend(frameon=False,fontsize=9,loc="upper right")
    shear.axvline(0,color=".55",ls=":")
    shear.plot(ref["profile"]["s"],1e3*ref["wake_shear"],color="#008474",lw=2,label="Matched wake")
    shear.scatter([0],[1e3*ref["wake_shear"][0]],color="#008474",s=34,zorder=3)
    shear.set(title="Turbulent shear across the trailing edge",xlabel="Signed distance from trailing edge / chord",
              ylabel="cτ × 1,000",xlim=(-.45,ref["profile"]["s"][-1]))
    shear.legend(frameon=False,fontsize=9)
    for ax,first,second,title in ((surface_delta,base,reset,"Surface transport − Head, equilibrium inlet"),
                                  (wake_delta,reset,matched,"Matched − equilibrium inlet, same surface model")):
        for before,after,color in zip(first,second,("#344784","#ad4c77")):
            delta = np.subtract(after["profile"]["drag"],before["profile"]["drag"])
            ax.plot(after["profile"]["s"],delta*1.e6,color=color,lw=2,label=after["placement"].capitalize())
        ax.set(title=title,xlabel="Wake extrapolation distance / chord",ylabel="Change in CD × 10⁶")
        ax.legend(frameon=False,fontsize=9)
    for ax in (skin,shear,surface_delta,wake_delta):
        ax.grid(alpha=.17)
        ax.spines[["right","top"]].set_visible(False)
    fig.supxlabel("The drag panels use different vertical scales. Each curve compares two converged solutions.",
                  fontsize=10)
    fig.savefig(path,dpi=170)
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("head","reset","matched"):
        parser.add_argument(key,type=Path)
    parser.add_argument("--plot",type=Path,required=True)
    args = parser.parse_args()
    plot(comparison(args.head,args.reset,args.matched),args.plot)
