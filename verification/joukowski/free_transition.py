"""Predicted transition on the shipped Joukowski case, with and without its trip.

    python free_transition.py path/to/aero-solve --plot figure.png
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.checks import check

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT/"verification/joukowski/free-transition.json"
SIDES = ("upper","lower")


def run(exe, case, folder):
    path = folder.with_suffix(".json")
    path.write_text(json.dumps(case),encoding="utf-8")
    subprocess.run([str(exe),"--case",str(path),"--out",str(folder)],check=True,capture_output=True)
    rows = list(csv.DictReader(open(folder/"boundary_layer.csv",encoding="utf-8")))
    return json.loads((folder/"boundary_layer.json").read_text(encoding="utf-8")),rows


def campaign(exe, root):
    case = json.loads(CASE.read_text(encoding="utf-8"))
    free = json.loads(json.dumps(case))
    del free["boundary_layer"]["trip_x_over_c"]
    out = {"tripped": run(exe,case,root/"tripped"),"free": run(exe,free,root/"free")}
    layer,_ = out["tripped"]
    free_layer,_ = out["free"]
    for side in SIDES:
        check(f"{side}: predicted onset x/c",free_layer[side]["predicted_transition_x_over_c"])
        check(f"{side}: laminar separation x/c",free_layer[side]["laminar_separation_x_over_c"])
        check(f"{side}: N at laminar separation",free_layer[side]["amplification_at_laminar_separation"])
    # The trip at x/c = 0.33 sits between the two predicted onsets.
    check("upper side keeps its predicted onset with the trip",
          layer["upper"]["transition_s_over_c"]-free_layer["upper"]["transition_s_over_c"],below=1e-12)
    check("lower side transitions at the trip, x/c",layer["lower"]["transition_x_over_c"],reference=0.33,below=1e-12)
    return out


def plot(out, path):
    chord = json.loads(CASE.read_text(encoding="utf-8"))["reference"]["length"]
    plt = plotting.pyplot()
    fig,axes = plt.subplots(2,2,figsize=(12.5,7.2),layout="constrained",sharex="col")
    for col,side in enumerate(SIDES):
        for name,color,style,label in (("free",plotting.BLUE,"-","free transition"),
                                       ("tripped",plotting.ORANGE,"--","trip at x/c = 0.33")):
            layer,rows = out[name]
            branch = [r for r in rows if r["branch"]==side]
            s = np.array([float(r["s"]) for r in branch])/chord
            n = np.array([float(r["amplification"]) if r["amplification"] else np.nan for r in branch])
            cf = np.array([float(r["cf"]) if r["cf"] else np.nan for r in branch])
            axes[0,col].plot(s,n,style,color=color,label=label)
            axes[1,col].plot(s,cf,style,color=color,label=label)
            for ax in axes[:,col]:
                ax.axvline(layer[side]["transition_s_over_c"],color=color,lw=.8,ls=style)
        free = out["free"][0][side]
        axes[0,col].axhline(9,color=plotting.MUTED,lw=.8,ls=":")
        axes[0,col].text(0.01,9.3,"N = 9",color=plotting.MUTED,fontsize=8)
        if free["laminar_separation_s_over_c"]:
            for ax in axes[:,col]:
                ax.axvline(free["laminar_separation_s_over_c"],color=plotting.INK,lw=1)
            axes[0,col].text(free["laminar_separation_s_over_c"]+0.01,1,
                             "where Thwaites would separate\n(after transition, not reached)",fontsize=8)
        axes[0,col].set(title=f"{side.capitalize()} side",ylabel="N",ylim=(0,12))
        axes[1,col].set(xlabel="s/c from stagnation",ylabel="Cf",ylim=(0,0.012))
        for ax in axes[:,col]:
            ax.grid()
    axes[0,0].legend(frameon=False,fontsize=9,loc="upper left")
    fig.suptitle("Joukowski airfoil, 1°, Re = 4 million, 160² cells: predicted transition, and a trip between the two onsets")
    plotting.save(fig,path)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("solve",type=Path)
    parser.add_argument("--plot",type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        out = campaign(args.solve.resolve(),Path(folder))
        if args.plot:
            plot(out,args.plot)
