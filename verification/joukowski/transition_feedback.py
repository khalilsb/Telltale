"""Compare paired, unfiltered airfoil histories at the same resolution."""
import argparse
import json
from pathlib import Path

import numpy as np


def check_convergence(data):
    """Reapply the requested tolerance to three consecutive unfiltered updates."""
    history = data["history"]
    tol = data.get("coupling_tolerance",1.e-4)
    assert 0 < tol <= 1.e-4 and len(history)>=4
    for row,prev in zip(history[-3:],history[-4:-1]):
        assert row["step"]==prev["step"]+1 and row["raw_peak"]<=tol
        if data.get("wake_intervals"):
            assert row["wake_peak"]<=tol
        if "path_tolerance" in data:
            assert row["path_peak"]<=data["path_tolerance"]<=1.e-6
        assert abs(row["lift"]-prev["lift"])<=1.e-5
        assert max(abs(np.subtract(row["endpoints"],prev["endpoints"])))<=1.e-3


def read_pair(root):
    pair = []
    for placement in ("centered","shifted"):
        path, = root.glob(f"{placement}-*-w0/history.json")
        data = json.loads(path.read_text())
        assert data["placement"]==placement and data["width_cells"]==0
        history = data["history"]
        assert history and all(r["peak"]==r["raw_peak"] for r in history)
        if data["status"]=="criteria_met":
            check_convergence(data)
        last = history[-1]
        print(root.name,placement,data["status"],last["step"],f'{last["raw_peak"]:.5g}')
        pair.append(data)
    for key in ("grid","transition_length_over_c","anderson_depth","weight","coupling_tolerance"):
        assert pair[0].get(key)==pair[1].get(key)
    return pair


def plot(pairs,path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    n, = {d["grid"] for pair in pairs for d in pair}
    tol, = {d.get("coupling_tolerance",1.e-4) for pair in pairs for d in pair}
    fig,axes = plt.subplots(1,2,figsize=(10.4,5.2))
    fig.subplots_adjust(left=.09,right=.98,bottom=.25,top=.84,wspace=.24)
    fig.suptitle(f"Unfiltered wall feedback  •  Joukowski at 1°  •  {n} × {n}",weight="bold")
    colors = ["#9c432c","#ac7721","#2e78a8","#007869","#724488"]
    for j,pair in enumerate(pairs):
        length = pair[0].get("transition_length_over_c",0.)
        depth = pair[0].get("anderson_depth",0)
        label = f"L/c = {length:g}" if length else "Abrupt"
        if depth:
            label += f", Anderson({depth})"
        for ax,d in zip(axes,pair):
            x = [r["step"] for r in d["history"]]
            y = [r["raw_peak"] for r in d["history"]]
            color = colors[j%len(colors)]
            ax.semilogy(x,y,marker=".",ms=7 if not length else 4,color=color,label=label,
                        lw=2.7 if not length else 1.5,ls="--" if not length else "-")
            marker = {"layer_failure":"x","criteria_met":"o","iteration_limit":"s"}[d["status"]]
            ax.plot(x[-1],y[-1],marker=marker,color=color,mfc="white",ms=10 if not length else 6,mew=1.8)
    for ax,side in zip(axes,("Centered","Shifted")):
        ax.set(title=f"{side} grid",xlabel="Feedback update")
        ax.axhline(tol,color=".3",ls="--",lw=1.)
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.2)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    axes[0].set_ylabel("Peak raw wall mismatch / U∞")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="lower center",bbox_to_anchor=(.5,.065),
               ncol=min(len(pairs),4),frameon=False,fontsize=9)
    fig.supxlabel(f"Dashed line = {tol:g}      ○  All checks passed      ×  Last state before failure      □  Step limit",
                  fontsize=10,y=.018)
    fig.savefig(path,dpi=170)
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaigns",type=Path,nargs="+")
    parser.add_argument("--plot",type=Path,required=True)
    args = parser.parse_args()
    plot([read_pair(root) for root in args.campaigns],args.plot)
