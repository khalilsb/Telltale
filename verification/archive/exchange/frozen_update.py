"""Apply one damped update from retained attached BL data and measure the outer response."""
import argparse
import json
from pathlib import Path
import numpy as np

import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon, run
from aeroflow.wall_transfer import panel_normal_speeds


def experiment(exe, source_root, root, plots):
    report, curves = {}, {}
    weight = 0.25
    for placement in ("centered","shifted"):
        name = f"{placement}-g320-p1024"
        case = json.loads((source_root/f"{name}.json").read_text())
        vertices = polygon(case)
        # Regenerate the input wall speeds from this binary's unforced BL.
        base, initial_surface = run(exe, root, case, vertices, name+"-base", None)
        initial = root/(name+"-base")
        lengths = np.abs(np.diff(vertices))
        target, coverage = panel_normal_speeds(case, initial, lengths)
        if any(abs(s["covered_fraction"]-1)>1e-10 for s in coverage.values()):
            raise ValueError(f"{name}: incomplete attached displacement coverage")
        speeds = (weight*target).tolist()
        updated, surface = run(exe, root, case, vertices, name+"-updated", speeds)
        assert abs(updated["wall"]-weight*sum(b["cv_flux"] for b in coverage.values())) < 1e-12
        assert abs(updated["gamma"]-base["gamma"]) > 1e-7
        branch_changes = {}
        for label, dst in (("initial",initial),("updated",root/(name+"-updated"))):
            bl = json.loads((dst/"boundary_layer.json").read_text())
            branch_changes[label] = {side: dict(end_s_over_c=bl[side]["end_s"]/case["reference"]["length"],
                                                termination=bl[side]["termination"]) for side in ("upper","lower")}
        report[placement] = dict(weight=weight, initial=base, updated=updated, branches=branch_changes,
                                 delta_lift=updated["lift"]-base["lift"], peak_abs_normal_speed=max(map(abs,speeds)))
        half = len(speeds)//2
        x = [((a+b).real/2-vertices[half].real)/case["reference"]["length"] for a,b in zip(vertices[:half],vertices[1:half+1])]
        curves[placement] = (x, speeds[:half], [float(a["cp"])-float(b["cp"]) for a,b in
                                                zip(surface[:half],initial_surface[:half],strict=True)])
    (root/"comparison.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    if plots:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1,2,figsize=(10,4),layout="constrained")
        fig.suptitle("One 25% displacement-flux update · 5°, 320 × 320, 1,024 panels")
        for name,(x,speeds,cp) in curves.items():
            axes[0].plot(x,speeds,label=name.capitalize())
            axes[1].plot(x,cp,label=name.capitalize())
        axes[0].set(title="Imposed upper-surface profile", ylabel="Wall-normal speed  $u_n/U_∞$")
        axes[1].set(title="Outer-flow response", ylabel="Change in $C_p$")
        for ax in axes:
            ax.set(xlabel="Chord position  $x/c$", xlim=(0,0.22))
            ax.grid(alpha=0.2)
            ax.legend()
        fig.savefig(root/"frozen-update.png",dpi=180)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("cases",type=Path,help="shared-nose sweep case directory")
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--plots",action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    experiment(args.executable.resolve(),args.cases,args.out,args.plots)
