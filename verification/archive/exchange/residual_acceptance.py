"""Measure the response to joint and single-surface updates at the unforced state."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from adaptive_relaxation import MAX_WEIGHT
from filtered_relaxation import read, update
import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon, run
from relaxation import evaluate
from aeroflow.wall_transfer import panel_normal_speeds


def experiment(solve, verify, baseline, scan, out):
    out.mkdir()
    case = read(baseline.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    h = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/case["grid"]["cells"][0]
    u = case["freestream"]["speed"]
    target, _ = panel_normal_speeds(case, baseline, lengths)
    increment = update(verify, baseline, lengths, MAX_WEIGHT*target, h)
    stag = read(baseline/"boundary_layer.json")["stagnation_contour_arc"]
    upper = lengths.cumsum() - lengths/2 < stag
    report = read(scan/"history.json")
    parent = report["history"][0]
    joint = []
    probes = []
    for t in report["trials"]:
        if t["iteration"] != 1:
            break
        assert t["parent"] == "unforced"
        proposed = (t["weight"]/MAX_WEIGHT)*increment
        np.testing.assert_allclose(proposed, read((scan/t["source"]).with_suffix(".json"))["wall_normal_speed"],
                                   atol=1e-14, rtol=1e-12)
        frozen = (target-proposed)/u
        joint.append(dict(**t, frozen_max=float(np.max(abs(frozen))),
                          frozen_rms=float(np.sqrt(np.average(frozen**2, weights=lengths)))))
    for halvings in (4, 8):
        weight = MAX_WEIGHT/2**halvings
        for side, mask in (("upper", upper), ("lower", ~upper)):
            name = f"{side}-half-{halvings}"
            speeds = np.where(mask, increment/2**halvings, 0.)
            flow, _ = run(solve, out, case, vertices, name, speeds.tolist())
            _, row = evaluate(case, out/name, lengths, speeds, flow)
            probes.append(dict(side=side, weight=weight, **row))
    (out/"startup.json").write_text(json.dumps(dict(parent=parent, joint=joint, single=probes), indent=2, allow_nan=False))


def plot(root, figure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(9, 6.2), layout="constrained", sharex=True, sharey="row")
    fig.suptitle("First feedback update from the unforced airfoil")
    for col, placement in enumerate(("centered", "shifted")):
        data = read(root/placement/"startup.json")
        joint = sorted(data["joint"], key=lambda t: t["weight"])
        for ax, norm in zip(axes[:,col], ("max", "rms")):
            metric = "residual_"+norm
            base = data["parent"][metric]
            weights = [100*t["weight"] for t in joint]
            ax.axhline(1, color="0.5", lw=1, ls=":")
            ax.plot(weights, [t[metric]/base if t["complete_input"] else np.nan for t in joint], ".-",
                    color="#125e70", label="Coupled")
            ax.plot(weights, [t["frozen_"+norm]/base for t in joint], "--", color="0.42", label="Previous target held fixed")
            for side, color, marker in (("upper", "#c15728", "^"), ("lower", "#6749a0", "s")):
                trials = [t for t in data["single"] if t["side"]==side and t["complete_input"]]
                ax.scatter([100*t["weight"] for t in trials], [t[metric]/base for t in trials],
                           color=color, marker=marker, facecolors="none", label=side.capitalize()+" only", zorder=3)
            ax.set_xscale("log", base=2)
            ax.grid(alpha=0.15)
        axes[0,col].set_title(placement.capitalize()+" grid")
        axes[1,col].set_xlabel("Trial weight (%)")
        axes[1,col].set_xticks([0.09765625, 0.390625, 1.5625, 6.25, 25], ["0.098","0.391","1.56","6.25","25"])
    axes[0,0].set_ylabel("Maximum mismatch / initial maximum")
    axes[1,0].set_ylabel("RMS mismatch / initial RMS")
    fig.legend(*axes[0,0].get_legend_handles_labels(), loc="outside lower center", ncol=4, frameon=False)
    figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve", "verify", "study", "maximum_scan", "out", "figure"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(experiment, args.solve.resolve(), args.verify.resolve(), args.study/p/"unforced",
                            args.maximum_scan/p, args.out/p) for p in ("centered", "shifted")]
        for job in jobs:
            job.result()
    plot(args.out, args.figure)
