"""Test smooth changes to the integrated displacement flux after patch exchanges."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from joint_correction import polygon, read, run, state
from relaxation import measure_change


def improves(baseline, candidate):
    """Require a complete profile and strict descent in all three diagnostics."""
    return candidate["complete_input"] and all(
        abs(candidate[key]) < abs(baseline[key])
        for key in ("residual_max", "residual_rms", "mean_mismatch"))


def branch_modes(lengths, residual, first, split, last):
    """Redistribute the interior integral of each attached branch smoothly."""
    if not (0 <= first and first+1 < split and split+1 < last < len(lengths)):
        raise ValueError("Insufficient interior panels for tapering")
    edges = np.r_[0., lengths.cumsum()]
    modes = np.zeros((len(lengths), 2))
    # Exclude the stagnation and terminal panels from the smooth inputs.
    for j, (start, stop) in enumerate(((first+1, split), (split+1, last))):
        patch = slice(start, stop)
        x = (edges[start:stop]+lengths[patch]/2-edges[start])/(edges[stop]-edges[start])
        profile = np.sin(np.pi/2*np.minimum(1., 10*np.minimum(x, 1-x)))**2
        integral = lengths[patch] @ residual[patch]
        modes[patch, j] = profile*(integral/(lengths[patch] @ profile))
    return modes


def inspect_state(cfg, directory, lengths, applied):
    """Cross-check the integrated residual against the two branch defects."""
    residual, row = state(cfg, directory, lengths, applied)
    if row["complete_input"]:
        row["peak_panel"] = int(np.argmax(abs(residual)))
        target_flux = sum(side["cv_flux"] for side in row["branches"].values())
        row["mean_mismatch"] = float(np.average(residual, weights=lengths))
        flow = cfg["freestream"]
        scale = flow["density"]*flow["speed"]*lengths.sum()
        np.testing.assert_allclose(row["applied_wall_flux"]-target_flux,
                                   row["mean_mismatch"]*scale, atol=1e-12, rtol=0)
    return residual, row


def experiment(solve, source, out, steps):
    out.mkdir()
    case = read(source.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    wall = np.array(case["wall_normal_speed"])
    speed = case["freestream"]["speed"]
    rho = case["freestream"]["density"]

    residual, parent = inspect_state(case, source, lengths, wall)
    assert parent["complete_input"]

    def directions(directory, mismatch, row):
        panels = row["endpoint_panels"]
        stag = read(directory/"boundary_layer.json")["stagnation_contour_arc"]
        split = int(np.searchsorted(lengths.cumsum(), stag, side="right"))
        modes = branch_modes(lengths, mismatch*speed, panels["upper"]["last_valid"],
                             split, panels["lower"]["last_valid"])
        cap = 0.01*speed*row["residual_max"]
        if np.max(abs(modes)) > cap:
            modes *= cap/np.max(abs(modes))
        return {"upper":modes[:,0], "lower":modes[:,1], "both":modes.sum(axis=1)}

    report = dict(parent=parent, cap=0.01*speed*parent["residual_max"], trials={})

    def trial(name, cfg, change, baseline):
        applied = wall+change
        flow, _ = run(solve, out, cfg, vertices, name, applied.tolist())
        expected = parent["applied_wall_flux"]-rho*(lengths @ change)
        assert abs(flow["wall"]-expected) < 1e-12
        _, row = inspect_state(cfg, out/name, lengths, applied)
        row["small_update"] = measure_change(baseline, row)
        row["joint_decrease"] = improves(baseline, row)
        report["trials"][name] = row
        return row

    changes = directions(source, residual, parent)
    for name, change in changes.items():
        trial(name, case, change, parent)
    tight = dict(case, solver=dict(case["solver"]))
    for key in ("nonlinear_tolerance", "mass_balance_tolerance"):
        tight["solver"][key] /= 10
    baseline = trial("tight-parent", tight, np.zeros_like(wall), parent)
    for name, change in changes.items():
        trial("tight-"+name, tight, change, baseline)

    # Follow the tight runs. Each change passed to trial is relative to the
    # original wall, including all prior accepted increments.
    history = ["tight-parent"]
    status, small = "iteration_limit", 0
    for step in range(1, steps+1):
        directory = out/history[-1]
        current = np.array(read(directory.with_suffix(".json"))["wall_normal_speed"])
        mismatch, row = inspect_state(tight, directory, lengths, current)
        if step > 1:
            changes = directions(directory, mismatch, row)
        accepted = None
        for halvings in range(4):
            for option in ("both", "upper"):
                if step == 1 and halvings == 0:
                    name = "tight-"+option
                    result = report["trials"][name]
                else:
                    name = f"step-{step:02d}-{option}-{halvings}"
                    result = trial(name, tight, (current-wall)+changes[option]/2**halvings, row)
                if result["joint_decrease"]:
                    accepted = name
                    break
            if accepted:
                break
        if not accepted:
            status = "no_joint_decrease"
            break
        history.append(accepted)
        small = small+1 if result["small_update"] else 0
        if small >= 3:
            status = "converged"
            break
    report.update(history=history, status=status)
    (out/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False))


def plot(root, figure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    fig, axes = plt.subplots(3, 2, figsize=(10, 7.6), sharey="row", sharex="col",
                             layout="constrained", height_ratios=[1.4, 1, 1])
    fig.suptitle("Smooth changes to the attached displacement flux", weight="bold")
    for col, placement in enumerate(("centered", "shifted")):
        data = read(root/placement/"report.json")
        rows = [data["trials"][name] for name in data["history"]]
        top, mid, bottom = axes[:,col]
        top.set_title(placement.capitalize()+" grid")
        for key, label, color in (("residual_max","Peak","#a4481f"),
                                  ("residual_rms","RMS","#107264"),
                                  ("mean_mismatch","Absolute mean","#4766ac")):
            top.plot([100*(1-abs(r[key]/rows[0][key])) for r in rows], "o-",
                     color=color, label=label, ms=4)
        x = np.arange(1,len(rows))
        for side, color in (("upper","#3173a2"),("lower","#9e4f84")):
            ends = [r["branches"][side]["end_s_over_c"] for r in rows]
            mid.plot(x, 1000*abs(np.diff(ends)), "o-", color=color, ms=4, label=side.capitalize())
        bottom.plot(x, [1e5*abs(r["delta_lift"]) for r in rows[1:]], "o-", ms=4, color="#2b475b")
        for ax in (mid,bottom):
            ax.axhline(1., ls="--", lw=1, color="#a4481f", label="Convergence limit")
            ax.set_ylim(bottom=-0.08)
        if data["status"] == "no_joint_decrease":
            top.text(0.05, 0.9, f"Stopped after {len(rows)-1} accepted updates",
                     transform=top.transAxes, va="top", color="#2b475b")
        for ax in (top,mid,bottom):
            ax.spines[["top","right"]].set_visible(False)
            ax.grid(axis="y",alpha=0.22)
        bottom.xaxis.set_major_locator(MaxNLocator(integer=True))
        bottom.set_xlabel("Accepted update")
    axes[0,0].set_ylabel("Mismatch reduction (%)")
    axes[1,0].set_ylabel("Endpoint movement\n(0.001 chord)")
    axes[2,0].set_ylabel("Absolute lift coefficient\nchange (10⁻⁵)")
    handles, labels = [], []
    for ax in axes[:2,0]:
        h, l = ax.get_legend_handles_labels()
        handles.extend(h)
        labels.extend(l)
    fig.legend(handles, labels, loc="outside lower center", ncol=6, fontsize=9, frameon=False)
    figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve", "previous", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--steps",type=int,default=12)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(experiment, args.solve.resolve(), args.previous/p/"balanced", args.out/p, args.steps)
                for p in ("centered", "shifted")]
        for job in jobs:
            job.result()
    if args.plot:
        plot(args.out, args.plot)
