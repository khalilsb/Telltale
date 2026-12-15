"""Backtrack lower-filtered Joukowski feedback using coverage or residual decrease."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from filtered_relaxation import locate_residuals, read, update
import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon, run
from relaxation import evaluate, measure_change


MAX_WEIGHT = 0.25
MAX_HALVINGS = 8


def chain(solve, verify, baseline, output, steps, acceptance="coverage"):
    metric = {"coverage": None, "maximum": "residual_max", "rms": "residual_rms"}[acceptance]
    output.mkdir()
    case = read(baseline.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    width = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/case["grid"]["cells"][0]
    source = baseline
    applied = np.zeros_like(lengths)
    native = read(source/"result.json")
    diag = read(source/"diagnostics.json")
    target, initial = evaluate(case, source, lengths, applied,
        dict(**native["coefficients"], **native["convergence"], wall=diag["wall_mass_flux"]))
    assert native["status"] == "converged" and initial["complete_input"]
    history = [dict(initial, iteration=0, source="unforced")]
    trials = []
    status = "iteration_limit"
    stable = floor_steps = 0
    for k in range(1, steps+1):
        parent = history[-1]
        raw = MAX_WEIGHT*(target-applied)
        increment = update(verify, source, lengths, raw, width)
        had_complete_trial = False
        for halvings in range(MAX_HALVINGS+1):
            fraction = 0.5**halvings
            name = f"step-{k:02d}-try-{halvings}"
            candidate = applied + fraction*increment
            flow, _ = run(solve, output, case, vertices, name, candidate.tolist())
            next_target, row = evaluate(case, output/name, lengths, candidate, flow)
            weight = MAX_WEIGHT*fraction
            small = measure_change(parent, row)
            reason = None
            if not row["complete_input"]:
                reason = "incomplete_displacement"
            else:
                had_complete_trial = True
                if metric and not small and row[metric] >= parent[metric]:
                    reason = "no_residual_decrease"
            trials.append(dict(iteration=k, source=name, parent=parent["source"], weight=weight,
                accepted=reason is None, rejection_reason=reason, **row))
            if reason is None:
                break
        else:
            status = "stalled_no_residual_decrease" if had_complete_trial else "stalled_no_valid_step"
            break
        source, applied, target = output/name, candidate, next_target
        history.append(dict(row, iteration=k, source=name, weight=weight))
        stable = stable+1 if small else 0
        if stable >= 3:
            status = "converged"
            break
        floor_steps = floor_steps+1 if halvings == MAX_HALVINGS and not small else 0
        if floor_steps >= 3:
            status = "stalled_at_weight_floor"
            break
    report = dict(status=status, acceptance=acceptance, max_weight=MAX_WEIGHT, max_halvings=MAX_HALVINGS, steps=steps,
                  history=history, trials=trials)
    (output/"history.json").write_text(json.dumps(report, indent=2, allow_nan=False))


def probe_final_state(solve, verify, baseline, directory):
    """Compare candidate step sizes independently at the final accepted state."""
    from aeroflow.wall_transfer import panel_normal_speeds

    report = read(directory/"history.json")
    parent = report["history"][-1]
    if report["status"] == "converged":
        return
    source = baseline if parent["iteration"] == 0 else directory/parent["source"]
    case = read(source.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    applied = np.asarray(case.get("wall_normal_speed", np.zeros_like(lengths)))
    target, _ = panel_normal_speeds(case, source, lengths)
    width = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/case["grid"]["cells"][0]
    increment = update(verify, source, lengths, MAX_WEIGHT*(target-applied), width)
    probes = []
    for halvings in range(4):
        name = f"terminal-probe-{halvings}"
        fraction = 0.5**halvings
        trial = applied + fraction*increment
        flow, _ = run(solve, directory, case, vertices, name, trial.tolist())
        _, row = evaluate(case, directory/name, lengths, trial, flow)
        measure_change(parent, row)
        probes.append(dict(parent=parent["source"], weight=MAX_WEIGHT*fraction, **row))
    (directory/"terminal-probes.json").write_text(json.dumps(probes, indent=2, allow_nan=False))


def plot(root, figure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(4, 2, sharex=True, sharey="row", figsize=(9, 8.5), layout="constrained")
    fig.suptitle("Adaptive boundary-layer feedback from the unforced airfoil")
    for col, placement in enumerate(("centered", "shifted")):
        report = read(root/placement/"history.json")
        history = report["history"]
        k = [r["iteration"] for r in history]
        ax = axes[:,col]
        ax[0].semilogy(k, [r["residual_max"] for r in history], color="#125e70", label="Maximum")
        ax[0].semilogy(k, [r["residual_rms"] for r in history], color="#bf5b2a", label="RMS")
        ax[0].axhline(1e-4, color="0.4", ls=":", label="Max. tolerance")
        for side, color in (("lower", "#125e70"), ("upper", "#bf5b2a")):
            ax[1].plot(k, [r["branches"][side]["end_s_over_c"] for r in history], color=color, label=side.capitalize())
        ax[2].plot(k, [r["lift"]-history[0]["lift"] for r in history], color="#125e70")
        ax[3].plot(k[1:], [100*r["weight"] for r in history[1:]], ".-", ms=4, color="#125e70", label="Accepted")
        rejected = [t for t in report["trials"] if not t["accepted"]]
        ax[3].scatter([t["iteration"] for t in rejected], [100*t["weight"] for t in rejected],
                      marker="x", s=24, color="#bf5b2a", label="Rejected", zorder=3)
        ax[3].set_xlabel("Feedback update")
        ax[0].set_title(placement.capitalize()+" grid")
        for a in ax:
            a.grid(alpha=0.18)
    for i, label in enumerate(("Wall-speed mismatch / $U_\\infty$", "Separation $s/c$",
                               "Lift change from unforced", "Weight (%)")):
        axes[i,0].set_ylabel(label)
    for i in (0, 1, 3):
        axes[i,0].legend(fontsize=8, ncol=3, frameon=False)
    figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve", "verify", "study", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--steps", type=int, default=40)
    parser.add_argument("--acceptance", choices=("coverage", "maximum", "rms"), default="coverage")
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    if args.steps < 1:
        parser.error("--steps must be positive")
    args.out.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(chain, args.solve.resolve(), args.verify.resolve(),
                            args.study/p/"unforced", args.out/p, args.steps, args.acceptance) for p in ("centered", "shifted")]
        for job in jobs:
            job.result()
    locate_residuals(args.out)
    if args.acceptance == "coverage":
        with ThreadPoolExecutor(max_workers=2) as pool:
            probes = [pool.submit(probe_final_state, args.solve.resolve(), args.verify.resolve(),
                                  args.study/p/"unforced", args.out/p) for p in ("centered", "shifted")]
            for job in probes:
                job.result()
    if args.plot:
        plot(args.out, args.plot)
