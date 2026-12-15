"""Fixed-panel relaxation study for the attached Joukowski displacement-flux update."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon, run
from aeroflow.airfoil import records
from aeroflow.wall_transfer import panel_normal_speeds


WEIGHTS = (0.05, 0.10, 0.25)
PLACEMENTS = ("centered", "shifted")


def evaluate(case, source, lengths, applied, flow):
    target, coverage = panel_normal_speeds(case, source, lengths)
    layer = json.loads((source/"boundary_layer.json").read_text())
    rows = records(source/"boundary_layer.csv")
    rho, speed = case["freestream"]["density"], case["freestream"]["speed"]
    states = {}
    valid = True
    for side in ("upper", "lower"):
        branch = [r for r in rows if r["branch"] == side]
        # A terminal slope jump may make the separation station's shape
        # factor unavailable. Use the contiguous interval ending just upstream.
        # An interior gap has no connected attached defect history.
        contiguous = all(r["displacement_thickness"] for r in branch[:-1])
        terminal_ok = bool(branch[-1]["displacement_thickness"]) or layer[side]["termination"]=="separation_criterion"
        valid &= contiguous and terminal_ok and coverage[side]["patches"] == 1
        states[side] = dict(end_s_over_c=layer[side]["end_s"]/case["reference"]["length"],
                            termination=layer[side]["termination"], **coverage[side])
    applied_flux = -rho*float(lengths@applied)
    assert math.isclose(applied_flux, flow["wall"], abs_tol=1e-12)
    mismatch = (target-applied)/speed
    data = dict(lift=flow["lift"], applied_wall_flux=applied_flux, mass_imbalance=flow["global_mass_imbalance"],
                kutta_residual=flow["kutta_residual"], branches=states, complete_input=bool(valid),
                residual_max=float(np.max(abs(mismatch))) if valid else None,
                residual_rms=float(np.sqrt(lengths@(mismatch*mismatch)/sum(lengths))) if valid else None)
    return target, data


def measure_change(previous, row):
    """Record coupled update metrics and apply the common one-step tolerances."""
    row["delta_lift"] = row["lift"] - previous["lift"]
    row["max_endpoint_change"] = max(abs(row["branches"][side]["end_s_over_c"] -
        previous["branches"][side]["end_s_over_c"]) for side in ("upper", "lower"))
    return (row["complete_input"] and row["residual_max"] <= 1e-4 and
            abs(row["delta_lift"]) <= 1e-5 and row["max_endpoint_change"] <= 1e-3)


def iterate(exe, root, case, vertices, lengths, baseline, weight, max_steps, extend):
    status = "iteration_limit"
    stable = 0
    checkpoint = root/f"weight-{round(weight*100):02d}.json"
    if extend:
        saved = json.loads(checkpoint.read_text())
        if saved["status"] != "iteration_limit" or saved["history"][-1]["iteration"] >= max_steps:
            return saved
        history = saved["history"]
        last = history[-1]
        name = f"w{round(100*weight):02d}-i{last['iteration']:02d}"
        applied = np.array(json.loads((root/f"{name}.json").read_text())["wall_normal_speed"])
        target, _ = panel_normal_speeds(case, root/name, lengths)
        stable = saved.get("successive_small_updates",0)
    else:
        target, initial_data = baseline
        history = [dict(iteration=0, **initial_data)]
        applied = np.zeros_like(target)
    for k in range(history[-1]["iteration"]+1,max_steps+1):
        applied = (1-weight)*applied+weight*target
        name = f"w{round(100*weight):02d}-i{k:02d}"
        try:
            flow, _ = run(exe, root, case, vertices, name, applied.tolist())
        except subprocess.CalledProcessError:
            result_path = root/name/"result.json"
            if not result_path.exists():
                raise
            result = json.loads(result_path.read_text())
            status = result.get("failure", {}).get("code", "native_failure")
            history.append(dict(iteration=k, failure=result.get("failure", {})))
            break
        target, row = evaluate(case, root/name, lengths, applied, flow)
        small = measure_change(history[-1], row)
        history.append(dict(iteration=k, **row))
        if not row["complete_input"]:
            status = "incomplete_displacement"
            break
        stable = stable+1 if small else 0
        if stable >= 3:
            status = "converged"
            break
    summary = dict(weight=weight, status=status, successive_small_updates=stable, history=history)
    checkpoint.write_text(json.dumps(summary, indent=2, allow_nan=False))
    return summary


def experiment(exe, cases, root, max_steps, extend):
    jobs = []
    for placement in PLACEMENTS:
        directory = root/placement
        if not extend:
            directory.mkdir()
        case = json.loads((cases/f"{placement}-g320-p1024.json").read_text())
        vertices = polygon(case)
        lengths = np.abs(np.diff(vertices))
        if extend:
            if json.loads((directory/"unforced.json").read_text()) != dict(case,case_id="unforced"):
                raise ValueError(f"{placement}: case differs from the retained baseline")
            baseline = None
        else:
            flow, _ = run(exe, directory, case, vertices, "unforced", None)
            baseline = evaluate(case, directory/"unforced", lengths, np.zeros_like(lengths), flow)
            if not baseline[1]["complete_input"]:
                raise ValueError(f"{placement}: incomplete unforced reference")
        jobs.extend((exe,directory,case,vertices,lengths,baseline,w,max_steps,extend) for w in WEIGHTS)
    # Each chain uses a single unforced solution and has distinct output names.
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(iterate,*job) for job in jobs]
        for future in futures:
            future.result()


def plot(root):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(4,2,figsize=(10,9.2),layout="constrained",sharex=True,sharey="row")
    fig.suptitle("Successive attached-layer updates · 5°, 320² grid, 1,024 panels")
    for col, placement in enumerate(PLACEMENTS):
        for weight in WEIGHTS:
            chain = json.loads((root/placement/f"weight-{round(weight*100):02d}.json").read_text())
            history = [r for r in chain["history"] if "lift" in r]
            k = [r["iteration"] for r in history]
            label = f"{weight:.0%}"
            axes[0,col].plot(k,[r["residual_max"] for r in history],".-",label=label)
            axes[1,col].plot(k,[r["branches"]["upper"]["end_s_over_c"] for r in history],".-")
            axes[2,col].plot(k,[r["branches"]["lower"]["end_s_over_c"] for r in history],".-")
            axes[3,col].plot(k,[r["lift"]-history[0]["lift"] for r in history],".-")
        axes[0,col].set_title(placement.capitalize())
        axes[0,col].legend(title="Relaxation",ncol=3,fontsize=8)
        axes[3,col].set_xlabel("Feedback updates")
    axes[0,0].set_ylabel("Max wall-speed mismatch / $U_∞$")
    axes[1,0].set_ylabel("Upper criterion  $s/c$")
    axes[2,0].set_ylabel("Lower criterion  $s/c$")
    axes[3,0].set_ylabel("Lift change from unforced")
    for ax in axes.flat:
        ax.grid(alpha=0.2)
    fig.savefig(root/"relaxation.png",dpi=180)
    plt.close(fig)


def summarize(root):
    table = []
    for placement in PLACEMENTS:
        directory = root/placement
        case = json.loads((directory/"unforced.json").read_text())
        chord = case["reference"]["length"]
        lengths = np.abs(np.diff(polygon(case)))
        arc_mid = np.cumsum(lengths)-lengths/2
        for weight in WEIGHTS:
            chain = json.loads((directory/f"weight-{round(weight*100):02d}.json").read_text())
            history = chain["history"]
            completed = [r for r in history if "lift" in r]
            last = completed[-1]
            valid = [r for r in completed if r["complete_input"]][-1]
            name = f"w{round(weight*100):02d}-i{valid['iteration']:02d}" if valid["iteration"] else "unforced"
            target, _ = panel_normal_speeds(case,directory/name,lengths)
            cfg = json.loads((directory/f"{name}.json").read_text())
            mismatch = target-np.array(cfg.get("wall_normal_speed",np.zeros_like(target)))
            peak = int(np.argmax(abs(mismatch)))
            stag = json.loads((directory/name/"boundary_layer.json").read_text())["stagnation_contour_arc"]
            peak_side = "upper" if arc_mid[peak]<stag else "lower"
            peak_s = abs(arc_mid[peak]-stag)/chord
            assert math.isclose(abs(mismatch[peak])/case["freestream"]["speed"],valid["residual_max"],abs_tol=1e-12)
            row = dict(placement=placement, weight=weight, status=chain["status"],
                       completed_updates=last["iteration"], initial_lift=history[0]["lift"],
                       final_lift=last["lift"], final_delta_lift=last.get("delta_lift"),
                       last_valid_iteration=valid["iteration"], last_valid_residual_max=valid["residual_max"],
                       last_valid_residual_rms=valid["residual_rms"],
                       peak_side=peak_side, peak_s_over_c=peak_s,
                       peak_distance_from_endpoint_over_c=peak_s-valid["branches"][peak_side]["end_s_over_c"],
                       max_mass_imbalance=max(r["mass_imbalance"] for r in completed),
                       max_kutta_residual=max(r["kutta_residual"] for r in completed))
            for side in ("upper","lower"):
                first = completed[1] if len(completed)>1 else None
                row[f"first_{side}_s_over_c"] = first["branches"][side]["end_s_over_c"] if first else None
                row[f"final_{side}_s_over_c"] = last["branches"][side]["end_s_over_c"]
                row[f"{side}_first_gap_s_over_c"] = None
                row[f"{side}_first_gap_lambda"] = None
            if chain["status"]=="incomplete_displacement":
                name = f"w{round(weight*100):02d}-i{last['iteration']:02d}"
                stations = records(directory/name/"boundary_layer.csv")
                for side in ("upper","lower"):
                    branch = [s for s in stations if s["branch"]==side]
                    gap = next((s for s in branch[:-1] if not s["displacement_thickness"]),None)
                    if gap:
                        row[f"{side}_first_gap_s_over_c"] = float(gap["s"])/chord
                        row[f"{side}_first_gap_lambda"] = float(gap["lambda"])
            table.append(row)
    with (root/"comparison.csv").open("w",newline="",encoding="utf-8") as dst:
        writer = csv.DictWriter(dst,fieldnames=table[0])
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("cases",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--steps",type=int,default=40)
    parser.add_argument("--extend",action="store_true",help="extend chains that reached the previous step limit")
    parser.add_argument("--plots",action="store_true")
    args = parser.parse_args()
    if args.steps < 1:
        parser.error("--steps must be positive")
    if not args.extend:
        args.out.mkdir(parents=True)
    experiment(args.executable.resolve(),args.cases,args.out,args.steps,args.extend)
    summarize(args.out)
    if args.plots:
        plot(args.out)
