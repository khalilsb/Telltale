"""Test conservative smoothing of lower attached wall-speed increments."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

import numpy as np

from endpoint_probe import lower_branch
import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon, run
from aeroflow.airfoil import records
from relaxation import evaluate, measure_change
from aeroflow.wall_transfer import panel_normal_speeds


def read(path):
    return json.loads(path.read_text())


def update(verify, source, lengths, raw, width):
    lower = lower_branch(source)
    start = float(lower[0]["contour_arc"])
    end = max(float(r["contour_arc"]) for r in lower if r["displacement_thickness"])
    edges = np.r_[0., lengths.cumsum()]
    patch = (edges[:-1] >= start) & (edges[1:] <= end)
    result = raw.copy()
    if patch.sum() >= 2:
        data = dict(increment=raw[patch].tolist(), lengths=lengths[patch].tolist(), width=width)
        output = subprocess.run([verify, "--smooth-wall-increment"], input=json.dumps(data),
                                capture_output=True, text=True, check=True)
        result[patch] = json.loads(output.stdout)
    assert abs(lengths @ (result-raw)) < 1e-13
    return result


def chain(solve, verify, source, output, weight, steps, initial):
    output.mkdir()
    case = read(source.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    width = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/case["grid"]["cells"][0]
    applied = np.asarray(case.get("wall_normal_speed", np.zeros_like(lengths)))
    target, _ = panel_normal_speeds(case, source, lengths)
    assert initial["complete_input"]
    history = [initial]
    stable = 0
    status = "iteration_limit"
    for k in range(1, steps+1):
        raw = weight*(target-applied)
        increment = update(verify, source, lengths, raw, width)
        applied = applied+increment
        name = f"step-{k:02d}"
        flow, _ = run(solve, output, case, vertices, name, applied.tolist())
        source = output/name
        target, row = evaluate(case, source, lengths, applied, flow)
        small = measure_change(history[-1], row)
        row["flux_change_from_unfiltered_increment"] = float(-case["freestream"]["density"]*(lengths @ (increment-raw)))
        history.append(row)
        if not row["complete_input"]:
            status = "incomplete_displacement"
            break
        stable = stable+1 if small else 0
        if stable >= 3:
            status = "converged"
            break
    result = dict(status=status, history=history, weight=weight, smoothing_length=width)
    (output/"history.json").write_text(json.dumps(result, indent=2, allow_nan=False))


def station_trace(source, previous, index, lengths, centers, case):
    """Measure both ends of the actual outgoing separation interval."""
    speeds = np.array(read(source.with_suffix(".json"))["wall_normal_speed"])
    old = np.array(read(previous.with_suffix(".json"))["wall_normal_speed"])
    rho = case["freestream"]["density"]
    u = np.array([float(r["tangential_speed"]) for r in records(source/"surface.csv")])
    c = case["reference"]["length"]
    grad = (u[index+1]-u[index])/(centers[index+1]-centers[index])
    lower = lower_branch(source)
    layer = read(source/"boundary_layer.json")
    matches = [r for r in lower if abs(float(r["contour_arc"])-centers[index]) < 1e-10*c]
    lam = None
    if matches:
        lam = float(matches[0]["momentum_thickness"])**2/layer["kinematic_viscosity"]*grad
    return dict(edge_gradient=grad*c/case["freestream"]["speed"], outgoing_lambda=lam,
                wall_flux=(-rho*speeds*lengths)[index:index+2].tolist(),
                wall_flux_increment=(-rho*(speeds-old)*lengths)[index:index+2].tolist(),
                lower_end_over_c=layer["lower"]["end_s"]/c)


def trace(study, replays, output):
    result = []
    for radius in ("1h", "2h"):
        for row in read(replays/radius/"comparison.json"):
            name = f"{row['placement']}-weight-{round(row['weight']*100):02d}"
            initial = replays/radius/name
            ordinary = replays/radius/(name+"-next")
            case = read(initial.with_suffix(".json"))
            lengths = np.abs(np.diff(polygon(case)))
            centers = lengths.cumsum()-lengths/2
            end = lower_branch(ordinary)[-1]
            index = int(np.argmin(abs(centers-float(end["contour_arc"]))))
            assert abs(centers[index]-float(end["contour_arc"])) < 1e-10
            states = dict(previous=initial, ordinary=ordinary)
            if radius == "1h":
                states["filtered"] = output/("restart-"+name)/"step-01"
            pre_replay = study/row["placement"]/f"w{round(row['weight']*100):02d}-i{row['update']-1:02d}"
            measurements = {k: station_trace(path, pre_replay if k=="previous" else initial, index, lengths, centers, case)
                            for k, path in states.items()}
            assert np.isclose(measurements["ordinary"]["outgoing_lambda"], float(end["lambda"]), atol=1e-10, rtol=0)
            result.append(dict(radius=radius, name=name, panel=index, **measurements))
    (output/"separation-trace.json").write_text(json.dumps(result, indent=2, allow_nan=False))


def experiment(args):
    args.out.mkdir(parents=True)
    jobs = []
    for row in read(args.replays/"1h"/"comparison.json"):
        name = f"{row['placement']}-weight-{round(row['weight']*100):02d}"
        jobs.append((args.replays/"1h"/name, args.out/("restart-"+name), row["weight"], 1, row["averaged"]))
    for placement in ("centered", "shifted"):
        archived = read(args.study/placement/"weight-25.json")
        jobs.append((args.study/placement/"unforced", args.out/placement, 0.25, args.steps, archived["history"][0]))
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = [pool.submit(chain, args.solve.resolve(), args.verify.resolve(), *j) for j in jobs]
        for future in futures:
            future.result()
    trace(args.study, args.replays, args.out)
    locate_residuals(args.out)
    replay_failed_steps(args.solve.resolve(), args.out)


def replay_failed_steps(solve, root):
    """Scale the last filtered increment from an identical predecessor."""
    comparisons = []
    for placement in ("centered", "shifted"):
        directory = root/placement
        chain_data = read(directory/"history.json")
        if chain_data["status"] != "incomplete_displacement":
            continue
        k = len(chain_data["history"])-1
        previous = directory/f"step-{k-1:02d}.json"
        # The unforced start has zero prescribed speed.
        case = read(directory/f"step-{k:02d}.json")
        vertices = polygon(case)
        lengths = np.abs(np.diff(vertices))
        applied = np.array(read(previous)["wall_normal_speed"]) if k > 1 else np.zeros_like(lengths)
        increment = np.array(case["wall_normal_speed"])-applied
        before = chain_data["history"][-2]
        for fraction in (0.5, 0.25):
            trial = applied+fraction*increment
            name = f"retry-{placement}-{int(100*fraction)}"
            flow, _ = run(solve, root, case, vertices, name, trial.tolist())
            _, outcome = evaluate(case, root/name, lengths, trial, flow)
            comparisons.append(dict(placement=placement, update=k, effective_weight=fraction*chain_data["weight"],
                previous_residual_max=before["residual_max"], previous_residual_rms=before["residual_rms"],
                outcome=outcome))
    (root/"failed-step-replays.json").write_text(json.dumps(comparisons, indent=2, allow_nan=False))


def locate_residuals(root):
    """Locate the true (unfiltered) mismatch relative to the current attached endpoints."""
    report = {}
    for placement in ("centered", "shifted"):
        directory = root/placement
        history = read(directory/"history.json")["history"]
        report[placement] = []
        for k, row in enumerate(history[1:], 1):
            if not row["complete_input"]:
                continue
            source = directory/row.get("source", f"step-{k:02d}")
            case = read(source.with_suffix(".json"))
            lengths = np.abs(np.diff(polygon(case)))
            centers = lengths.cumsum()-lengths/2
            target, _ = panel_normal_speeds(case, source, lengths)
            mismatch = np.abs(target-case["wall_normal_speed"])/case["freestream"]["speed"]
            i = int(np.argmax(mismatch))
            assert np.isclose(mismatch[i], row["residual_max"], rtol=1e-12, atol=1e-14)
            stag = read(source/"boundary_layer.json")["stagnation_contour_arc"]
            side = "upper" if centers[i] < stag else "lower"
            rows = records(source/"boundary_layer.csv")
            endpoint = float([r for r in rows if r["branch"] == side and r["displacement_thickness"]][-1]["contour_arc"])
            h = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/case["grid"]["cells"][0]
            downstream = -1 if side == "upper" else 1
            report[placement].append(dict(update=k, peak=float(mismatch[i]), panel=i, branch=side,
                downstream_distance_from_last_valid_station_over_h=downstream*(centers[i]-endpoint)/h))
    (root/"residual-locations.json").write_text(json.dumps(report, indent=2, allow_nan=False))


def plot(study, root, figure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 2, sharex=True, sharey="row", figsize=(8.6, 7.5), layout="constrained")
    fig.suptitle("25% boundary-layer feedback from the unforced airfoil")
    for col, placement in enumerate(("centered", "shifted")):
        for label, path, color in (("Ordinary", study/placement/"weight-25.json", "#b65022"),
                                   ("Filtered", root/placement/"history.json", "#146778")):
            chain = read(path)
            history = chain["history"]
            x = np.arange(len(history))
            residual = [r["residual_max"] for r in history]
            axes[0,col].semilogy(x, residual, ".-", color=color, label=label)
            endpoint = [r["branches"]["lower"]["end_s_over_c"] for r in history]
            lift = [r["lift"]-history[0]["lift"] for r in history]
            for ax, values in zip(axes[1:,col], (endpoint, lift)):
                ax.plot(x, values, ".-", color=color)
                if chain["status"] == "incomplete_displacement":
                    ax.plot(x[-1], values[-1], "x", color=color, ms=9, mew=2)
        axes[0,col].set_title(placement.capitalize()+" grid")
        axes[2,col].set_xlabel("Feedback update")
        for ax in axes[:,col]:
            ax.grid(alpha=0.2)
    axes[0,0].legend(frameon=False)
    axes[0,0].set_ylabel("Max wall-speed mismatch / $U_\\infty$")
    axes[1,0].set_ylabel("Lower separation $s/c$")
    axes[2,0].set_ylabel("Lift change from unforced")
    fig.supxlabel("Crosses mark the first incomplete displacement profile.", fontsize=9)
    figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve", "verify", "study", "replays", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--steps", type=int, default=12)
    parser.add_argument("--plot", type=Path, help="save attached extent, lift and true residual histories")
    args = parser.parse_args()
    if args.steps < 1:
        parser.error("--steps must be positive")
    experiment(args)
    if args.plot:
        plot(args.study, args.out, args.plot)
