"""Validate two-surface residual predictions against independent native flow solutions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from adaptive_relaxation import MAX_WEIGHT
from filtered_relaxation import read, update
import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon, run
from aeroflow.airfoil import records
from relaxation import evaluate


def box_fit(residual, response, lengths):
    """Minimize the length-weighted squared residual over [-1,1]^2."""
    scale = np.sqrt(lengths/lengths.sum())
    matrix = scale[:, None]*response
    rhs = -scale*residual
    interior = np.linalg.lstsq(matrix, rhs, rcond=None)[0]
    candidates = [np.zeros(2)]
    if np.max(abs(interior)) <= 1:
        candidates.append(interior)
    # A constrained minimizer lies on an edge if it is outside the interior.
    for fixed in (0, 1):
        free = 1-fixed
        col = matrix[:, free]
        denom = col @ col
        for bound in (-1., 1.):
            v = np.zeros(2)
            v[fixed] = bound
            if denom:
                v[free] = np.clip((col @ (rhs-bound*matrix[:, fixed]))/denom, -1, 1)
            candidates.append(v)
    return min(candidates, key=lambda v: np.linalg.norm(matrix@v-rhs))


def norms(vector, lengths):
    return dict(maximum=float(np.max(abs(vector))), rms=float(np.sqrt(np.average(vector**2, weights=lengths))))


def state(case, path, lengths, speeds):
    native = read(path/"result.json")
    assert native["status"] == "converged"
    flow = dict(**native["coefficients"], **native["convergence"], wall=read(path/"diagnostics.json")["wall_mass_flux"])
    target, row = evaluate(case, path, lengths, speeds, flow)
    edges = np.r_[0., lengths.cumsum()]
    stations = records(path/"boundary_layer.csv")
    panels = {}
    for side in ("upper", "lower"):
        branch = [r for r in stations if r["branch"] == side]
        # The last valid station bounds the mass-defect target. The terminal
        # separation point may lack a displacement thickness.
        last_valid = next(r for r in reversed(branch) if r["displacement_thickness"])
        panels[side] = {key: int(np.clip(edges.searchsorted(float(r["contour_arc"]), side="right")-1, 0, len(lengths)-1))
                        for key, r in (("separation", branch[-1]), ("last_valid", last_valid))}
    row["endpoint_panels"] = panels
    return (target-speeds)/case["freestream"]["speed"], row


def surface_directions(verify, case, source, lengths, residual):
    h = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/case["grid"]["cells"][0]
    direction = update(verify, source, lengths, case["freestream"]["speed"]*residual, h)
    upper = lengths.cumsum()-lengths/2 < read(source/"boundary_layer.json")["stagnation_contour_arc"]
    return np.column_stack((direction*upper, direction*~upper))


def experiment(solve, verify, baseline, startup, output):
    output.mkdir()
    case = read(baseline.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    residual, base = state(case, baseline, lengths, np.zeros_like(lengths))
    assert base["complete_input"]
    basis = surface_directions(verify, case, baseline, lengths, residual)
    report = dict(baseline=base, models=[])
    for halvings in (4, 8):
        weight = MAX_WEIGHT/2**halvings
        columns = []
        probes = {}
        for i, side in enumerate(("upper", "lower")):
            pos = startup/f"{side}-half-{halvings}"
            speeds = basis[:, i]*weight
            np.testing.assert_allclose(speeds, read(pos.with_suffix(".json"))["wall_normal_speed"], atol=1e-14, rtol=1e-12)
            plus, plus_row = state(case, pos, lengths, speeds)
            name = f"negative-{side}-{halvings}"
            run(solve, output, case, vertices, name, (-speeds).tolist())
            minus, minus_row = state(case, output/name, lengths, -speeds)
            if not (plus_row["complete_input"] and minus_row["complete_input"]):
                raise ValueError(f"incomplete displacement in {side} response at {weight}")
            response = (plus-minus)/2
            columns.append(response)
            probes[side] = dict(positive=plus_row, negative=minus_row,
                                odd_rms=norms(response, lengths)["rms"],
                                even_rms=norms((plus+minus)/2-residual, lengths)["rms"])
        matrix = np.column_stack(columns)
        coeff = box_fit(residual, matrix, lengths)
        model = dict(probe_weight=weight, probes=probes, fitted_weights=(weight*coeff).tolist(), trials=[])
        # Use the same independently fitted direction at full and half length.
        for fraction in (1., 0.5):
            predicted = residual+matrix@(fraction*coeff)
            speeds = basis@(fraction*weight*coeff)
            name = f"joint-{halvings}-{int(100*fraction)}"
            run(solve, output, case, vertices, name, speeds.tolist())
            actual, row = state(case, output/name, lengths, speeds)
            error = norms(actual-predicted, lengths) if row["complete_input"] else None
            model["trials"].append(dict(fraction=fraction, predicted=norms(predicted, lengths),
                                        measured=row, prediction_error=error))
        report["models"].append(model)
    (output/"comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False))


def check_small_model(solve, verify, baseline, output):
    case = read(baseline.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    first = output/"joint-8-100"
    applied = np.array(read(first.with_suffix(".json"))["wall_normal_speed"])
    residual, parent = state(case, first, lengths, applied)
    assert parent["complete_input"]
    basis = surface_directions(verify, case, first, lengths, residual)
    weight = MAX_WEIGHT/2**8
    columns = []
    report = dict(parent=parent, probes={})
    for i, side in enumerate(("upper", "lower")):
        pair = []
        for sign in (1, -1):
            speeds = applied + sign*weight*basis[:, i]
            name = f"refit-{side}-{sign:+d}"
            run(solve, output, case, vertices, name, speeds.tolist())
            vector, row = state(case, output/name, lengths, speeds)
            if not row["complete_input"]:
                raise ValueError(f"incomplete displacement in {name}")
            report["probes"][name] = row
            pair.append(vector)
        columns.append((pair[0]-pair[1])/2)
    matrix = np.column_stack(columns)
    coeff = box_fit(residual, matrix, lengths)
    report["fitted_weights"] = (weight*coeff).tolist()
    predicted = residual+matrix@coeff
    report["predicted"] = norms(predicted, lengths)
    second = applied+basis@(weight*coeff)
    run(solve, output, case, vertices, "refit-joint", second.tolist())
    actual, report["measured"] = state(case, output/"refit-joint", lengths, second)
    if report["measured"]["complete_input"]:
        report["error_location"] = error_location(case, lengths, actual-predicted, parent)

    # Replay identical boundary inputs, including the baseline, to isolate
    # the effect of outer convergence error on the small measured changes.
    solver = dict(case["solver"])
    for key in ("nonlinear_tolerance", "mass_balance_tolerance"):
        solver[key] /= 10
    tighter = dict(case, solver=solver)
    report["tighter"] = {}
    for key, speeds in (("unforced", np.zeros_like(applied)), ("first", applied), ("refit", second)):
        name = "tighter-"+key
        run(solve, output, tighter, vertices, name, speeds.tolist())
        _, report["tighter"][key] = state(tighter, output/name, lengths, speeds)
    (output/"refit.json").write_text(json.dumps(report, indent=2, allow_nan=False))


def error_location(case, lengths, error, parent):
    centers = lengths.cumsum()-lengths/2
    panel = parent["endpoint_panels"]["lower"]["last_valid"]
    h = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/case["grid"]["cells"][0]
    energy = lengths*error**2
    near = abs(centers-centers[panel]) <= h
    return dict(peak_panel=int(energy.argmax()), lower_endpoint_panel=panel,
                fraction_within_one_spacing=float(energy[near].sum()/energy.sum()) if energy.sum() else None)


def plot(root, figure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(9, 6.4), layout="constrained", sharex=True)
    fig.suptitle("Joint upper- and lower-surface corrections")
    x = np.arange(3)
    for col, placement in enumerate(("centered", "shifted")):
        study = read(root/placement/"comparison.json")
        refit = read(root/placement/"refit.json")
        pairs = [(study["baseline"], m["trials"][0]["predicted"], m["trials"][0]["measured"])
                 for m in study["models"]]
        pairs.append((refit["parent"], refit["predicted"], refit["measured"]))
        for ax, metric, label in zip(axes[:,col], ("rms", "max"), ("RMS", "Maximum")):
            key = "residual_"+metric
            pred_key = "maximum" if metric=="max" else metric
            predicted = [100*(prediction[pred_key]/parent[key]-1) for parent,prediction,_ in pairs]
            measured = [100*(actual[key]/parent[key]-1) if actual["complete_input"] else np.nan
                        for parent,_,actual in pairs]
            ax.bar(x-0.18, predicted, width=0.36, color="#86abc0", label="Predicted")
            ax.bar(x+0.18, measured, width=0.36, color="#17645f", label="Native solve")
            ax.axhline(0, lw=0.8, color="0.3")
            ax.grid(axis="y", alpha=0.2)
            ax.set_axisbelow(True)
            ax.set_ylabel(label+" change from parent (%)")
        axes[0,col].set_title(placement.capitalize()+" grid")
        axes[1,col].set_xticks(x, ["1.5625%\ninitial fit", "0.0977%\ninitial fit", "0.0977%\nrefit"])
    fig.legend(*axes[0,0].get_legend_handles_labels(), loc="outside lower center", ncol=2, frameon=False)
    figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve", "verify", "study", "startup", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(experiment, args.solve.resolve(), args.verify.resolve(), args.study/p/"unforced",
                            args.startup/p, args.out/p) for p in ("centered", "shifted")]
        for job in jobs:
            job.result()
        checks = [pool.submit(check_small_model, args.solve.resolve(), args.verify.resolve(),
                              args.study/p/"unforced", args.out/p) for p in ("centered", "shifted")]
        for check in checks:
            check.result()
    if args.plot:
        plot(args.out, args.plot)
