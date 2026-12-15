"""Continue smooth displacement updates with local, flux-neutral upper corrections."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from branch_flux import branch_modes, improves, inspect_state
from endpoint_response import replay, target
from joint_correction import polygon, read, run
from panel_exchange import exchange, edge_field
from relaxation import measure_change


def minimax(residual, response, smooth, modes, cap):
    """Minimize the predicted global peak with a small tie-break on exchange size."""
    from scipy.optimize import linprog

    # Unknowns are signed pair weights, peak residual and absolute pair weights.
    # Scale residuals and wall changes separately for the LP feasibility tolerance.
    count = modes.shape[1]
    unit = max(np.max(abs(residual)), 1e-14)
    active = np.any(modes != 0, axis=1)
    eye = np.eye(count)
    constraints, rhs = [], []
    for sign in (-1, 1):
        constraints.append(np.column_stack((sign*response/unit, -np.ones(len(residual)),
                                            np.zeros_like(response))))
        rhs.append(-sign*residual/unit)
        constraints.append(np.column_stack((sign*modes[active]/cap,
                                            np.zeros((active.sum(), count+1)))))
        rhs.append(1-sign*smooth[active]/cap)
        constraints.append(np.column_stack((sign*eye, np.zeros(count), -eye)))
        rhs.append(np.zeros(count))
    result = linprog(np.r_[np.zeros(count), 1., np.full(count, 1e-6)],
                     A_ub=np.vstack(constraints), b_ub=np.concatenate(rhs),
                     bounds=[(-1., 1.)]*count+[(0., None)]*(count+1),
                     method="highs", options={"primal_feasibility_tolerance":1e-9})
    if not result.success:
        raise RuntimeError(result.message)
    return result.x[:count]


def local_response(verify, case, vertices, lengths, layer, field, wall, modes, velocity):
    """Recompute BL sensitivity around the proposed smooth flow, including endpoint motion."""
    edges = np.r_[0., lengths.cumsum()]
    fraction = 0.125
    fields = np.vstack((field, field+fraction*velocity.T, field-fraction*velocity.T))
    marches = replay(verify, case, vertices, fields, layer)
    values = [target(m, edges) for m in marches]
    if any(v is None for v in values):
        return None
    plus, minus = np.split(np.array(values[1:]), 2)
    speed = case["freestream"]["speed"]
    return (values[0]-wall)/speed, ((plus-minus).T/(2*fraction)-modes)/speed


def experiment(solve, verify, previous, out, steps, width):
    out.mkdir()
    prior = read(previous/"report.json")
    source = previous/prior["history"][-1]
    case = read(source.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    speed = case["freestream"]["speed"]
    rho = case["freestream"]["density"]
    wall = np.array(case["wall_normal_speed"])
    residual, parent = inspect_state(case, source, lengths, wall)
    assert parent["complete_input"]
    first = parent["endpoint_panels"]["upper"]["last_valid"]+1
    near = first+int(np.argmax(abs(residual[first:first+width])))
    far = first+width+int(np.argmax(abs(residual[first+width:])))
    report = dict(source=source.name, tracked=[near,far], trials={}, history=["parent"],
                  status="iteration_limit", width=width)

    def track(row, mismatch):
        if row["complete_input"]:
            row["tracked_mismatch"] = [float(mismatch[i]) for i in (near,far)]

    track(parent, residual)
    report["trials"]["parent"] = parent
    stable = 0
    cache = {}
    for step in range(1, steps+1):
        layer = read(source/"boundary_layer.json")
        split = int(np.searchsorted(lengths.cumsum(), layer["stagnation_contour_arc"], side="right"))
        panels = parent["endpoint_panels"]
        start = panels["upper"]["last_valid"]+1
        stop = min(start+width, split)
        smooth = branch_modes(lengths, residual*speed, start-1, split,
                              panels["lower"]["last_valid"]).sum(axis=1)
        cap = 0.01*speed*parent["residual_max"]
        if max(abs(smooth)) > cap:
            smooth *= cap/max(abs(smooth))
        current = edge_field(source)

        def trial(name, fraction, correction, **details):
            delta = fraction*smooth+correction
            assert max(abs(delta)) <= cap*(1+1e-8)
            assert abs(lengths[:split] @ correction[:split]) < 1e-14
            assert not np.any(correction[split:])
            applied = wall+delta
            flow, _ = run(solve, out, case, vertices, name, applied.tolist())
            expected = parent["applied_wall_flux"]-rho*fraction*(lengths@smooth)
            assert abs(flow["wall"]-expected) < 1e-12
            mismatch, row = inspect_state(case, out/name, lengths, applied)
            track(row, mismatch)
            row.update(fraction=fraction, cap=cap, speed_change=float(max(abs(delta))),
                       small_update=measure_change(parent,row), joint_decrease=improves(parent,row),
                       **details)
            report["trials"][name] = row
            return applied, mismatch, row

        prefix = f"step-{step:02d}"
        name = prefix+"-smooth"
        applied, mismatch, row = trial(name, 1., np.zeros_like(wall))
        if not row["joint_decrease"] and stop-start >= 2:
            # Potential-flow edge responses are cached per adjacent pair. The
            # displacement target and its derivatives are refreshed every step.
            smooth_field = edge_field(out/name)
            pairs = range(start+1,stop)
            modes = np.column_stack([exchange(lengths,j,cap) for j in pairs])
            for j, mode in zip(pairs,modes.T):
                if j not in cache:
                    probe = f"probe-{j}"
                    flow, _ = run(solve, out, case, vertices, probe, (wall+mode).tolist())
                    assert abs(flow["wall"]-parent["applied_wall_flux"]) < 1e-12
                    cache[j] = (edge_field(out/probe)-current)/cap
            velocity = np.column_stack([cache[j]*cap for j in pairs])
            for half in range(4):
                fraction = 2.**(-half)
                field = current+fraction*(smooth_field-current)
                model = local_response(verify, case, vertices, lengths, layer, field,
                                       wall+fraction*smooth, modes, velocity)
                if model is None:
                    continue
                base, response = model
                weights = minimax(base, response, fraction*smooth, modes, cap)
                predicted = float(max(abs(base+response@weights)))
                if predicted >= parent["residual_max"]:
                    continue
                name = prefix+f"-local-{half}"
                applied, mismatch, row = trial(name, fraction, modes@weights, start=start,
                                               weights=weights.tolist(), predicted_peak=predicted)
                if row["joint_decrease"]:
                    break
        if not row["joint_decrease"]:
            report["status"] = "no_joint_decrease"
            break
        report["history"].append(name)
        source, wall, residual, parent = out/name, applied, mismatch, row
        stable = stable+1 if row["small_update"] else 0
        if stable >= 3:
            report["status"] = "converged"
            break
    report["probes"] = sorted(cache)
    (out/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False))


def replay_peaks(verify, source, root, data):
    """Compare the linear peak estimate with a BL march on the combined edge field."""
    case = read(source.with_suffix(".json"))
    vertices = polygon(case)
    edges = np.r_[0., np.abs(np.diff(vertices)).cumsum()]
    speed = case["freestream"]["speed"]
    history = data["history"]
    cache, checks = {}, {}
    for name, row in data["trials"].items():
        if "weights" not in row:
            continue
        prefix = name.split("-local")[0]
        step = int(prefix.split("-")[1])
        previous = source if step == 1 else root/history[step-1]
        field = edge_field(previous)
        candidate = field+row["fraction"]*(edge_field(root/(prefix+"-smooth"))-field)
        for j, weight in enumerate(row["weights"], start=row["start"]+1):
            if j not in cache:
                cache[j] = (edge_field(root/f"probe-{j}")-field)/row["cap"]
            candidate += weight*row["cap"]*cache[j]
        layer = read(previous/"boundary_layer.json")
        march = replay(verify,case,vertices,candidate[None,:],layer)[0]
        speeds = target(march,edges)
        wall = read(root/(name+".json"))["wall_normal_speed"]
        peak = float(max(abs(speeds-wall))/speed) if speeds is not None else None
        checks[name] = dict(linear=row["predicted_peak"], replay=peak, measured=row["residual_max"],
                            baseline=data["trials"][history[step-1]]["residual_max"])
    return checks


def audit(solve, verify, previous_root, root, out):
    """Remove the exchange at identical smooth amplitude and re-solve the last step tightly."""
    out.mkdir()
    data = read(root/"report.json")
    trials, history = data["trials"], data["history"]
    peaks = replay_peaks(verify, previous_root/data["source"], root, data)
    result = {"controls":{}, "tight":{}, "peaks":peaks}
    for previous, name in zip(history,history[1:]):
        if "local" not in name:
            continue
        row = trials[name]
        if row["fraction"] == 1.:
            control = trials[name.split("-local")[0]+"-smooth"]
        else:
            case = read(root/(name+".json"))
            vertices = polygon(case)
            lengths = np.abs(np.diff(vertices))
            wall = np.array(case["wall_normal_speed"])
            for j, weight in enumerate(row["weights"], start=row["start"]+1):
                wall -= weight*exchange(lengths,j,row["cap"])
            run(solve,out,case,vertices,name,wall.tolist())
            _, control = inspect_state(case,out/name,lengths,wall)
            control["joint_decrease"] = improves(trials[previous],control)
        assert abs(control["applied_wall_flux"]-row["applied_wall_flux"]) < 1e-12
        result["controls"][name] = control
    if len(history) >= 3:
        for label, name in zip(("before","after"),history[-2:]):
            case = read(root/(name+".json"))
            for key in ("nonlinear_tolerance","mass_balance_tolerance"):
                case["solver"][key] /= 10
            vertices = polygon(case)
            lengths = np.abs(np.diff(vertices))
            run(solve,out,case,vertices,label,case["wall_normal_speed"])
            _, row = inspect_state(case,out/label,lengths,np.array(case["wall_normal_speed"]))
            result["tight"][label] = row
        result["tight_joint_decrease"] = improves(result["tight"]["before"], result["tight"]["after"])
    (out/"audit.json").write_text(json.dumps(result,indent=2,allow_nan=False))


def plot(root, figure, audits=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    fig, axes = plt.subplots(4, 2, figsize=(11, 10), layout="constrained",
                             sharex="col", sharey="row", height_ratios=[1.2, 1.35, 1., 1.])
    fig.suptitle("Local exchanges near upper separation", weight="bold")
    for col, grid in enumerate(("centered","shifted")):
        data = read(root/grid/"report.json")
        rows = [data["trials"][name] for name in data["history"]]
        top, peaks, ends, lift = axes[:,col]
        for key, label, color in (("residual_max","Peak","#a4481f"),
                                  ("residual_rms","RMS","#107264"),
                                  ("mean_mismatch","Absolute mean","#4766ac")):
            top.plot([100*(1-abs(r[key]/rows[0][key])) for r in rows],
                     "o-", color=color, label=label, ms=3.5)
        peaks.plot([r["residual_max"] for r in rows], "o-", color="#243745", ms=4, label="Peak")
        for i, color in enumerate(("#b14b72","#258781")):
            peaks.plot([abs(r["tracked_mismatch"][i]) for r in rows], "--", color=color,
                       lw=1.7, label=f"Panel {data['tracked'][i]}")
        if audits:
            audit_rows = read(audits/grid/"audit.json")["controls"]
            controls = [(int(n.split("-")[1]),r["residual_max"]) for n,r in audit_rows.items()
                        if r["complete_input"]]
            if controls:
                peaks.scatter(*zip(*controls), marker="x", s=32, color="#c85817", label="Without exchange")
        x = np.arange(1,len(rows))
        for side, color in (("upper","#3173a2"),("lower","#9e4f84")):
            arc = [r["branches"][side]["end_s_over_c"] for r in rows]
            ends.plot(x, 1000*abs(np.diff(arc)), "o-", color=color, ms=3.5, label=side.capitalize())
        lift.plot(x, [1e5*abs(r["delta_lift"]) for r in rows[1:]], "o-", ms=4, color="#2b475b")
        for ax in (ends,lift):
            ax.axhline(1., ls="--", lw=1, color="#a4481f", label="Convergence limit")
        for ax in (top,peaks,ends,lift):
            ax.spines[["top","right"]].set_visible(False)
            ax.grid(axis="y",alpha=0.2)
        for ax in (top,peaks,ends):
            ax.legend(loc="lower center", bbox_to_anchor=(0.5,1.), ncol=4,
                      frameon=False, fontsize=8, handlelength=1.5, borderaxespad=0.2)
        top.set_title(grid.capitalize()+" grid", pad=23)
        lift.xaxis.set_major_locator(MaxNLocator(integer=True))
        lift.set_xlabel("Additional update")
    # Set shared bounds only once, after both grid placements contribute.
    for row in (2,3):
        axes[row,0].set_ylim(bottom=-0.08)
    axes[0,0].set_ylabel("Mismatch reduction (%)")
    axes[1,0].set_ylabel("Absolute mismatch / $U_\\infty$")
    axes[2,0].set_ylabel("Endpoint movement\n(0.001 chord)")
    axes[3,0].set_ylabel("Absolute lift coefficient\nchange (10⁻⁵)")
    figure.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(figure,dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve","verify","previous","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--steps",type=int,default=12)
    parser.add_argument("--width",type=int,default=8)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--audit", type=Path, help="Write matched controls and tight replays to a fresh directory")
    args = parser.parse_args()
    if args.width < 2 or args.steps < 1:
        parser.error("Use at least two panels and one step")
    args.out.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(experiment,args.solve.resolve(),args.verify.resolve(),
                            args.previous/p,args.out/p,args.steps,args.width)
                for p in ("centered","shifted")]
        for job in jobs:
            job.result()
        if args.audit:
            args.audit.mkdir(parents=True)
            jobs = [pool.submit(audit, args.solve.resolve(), args.verify.resolve(), args.previous/p,
                                args.out/p, args.audit/p)
                    for p in ("centered","shifted")]
            for job in jobs:
                job.result()
    if args.plot:
        plot(args.out, args.plot, args.audit)
