"""Compare NACA 0012 with wind-tunnel measurements at matched Reynolds number and trip.

The model is the one-way boundary layer: an inviscid outer flow, then the layer
and the Squire–Young wake drag. It has no displacement feedback, so its lift is
the inviscid lift. Points are split into a development set and a held-back set
in experiment/README.md, chosen before any comparison was made. The held-back set
is run once, with `--held-back`, after every setting here is frozen.

`--free-transition` runs every force point again with predicted transition ahead of the trip
(#38). All of them had been seen by then, so that run is development, not held back, and it
has its own table. `--shape finite_difference` repeats it with the finite-difference layer
feeding the rate (#45), in a table of its own, without the grid study.

`--coupled` repeats the same points with the displacement of the layer fed back to the outer
flow (#27). The points and the split are the same, but all of them had been seen by then. Its
settings come from convergence and from the exact check in `edge_sources.py`, and were committed
before a coupled load was compared with a measured one.

Errors are model minus measurement. The model is incompressible, so lift and
pressure errors are also given after a Prandtl–Glauert correction to the
measured Mach number.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import coordinates, plotting
from aeroflow.airfoil import records
from aeroflow.checks import check
from aeroflow.parallel import run_all, workers

DATA = Path(__file__).resolve().parent/"experiment"
TRIP = .05            # x/c of Ladson's grit strips
TRANSITION = .01      # strip width, used as the 25–75% intermittency length
LADSON_MACH = .15
GREGORY_RE = 2.88e6
LADSON_RE = 6e6
CP_LADSON_MACH = .3

# The coupled runs: grid, wake and mixing as in the NACA 0012 runs of theory chapter 8.
COUPLED = dict(panels=512, tail=.004, wall_fit="focal_edges", start_fit="focal_nose", start_steps=4,
               steps=45, depth=8, wake_length=.5, wake_decay=None, surface_transport=True,
               transition_length=TRANSITION)

DEVELOPMENT = {"80 grit": (-4.04, -2.14, -.05, 2.05, 4.04)}
HELD_BACK = {"80 grit": (6.09, 8.30)}   # plus every 120 and 180 grit point with |alpha| <= 8.3


def zones(path):
    """Tecplot-style zones: title -> array of rows."""
    out, title = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or line.startswith("variables"):
            continue
        if line.startswith("zone"):
            title = line.split("=", 1)[1].strip().strip('"')
            out[title] = []
        else:
            out[title].append([float(v) for v in line.split()])
    return {k: np.array(v) for k, v in out.items()}


def force_points(held_back):
    """(grit, alpha, measured lift, measured drag) for one set."""
    data = zones(DATA/"CLCD_Ladson_expdata.dat")
    points = []
    for grit, table in data.items():
        for alpha, cl, cd in table:
            if held_back:
                chosen = alpha in HELD_BACK.get(grit, ()) or (grit != "80 grit" and abs(alpha) <= 8.3)
            else:
                chosen = alpha in DEVELOPMENT.get(grit, ())
            if chosen:
                points.append(dict(grit=grit, alpha=alpha, cl=cl, cd=cd))
    return points


def pressure_cases(held_back):
    if held_back:
        table = zones(DATA/"CP_Ladson.dat")["Re=9 million, alpha=.0210, fixed transition"]
        return [dict(name="ladson-cp-9M", source="Ladson, Hill and Johnson 1987", alpha=.021,
                     reynolds=9e6, mach=CP_LADSON_MACH, data=table, both_sides=True)]
    table = zones(DATA/"CP_Gregory_expdata.dat")["alpha=0"]
    return [dict(name="gregory-cp", source="Gregory and O'Reilly 1970", alpha=0., reynolds=GREGORY_RE,
                 mach=0., data=table, both_sides=False)]


def solve(exe, root, name, alpha, reynolds, cells):
    """One-way run; returns coefficients, the surface and the failure, if any."""
    folder = root/name
    if not (folder/"result.json").exists():
        case = coordinates.case(coordinates.load("naca0012"), name, alpha=alpha, cells=cells)
        case["freestream"]["dynamic_viscosity"] = 1/reynolds  # unit chord, speed and density
        case["boundary_layer"] = dict(method="one_way_fixed_trip", trip_x_over_c=TRIP,
                                      transition_length_over_c=TRANSITION, turbulent_model="energy_shear_lag")
        path = root/f"{name}.json"
        path.write_text(json.dumps(case, indent=1), encoding="utf-8")
        subprocess.run([exe, "--case", path, "--out", folder], capture_output=True, text=True)
    result = json.loads((folder/"result.json").read_text(encoding="utf-8"))
    return result, records(folder/"surface.csv")


SHAPE = "falkner_skan_wedge"     # the shape of the frozen free-transition run
SHAPES = ("falkner_skan_wedge", "falkner_skan_lambda", "thwaites_fit", "finite_difference")


def run_free(exe, root, name, alpha, length, cells, shape=SHAPE):
    """One run with transition predicted ahead of the trip: the result and the transition output."""
    case = coordinates.case(coordinates.load("naca0012"), name, alpha=alpha, cells=cells)
    case["freestream"]["dynamic_viscosity"] = 1/LADSON_RE
    case["boundary_layer"] = dict(method="one_way_transition", trip_x_over_c=TRIP,
                                  transition_length_over_c=length, turbulent_model="energy_shear_lag")
    if shape != SHAPE:
        case["boundary_layer"]["transition"] = dict(amplification_shape=shape)
    path = root/f"{name}.json"
    path.write_text(json.dumps(case, indent=1), encoding="utf-8")
    subprocess.run([exe, "--case", path, "--out", root/name], capture_output=True, text=True)
    result = json.loads((root/name/"result.json").read_text(encoding="utf-8"))
    found = root/name/"transition.json"
    return result, json.loads(found.read_text(encoding="utf-8")) if found.exists() else {}


def free_transition(exe, root, cells, shape=SHAPE, pool=None):
    """Every force point with transition predicted ahead of the trip, with the frozen
    transition length and with none. A layer that separates first still stops the run.

    In pool, when given (shared with free_transition_grids)."""
    root.mkdir(parents=True, exist_ok=True)
    points = force_points(False)+force_points(True)
    tag = "" if shape == SHAPE else f"-{shape}"

    def one(job):
        alpha, length = job
        return run_free(exe, root, f"free{tag}-a{alpha:+.2f}-L{length:g}", alpha, length, cells, shape)

    jobs = [(a, length) for length in (TRANSITION, 0.) for a in sorted({p["alpha"] for p in points})]
    if pool is None:
        with ThreadPoolExecutor(workers(len(jobs))) as own:
            results = dict(zip(jobs, run_all(own, one, jobs)))
    else:
        results = dict(zip(jobs, run_all(pool, one, jobs)))
    rows = []
    for length in (TRANSITION, 0.):
        for p in points:
            result, transition = results[p["alpha"], length]
            drag = result["coefficients"].get("drag_wake_momentum", math.nan)
            row = dict(transition_length=length, grit=p["grit"], alpha=p["alpha"], measured_drag=p["cd"], drag=drag,
                       relative_drag_error=drag/p["cd"]-1)
            for side in ("upper", "lower"):
                onset = transition.get(side, {})
                row |= {f"{side}_transition": onset.get("transition_x_over_c", math.nan),
                        f"{side}_cause": onset.get("transition_cause", "")}
            rows.append(dict(row, failure=result.get("failure", {}).get("message", "")))
    return rows


GRIDS = (240, 320, 400, 480, 560)


def free_transition_grids(exe, root, alpha=6.09, pool=None):
    """One of the points at 6 degrees on other grids: its drag depends on the grid.

    Starts the runs in pool, finest first, and returns a function that records their checks
    in the order of jobs. Without a pool, runs and records them at once."""
    root.mkdir(parents=True, exist_ok=True)
    if pool is None:
        with ThreadPoolExecutor(workers(2*len(GRIDS))) as own:
            free_transition_grids(exe, root, alpha, own)()
        return None

    def one(job):
        cells, length = job
        return run_free(exe, root, f"grid{cells}-L{length:g}", alpha, length, cells)[0]

    jobs = [(cells, length) for length in (TRANSITION, 0.) for cells in GRIDS]
    started = {job: pool.submit(one, job) for job in sorted(jobs, key=lambda job: -job[0])}

    def record():
        for (cells, length) in jobs:
            result = started[cells, length].result()
            name = f"NACA 0012, predicted transition, {alpha:g} degrees, transition length {length:g}c, {cells} cells"
            drag = result["coefficients"].get("drag_wake_momentum")
            if drag is None:
                print(f"{name}: {result['failure']['message']}")
            check(f"{name}: " + ("drag" if drag is not None else "stopped, 1 = yes"), 1 if drag is None else drag)
    return record


def free_transition_checks(rows, shape=SHAPE):
    for length in (TRANSITION, 0.):
        name = f"NACA 0012 against Ladson, predicted transition ahead of the trip, transition length {length:g}c"
        if shape != SHAPE:
            name += f", {shape}"
        mine = [r for r in rows if r["transition_length"] == length]
        error = np.array([r["relative_drag_error"] for r in mine if not r["failure"]])
        check(f"{name}: points", len(mine))
        check(f"{name}: points stopped", len(mine)-len(error))
        check(f"{name}: largest incidence that ran", max(abs(r["alpha"]) for r in mine if not r["failure"]))
        for label, value in (("mean", error.mean()), ("lowest", error.min()), ("highest", error.max())):
            check(f"{name}: drag / measured - 1, {label}", value)
        six = [r["relative_drag_error"] for r in mine if 6 <= abs(r["alpha"]) <= 6.1]
        check(f"{name}: drag / measured - 1 at 6 degrees, mean of {len(six)}", np.mean(six))


def coupled(exe, root, cells, placement="centered"):
    """Every force point with displacement feedback: one-way and coupled loads of the same run."""
    sys.path.append(str(Path(__file__).resolve().parents[1]/"joukowski"))
    from attached_feedback import chain
    root.mkdir(parents=True, exist_ok=True)
    points = [dict(p, set=name) for name, held in (("development", False), ("held back", True)) for p in force_points(held)]
    options = {k: v for k, v in COUPLED.items() if k not in ("panels", "tail", "wall_fit", "steps")}

    def one(alpha):
        case = coordinates.case(coordinates.load("naca0012"), "ladson", alpha=alpha, cells=cells,
                                panels=COUPLED["panels"], tail=COUPLED["tail"])
        case["freestream"]["dynamic_viscosity"] = 1/LADSON_RE
        case["solver"]["wall_velocity_fit"] = COUPLED["wall_fit"]
        case["boundary_layer"] = dict(method="one_way_fixed_trip", trip_x_over_c=TRIP)
        folder = root/f"a{alpha:+.2f}"
        folder.mkdir()
        return chain(exe, None, folder, cells, placement, 0., COUPLED["steps"], wake_intervals=cells//8, case=case, **options)

    angles = sorted({p["alpha"] for p in points})
    with ThreadPoolExecutor(workers(len(angles))) as pool:
        reports = dict(zip(angles, run_all(pool, one, angles)))
    rows, beta = [], math.sqrt(1-LADSON_MACH**2)
    for p in points:
        report = reports[p["alpha"]]
        done = report["status"] == "criteria_met"
        first, last = (report["history"][0], report["history"][-1]) if done else ({}, {})
        lift, drag = last.get("lift", math.nan), last.get("drag", math.nan)
        rows.append(dict(set=p["set"], grit=p["grit"], alpha=p["alpha"], measured_lift=p["cl"],
                         inviscid_lift=first.get("lift", math.nan), lift=lift, lift_error=lift-p["cl"],
                         corrected_lift_error=lift/beta-p["cl"], measured_drag=p["cd"],
                         one_way_drag=first.get("drag", math.nan), drag=drag, relative_drag_error=drag/p["cd"]-1,
                         updates=len(report["history"])-1 if done else 0, message=report["message"]))
    return rows


def plot_coupled(rows, path):
    plt = plotting.pyplot()
    fig, (lift, drag) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    beta = math.sqrt(1-LADSON_MACH**2)
    ran = [r for r in rows if r["updates"]]
    alpha = np.array([r["alpha"] for r in ran])
    lift.axhline(0, color=plotting.MUTED, lw=.8)
    for key, color, name in (("inviscid_lift", plotting.ORANGE, "One way"), ("lift", plotting.BLUE, "Coupled")):
        lift.plot(alpha, [r[key]/beta-r["measured_lift"] for r in ran], "o", ms=5, color=color, label=name)
    lift.set(xlabel="Incidence (degrees)", ylabel="Model − measured lift coefficient", title="Lift error, with Prandtl–Glauert")
    for grit, mark in (("80 grit", "o"), ("120 grit", "s"), ("180 grit", "^")):
        some = [r for r in ran if r["grit"] == grit]
        drag.plot([r["alpha"] for r in some], [1e4*r["measured_drag"] for r in some], mark, mfc="none", color=plotting.MUTED,
                  ms=6, label=f"Ladson, {grit}")
    order = np.argsort(alpha)
    for key, color, name in (("one_way_drag", plotting.ORANGE, "One way"), ("drag", plotting.BLUE, "Coupled")):
        drag.plot(alpha[order], 1e4*np.array([r[key] for r in ran])[order], "-", color=color, lw=1.5, label=name)
    drag.set(xlabel="Incidence (degrees)", ylabel="Drag coefficient × 10⁴", title="Drag")
    for ax in (lift, drag):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


def coupled_checks(rows):
    for name in ("development", "held back"):
        mine = [r for r in rows if r["set"] == name]
        ran = [r for r in mine if r["updates"]]
        label = f"NACA 0012 against Ladson, coupled, {name}"
        check(f"{label}: points", len(mine))
        check(f"{label}: points that did not converge", len(mine)-len(ran))
        for key, text in (("corrected_lift_error", "lift error after Prandtl–Glauert"), ("relative_drag_error", "drag / measured - 1")):
            values = np.array([r[key] for r in ran])
            for how, value in (("mean", values.mean()), ("lowest", values.min()), ("highest", values.max())):
                check(f"{label}: {text}, {how}", value)
    ran = [r for r in rows if r["updates"]]
    angles = [r["alpha"] for r in ran]
    beta = math.sqrt(1-LADSON_MACH**2)
    for key, text, scale in (("measured_lift", "measured", 1.), ("inviscid_lift", "inviscid", 1/beta), ("lift", "coupled", 1/beta)):
        check(f"NACA 0012 against Ladson: lift slope per degree over the points that converged, {text}",
              scale*np.polyfit(angles, [r[key] for r in ran], 1)[0])


def run(exe, root, held_back, cells):
    root.mkdir(parents=True, exist_ok=True)
    forces = force_points(held_back)
    jobs = [(f"{'held' if held_back else 'dev'}-{p['grit'].split()[0]}-a{p['alpha']:+.2f}", p["alpha"], LADSON_RE)
            for p in forces]
    jobs += [(c["name"], c["alpha"], c["reynolds"]) for c in pressure_cases(held_back)]
    with ThreadPoolExecutor(workers(len(jobs))) as pool:
        results = run_all(pool, lambda j: solve(exe, root, *j, cells), jobs)
    rows = []
    beta = math.sqrt(1-LADSON_MACH**2)
    for p, (result, _) in zip(forces, results):
        coefficients = result["coefficients"]
        failure = result.get("failure", {}).get("message", "")
        lift = coefficients["lift"]
        drag = coefficients.get("drag_wake_momentum", math.nan)
        rows.append(dict(set="held back" if held_back else "development", grit=p["grit"], alpha=p["alpha"],
                         measured_lift=p["cl"], lift=lift, lift_error=lift-p["cl"],
                         corrected_lift_error=lift/beta-p["cl"],
                         measured_drag=p["cd"], drag=drag, drag_error=drag-p["cd"],
                         relative_drag_error=(drag-p["cd"])/p["cd"], failure=failure))
    pressures = []
    for c, (result, surface) in zip(pressure_cases(held_back), results[len(forces):]):
        pressures.append(dict(c, result=result, surface=surface))
    return rows, pressures


def surface_cp(surface, side):
    """Pressure on one geometric side against x/c, sorted by x."""
    pts = [(float(r["x"])+.5, float(r["cp"])) for r in surface if r["side"] == side]
    x, cp = np.array(sorted(pts)).T
    return x, cp


def pressure_errors(case):
    beta = math.sqrt(1-case["mach"]**2)
    data = case["data"]
    x_m, cp_m = data[:, 0], data[:, 1]
    if case["both_sides"]:
        # Ladson lists the lower side from the trailing edge to the nose, then the
        # upper side back to the trailing edge. At 10° the second half carries the suction.
        nose = int(np.argmin(x_m))
        segments = [(x_m[nose:], cp_m[nose:], "upper"), (x_m[:nose+1][::-1], cp_m[:nose+1][::-1], "lower")]
    else:
        segments = [(x_m, cp_m, "upper")]
    out = []
    for x, cp, side in segments:
        xs, model = surface_cp(case["surface"], side)
        inside = (x > .002) & (x < .99)
        predicted = np.interp(x[inside], xs, model)
        out.append(dict(side=side, x=x[inside], measured=cp[inside], raw=predicted-cp[inside],
                        corrected=predicted/beta-cp[inside]))
    return out


def checks(rows, pressures):
    for r in rows:
        name = f"NACA 0012 against Ladson, {r['set']}, {r['grit']}, {r['alpha']:+.2f}°"
        if r["failure"]:
            check(f"{name}: run stopped ({r['failure']})", math.nan)
            continue
        check(f"{name}: lift error", r["lift_error"])
        check(f"{name}: lift error after Prandtl–Glauert", r["corrected_lift_error"])
        check(f"{name}: drag error", r["drag_error"])
    for case in pressures:
        for part in pressure_errors(case):
            name = f"NACA 0012 against {case['source']}, {case['alpha']:g}°, {part['side']} side"
            check(f"{name}: pressure RMS error", np.sqrt(np.mean(part["raw"]**2)))
            check(f"{name}: pressure mean error", np.mean(part["raw"]))


def plot(rows, pressures, path):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.2), layout="constrained")
    (lift, drag), (lift_error, pressure) = axes
    held = rows[0]["set"]
    fig.suptitle(f"NACA 0012, one-way boundary layer against measurements ({held} set) · "
                 "Re = 6 million, trip at x/c = 0.05")
    measured = zones(DATA/"CLCD_Ladson_expdata.dat")
    shapes = {"80 grit": "o", "120 grit": "s", "180 grit": "^"}
    # Plot only the measurements of the set being compared.
    span = max(abs(r["alpha"]) for r in rows)+.2
    for grit, table in measured.items():
        keep = abs(table[:, 0]) <= span
        style = dict(marker=shapes[grit], mfc="none", ls="none", color=plotting.MUTED, ms=5)
        lift.plot(table[keep, 0], table[keep, 1], label=f"Ladson, {grit}", **style)
        drag.plot(table[keep, 0], 1e4*table[keep, 2], **style)
    ok = sorted((r for r in rows if not r["failure"]), key=lambda r: (r["alpha"], r["grit"]))
    alpha = [r["alpha"] for r in ok]
    lift.plot(alpha, [r["lift"] for r in ok], "o-", color=plotting.BLUE, ms=4, lw=1.2, label="Model, incompressible")
    lift.plot(alpha, [r["lift"]/math.sqrt(1-LADSON_MACH**2) for r in ok], "--", color=plotting.BLUE, lw=1,
              label="Model, Prandtl–Glauert M = 0.15")
    drag.plot(alpha, [1e4*r["drag"] for r in ok], "o-", color=plotting.ORANGE, ms=4, lw=1.2, label="Model")
    stopped = [r for r in rows if r["failure"]]
    for r in stopped:
        for ax in (lift, drag):
            ax.axvline(r["alpha"], color=plotting.INK, lw=.8, ls=":")
    if stopped:
        lift.text(min(r["alpha"] for r in stopped)-.15, lift.get_ylim()[0]+.1,
                  f"{len(stopped)} runs stopped (dotted):\nlaminar separation\nbefore the trip",
                  ha="right", va="bottom", fontsize=8, color=plotting.INK)
    lift.set(xlabel="Incidence (degrees)", ylabel="Lift coefficient", title="Lift")
    drag.set(xlabel="Incidence (degrees)", ylabel="Drag coefficient × 10⁴", title="Drag")
    lift.legend(frameon=False, fontsize=8)
    drag.legend(frameon=False, fontsize=8)
    lift_error.axhline(0, color=plotting.MUTED, lw=.8)
    lift_error.plot(alpha, [100*r["lift_error"]/r["measured_lift"] if abs(r["measured_lift"]) > .05 else np.nan
                            for r in ok], "o", color=plotting.BLUE, label="Lift")
    lift_error.plot(alpha, [100*r["relative_drag_error"] for r in ok], "D", color=plotting.ORANGE, label="Drag")
    lift_error.set(xlabel="Incidence (degrees)", ylabel="Model − measured (%)",
                   title="Signed error (lift shown where |CL| > 0.05)")
    lift_error.legend(frameon=False, fontsize=8)
    for case in pressures:
        for side, color in (("upper", plotting.BLUE), ("lower", plotting.ORANGE)):
            if side == "lower" and not case["both_sides"]:
                continue
            xs, cp = surface_cp(case["surface"], side)
            pressure.plot(xs, cp, color=color, lw=1.2, label=f"Model, {side}")
        for part in pressure_errors(case):
            pressure.plot(part["x"], part["measured"], "o", mfc="none", color=plotting.MUTED, ms=4,
                          label=f"{case['source']}, {part['side']}")
        pressure.set(title=f"Pressure at {case['alpha']:g}°, Re = {case['reynolds']/1e6:g} million")
    pressure.invert_yaxis()
    pressure.set(xlabel="x/c", ylabel="Pressure coefficient")
    pressure.legend(frameon=False, fontsize=8)
    for ax in axes.flat:
        ax.grid(alpha=.3)
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solve", type=Path)
    parser.add_argument("out", type=Path, nargs="?",
                        help="folder for the runs; existing runs are reused. A fresh temporary folder when omitted")
    parser.add_argument("--held-back", action="store_true", help="run the held-back set (once, when frozen)")
    parser.add_argument("--free-transition", action="store_true",
                        help="all force points with transition predicted ahead of the trip (development)")
    parser.add_argument("--coupled", action="store_true", help="all force points with displacement feedback (development)")
    parser.add_argument("--shape", default=SHAPE, choices=SHAPES, help="amplification shape of the free-transition run")
    parser.add_argument("--cells", type=int, default=320)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    if args.coupled:
        with TemporaryDirectory() as scratch:
            rows = coupled(args.solve.resolve(), args.out or Path(scratch), args.cells)
        for r in rows:
            print(f"{r['set']:11} {r['grit']:8} {r['alpha']:+6.2f}  lift {r['lift']:+.4f} (inviscid {r['inviscid_lift']:+.4f}) vs "
                  f"{r['measured_lift']:+.4f}  drag {r['drag']:.5f} vs {r['measured_drag']:.5f} "
                  f"({100*r['relative_drag_error']:+.1f}%)  {r['message']}")
        if args.csv:
            with args.csv.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows])
        if args.plot:
            plot_coupled(rows, args.plot)
        coupled_checks(rows)
        raise SystemExit
    if args.free_transition:
        grids = 2*len(GRIDS) if args.shape == SHAPE else 0
        with TemporaryDirectory() as scratch, \
                ThreadPoolExecutor(workers(2*len({p["alpha"] for p in force_points(False)+force_points(True)})+grids)) as pool:
            # The grid study's finer runs are the longest, so they start first in the same pool.
            record_grids = free_transition_grids(args.solve.resolve(), args.out or Path(scratch), pool=pool) if grids else None
            rows = free_transition(args.solve.resolve(), args.out or Path(scratch), args.cells, args.shape, pool)
            if record_grids:
                record_grids()
        for r in rows:
            print(f"L {r['transition_length']:.2f} {r['grit']:8} {r['alpha']:+6.2f}  drag {r['drag']:.5f} vs {r['measured_drag']:.5f} "
                  f"({100*r['relative_drag_error']:+.1f}%)  upper {r['upper_transition']:.4f} {r['upper_cause']}, "
                  f"lower {r['lower_transition']:.4f} {r['lower_cause']} {r['failure']}")
        if args.csv:
            with args.csv.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows])
        free_transition_checks(rows, args.shape)
        raise SystemExit
    with TemporaryDirectory() as scratch:
        rows, pressures = run(args.solve.resolve(), args.out or Path(scratch), args.held_back, args.cells)
    for r in rows:
        print(f"{r['grit']:8} {r['alpha']:+6.2f}  lift {r['lift']:.4f} vs {r['measured_lift']:+.4f}  "
              f"drag {r['drag']:.5f} vs {r['measured_drag']:.5f} ({100*r['relative_drag_error']:+.1f}%) {r['failure']}")
    for case in pressures:
        for part in pressure_errors(case):
            print(f"{case['source']} {part['side']}: Cp RMS error {np.sqrt(np.mean(part['raw']**2)):.4f}, "
                  f"mean {np.mean(part['raw']):+.4f}")
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    if args.plot:
        plot(rows, pressures, args.plot)
    checks(rows, pressures)
