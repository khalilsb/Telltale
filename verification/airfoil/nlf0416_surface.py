"""NLF(1)-0416 in the cut-cell solver, against the panel method on the same section.

The lower side of NLF(1)-0416 rises above its chord line near the trailing edge, and the
two walls there are thinner than a cell. `coordinates.case` gives such a section its nose
by index and asks the solver to turn it about its trailing edge for the solve
(`frame: trailing_edge_bisector`), so that the line y = 0 through the cells keeps the two
walls apart (issue #33). This script checks the edge speeds that result.

Each run is at the incidence where the 1600-panel method of `nlf0416.py` gives the lift
coefficient, so both solve the same inviscid problem. Cp is compared on each side from
2% to 95% chord, at 128 and 256 cells per chord and two grid placements.

The limits were approved by the owner on 2026-12-16, before the first run on this section,
from the errors on the exact Kármán–Trefftz section with a 6° wedge and 12% camber in
`karman_trefftz.py`. The circulation limit is relative. At cl = 0 that is undefined, so
there the difference in cl is held to the allowance at cl = 0.4: 0.4 times the limit.

The transition onset on the cut-cell speeds, against the panel speeds, is reported with no limit.

The first run missed the circulation limit below cl = 1.2 (see KNOWN_UNMET). `--finer` adds
512 cells per chord at two lifts, which shows that the difference in cl keeps falling.

    python nlf0416_surface.py aero-solve aero-verify [--csv table.csv] [--plot fig.png] [--finer]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import coordinates, plotting
from aeroflow import checks
from aeroflow.parallel import workers
from nlf0416 import DATA, N_CRITICAL, SHAPE, Section, onset

LIFTS = (0., .4, .8, 1.2)
CELLS = {128: 320, 256: 640, 512: 1280}  # cells per chord: cells across the 2.5-chord box
FINER = [(0., 512, "centered"), (.8, 512, "centered")]  # with --finer: about 15 minutes, no limits
PLACEMENTS = {"centered": [0., 0.], "shifted": [.37, -.23]}
BAND = (.02, .95)
# Approved 2026-12-16, before the first run (issue #33).
CP_RMS_LIMIT = {128: 3e-3, 256: 1.5e-3}
CIRCULATION_LIMIT = {128: 3e-3, 256: 1.5e-3}
SMALLEST_LIFT = .4
# The first run, on 2026-12-17, did not meet the circulation limit below cl = 1.2. The cut-cell cl is
# low by about 0.0027 at 128 cells per chord and 0.0015 at 256, nearly the same at every lift, so the
# relative error grows as the lift falls. These are its values: (cl, cells per chord, placement) ->
# relative circulation error, or the cl itself at cl = 0. They stay recorded as not met, and the check
# fails if one moves by more than KNOWN_DRIFT or comes within its limit.
KNOWN_UNMET = {
    (0., 128, "centered"): -.00259645, (0., 128, "shifted"): -.00272203,
    (0., 256, "centered"): -.0015344, (0., 256, "shifted"): -.00139489,
    (.4, 128, "centered"): -.0067525, (.4, 128, "shifted"): -.0070275,
    (.4, 256, "centered"): -.0039025, (.4, 256, "shifted"): -.003535,
    (.8, 128, "centered"): -.0034975, (.8, 128, "shifted"): -.003615,
    (.8, 256, "centered"): -.00197875, (.8, 256, "shifted"): -.001785,
}
KNOWN_DRIFT = 2e-4
REYNOLDS = (1e6, 2e6, 3e6, 4e6)
LAYER_LIFTS = (0., .8)  # the solver's own layer, at 3 million (layer_in_frame)


def solve(exe, root, cl, alpha, per_chord, placement):
    name = f"nlf0416-cl{cl:g}-{per_chord}-{placement}"
    case = coordinates.case(coordinates.load(DATA/"nlf0416.dat"), name, alpha=alpha, cells=CELLS[per_chord])
    case["grid"]["translation_fraction"] = PLACEMENTS[placement]
    config, out = root/f"{name}.json", root/name
    config.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([str(exe), "--case", str(config), "--out", str(out)], capture_output=True, text=True)
    if proc.returncode:
        return dict(failure=(proc.stderr or proc.stdout).strip().splitlines()[-1])
    result = json.loads((out/"result.json").read_text(encoding="utf-8"))
    diag = json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))
    with (out/"surface.csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    pts = np.array(case["geometry"]["points"])
    center = np.array(diag["center"])  # the case's center moved by the grid translation
    middle = (pts+np.roll(pts, -1, axis=0))/2+center
    xy = np.array([[float(r["x"]), float(r["y"])] for r in rows])
    if result["status"] != "converged":
        return dict(failure="not converged")
    return dict(cl=diag["cl_from_circulation"], frame=diag["frame_angle_deg"], nose=case["geometry"]["nose_index"],
                moved=float(np.abs(xy-middle).max()), x=middle[:, 0]-center[0],
                upper=np.array([r["side"] == "upper" for r in rows]), cp=np.array([float(r["cp"]) for r in rows]),
                ut=np.array([float(r["tangential_speed"]) for r in rows]), length=np.hypot(*(np.roll(pts, -1, axis=0)-pts).T),
                z=middle[:, 0]+1j*middle[:, 1])


def reference_cp(section, alpha):
    """Panel-method Cp against x on each side, upper from the trailing edge to the nose."""
    speed = section.solve(alpha)[0]
    half = int(np.argmin(section.x))
    cp = 1-speed**2
    upper = (section.x[:half+1][::-1], cp[:half+1][::-1])
    lower = (section.x[half:], cp[half:])
    return {True: upper, False: lower}


def compare(run, ref):
    out = {}
    for side, label in ((True, "upper"), (False, "lower")):
        mask = (run["upper"] == side) & (run["x"] > BAND[0]) & (run["x"] < BAND[1])
        xs, cps = ref[side]
        error = run["cp"][mask]-np.interp(run["x"][mask], xs, cps)
        w = run["length"][mask]
        out[label] = float(np.sqrt((w*error**2).sum()/w.sum()))
    return out


def branches(run):
    """Arc length from stagnation, edge speed and x/c on each side, at the panel midpoints."""
    z, speed, x = run["z"], run["ut"], run["x"]
    arc = np.r_[0., np.cumsum(abs(np.diff(z)))]
    k = np.flatnonzero((speed[:-1] < 0) & (speed[1:] >= 0))
    if len(k) != 1:
        raise RuntimeError(f"{len(k)} stagnation points")
    k = int(k[0])
    f = -speed[k]/(speed[k+1]-speed[k])
    s0, x0 = arc[k]+f*(arc[k+1]-arc[k]), x[k]+f*(x[k+1]-x[k])
    return {"upper": (np.r_[0., s0-arc[:k+1][::-1]], np.r_[0., -speed[:k+1][::-1]], np.r_[x0, x[:k+1][::-1]]),
            "lower": (np.r_[0., arc[k+1:]-s0], np.r_[0., speed[k+1:]], np.r_[x0, x[k+1:]])}


def study(solver, verify, root, finer=False):
    """The cut-cell runs and their rows, and the solver's own layer at two lifts (layer_in_frame).

    All solves share one pool, the finest grids first; then the onsets on the cut-cell speeds,
    and once each on the panel speeds, share it too. Rows and checks keep the order of jobs."""
    section = Section()
    alphas = {cl: section.alpha_for(cl) for cl in LIFTS}
    jobs = [(cl, n, p) for cl in LIFTS for n in CP_RMS_LIMIT for p in PLACEMENTS]+(FINER if finer else [])
    with ThreadPoolExecutor(workers(len(jobs)+len(LAYER_LIFTS))) as pool:
        solved = {j: pool.submit(solve, solver, root, j[0], alphas[j[0]], j[1], j[2])
                  for j in sorted(jobs, key=lambda j: -j[1])}
        layered = {cl: pool.submit(layer_run, solver, root, alphas[cl], cl) for cl in LAYER_LIFTS}
        runs = {j: solved[j].result() for j in jobs}
        theirs = {(cl, side, reynolds): pool.submit(onset, verify, section.branches(alphas[cl])[side], reynolds)
                  for cl in LIFTS for side in ("upper", "lower") for reynolds in REYNOLDS}
        mine = {(j, side, reynolds): pool.submit(onset, verify, branches(run)[side], reynolds)
                for j, run in runs.items() if "failure" not in run for side in ("upper", "lower") for reynolds in REYNOLDS}
        rows = []
        for (cl, n, p), run in runs.items():
            row = dict(cl=cl, alpha=alphas[cl], cells_per_chord=n, placement=p, failure=run.get("failure", ""))
            if not row["failure"]:
                rms = compare(run, reference_cp(section, alphas[cl]))
                row.update(cut_cell_cl=run["cl"], cp_rms_upper=rms["upper"], cp_rms_lower=rms["lower"],
                           frame_angle_deg=run["frame"], moved=run["moved"])
                for reynolds in REYNOLDS:
                    for side in ("upper", "lower"):
                        a, b = mine[(cl, n, p), side, reynolds].result(), theirs[cl, side, reynolds].result()
                        row[f"onset_shift_{side}_{reynolds/1e6:.0f}M"] = a["x"]-b["x"]
                        row[f"onset_cause_{side}_{reynolds/1e6:.0f}M"] = f"{a['cause']}/{b['cause']}"
            rows.append(row)
        layers = {cl: f.result() for cl, f in layered.items()}
    return rows, runs, section, alphas, layers


def layer_run(solver, root, alpha, cl, reynolds=3e6):
    """The solver's own one-way transition at lift cl, cl's angle alpha and 128 cells per chord."""
    name = f"nlf0416-layer-cl{cl:g}"
    case = coordinates.case(coordinates.load(DATA/"nlf0416.dat"), name, alpha=alpha, cells=CELLS[128])
    free = case["freestream"]
    free["dynamic_viscosity"] = free["density"]*free["speed"]*case["reference"]["length"]/reynolds
    case["boundary_layer"] = dict(method="one_way_transition", transition=dict(
        n_critical=N_CRITICAL, amplification_shape=SHAPE, at_laminar_separation="transition"))
    config, folder = root/f"{name}.json", root/name
    config.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([str(solver), "--case", str(config), "--out", str(folder)], capture_output=True, text=True)
    return json.loads((folder/"boundary_layer.json").read_text(encoding="utf-8")) if not proc.returncode else {}


def layer_in_frame(verify, runs, layers, reynolds=3e6):
    """The solver's own one-way transition in the turned frame, against the replay of its speeds.

    The layer splits the sides at stagnation and measures x in the case frame. A wrong side or a
    position left in the turned frame would move the onset far from the replay's."""
    out = []
    for cl in LAYER_LIFTS:
        layer = layers[cl]
        run = runs[cl, 128, "centered"]
        for side in ("upper", "lower"):
            replay = onset(verify, branches(run)[side], reynolds) if "failure" not in run else dict(x=math.nan, cause="")
            mine = layer.get(side, {})
            out.append(dict(cl=cl, side=side, x=mine.get("transition_x_over_c", math.nan), replay=replay["x"],
                            same_cause=mine.get("transition_cause") == replay["cause"]))
    return out


def record(rows, layers=()):
    """Record every check, then fail once if any limit was not met."""
    failures = []

    def check(name, value, known=None, **limits):
        try:
            checks.check(name, value, known_unmet=known is not None, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None:
            if abs(value) < limits["below"]:
                failures.append(f"{name}: now met ({value:.6g}); take it out of KNOWN_UNMET")
            elif abs(value-known) > KNOWN_DRIFT:
                failures.append(f"{name}: {value:.6g} moved from the first run's {known:.6g}")

    check("NLF(1)-0416 cut cells: runs that failed", sum(bool(r["failure"]) for r in rows), below=.5)
    check("NLF(1)-0416 cut cells: transition runs that failed",
          sum("failed" in v for r in rows for k, v in r.items() if k.startswith("onset_cause")), below=.5)
    for r in rows:
        if r["failure"]:
            check(f"NLF(1)-0416 cut cells, cl {r['cl']:g}, {r['cells_per_chord']} per chord, {r['placement']}: "
                  f"failed ({r['failure']})", math.nan)
            continue
        name = f"NLF(1)-0416 cut cells, cl {r['cl']:g}, {r['cells_per_chord']} cells per chord, {r['placement']}"
        n = r["cells_per_chord"]
        if n not in CP_RMS_LIMIT:
            check(f"{name}: cl less the panel method's", r["cut_cell_cl"]-r["cl"])
            for side in ("upper", "lower"):
                check(f"{name}: Cp RMS against the panel method, {side} side, 2% to 95% chord", r[f"cp_rms_{side}"])
            continue
        for side in ("upper", "lower"):
            check(f"{name}: Cp RMS against the panel method, {side} side, 2% to 95% chord", r[f"cp_rms_{side}"],
                  below=CP_RMS_LIMIT[n])
        known = KNOWN_UNMET.get((r["cl"], n, r["placement"]))
        if r["cl"]:
            check(f"{name}: circulation against the panel method, relative", r["cut_cell_cl"]/r["cl"]-1,
                  known, below=CIRCULATION_LIMIT[n])
        else:
            check(f"{name}: cl against the panel method's 0", r["cut_cell_cl"], known,
                  below=SMALLEST_LIFT*CIRCULATION_LIMIT[n])
        check(f"{name}: surface positions back in the case frame", r["moved"], below=1e-12)
        check(f"{name}: frame angle (degrees)", r["frame_angle_deg"])
        for key in sorted(k for k in r if k.startswith("onset_shift")):
            check(f"{name}: transition onset on cut-cell speeds less that on panel speeds, "
                  f"{key.removeprefix('onset_shift_').replace('_', ', ')} (causes {r[key.replace('shift', 'cause')]})", r[key])
    for cl in LIFTS:
        for p in PLACEMENTS:
            pair = {r["cells_per_chord"]: r for r in rows if r["cl"] == cl and r["placement"] == p and not r["failure"]}
            if 128 not in pair or 256 not in pair:
                continue
            for side in ("upper", "lower"):
                check(f"NLF(1)-0416 cut cells, cl {cl:g}, {p}: Cp RMS at 128 per chord over that at 256, {side} side",
                      pair[128][f"cp_rms_{side}"]/pair[256][f"cp_rms_{side}"], above=1.)
    for r in layers:
        name = f"NLF(1)-0416 cut cells, cl {r['cl']:g}, one-way transition at Re 3M in the turned frame, {r['side']} side"
        check(f"{name}: onset x/c less that of the replayed speeds", r["x"]-r["replay"], below=1e-4)
        check(f"{name}: same cause as the replay, 1 = yes", float(r["same_cause"]), reference=1., below=.5)
    if failures:
        raise AssertionError("; ".join(failures))


def plot(runs, section, alphas, path):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), layout="constrained")
    fig.suptitle("NLF(1)-0416 in the cut-cell solver against the panel method · turned about the trailing edge")
    ax = axes[0]
    for cl, colour in zip(LIFTS, plotting.SERIES):
        run = runs.get((cl, 256, "shifted"))
        if not run or "failure" in run:
            continue
        ref = reference_cp(section, alphas[cl])
        for side in (True, False):
            ax.plot(*ref[side], color=colour, lw=1, alpha=.6)
        ax.plot(run["x"], run["cp"], ".", ms=1.6, color=colour, label=f"cl {cl:g}, {alphas[cl]:+.2f}°")
    ax.invert_yaxis()
    ax.set(xlabel="x/c", ylabel="Cp", title="Cut cells, 256 per chord (dots), panel method (lines)")
    ax.legend(frameon=False, fontsize=8, markerscale=5)
    ax.grid(True)
    ax = axes[1]
    for cl, colour in zip(LIFTS, plotting.SERIES):
        run = runs.get((cl, 256, "shifted"))
        if not run or "failure" in run:
            continue
        ref = reference_cp(section, alphas[cl])
        for side, style in ((True, "-"), (False, "--")):
            mask = run["upper"] == side
            ax.plot(run["x"][mask], run["cp"][mask]-np.interp(run["x"][mask], *ref[side]), style, color=colour, lw=.9,
                    label=f"cl {cl:g}" if side else None)
    ax.axvspan(*BAND, color=plotting.MUTED, alpha=.08, lw=0)
    ax.set(xlabel="x/c", ylabel="Cp, cut cells less panel method", ylim=(-.03, .03),
           title="Difference (upper solid, lower dashed); shaded: compared band")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(True)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("solver", type=Path)
    parser.add_argument("verify", type=Path)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--finer", action="store_true", help="add 512 cells per chord at cl 0 and 0.8, with no limits")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        rows, runs, section, alphas, layers = study(args.solver.resolve(), args.verify.resolve(), Path(tmp), args.finer)
        layers = layer_in_frame(args.verify.resolve(), runs, layers)
    for r in rows:
        if r["failure"]:
            print(f"cl {r['cl']:g} {r['cells_per_chord']} {r['placement']}: {r['failure']}")
        else:
            print(f"cl {r['cl']:g} a {r['alpha']:+.3f} {r['cells_per_chord']} {r['placement']:8}: cl {r['cut_cell_cl']:.5f}, "
                  f"Cp RMS upper {r['cp_rms_upper']:.2e} lower {r['cp_rms_lower']:.2e}, frame {r['frame_angle_deg']:.2f}°")
    if args.csv:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with args.csv.open("w", newline="", encoding="utf-8") as f:
            out = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows])
    if args.plot:
        plot(runs, section, alphas, args.plot)
    record(rows, layers)


if __name__ == "__main__":
    main()
