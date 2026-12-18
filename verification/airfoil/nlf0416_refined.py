"""NLF(1)-0416 with a refined region, solved turned about its trailing edge (#54).

The section's walls both leave its trailing edge above the chord line, so the solver turns it about
that edge (`frame: trailing_edge_bisector`). The refined region is given in the frame of the case and
turns with the section; its vortex sheet runs along the middle of the section, not on the chord line,
which leaves the body. The reference is a uniform grid with the same small cells, at the same three
placements, with the one-way boundary layer tripped at x/c = 0.05 at Reynolds number 6 million, as in
`nlf0416_coupled.py`. Its own error is the change when the section moves across a cell. The section
has no exact flow, so at 128 cells per chord wall pressure is compared with a uniform grid of twice
as many cells; at 256 the change from the uniform grid is reported without a limit. The limits were
approved by the owner on 2026-12-17, from exploratory runs at 128 cells per chord, before the first
run of this script as it stands.

    python nlf0416_refined.py aero-solve [--quick] [--csv table.csv] [--plot fig.png]
    python nlf0416_refined.py --plot-saved table.csv fig.png

aero-solve must come from a build with AMReX. `--quick` keeps 128 cells per chord, for CTest.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import time

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import coordinates, plotting
from aeroflow.checks import check
from aeroflow.parallel import workers
from nlf0416 import DATA

INCIDENCES = (0., -2.)
CELLS = (320, 640)               # small cells along the box of 2.5 chords: 128 and 256 per chord
SHIFTS = (0., .25, .37)          # in large cells along the chord
REGION = dict(lower=[-.62, -.2], upper=[.75, .2])   # the case's frame; the chord runs from -0.5 to 0.5
COLUMNS = ("alpha", "cells", "grid", "shift", "circulation", "lift", "drag", "theta_upper", "theta_lower",
           "cp_error", "cp_change", "interface_imbalance", "refined_cells", "seconds")


def make_case(alpha, n, refined, shift):
    """`n` counts small cells along the box, so a refined case has n/2 large ones."""
    case = coordinates.case(coordinates.load(DATA/"nlf0416.dat"), "nlf0416", alpha=alpha,
                            cells=n//2 if refined else n, panels=512, tail=.004)
    case["freestream"]["dynamic_viscosity"] = 1/6e6
    case["solver"]["wall_velocity_fit"] = "focal_edges"
    case["boundary_layer"] = dict(method="one_way_fixed_trip", trip_x_over_c=.05)
    case["grid"]["translation_fraction"] = [shift if refined else 2*shift, 0.]
    if refined:
        case["grid"]["refined_region"] = REGION
    return case


def measure(exe, root, alpha, n, refined, shift):
    with TemporaryDirectory(dir=root) as tmp:
        config, out = Path(tmp)/"case.json", Path(tmp)/"out"
        config.write_text(json.dumps(make_case(alpha, n, refined, shift)), encoding="utf-8")
        start = time.perf_counter()
        proc = subprocess.run([exe, "--case", config, "--out", out], capture_output=True, text=True)
        seconds = time.perf_counter()-start
        if proc.returncode:
            raise RuntimeError(f"NLF(1)-0416 {alpha:g} degrees, {n} cells, refined={refined}: {proc.stderr}")
        result = json.loads((out/"result.json").read_text(encoding="utf-8"))
        diag = json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))
        layers = json.loads((out/"boundary_layer.json").read_text(encoding="utf-8"))
        with (out/"surface.csv").open(newline="", encoding="utf-8") as stream:
            surface = list(csv.DictReader(stream))
    assert result["status"] == "converged" and "frame_angle_deg" in diag
    return dict(alpha=alpha, cells=n, grid="refined" if refined else "uniform", shift=shift,
                circulation=diag["circulation"], lift=result["coefficients"]["lift"],
                drag=result["coefficients"]["drag_wake_momentum"],
                theta_upper=layers["upper"]["momentum_thickness"], theta_lower=layers["lower"]["momentum_thickness"],
                cp_error="", cp_change="", interface_imbalance=diag["interface_mass_imbalance"] if refined else "",
                refined_cells=diag["refined_cells"] if refined else "", seconds=round(seconds, 2),
                x=np.array([float(r["x"]) for r in surface])+.5, cp=np.array([float(r["cp"]) for r in surface]))


def run(exe, root, quick, pool=None):
    """Every case, and the rows. With pool, the cases run in it at once, the costliest first, and a
    case run twice (the fine reference is a case of the 256-per-chord group) runs once; the seconds
    are then not each case's own, so a published table is made without one."""
    grids = CELLS[:1] if quick else CELLS
    if pool:
        jobs = [(alpha, n, refined, s) for alpha in INCIDENCES for n in grids for s in SHIFTS for refined in (False, True)]
        jobs = list(dict.fromkeys(jobs+[(alpha, 2*CELLS[0], False, 0.) for alpha in INCIDENCES]))
        started = {job: pool.submit(measure, exe, root, *job) for job in sorted(jobs, key=lambda job: -job[1]**2/(8 if job[2] else 1))}

        def get(alpha, n, refined, shift):
            return started[alpha, n, refined, shift].result()
    else:
        def get(alpha, n, refined, shift):
            return measure(exe, root, alpha, n, refined, shift)
    rows = []
    for alpha in INCIDENCES:
        for n in grids:
            group = [get(alpha, n, refined, s) for s in SHIFTS for refined in (False, True)]
            uniform = {r["shift"]: r for r in group if r["grid"] == "uniform"}
            middle = (group[0]["x"] > .2) & (group[0]["x"] < .8)
            for r in group:
                # The change from the uniform grid at the same placement, or between uniform placements.
                others = [uniform[r["shift"]]] if r["grid"] == "refined" else uniform.values()
                r["cp_change"] = max(float(abs(r["cp"]-u["cp"])[middle].max()) for u in others)
            if n == CELLS[0]:
                fine = get(alpha, 2*n, False, 0.)
                for r in group:
                    r["cp_error"] = float(abs(r["cp"]-fine["cp"])[middle].max())
            for r in group:
                print(*(r[k] for k in COLUMNS), flush=True)
            rows += group
    return rows


def record(rows):
    """Each refined result must lie within the uniform grid's own error, at every placement."""
    for alpha in INCIDENCES:
        for n in sorted({r["cells"] for r in rows}):
            pick = lambda grid: {r["shift"]: r for r in rows if (r["alpha"], r["cells"], r["grid"]) == (alpha, n, grid)}
            uniform, refined = pick("uniform"), pick("refined")
            name = f"NLF(1)-0416 turned, {alpha:g} degrees, {n*2//5} cells per chord"
            check(f"{name}: largest mass imbalance of a cell around the refined region",
                  max(r["interface_imbalance"] for r in refined.values()), below=1e-10)
            for key in ("circulation", "lift", "drag", "theta_upper", "theta_lower"):
                values = [r[key] for r in uniform.values()]
                spread = (max(values)-min(values))/abs(np.mean(values))
                worst = max((refined[s][key]/uniform[s][key]-1 for s in SHIFTS), key=abs)
                check(f"{name}: {key}, refined against uniform, with the uniform grid's own spread as the limit",
                      worst, below=spread)
            if n == CELLS[0]:
                errors = [max(r["cp_error"] for r in grid.values()) for grid in (refined, uniform)]
                check(f"{name}: largest Cp error from 20 to 80% chord against a uniform grid of twice the cells, "
                      "refined, with 1.2 times the uniform one as the limit", errors[0], below=1.2*errors[1])
            else:
                check(f"{name}: largest Cp change from 20 to 80% chord, refined against uniform",
                      max(r["cp_change"] for r in refined.values()))


def write(rows, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, COLUMNS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    for row in rows:
        for key in set(COLUMNS)-{"grid"}:
            row[key] = float(row[key]) if row[key] else ""
    return rows


def plot(rows, path):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2), layout="constrained")
    fig.suptitle("NLF(1)-0416 turned about its trailing edge, one refined region against uniform grids "
                 "with the same small cells, at three placements · one-way layer, Re 6 million")
    grids = sorted({int(r["cells"]) for r in rows})
    per_chord = [n*2/5 for n in grids]
    styles = ((0., plotting.BLUE, "o"), (-2., plotting.ORANGE, "D"))
    for ax, key, title in ((axes[0], "lift", "Lift"), (axes[1], "drag", "Drag from the wake")):
        for alpha, color, marker in styles:
            spreads, worst = [], []
            for n in grids:
                pick = lambda grid: {r["shift"]: r[key] for r in rows if (r["alpha"], r["cells"], r["grid"]) == (alpha, n, grid)}
                uniform, refined = pick("uniform"), pick("refined")
                spreads.append(100*(max(uniform.values())-min(uniform.values()))/abs(np.mean(list(uniform.values()))))
                worst.append(max(100*abs(refined[s]/uniform[s]-1) for s in uniform))
            ax.plot(per_chord, worst, marker=marker, ms=7, mec="white", color=color, label=f"{alpha:g}°, refined")
            ax.plot(per_chord, spreads, ls="--", color=color, lw=1.3, label=f"{alpha:g}°, uniform spread")
        ax.set(xscale="log", yscale="log", title=f"{title}: largest change",
               xlabel="Small cells per chord", ylabel="|Change| (%)")
        ax.set_xticks(per_chord, [f"{n:g}" for n in per_chord])
        ax.minorticks_off()
        ax.legend(frameon=False, fontsize=8.5)
    ax = axes[2]
    for grid, color, marker, label in (("uniform", plotting.BLUE, "o", "Uniform"),
                                       ("refined", plotting.ORANGE, "D", "Refined region")):
        times = [np.median([r["seconds"] for r in rows if r["cells"] == n and r["grid"] == grid]) for n in grids]
        ax.plot(per_chord, times, marker=marker, ms=7, mec="white", color=color, label=label)
    ax.set(xscale="log", yscale="log", title="Time for one case", xlabel="Small cells per chord",
           ylabel="Seconds")
    ax.set_xticks(per_chord, [f"{n:g}" for n in per_chord])
    ax.minorticks_off()
    ax.legend(frameon=False)
    for ax in axes:
        ax.grid(True, alpha=.5)
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("executable", type=Path, nargs="?", help="aero-solve from a build with AMReX")
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--plot-saved", nargs=2, type=Path, metavar=("TABLE", "FIGURE"))
    args = parser.parse_args()
    if args.plot_saved:
        plot(read(args.plot_saved[0]), args.plot_saved[1])
    if args.executable:
        with TemporaryDirectory() as tmp, ThreadPoolExecutor(1 if args.csv else workers(14)) as pool:
            # A table records each case's seconds, so its cases run one at a time.
            rows = run(args.executable.resolve(), Path(tmp), args.quick, None if args.csv else pool)
        if args.csv:
            write(rows, args.csv)
        if args.plot:
            plot(rows, args.plot)
        record(rows)
