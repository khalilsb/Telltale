"""NLF(1)-0416 coupled with its boundary layer, solved turned about its trailing edge (#54).

The section's walls both leave its trailing edge above the chord line, so the solver turns it
about that edge for the solve (`frame: trailing_edge_bisector`, see `nlf0416_surface.py`). Wall
and wake speeds are normal to their panel or wake interval and pass into the turned solve
unchanged; the wake leaves the edge along the bisector of the two walls.

Two groups of runs, both with the layer tripped at x/c = 0.05 and displacement fed back on the wall
and along the wake by `attached_feedback.chain`, as for NACA 0012 in `coupled.py`:

- Reynolds number 6 million, 0 and -2 degrees (one-way cl 0.56 and 0.31), on two grid placements.
- The same two incidences at Reynolds numbers 24 and 96 million.

A thinner layer displaces the flow less, so the coupled lift must come back towards the one-way
lift as the Reynolds number grows. A turbulent layer's displacement thickness goes about as
Re^(-1/5), and so should the part of the one-way lift lost. The limits were approved by the owner
on 2026-12-17, before the first run of this script, from exploratory runs in the turned frame.

    python nlf0416_coupled.py aero-solve [--quick] [--csv table.csv] [--plot fig.png]
    python nlf0416_coupled.py --plot-saved table.csv fig.png

`--quick` keeps the 160-cell runs, for CTest. The full study adds 320 cells at Reynolds number 6 million.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import coordinates, plotting
from aeroflow.checks import check
from aeroflow.parallel import run_all, workers
from nlf0416 import DATA

sys.path.append(str(Path(__file__).resolve().parents[1]/"joukowski"))
from attached_feedback import chain  # noqa: E402

INCIDENCES = (0., -2.)
REYNOLDS = (6e6, 24e6, 96e6)
PLACEMENTS = ("centered", "shifted")
# Approved 2026-12-17, before the first run (issue #54).
PLACEMENT_LIMIT = .003       # lift change between the two placements, as for NACA 0012
EXPONENT, EXPONENT_BAND = -.2, .1   # the part of the lift lost goes as Re^exponent, -0.3 to -0.1


def nlf(exe, root, alpha, cells, placement, reynolds):
    case = coordinates.case(coordinates.load(DATA/"nlf0416.dat"), "nlf0416", alpha=alpha, cells=cells,
                            panels=512, tail=.004)
    case["freestream"]["dynamic_viscosity"] = 1/reynolds
    case["solver"]["wall_velocity_fit"] = "focal_edges"
    case["boundary_layer"] = dict(method="one_way_fixed_trip", trip_x_over_c=.05)
    folder = root/f"nlf0416-{alpha:g}-{reynolds:g}-{cells}-{placement}"
    folder.mkdir(parents=True)
    return chain(exe, None, folder, cells, placement, 0., 45, transition_length=.01, depth=8,
                 wake_intervals=round(cells/8), wake_length=.5, wake_decay=None, surface_transport=True,
                 case=case, start_fit="focal_nose", start_steps=4)


def run(exe, root, quick):
    jobs = [(alpha, cells, placement, 6e6) for cells in ((160,) if quick else (160, 320))
            for alpha in INCIDENCES for placement in PLACEMENTS]
    jobs += [(alpha, 160, "centered", reynolds) for alpha in INCIDENCES for reynolds in REYNOLDS[1:]]

    def one(job):
        alpha, cells, placement, reynolds = job
        report = nlf(exe, root, *job)
        history = report["history"]
        start, end = (history[0], history[-1]) if history else ({}, {})
        print(f"NLF(1)-0416 {alpha:g} degrees, Re {reynolds:g}, {cells} cells, {placement}: {report['message']}, "
              f"lift {start.get('lift', math.nan):.5f} -> {end.get('lift', math.nan):.5f}", flush=True)
        return dict(alpha=alpha, reynolds=reynolds, cells=cells, placement=placement, status=report["status"],
                    updates=max(len(history)-1, 0), inviscid_lift=start.get("lift", math.nan), lift=end.get("lift", math.nan),
                    one_way_drag=start.get("drag", math.nan), drag=end.get("drag", math.nan))

    with ThreadPoolExecutor(workers(len(jobs))) as pool:
        return run_all(pool, one, jobs, cost=lambda job: job[1])


def lost(row):
    """The part of the one-way lift that the layer's displacement takes away."""
    return 1-row["lift"]/row["inviscid_lift"]


def record(rows):
    for r in rows:
        check(f"Coupled NLF(1)-0416, {r['alpha']:g} degrees, Reynolds number {r['reynolds']:g}, {r['cells']} cells, "
              f"{r['placement']}: did not converge, 1 = yes", r["status"] != "criteria_met", reference=0, below=.5)
    for alpha in INCIDENCES:
        for cells in sorted({r["cells"] for r in rows}):
            pair = [r for r in rows if (r["alpha"], r["cells"], r["reynolds"]) == (alpha, cells, 6e6)]
            label = f"Coupled NLF(1)-0416, {alpha:g} degrees, Reynolds number 6 million, {cells} cells"
            check(f"{label}: lift change between placements", abs(pair[0]["lift"]-pair[1]["lift"]), below=PLACEMENT_LIMIT)
            check(f"{label}: lift", np.mean([r["lift"] for r in pair]))
            check(f"{label}: drag", np.mean([r["drag"] for r in pair]))
            check(f"{label}: part of the one-way lift lost", np.mean([lost(r) for r in pair]))
            check(f"{label}: updates, largest", max(r["updates"] for r in pair))
        if {160, 320} <= {r["cells"] for r in rows}:
            lift = {n: np.mean([r["lift"] for r in rows if (r["alpha"], r["cells"], r["reynolds"]) == (alpha, n, 6e6)])
                    for n in (160, 320)}
            check(f"Coupled NLF(1)-0416, {alpha:g} degrees, Reynolds number 6 million: lift at 320 cells less at 160",
                  lift[320]-lift[160])
        sweep = sorted((r for r in rows if (r["alpha"], r["cells"], r["placement"]) == (alpha, 160, "centered")),
                       key=lambda r: r["reynolds"])
        label = f"Coupled NLF(1)-0416, {alpha:g} degrees, 160 cells"
        for low, high in zip(sweep, sweep[1:]):
            check(f"{label}: part of the one-way lift lost at Reynolds number {high['reynolds']:g} "
                  f"over that at {low['reynolds']:g}", lost(high)/lost(low), below=1.)
        part = [lost(r) for r in sweep]
        check(f"{label}: smallest part of the one-way lift lost over the Reynolds numbers", min(part), above=0.)
        if min(part) <= 0:
            continue  # no power law to fit; the check above fails
        slope = np.polyfit(np.log([r["reynolds"] for r in sweep]), np.log(part), 1)[0]
        check(f"{label}: exponent of the Reynolds number in the part of the one-way lift lost", slope,
              reference=EXPONENT, below=EXPONENT_BAND)


def plot(rows, path):
    plt = plotting.pyplot()
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    for k, alpha in enumerate(INCIDENCES):
        color = plotting.SERIES[k]
        sweep = sorted((r for r in rows if (r["alpha"], r["cells"], r["placement"]) == (alpha, 160, "centered")),
                       key=lambda r: r["reynolds"])
        re, part = np.array([r["reynolds"] for r in sweep]), np.array([100*lost(r) for r in sweep])
        left.loglog(re, part, "o-", ms=6, color=color, label=f"{alpha:g}°, one-way cl {sweep[0]['inviscid_lift']:.2f}")
        left.loglog(re, part[0]*(re/re[0])**EXPONENT, "--", lw=1, color=color)
        for cells, mark in ((160, "o"), (320, "D")):
            for j, placement in enumerate(PLACEMENTS):
                some = [r for r in rows if (r["alpha"], r["cells"], r["placement"], r["reynolds"]) == (alpha, cells, placement, 6e6)]
                if some:
                    right.plot(cells*(1+.04*(2*j-1)), 100*lost(some[0]), mark, ms=7, color=color,
                               mfc=color if placement == "centered" else "white",
                               label=f"{alpha:g}°, {placement}" if cells == 160 else None)
    left.text(.97, .95, "dashed: Re$^{-1/5}$", transform=left.transAxes, ha="right", va="top", fontsize=9, color=plotting.MUTED)
    left.set(xlabel="Reynolds number", ylabel="Part of the one-way lift lost (%)", title="160², centered: back to one-way as the layer thins")
    left.set_yticks([10, 15, 20, 25], labels=["10", "15", "20", "25"])
    left.minorticks_off()
    right.set(xscale="log", xticks=[160, 320], xticklabels=["160²", "320²"], xlim=(120, 430), ylim=(14, 28),
              xlabel="Cells", ylabel="Part of the one-way lift lost (%)", title="Reynolds number 6 million: grid and placement")
    right.minorticks_off()
    for ax in (left, right):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8, loc="lower left" if ax is left else "center right")
    plotting.save(fig, path)


def saved(path):
    """The rows of a table written with --csv."""
    with path.open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    words = ("placement", "status")
    return [{k: v if k in words else int(v) if k in ("cells", "updates") else float(v) for k, v in r.items()} for r in rows]


def main():
    if sys.argv[1:2] == ["--plot-saved"]:
        return plot(saved(Path(sys.argv[2])), Path(sys.argv[3]))
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("solve", type=Path, help="aero-solve")
    parser.add_argument("out", type=Path, nargs="?", help="new folder for the runs; a temporary one when omitted")
    parser.add_argument("--quick", action="store_true", help="only the 160-cell runs, for CTest")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as scratch:
        rows = run(args.solve.resolve(), args.out or Path(scratch), args.quick)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows])
    if args.plot:
        plot(rows, args.plot)
    record(rows)


if __name__ == "__main__":
    main()
