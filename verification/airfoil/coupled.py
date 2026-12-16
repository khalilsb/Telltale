"""Coupled runs on airfoils given by points (#27).

Three groups of runs, all with displacement feedback on the wall and along the wake:

- NACA 0012 from 0 to 5 degrees, Reynolds number 6 million, trip at x/c = 0.05, on two grid positions.
- The same at 2 degrees with other panels, wakes, boxes and wall fits, one change at a time.
- The Joukowski airfoil of theory chapter 8, from its map and from its points.

    python coupled.py aero-solve [--quick] [--csv table.csv]

`--quick` keeps the 160-cell runs of the first and last group, for CTest.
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
from aeroflow import coordinates
from aeroflow.airfoil import baseline, polygon
from aeroflow.checks import check

sys.path.append(str(Path(__file__).resolve().parents[1]/"joukowski"))
from attached_feedback import chain  # noqa: E402

REYNOLDS = 6e6
PLACEMENTS = ("centered", "shifted")
# What every run uses unless its group says otherwise.
NACA = dict(panels=512, tail=.004, box=2.5, fit="focal_edges", start_fit="focal_nose", start_steps=4, wake_length=.5)
CHANGES = {"as above": {}, "tail panel 0.002": dict(tail=.002), "tail panel 0.001": dict(tail=.001),
           "tail panel 0.006": dict(tail=.006), "768 panels": dict(panels=768, tail=.003),
           "wake 0.25 chords": dict(wake_length=.25), "wake 1 chord": dict(wake_length=1.),
           "box 5 chords": dict(box=5.), "8 starting solves": dict(start_steps=8),
           "wall fit focal_nose": dict(fit="focal_nose", start_fit=None)}


def naca(exe, root, label, alpha, cells, placement, **change):
    o = NACA | change
    across = round(cells*o["box"]/2.5)
    case = coordinates.case(coordinates.load("naca0012"), "naca0012", alpha=alpha, cells=across, box=o["box"],
                            panels=o["panels"], tail=o["tail"])
    case["freestream"]["dynamic_viscosity"] = 1/REYNOLDS
    case["solver"]["wall_velocity_fit"] = o["fit"]
    case["boundary_layer"] = dict(method="one_way_fixed_trip", trip_x_over_c=.05)
    folder = root/label.replace(" ", "-")
    folder.mkdir(parents=True)
    return chain(exe, None, folder, across, placement, 0., 45, transition_length=.01, depth=8,
                 wake_intervals=round(cells/8*o["wake_length"]/.5), wake_length=o["wake_length"], wake_decay=None,
                 surface_transport=True, case=case, start_fit=o["start_fit"], start_steps=o["start_steps"])


def joukowski(exe, root, label, cells, placement, points):
    """The 1 degree case of chapter 8, from the map or from the same contour as points."""
    case = baseline()
    fit = "focal_nose"
    case["domain"]["farfield"] = "free_air"
    if points:
        fit = "focal_edges"
        wall = np.array(polygon(case)[:-1])
        case["geometry"] = dict(kind="airfoil_points", center=case["geometry"]["center"], wall_tag="airfoil",
                                points=[[float(p.real), float(p.imag)] for p in wall])
        case["geometry"]["points"][0][1] = case["geometry"]["points"][len(wall)//2][1] = 0.
    folder = root/label.replace(" ", "-")
    folder.mkdir(parents=True)
    return chain(exe, None, folder, cells, placement, 0., 45, transition_length=.01, depth=16, wake_intervals=cells//10,
                 wake_length=.5, wake_decay=None, surface_transport=True, wall_fit=fit, case=case)


def run(exe, root, quick):
    jobs = [("incidence", f"{alpha:g} degrees", cells, p, naca, (alpha,), {})
            for cells in ((160,) if quick else (160, 320)) for alpha in ((0., 2., 4.) if quick else (0., 1., 2., 3., 4., 5.))
            for p in PLACEMENTS if cells == 320 or alpha < 5]
    if not quick:
        jobs += [("change", name, 160, p, naca, (2.,), change) for name, change in CHANGES.items() for p in PLACEMENTS]
    jobs += [("joukowski", "points" if points else "map", cells, p, joukowski, (), dict(points=points))
             for cells in ((160,) if quick else (320,)) for points in (False, True) for p in PLACEMENTS]

    def one(job):
        group, name, cells, placement, solve, first, options = job
        label = f"{group}-{name}-{cells}-{placement}"
        report = (naca(exe, root, label, *first, cells, placement, **options) if solve is naca
                  else joukowski(exe, root, label, cells, placement, **options))
        history = report["history"]
        start, end = (history[0], history[-1]) if history else ({}, {})
        print(f"{label}: {report['message']}, lift {start.get('lift', math.nan):.5f} -> {end.get('lift', math.nan):.5f}", flush=True)
        return dict(group=group, name=name, cells=cells, placement=placement, status=report["status"],
                    updates=max(len(history)-1, 0), inviscid_lift=start.get("lift", math.nan), lift=end.get("lift", math.nan),
                    one_way_drag=start.get("drag", math.nan), drag=end.get("drag", math.nan), residual=end.get("raw_peak", math.nan))

    with ThreadPoolExecutor(4) as pool:
        return list(pool.map(one, jobs))


def record(rows):
    for r in rows:
        if r["group"] != "change" and r["status"] != "criteria_met":
            raise AssertionError(f"{r['group']} {r['name']} {r['cells']} {r['placement']}: {r['status']}")
    for group, name, cells in dict.fromkeys((r["group"], r["name"], r["cells"]) for r in rows):
        pair = [r for r in rows if (r["group"], r["name"], r["cells"]) == (group, name, cells)]
        label = {"incidence": "Coupled NACA 0012, ", "change": "Coupled NACA 0012, 2 degrees, ", "joukowski": "Coupled Joukowski airfoil, 1 degree, from its "}[group]+f"{name}, {cells} cells"
        if any(r["status"] != "criteria_met" for r in pair):
            check(f"{label}: runs that did not converge", sum(r["status"] != "criteria_met" for r in pair))
            continue
        lift, drag = [r["lift"] for r in pair], [r["drag"] for r in pair]
        limits = {} if group == "change" else dict(below=.003)
        check(f"{label}: lift change between placements", abs(lift[0]-lift[1]), **limits)
        if group == "change":
            check(f"{label}: lift", np.mean(lift))
        check(f"{label}: drag", np.mean(drag))
        check(f"{label}: updates, largest", max(r["updates"] for r in pair))
        if np.mean(lift) > .05:
            check(f"{label}: part of the inviscid lift lost", 1-np.mean(lift)/np.mean([r["inviscid_lift"] for r in pair]))
    for cells in sorted({r["cells"] for r in rows if r["group"] == "joukowski"}):
        for placement in PLACEMENTS:
            here = {r["name"]: r for r in rows if (r["group"], r["cells"], r["placement"]) == ("joukowski", cells, placement)}
            for key, limit in (("lift", .01), ("drag", .002)):
                check(f"Coupled Joukowski airfoil, {cells} cells, {placement}: {key} from points / from the map - 1",
                      here["points"][key]/here["map"][key]-1, below=limit)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("solve", type=Path, help="aero-solve")
    parser.add_argument("out", type=Path, nargs="?", help="new folder for the runs; a temporary one when omitted")
    parser.add_argument("--quick", action="store_true", help="only the 160-cell runs that CTest needs")
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as scratch:
        rows = run(args.solve.resolve(), args.out or Path(scratch), args.quick)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows])
    record(rows)


if __name__ == "__main__":
    main()
