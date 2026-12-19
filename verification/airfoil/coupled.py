"""Coupled runs on airfoils given by points (#27).

Five groups of runs, all with displacement feedback on the wall and along the wake:

- NACA 0012 from 0 to 5 degrees, Reynolds number 6 million, trip at x/c = 0.05, on two grid positions.
- NACA 2412 at 0, 2 and 4 degrees with the same settings: the reference for the coupled wing strips (#75).
  At 4 degrees the layer separates in the first solve, so that run starts from the one at 2 degrees, by way of 3.
  Its wake leaves along the chord line, and in a second set of runs along the bisector of the trailing edge,
  3.8 degrees below, as in the wing strips.
- NACA 0012 at 2 degrees with other panels, wakes, boxes and wall fits, one change at a time.
- The same at 2 degrees with ever shorter panels at the trailing edge, each run started from the one before.
- The Joukowski airfoil of theory chapter 8: from its map, from the same panels given as points,
  and from fewer points with the wall fit for sharp edges.

    python coupled.py aero-solve [--quick] [--csv table.csv] [--plot fig.png]
    python coupled.py --plot-saved table.csv fig.png

`--quick` keeps the 160-cell runs of the first and last groups, for CTest.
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
from aeroflow.airfoil import baseline, mapped, polygon
from aeroflow.checks import check
from aeroflow.parallel import run_all, workers

sys.path.append(str(Path(__file__).resolve().parents[1]/"joukowski"))
from attached_feedback import chain  # noqa: E402

REYNOLDS = 6e6
PLACEMENTS = ("centered", "shifted")
# What every run uses unless its group says otherwise.
NACA = dict(section="naca0012", panels=512, tail=.004, box=2.5, fit="focal_edges", start_fit="focal_nose", start_steps=4, wake_length=.5, frame=None)
CHANGES = {"as above": {}, "tail panel 0.002": dict(tail=.002), "768 panels": dict(panels=768),
           "wake 0.25 chords": dict(wake_length=.25), "wake 0.7 chords": dict(wake_length=.7),
           "box 5 chords": dict(box=5.), "8 starting solves": dict(start_steps=8),
           "wall fit focal_nose": dict(fit="focal_nose", start_fit=None)}
CAMBER = {"camber": None, "camber bisector": "trailing_edge_bisector"}
TAILS = (.006, .004, .003, .002, .0015, .001)


def naca(exe, root, label, alpha, cells, placement, start_from=None, **change):
    o = NACA | change
    across = round(cells*o["box"]/2.5)
    case = coordinates.case(coordinates.load(o["section"]), o["section"], alpha=alpha, cells=across, box=o["box"],
                            panels=o["panels"], tail=o["tail"])
    if o["frame"]:       # turned about the trailing edge, so that the wake leaves along the bisector
        nose = coordinates.load(o["section"]).wall(o["panels"], o["tail"])[1]
        case["geometry"].update(nose_index=int(nose), frame=o["frame"])
    case["freestream"]["dynamic_viscosity"] = 1/REYNOLDS
    case["solver"]["wall_velocity_fit"] = o["fit"]
    case["boundary_layer"] = dict(method="one_way_fixed_trip", trip_x_over_c=.05)
    folder = root/label.replace(" ", "-")
    folder.mkdir(parents=True)
    return chain(exe, None, folder, across, placement, 0., 45, transition_length=.01, depth=8,
                 wake_intervals=round(cells/8*o["wake_length"]/.5), wake_length=o["wake_length"], wake_decay=None,
                 surface_transport=True, case=case, start_fit=None if start_from else o["start_fit"], start_steps=o["start_steps"],
                 start_from=start_from)


def spaced(geometry, count, tail):
    """The mapped contour with panels that get no shorter than `tail` of each side near the cusp."""
    fine = np.linspace(0, math.pi, 100001)
    wall = np.array([mapped(t, geometry) for t in fine])
    arc = np.r_[0, np.cumsum(abs(np.diff(wall)))]
    arc /= arc[-1]
    at = np.interp(np.linspace(0, math.pi, count//2+1), fine, arc)
    first = 1+int(np.argmax(np.diff(at) >= tail))
    at = np.r_[np.linspace(0, at[first], 1+round(at[first]/tail)), at[first+1:]]
    upper = [mapped(t, geometry) for t in np.interp(at, arc, fine)]
    return np.array([*upper, *np.conj(upper[1:-1])[::-1]]), len(at)-1


def joukowski(exe, root, label, cells, placement, wall):
    """The 1 degree case of chapter 8 from its map, or with its wall given as points."""
    case = baseline()
    case["domain"]["farfield"] = "free_air"
    fit = "focal_edges" if wall == "fewer points" else "focal_nose"
    if wall != "map":
        shape = case["geometry"]
        if wall == "same points":
            contour, nose = np.array(polygon(case)[:-1]), shape["panels"]//2
        else:
            contour, nose = spaced(shape, 512, .004)
        points = [[float(p.real), float(p.imag)] for p in contour]
        points[0][1] = points[nose][1] = 0.
        case["geometry"] = dict(kind="airfoil_points", center=shape["center"], wall_tag="airfoil", points=points)
    folder = root/label.replace(" ", "-")
    folder.mkdir(parents=True)
    return chain(exe, None, folder, cells, placement, 0., 45, transition_length=.01, depth=16, wake_intervals=cells//10,
                 wake_length=.5, wake_decay=None, surface_transport=True, wall_fit=fit, case=case)


def inviscid(exe, folder, case):
    """The lift of a case without layers or displacement."""
    path = folder.with_suffix(".json")
    path.write_text(json.dumps(case), encoding="utf-8")
    subprocess.run([exe, "--case", path, "--out", folder], check=True, capture_output=True)
    return json.loads((folder/"result.json").read_text(encoding="utf-8"))["coefficients"]["lift"]


def run(exe, root, quick):
    jobs = [("incidence", f"{alpha:g} degrees", cells, p, naca, (alpha,), {})
            for cells in ((160,) if quick else (160, 320)) for alpha in ((0., 2., 4.) if quick else (0., 1., 2., 3., 4., 5.))
            for p in PLACEMENTS if cells == 320 or alpha < 5]
    if not quick:
        for group, frame in CAMBER.items():
            jobs += [(group, name, 320, p, naca, (alpha,), dict(section="naca2412", frame=frame))
                     for alpha, name in ((0., "0 degrees"), (2., "")) for p in PLACEMENTS]
        jobs += [("tail", "", cells, "centered", naca, (2.,), {}) for cells in (320, 160)]
        jobs += [("change", name, 160, p, naca, (2.,), change) for name, change in CHANGES.items() for p in PLACEMENTS]
    jobs += [("joukowski", wall, cells, p, joukowski, (), dict(wall=wall))
             for cells in ((160,) if quick else (320,)) for wall in ("map", "same points", "fewer points") for p in PLACEMENTS]

    def one(job):
        group, name, cells, placement, solve, first, options = job
        if group == "tail":
            rows, last = [], None
            for tail in TAILS:
                rows += one(("shorter tail", f"{tail:g}", cells, placement, naca, first, dict(tail=tail, start_from=last)))
                if rows[-1]["status"] != "criteria_met":
                    break
                last, = (root/f"shorter-tail-{tail:g}-{cells}-{placement}").iterdir()
                # Only the first run starts without the layer's displacement.
                rows[-1].update(inviscid_lift=rows[0]["inviscid_lift"], one_way_drag=rows[0]["one_way_drag"])
            return rows
        if group in CAMBER and not name:
            rows, last = [], None
            for alpha in (2., 3., 4.):
                rows += one((group, f"{alpha:g} degrees", cells, placement, naca, (alpha,), options | dict(start_from=last)))
                if rows[-1]["status"] != "criteria_met":
                    break
                folder = root/f"{group}-{alpha:g}-degrees-{cells}-{placement}".replace(" ", "-")
                last, = folder.iterdir()
                if alpha > 2:      # started with displacement: the inviscid lift needs its own solve
                    case = json.loads((last/"step-00.json").read_text(encoding="utf-8"))
                    del case["boundary_layer"], case["wall_normal_speed"], case["wake"]["displacement"]
                    case["solver"]["wall_velocity_fit"] = NACA["start_fit"]   # as in the other rows' first solve
                    flow = inviscid(exe, folder.with_name(folder.name+"-inviscid"), case)
                    rows[-1].update(inviscid_lift=flow, one_way_drag=math.nan)
            return rows
        label = f"{group}-{name}-{cells}-{placement}"
        report = (naca(exe, root, label, *first, cells, placement, **options) if solve is naca
                  else joukowski(exe, root, label, cells, placement, **options))
        history = report["history"]
        start, end = (history[0], history[-1]) if history else ({}, {})
        print(f"{label}: {report['message']}, lift {start.get('lift', math.nan):.5f} -> {end.get('lift', math.nan):.5f}", flush=True)
        return [dict(group=group, name=name, cells=cells, placement=placement, status=report["status"],
                    updates=max(len(history)-1, 0), inviscid_lift=start.get("lift", math.nan), lift=end.get("lift", math.nan),
                    one_way_drag=start.get("drag", math.nan), drag=end.get("drag", math.nan), residual=end.get("raw_peak", math.nan))]

    # A shorter-tail job is a chain of runs; the finer grids cost more.
    with ThreadPoolExecutor(workers(len(jobs))) as pool:
        return [row for rows in run_all(pool, one, jobs, cost=lambda job: job[2]**2*(1 if job[1] else len(TAILS)))
                for row in rows]


def record(rows):
    for r in rows:
        if r["group"] in ("incidence", *CAMBER, "joukowski") and r["status"] != "criteria_met":
            raise AssertionError(f"{r['group']} {r['name']} {r['cells']} {r['placement']}: {r['status']}")
    for group, name, cells in dict.fromkeys((r["group"], r["name"], r["cells"]) for r in rows):
        pair = [r for r in rows if (r["group"], r["name"], r["cells"]) == (group, name, cells)]
        label = {"incidence": "Coupled NACA 0012, ", "camber": "Coupled NACA 2412, ",
                 "camber bisector": "Coupled NACA 2412, wake along the bisector, ", "change": "Coupled NACA 0012, 2 degrees, ",
                 "shorter tail": "Coupled NACA 0012, 2 degrees, started from a longer tail panel, tail panel ",
                 "joukowski": "Coupled Joukowski airfoil, 1 degree, from its "}[group]+f"{name}, {cells} cells"
        if any(r["status"] != "criteria_met" for r in pair):
            check(f"{label}: runs that did not converge", sum(r["status"] != "criteria_met" for r in pair))
            continue
        lift, drag = [r["lift"] for r in pair], [r["drag"] for r in pair]
        if len(pair) == 2:
            check(f"{label}: lift change between placements", abs(lift[0]-lift[1]), **({} if group == "change" else dict(below=.003)))
        if group in ("change", "shorter tail"):
            check(f"{label}: lift", np.mean(lift))
        check(f"{label}: drag", np.mean(drag))
        check(f"{label}: updates, largest", max(r["updates"] for r in pair))
        if np.mean(lift) > .05:
            check(f"{label}: part of the inviscid lift lost", 1-np.mean(lift)/np.mean([r["inviscid_lift"] for r in pair]))
    for cells in sorted({r["cells"] for r in rows if r["group"] == "joukowski"}):
        for placement in PLACEMENTS:
            here = {r["name"]: r for r in rows if (r["group"], r["cells"], r["placement"]) == ("joukowski", cells, placement)}
            for name in ("same points", "fewer points"):
                # On 160 cells the uncoupled lifts already differ by up to 1.5%: the two edges have their own Kutta fits.
                for key, limit in (("lift", .02 if cells < 320 else .01), ("drag", .002)):
                    check(f"Coupled Joukowski airfoil, {cells} cells, {placement}: {key} from {name} / from the map - 1",
                          here[name][key]/here["map"][key]-1, below=limit)


def plot(rows, path):
    plt = plotting.pyplot()
    fig, ((lost, drag), (changes, tails)) = plt.subplots(2, 2, figsize=(11, 8.4), layout="constrained")
    marks = {"centered": "o", "shifted": "D"}
    colors = {160: plotting.ORANGE, 320: plotting.BLUE}
    for cells, color in colors.items():
        for placement, mark in marks.items():
            some = [r for r in rows if (r["group"], r["cells"], r["placement"]) == ("incidence", cells, placement)]
            alpha = np.array([float(r["name"].split()[0]) for r in some])
            lift, inviscid = (np.array([r[k] for r in some]) for k in ("lift", "inviscid_lift"))
            style = dict(marker=mark, ms=5, lw=1.2, color=color, mfc=color if placement == "centered" else "white")
            up = alpha > 0
            lost.plot(alpha[up], 100*(1-lift/inviscid)[up], label=f"{cells}², {placement}", **style)
            drag.plot(alpha, [1e4*r["drag"] for r in some], **style)
    lost.set(xlabel="Incidence (degrees)", ylabel="Part of the inviscid lift lost (%)", title="Lift lost to the layer", ylim=(0, 8), xticks=range(1, 6))
    drag.set(xlabel="Incidence (degrees)", ylabel="Wake drag coefficient × 10⁴", title="Drag")
    lost.legend(frameon=False, fontsize=8, loc="lower right")
    names = list(CHANGES)
    for k, name in enumerate(names):
        for placement, mark in marks.items():
            r = next(r for r in rows if (r["group"], r["name"], r["placement"]) == ("change", name, placement))
            if r["status"] == "criteria_met":
                changes.plot(100*(1-r["lift"]/r["inviscid_lift"]), k, mark, ms=6, color=plotting.ORANGE,
                             mfc=plotting.ORANGE if placement == "centered" else "white")
            elif placement == "centered":
                changes.text(.15, k, "stops", va="center", fontsize=9, color=plotting.ORANGE)
    changes.set(yticks=range(len(names)), yticklabels=names, xlabel="Part of the inviscid lift lost (%)",
                title="2°, 160²: one change at a time", xlim=(0, 8))
    changes.invert_yaxis()
    for cells, color in colors.items():
        some = [r for r in rows if r["group"] == "shorter tail" and r["cells"] == cells and r["status"] == "criteria_met"]
        tails.semilogx([float(r["name"]) for r in some], [100*(1-r["lift"]/r["inviscid_lift"]) for r in some],
                       "o-", ms=5, lw=1.2, color=color, label=f"{cells}², centered")
    tails.axvline(NACA["tail"], color=plotting.MUTED, lw=1, ls="--")
    tails.text(NACA["tail"]*1.03, .4, "other panels", fontsize=8, color=plotting.MUTED)
    tails.set(xlabel="Length of the panels at the trailing edge / length of a side", ylabel="Part of the inviscid lift lost (%)",
              title="2°: shorter panels at the edge", ylim=(0, 9), xticks=TAILS, xticklabels=[f"{t:g}" for t in TAILS])
    tails.minorticks_off()
    tails.legend(frameon=False, fontsize=8, loc="lower left")
    for ax in (lost, drag, changes, tails):
        ax.grid(True)
    plotting.save(fig, path)


def saved(path):
    """The rows of a table written with --csv."""
    with path.open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    words = ("group", "name", "placement", "status")
    return [{k: v if k in words else int(v) if k in ("cells", "updates") else float(v) for k, v in r.items()} for r in rows]


def main():
    if sys.argv[1:2] == ["--plot-saved"]:
        return plot(saved(Path(sys.argv[2])), Path(sys.argv[3]))
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("solve", type=Path, help="aero-solve")
    parser.add_argument("out", type=Path, nargs="?", help="new folder for the runs; a temporary one when omitted")
    parser.add_argument("--quick", action="store_true", help="only the 160-cell runs that CTest needs")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path, help="needs the full study")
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
