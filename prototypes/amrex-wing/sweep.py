"""Run the wings with sweep, twist and dihedral, score them against the limits, and store the results.

python sweep.py EXE [--jobs 8] [--reference] [--missing]

EXE is the MPI build of README.md. `--jobs` is the number of processes at once. With 8 the cases run one after another, which is the
fastest on a laptop that does other work. `--reference` also solves the 3D panel method again (over an hour, 6 GB) and writes
sweep-reference.csv. The limits are in verification/wing/cut-cell-wing-sweep-limits.md. Not part of `aero verify`.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path

import numpy as np

from measure import AREA, HERE, Processors, solve
from aeroflow.panel import Panels
from aeroflow.thick_panel import lift_coefficient, lofted_wing, rectangular_wing
from thickness import ALPHA, ASPECT, GRIDS, STATIONS, THICKNESS, at_stations, points

WINGS = {"swept": dict(sweep=20.), "twisted": dict(twist=-4.), "all three": dict(sweep=20., twist=-4., dihedral=5.)}
CELLS = (32, 64, 128)
LONG = 200.                                                  # aspect ratio of the wing that stands for an endless one
# name: processes, settings
CASES = {f"{wing} {n}": (p, dict(cells=n, **angles)) for n, p in ((128, 8), (64, 6), (32, 4)) for wing, angles in WINGS.items()}
CASES |= {
    "twisted, grid turned by 2 degrees": (6, dict(cells=64, turn=2, **WINGS["twisted"])),
    "all three, grid turned by 2 degrees": (6, dict(cells=64, turn=2, **WINGS["all three"])),
    "swept, leading edge elsewhere in its cell": (6, dict(cells=64, offset=.2, **WINGS["swept"])),
    "all three, leading edge elsewhere in its cell": (6, dict(cells=64, offset=.2, **WINGS["all three"])),
    "all three, two more passes": (6, dict(cells=64, extra=2, **WINGS["all three"])),
    **{f"{wing}, sheet pieces of a quarter chord at most": (6, dict(cells=64, most=.25, **angles)) for wing, angles in WINGS.items()},   # added after the first run
    **{f"{wing}, short pieces at the root {n}": (p, dict(cells=n, first=.0625, **angles)) for n, p in ((128, 8), (64, 6)) for wing, angles in WINGS.items()},   # the second setting
    **{f"{wing}, short pieces at the root, {name}": (6, dict(cells=64, first=.0625, **extra, **WINGS[wing])) for wing, name, extra in (
        ("twisted", "grid turned by 2 degrees", dict(turn=2)), ("all three", "grid turned by 2 degrees", dict(turn=2)),
        ("swept", "leading edge elsewhere in its cell", dict(offset=.2)), ("all three", "leading edge elsewhere in its cell", dict(offset=.2)),
        ("all three", "two more passes", dict(extra=2)))},
    **{f"all three, sheet pieces of 1/{n} chord at most": (6, dict(cells=64, most=1/n, **WINGS["all three"])) for n in (8, 16)},
    "dihedral of 30 degrees 32": (4, dict(cells=32, dihedral=30)),
    "dihedral 64": (6, dict(cells=64, dihedral=5)),
    "straight 64": (6, dict(cells=64)),
    "dipoles, straight": (4, dict(cells=64, dipoles=1)),
    "dipoles, all three": (4, dict(cells=64, dipoles=1, **WINGS["all three"])),
    "dipoles, all three, no cross terms": (4, dict(cells=64, dipoles=1, passes=1, **WINGS["all three"])),
}


def limit_of(a, b, c):
    """The limit of three grids, each twice as fine as the one before, with an error of a h + b h^2."""
    return (8*c-6*b+a)/3


def endless(sweep, dihedral):
    """Circulation / (U chord) of an endless wing: only the stream across its edge counts. One of the two angles is 0."""
    s, d, a = (math.radians(v) for v in (sweep, dihedral, ALPHA))
    along, up = math.cos(a)*math.cos(s), math.sin(a)*math.cos(d)
    section = Panels(points(THICKNESS*math.cos(d)/math.cos(s), half=400))
    return section.solve(math.degrees(math.atan2(up, along)))[1]*math.hypot(along, up)*math.cos(s)


def write_reference():
    """Nine grids, finer along the chord and along the span, their limit both ways, and one more grid along the span as a check."""
    rows, counts = [], (24, 48, 96)
    names = [f"{c}x{s}" for c in counts for s in counts]
    for wing, angles in {**WINGS, "straight": {}}.items():
        def values(c, s):
            y, edge, g = lofted_wing(ASPECT, THICKNESS, ALPHA, c, s, wake_angle=0., root=True, **angles)
            print(f"{wing}, {c} x {s}: lift {lift_coefficient(edge, g):.6f}", flush=True)
            return np.r_[lift_coefficient(edge, g), at_stations(y, g, ASPECT/2)]
        grid = [[values(c, s) for s in counts] for c in counts]
        limit = limit_of(*(limit_of(*line) for line in grid))
        shorter = 2*(2*grid[2][2]-grid[2][1])-(2*grid[1][2]-grid[1][1])             # the two finest grids each way, error a h
        a, b, c = grid[1]
        predicted = (a-7*b+14*c)/8                      # the parabola through h, h/2, h/4 at h/8
        columns = [*(v for line in grid for v in line), limit, shorter, predicted, values(48, 192)]
        rows += [[wing, name, *line] for name, line in zip(["lift", *(f"{s:g}" for s in STATIONS)], np.array(columns).T)]
    for sweep, dihedral in ((0., 0.), (20., 0.), (0., 15.)):
        found = []
        for c in counts:
            y, _, g = lofted_wing(LONG, THICKNESS, ALPHA, c, 24, sweep=sweep, dihedral=dihedral, wake_angle=0.)
            found.append(g[np.argmin(abs(y-.45*LONG/2))]/endless(sweep, dihedral)-1)
        rows.append([f"aspect ratio {LONG:g}, sweep {sweep:g}, dihedral {dihedral:g}", "load / endless wing - 1",
                     *(v for f in found for v in (f, "", "")), limit_of(*found), "", "", ""])
    old, new = rectangular_wing(ASPECT, THICKNESS, ALPHA, 20, 10)[2], lofted_wing(ASPECT, THICKNESS, ALPHA, 20, 10)[2]
    rows.append(["straight", "largest change against rectangular_wing", *[""]*9, np.abs(new/old-1).max(), "", "", ""])
    with (HERE/"sweep-reference.csv").open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["wing", "quantity", *names, "limit", "limit of two grids", "48x192 predicted", "48x192"])
        out.writerows([*row[:2], *(v if isinstance(v, str) else f"{v:.8g}" for v in row[2:])] for row in rows)


def read_reference():
    """Every quantity's row."""
    with (HERE/"sweep-reference.csv").open(encoding="utf-8") as stream:
        return {(r["wing"], r["quantity"]): {k: float(v) for k, v in r.items() if k not in ("wing", "quantity") and v} for r in csv.DictReader(stream)}


def volume(twist):
    """Of the half wing: the section's area times the square of its chord, which is a hair below 1 between root and tip."""
    f = (np.arange(1000)+.5)/1000
    return AREA*ASPECT/2*float(np.mean(1-2*f*(1-f)*(1-math.cos(math.radians(twist)))))


def largest(values):
    return values[np.abs(values).argmax()]


def score(found):
    """Rows of (quantity, value, limit or None, uncertainty of the reference)."""
    reference, rows, at = read_reference(), [], np.array(STATIONS)
    inboard = at <= .9

    def add(name, value, limit=None, doubt=0.):
        rows.append((name, value, limit, doubt))
    add("reference, straight wing: largest change against the earlier function", reference["straight", "largest change against rectangular_wing"]["limit"], .001)
    for sweep, dihedral in ((0, 0), (20, 0), (0, 15)):
        r = reference[f"aspect ratio {LONG:g}, sweep {sweep}, dihedral {dihedral}", "load / endless wing - 1"]
        add(f"reference, aspect ratio {LONG:g}, sweep {sweep}, dihedral {dihedral}: load / endless wing - 1", r["limit"], .01 if sweep else None)
        add(f"reference, aspect ratio {LONG:g}, sweep {sweep}, dihedral {dihedral}: the same on its finest grid", r["96x24"])

    def compare(r, wing, column="limit"):
        """Error of the lift, and of the load at the stations over its peak."""
        load = np.array([reference[wing, f"{s:g}"][column] for s in STATIONS])
        return r["cl_circulation"]/reference[wing, "lift"][column]-1, (at_stations(r["y"], r["circulation"], ASPECT/2)-load)/load.max()
    straight = json.loads((HERE/"results.json").read_text(encoding="utf-8"))["wing 128"]["runs"][0]
    lift, off = compare(straight, "straight")
    add("straight wing of step 1, 128 cells: lift / this reference - 1", lift)
    add("straight wing of step 1, 128 cells: load inboard of 90% - this reference, over the peak, largest", largest(off[inboard]))
    for wing, angles in WINGS.items():
        lifts = reference[wing, "lift"]
        loads = {k: np.array([reference[wing, f"{s:g}"][k] for s in STATIONS]) for k in lifts}
        peak = loads["limit"].max()
        add(f"{wing}, reference: lift, predicted for the grid 48 x 192 / found - 1", lifts["48x192 predicted"]/lifts["48x192"]-1, .002)
        add(f"{wing}, reference: load inboard of 90%, predicted - found, over the peak, largest", largest((loads["48x192 predicted"]-loads["48x192"])[inboard])/peak, .003)
        add(f"{wing}, reference: lift, limit of two grids / of three - 1", lifts["limit of two grids"]/lifts["limit"]-1)
        add(f"{wing}, reference: load inboard of 90%, limit of two grids - of three, over the peak, largest", largest((loads["limit of two grids"]-loads["limit"])[inboard])/peak)
        for name, (middle, fine) in (("along the chord", ("48x96", "96x96")), ("along the span", ("96x48", "96x96"))):
            add(f"{wing}, reference: lift, middle / fine grid {name} - 1", lifts[middle]/lifts[fine]-1, .005)
            add(f"{wing}, reference: load inboard of 90%, middle - fine grid {name}, over the peak, largest", largest((loads[middle]-loads[fine])[inboard])/peak, .005)
        doubt = {"lift": max(abs(lifts["limit of two grids"]/lifts["limit"]-1), abs(lifts["48x192 predicted"]/lifts["48x192"]-1)),
                 "load": max(np.abs((loads[p]-loads[q])[inboard]).max()/peak for p, q in (("limit of two grids", "limit"), ("48x192 predicted", "48x192")))}
        add(f"{wing}, reference: its uncertainty, lift", doubt["lift"])
        add(f"{wing}, reference: its uncertainty, load inboard of 90%, over the peak", doubt["load"])
        for case, cells in ((wing, CELLS), (f"{wing}, short pieces at the root", CELLS[1:])):
            for n in cells:
                r, top = found[f"{case} {n}"]["runs"][0], n == CELLS[-1]
                lift, off = compare(r, wing)
                add(f"{case}, {n} cells: lift / reference - 1", lift, .005 if top else None, doubt["lift"])
                add(f"{case}, {n} cells: load inboard of 90% - reference, over the peak, largest", largest(off[inboard]), .01 if top else None, doubt["load"])
                add(f"{case}, {n} cells: load at the root - reference, over the peak", off[0])
                add(f"{case}, {n} cells: load from 10% to 90% - reference, over the peak, largest", largest(off[inboard][1:]))
                add(f"{case}, {n} cells: load at 95% and 98% - reference, over the peak, largest", largest(off[~inboard]))
                add(f"{case}, {n} cells: lift from the pressure / from the circulation - 1", r["cl_pressure"]/r["cl_circulation"]-1, .02 if top else None)
                add(f"{case}, {n} cells: drag coefficient from the pressure", r["cd_pressure"])
                add(f"{case}, {n} cells: flow around the edge left after the Kutta condition", r["edge_left"])
            last, before = (found[f"{case} {n}"]["runs"][0]["cl_circulation"] for n in (128, 64))
            add(f"{case}: change of lift from 64 to 128 cells", last/before-1, .005)
            for column in ("limit of two grids", "96x96"):
                lift, off = compare(found[f"{case} 128"]["runs"][0], wing, column)
                add(f"{case}, 128 cells: lift / the reference's {column} - 1", lift)
                add(f"{case}, 128 cells: load inboard of 90% - the reference's {column}, over the peak, largest", largest(off[inboard]))
        add(f"{wing}, 128 cells: volume / exact - 1", found[f"{wing} 128"]["solid"]/volume(angles.get("twist", 0))-1, .005)

    def lift_of(name):
        return found[name]["runs"][0]["cl_circulation"]
    for name in CASES:
        if ", " in name and not name.startswith("dipoles") and not name[-3:].strip().isdigit():
            pieces = "sheet pieces" in name
            add(f"{name}: change of lift at 64 cells", lift_of(name)/lift_of(name.rsplit(", ", 1)[0]+" 64")-1, None if pieces else .002)
            if pieces:
                off = compare(found[name]["runs"][0], name.split(", ")[0])[1]
                add(f"{name}, 64 cells: load at the root - reference, over the peak", off[0])
                add(f"{name}, 64 cells: load inboard of 90% - reference, over the peak, largest", largest(off[inboard]))
    step1 = json.loads((HERE/"results.json").read_text(encoding="utf-8"))["wing 64"]["runs"][0]["cl_circulation"]
    add("straight wing, 64 cells: change of lift since step 1", lift_of("straight 64")/step1-1, .0005)
    add("dihedral of 5 degrees, 64 cells: lift from the pressure / from the circulation - 1", found["dihedral 64"]["runs"][0]["cl_pressure"]/lift_of("dihedral 64")-1)
    straight, slanted, bare = (found[f"dipoles, {n}"]["dipole_error"] for n in ("straight", "all three", "all three, no cross terms"))
    add("dipoles, 64 cells: error of the potential, straight grid", straight)
    add("dipoles, 64 cells: error of the potential, slanted grid", slanted)
    add("dipoles, 64 cells: error of the potential, slanted grid without cross terms", bare)
    add("dipoles, 64 cells: error on the slanted grid / on the straight one", slanted/straight, 1.5)
    wings = [f for f in found.values() if f["runs"]]
    for name in ("straight", "all three"):
        add(f"dipoles, 64 cells: speed left on the wall, {name}, exactly 0", found[f"dipoles, {name}"]["wall_error"])
    add("dipoles, 64 cells: largest mass imbalance of a cell", max(found[f"dipoles, {n}"]["imbalance"] for n in ("straight", "all three")))
    add("largest change of the potential in the last pass, all wings", max(f["change"] for f in wings), 1e-6)
    add("largest mass imbalance of a cell, all wings", max(f["imbalance"] for f in wings), 1e-8)
    add("largest residual of a solve over its largest source, all wings", max(f["residual"] for f in wings))
    add("most passes of the cross terms, dihedral up to 5 degrees", max(f["passes"] for n, f in found.items() if f["runs"] and "30" not in n))
    add("dihedral of 30 degrees, 32 cells: passes of the cross terms", found["dihedral of 30 degrees 32"]["passes"])
    add("pieces of wall fitted by a plane, all wings", sum(f["plane_fits"] for f in wings))
    add("pieces of wall without a fit of the speed, all wings", sum(f["failed_fits"] for f in wings))
    return rows


def write_scores(found):
    with (HERE/"sweep-results.csv").open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["quantity", "value", "limit", "result"])
        for name, value, limit, doubt in score(found):
            result = "" if limit is None else "met" if abs(value)+doubt <= limit else "not met" if abs(value)-doubt > limit else "not decided"
            out.writerow([name, f"{value:.6g}", "" if limit is None else f"{limit:g}", result])
            print(f"{result:11s} {value:+.3e}  {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--reference", action="store_true")
    parser.add_argument("--missing", action="store_true", help="run only the cases that sweep-results.json does not have")
    args = parser.parse_args()
    if args.reference:
        write_reference()
    exe, room = args.exe.resolve(), Processors(args.jobs)

    def job(name):
        processes, settings = CASES[name]
        got = room.run(processes, lambda: solve(exe, processes, settings))
        print(f"{name}: {got['solve_seconds']:.0f} s", flush=True)
        return name, got
    stored = json.loads((HERE/"sweep-results.json").read_text(encoding="utf-8")) if args.missing else {}
    with ThreadPoolExecutor(len(CASES)) as pool:
        found = stored | dict(pool.map(job, [name for name in CASES if name not in stored]))
    found = {name: found[name] for name in CASES}
    (HERE/"sweep-results.json").write_text(json.dumps(found, separators=(",", ":"))+"\n", encoding="utf-8", newline="\n")
    write_scores(found)


if __name__ == "__main__":
    main()
