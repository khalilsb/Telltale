"""The flow around the turboprop-like wing: planes and streamlines, checked against the limits and stored.

python flow.py EXE [--processes 8] [--out FOLDER] [--saved]

EXE is the MPI build of README.md. The wing comes from its surface mesh, as in surface.py. The limits are in
verification/wing/cut-cell-wing-field-limits.md. `--saved` does not run
a case again whose output FOLDER already has. Writes flow-results.csv, and flow-planes.csv and flow-lines.csv for the figure. Not part of `aero verify`.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline

from measure import HERE, solve
from surface import SHEET, make
from aeroflow.surface_mesh import apart, prepare, section, write_wing

ACROSS = (.25, .5, .75, .9)                                  # planes across the span, over the semispan
BEHIND = (.1, 1.)                                            # planes across the stream, chords behind the root's trailing edge
SPACING, WIDE = .02, .04                                     # of the points in the two kinds of planes
LOOP, PIECE = .25, .005                                      # the rectangle's distance from the section, and its pieces
DRAWN = .5                                                   # the plane across the span kept for the figure
UNTIL = 5.


def places(wing, mesh):
    """Points as a list of (name, array), and the section of the wing in each plane across the span."""
    out, curves = [], {}
    for part in ACROSS:
        y = part*wing.tip
        curve = curves[part] = section(mesh, y)
        nose, tail = curve[:, 0].min(), curve[:, 0].max()
        x = np.arange(nose-.5, tail+1, SPACING)
        z = curve[0, 1]+np.arange(-.5+SPACING/2, .5, SPACING)
        gx, gz = np.meshgrid(x, z, indexing="ij")
        out.append((f"span {part:g}", np.column_stack([gx.ravel(), np.full(gx.size, y), gz.ravel()])))
        low, high = curve.min(axis=0)-LOOP, curve.max(axis=0)+LOOP
        corners = np.array([[low[0], low[1]], [low[0], high[1]], [high[0], high[1]], [high[0], low[1]], [low[0], low[1]]])   # up, back, down, forward
        steps = []
        for a, b in zip(corners[:-1], corners[1:]):
            n = math.ceil(np.linalg.norm(b-a)/PIECE)
            steps.append(np.column_stack([a+(b-a)*((np.arange(n)+.5)/n)[:, None], np.tile((b-a)/n, (n, 1))]))
        steps = np.concatenate(steps)
        out.append((f"loop {part:g}", np.column_stack([steps[:, 0], np.full(len(steps), y), steps[:, 1]]), steps[:, 2:]))
    for back in BEHIND:
        gy, gz = np.meshgrid(np.arange(WIDE/2, 1.35*wing.tip, WIDE), np.arange(-1+WIDE/2, 1.2, WIDE), indexing="ij")
        out.append((f"behind {back:g}", np.column_stack([np.full(gy.size, 1+back), gy.ravel(), gz.ravel()])))
    return out, curves


def starts(wing):
    """Where the streamlines start: half a chord in front of the wing, in columns along the span."""
    rows = []
    for part in np.r_[np.linspace(.02, .9, 12), .95, .98, 1., 1.02, 1.06]:
        y = part*wing.tip
        chord = np.array([np.interp(y, wing.stations[:, 0], wing.stations[:, c]) for c in (1, 2)])
        nose = 1+wing.lean*y-chord[0]
        rows += [(nose-.5, y, wing.rise*y+z) for z in (-.35, -.2, -.12, -.08, -.05, -.02, .01, .05, .12, .25)]
    return np.array(rows)


def read(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def score(planes, curves, found, wing):
    rows = []

    def add(name, value, limit=None):
        rows.append((name, value, limit))
    distance = {}
    for name, p, *_ in planes:
        kind, part = name.split()
        curve = curves.get(float(part)) if kind == "span" else None
        distance[name] = np.full(len(p), 9.) if curve is None else apart(p[:, [0, 2]], curve)

    def pick(case, kinds):
        """Rows of the output for these planes, and the distance of each from the wall."""
        at = 0
        got, far = [], []
        for name, p, *_ in planes:
            if name.split()[0] in kinds:
                got.append(found[case][0][at:at+len(p)])
                far.append(distance[name])
            at += len(p)
        got, far = np.concatenate(got), np.concatenate(far)
        return got, far

    def vector(rows, names=("u", "v", "w")):
        return np.column_stack([rows[n] for n in names])
    errors = {}
    for cells in (128, 64):
        got, far = pick(f"dipoles {cells}", ("span", "behind"))
        exact, error = vector(got, ("exact_u", "exact_v", "exact_w")), np.linalg.norm(vector(got)-vector(got, ("exact_u", "exact_v", "exact_w")), axis=1)
        for text, least, limit in (("2 cells", 2/cells, .05), (".1 chords", .1, .01)):
            use = (got["cell"] > 0) & (far >= least-1e-9)
            errors[cells, text] = math.sqrt((error[use]**2).sum()/(exact[use]**2).sum())
            add(f"known flow, {cells} cells: error of the velocity {text} or more from the wall, over the exact one", errors[cells, text], limit if cells == 128 else None)
            add(f"known flow, {cells} cells: the largest single error {text} or more from the wall, over the largest exact velocity there", (error[use]/np.linalg.norm(exact[use], axis=1).max()).max())
        use = (got["cell"] > 0) & (far < 2/cells)
        add(f"known flow, {cells} cells: error closer than 2 cells", math.sqrt((error[use]**2).sum()/(exact[use]**2).sum()))
    for text in ("2 cells", ".1 chords"):
        add(f"known flow, error {text} or more from the wall, 128 cells over 64", errors[128, text]/errors[64, text], 1)
    for cells in (128, 64):
        lines, points, run = found[f"wing {cells}"][1], found[f"wing {cells}"][0], found[f"wing {cells}"][2]["runs"][0]
        load, at = CubicSpline(run["y"], run["circulation"]), 0
        for name, p, *steps in planes:
            rows_here = points[at:at+len(p)]
            at += len(p)
            if name.startswith("loop"):
                part = float(name.split()[1])
                around = float((rows_here["u"]*steps[0][:, 0]+rows_here["w"]*steps[0][:, 1]).sum())
                add(f"wing, {cells} cells: circulation around the loop at {part:g} of the semispan - sheet's, over the root's", (around-float(load(part*wing.tip)))/float(load(0.)), .005 if cells == 128 else None)
        ends = {int(k): int(e) for k, e in zip(lines["line"], lines["end"])}
        add(f"wing, {cells} cells: streamlines that end inside the wing or at its wall", sum(e != 0 for e in ends.values()), 0 if cells == 128 else None)
        add(f"wing, {cells} cells: streamlines", len(ends))
        add(f"wing, {cells} cells: streamlines led along the wall for some steps", len({int(k) for k, n in zip(lines["line"], lines["led"]) if n}))
    (fine, far), (coarse, _) = pick("wing 128", ("span", "behind")), pick("wing 64", ("span", "behind"))
    change = np.linalg.norm(vector(fine)-vector(coarse), axis=1)
    use = (fine["cell"] > 0) & (coarse["cell"] > 0) & (far >= 2/64-1e-9)
    add("wing: change of the velocity from 64 to 128 cells, 2 of the larger cells or more from the wall", math.sqrt((change[use]**2).mean()), .01)
    add("wing: the largest single change there", change[use].max())
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--processes", type=int, default=8)
    parser.add_argument("--out", type=Path, help="keep the raw output here")
    parser.add_argument("--saved", action="store_true", help="use the output that is there")
    parser.add_argument("--cells", type=int, nargs="*", default=(128, 64))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="flow") as folder:
        folder = (args.out or Path(folder)).resolve()
        folder.mkdir(parents=True, exist_ok=True)
        mesh = make("turboprop", folder)
        wing = prepare(mesh)
        write_wing(folder/"wing.txt", wing)
        planes, curves = places(wing, mesh)
        np.savetxt(folder/"points.txt", np.concatenate([p[1] for p in planes]), fmt="%.9g")
        np.savetxt(folder/"starts.txt", starts(wing), fmt="%.9g")
        found = {}
        for cells in args.cells:
            for name, extra in ((f"dipoles {cells}", dict(dipoles=1)), (f"wing {cells}", dict(lines=(folder/"starts.txt").as_posix(), until=UNTIL))):
                out = folder/name.replace(" ", "-")
                report = folder/f"{out.name}.json"
                if args.saved and report.exists():
                    run = json.loads(report.read_text(encoding="utf-8"))
                else:
                    run = solve(args.exe.resolve(), args.processes, dict(cells=cells, mesh=(folder/"wing.txt").as_posix(), points=(folder/"points.txt").as_posix(), **SHEET, **extra), out)
                    report.write_text(json.dumps(run)+"\n", encoding="utf-8", newline="\n")
                lines = None if extra.get("dipoles") else np.concatenate([np.atleast_1d(read(f)) for f in sorted(folder.glob(f"{out.name}-lines-*.csv"))])
                found[name] = read(f"{out}-points.csv"), lines, run
                print(f"{name}: {run['geometry_seconds']+run['sheet_seconds']+run['solve_seconds']:.0f} s to the solution", flush=True)
        if set(args.cells) != {64, 128}:
            return
        write(planes, curves, found, wing)


def write(planes, curves, found, wing):
    with (HERE/"flow-results.csv").open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["quantity", "value", "limit", "result"])
        for name, value, limit in score(planes, curves, found, wing):
            result = "" if limit is None else "met" if abs(value) <= limit else "not met"
            out.writerow([name, f"{value:.6g}", "" if limit is None else f"{limit:g}", result])
            print(f"{result:8s} {value:+.3e}  {name}")
    points, lines, _ = found["wing 128"]
    at = 0
    with (HERE/"flow-planes.csv").open("w", newline="", encoding="utf-8") as stream:
        stream.write("plane,x,y,z,u,v,w\n")
        for name, p, *_ in planes:
            if name in (f"span {DRAWN:g}", f"behind {BEHIND[1]:g}"):
                for q in points[at:at+len(p)]:
                    speeds = ",".join("" if q["cell"] < 0 else f"{q[c]:.4f}" for c in "uvw")
                    stream.write(f"{name},{q['x']:.4f},{q['y']:.4f},{q['z']:.4f},{speeds}\n")
            at += len(p)
    with (HERE/"flow-lines.csv").open("w", newline="", encoding="utf-8") as stream:
        stream.write("line,x,y,z,speed\n")
        for k in np.unique(lines["line"]):
            line = lines[lines["line"] == k]
            along = np.r_[0, np.cumsum(np.sqrt(np.diff(line["x"])**2+np.diff(line["y"])**2+np.diff(line["z"])**2))]
            keep = np.unique(np.searchsorted(along, np.arange(0, along[-1], .04)).clip(0, len(line)-1))
            for q in line[np.union1d(keep, [len(line)-1])]:
                stream.write(f"{int(k)},{q['x']:.4f},{q['y']:.4f},{q['z']:.4f},{math.sqrt(q['u']**2+q['v']**2+q['w']**2):.4f}\n")


if __name__ == "__main__":
    main()
