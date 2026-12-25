"""Score the fit of the wall speed at the nose: drag and lift from the pressure, and the speed itself, with the old fit and the new one.

python fit.py EXE [--before EXE] [--jobs 16] [--out FOLDER] [--missing]

EXE is the MPI build of README.md, `--before` one from before the new fit, which must give the same digits as the old fit. `--missing` runs only
what FOLDER does not have. The limits are in verification/wing/nose-fit-limits.md. Not part of `aero verify`.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path

import numpy as np

from measure import HERE, ROOT, Processors, solve
from nose import SHAPE, half_thickness
from aeroflow.flow import read_wing
from aeroflow.panel import Panels
from aeroflow.surface_mesh import prepare, read_stl, wing_mesh, write_stl, write_wing
from thickness import ALPHA, points

FRONT = .1                                                      # part of the chord where the speed is scored
CELLS = (64, 128)
BANDS = ((0, .01), (.01, .02), (.02, .05), (.05, .1), (.1, .5))     # of the chord, for the change between the grids
FITS = {"old": 0, "new": 1}
MESHES = {"all three": (6., .12, dict(sweep=20., twist=-4., dihedral=5.)), "turboprop": (11., .18, SHAPE)}
# name: settings; the meshes and the short first pieces of the sheet as in surface.py
CASES = {"section": dict(section=1), "straight": dict(alpha=(4, 0)), "all three": dict(first=.0625), "turboprop": dict(first=.0625)}
CAMBERED = {"NACA 3412": .12, "NACA 23012": .12, "NACA 43013": .13}     # and the thickness
AGREE = (.15, .5)                                               # part of the chord where the two fits have to agree


def mean_line(name, x):
    """Height and slope of the mean line of a four-digit or a 230 or 430 section."""
    digits = name.split()[1]
    if len(digits) == 4:
        m, p = int(digits[0])/100, int(digits[1])/10
        front = x < p
        return np.where(front, m/p**2*(2*p*x-x*x), m/(1-p)**2*(1-2*p+2*p*x-x*x)), np.where(front, 2*m/p**2*(p-x), 2*m/(1-p)**2*(p-x))
    k, m = 15.957*int(digits[0])/2, .2025
    front = x < m
    return np.where(front, k/6*(x**3-3*m*x*x+m*m*(3-m)*x), k*m**3/6*(1-x)), np.where(front, k/6*(3*x*x-6*m*x+m*m*(3-m)), -k*m**3/6)


def cambered_mesh(name):
    """A straight wing of aspect ratio 6: the symmetric one with its points moved onto the section around the mean line."""
    mesh = wing_mesh(6., CAMBERED[name], 96, 40)
    x, half = mesh.points[:, 0].copy(), mesh.points[:, 2].copy()
    height, slope = mean_line(name, x)
    turn = np.arctan(slope)
    mesh.points[:, 0], mesh.points[:, 2] = x-half*np.sin(turn), height+half*np.cos(turn)
    return mesh


def induced_drag(run, tip, area):
    """From the sine series of the circulation, as in measure.py, for any plan area. The speed is 1; `area` is that of the half wing."""
    span = 2*tip
    t = np.arccos(np.asarray(run["y"])/tip)
    n = np.arange(1, 40, 2)
    a = np.linalg.lstsq(np.sin(np.outer(t, n)), np.asarray(run["circulation"])/(2*span), rcond=None)[0]
    return math.pi*span**2/(2*area)*float(np.sum(n*a*a))


def wall(prefix):
    """Places, areas and speeds of all pieces of wall."""
    parts = [np.loadtxt(f, delimiter=",", skiprows=1, ndmin=2) for f in sorted(prefix.parent.glob(prefix.name+"-wall-*.csv")) if f.stat().st_size > 60]
    return np.concatenate(parts)


def section_speed(prefix):
    """x, z, area, speed and exact speed of the pieces on the first part of the section."""
    data = wall(prefix)
    data = data[(data[:, 0] < FRONT) & (np.abs(data[:, 4]) < .5*np.linalg.norm(data[:, 3:6], axis=1))]
    data = data[np.abs(data[:, 1]-data[0, 1]) < 1e-9]           # of a section one row is enough
    nodes = points(half=1500)
    speed = np.abs(Panels(nodes).solve(ALPHA)[0][:-1])
    root = np.sign(nodes[:, 1])*np.sqrt(nodes[:, 0])            # smooth around the nose
    line = np.flatnonzero(nodes[:, 0] < .3)
    line = line[np.argsort(root[line])]
    # The nearest place on the real wall, in steps of 1/20000 of the root.
    s = np.linspace(-.5, .5, 20001)
    real = s*s+1j*np.sign(s)*half_thickness(s*s, .12)
    s = s[[np.abs(real-p).argmin() for p in data[:, 0]+1j*data[:, 2]]]
    return data[:, 0], data[:, 2], np.linalg.norm(data[:, 3:6], axis=1), np.linalg.norm(data[:, 6:9], axis=1), np.interp(s, root[line], speed[line])


def wing_pressure(prefix, wing, cells):
    """Row along the span, place, span position and pressure coefficient of the pieces on the front of the wing. The place is the root of the part of the chord, below 0 on the lower side."""
    data = wall(prefix)
    y = data[:, 1]
    chord = np.interp(y, wing.stations[:, 0], wing.stations[:, 1])+1j*np.interp(y, wing.stations[:, 0], wing.stations[:, 2])
    local = (data[:, 0]-1-wing.lean*y+1j*(data[:, 2]-wing.rise*y))/chord+1
    keep = (y < .99*wing.tip) & (y > 3/cells) & (local.real < .6)      # the rows at the root use mirrored cells
    place = np.sign(local.imag)*np.sqrt(np.maximum(local.real, 0))
    return np.floor(y*cells).astype(int)[keep], place[keep], y[keep], 1-(data[keep, 6:9]**2).sum(axis=1)


def change(coarse, fine, tip):
    """Part of the chord and change of the pressure coefficient to twice as many cells, one row a piece of the coarse grid, inboard of 90% of the semispan."""
    rows, place, y, cp = coarse
    rows_fine, there, _, cp_fine = fine
    out = np.full(len(place), np.nan)
    for row in np.unique(rows):
        here = np.flatnonzero((rows == row) & (place**2 < BANDS[-1][1]) & (y < .9*tip))
        both = []
        for r in (2*row, 2*row+1):                              # the two finer rows beside the middle of the coarse one
            k = np.flatnonzero(rows_fine == r)
            if len(k) > 5:
                k = k[np.argsort(there[k])]
                both.append(np.interp(place[here], there[k], cp_fine[k]))
        if both:
            out[here] = cp[here]-np.mean(both, axis=0)
    known = np.isfinite(out)
    return place[known]**2, out[known]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("exe", type=Path)
    parser.add_argument("--before", type=Path)
    parser.add_argument("--jump", type=Path, help="the program whose square root jumps inside cambered wings, with a prepared NACA 43013 wing of its own in FOLDER/jump.txt")
    parser.add_argument("--jobs", type=int, default=16, help="processes at once")
    parser.add_argument("--out", type=Path, default=ROOT/"build/fit")
    parser.add_argument("--missing", action="store_true")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    wings = {}
    for name, (aspect, thickness, shape) in MESHES.items():
        path = out/f"{name.replace(' ', '-')}.txt"
        if not (args.missing and path.exists()):
            write_stl(path.with_suffix(".stl"), wing_mesh(aspect, thickness, 96, 40, **shape))
            write_wing(path, prepare(read_stl(path.with_suffix(".stl"))))
        wings[name] = path
    for name in CAMBERED:
        path = out/f"{name.replace(' ', '-')}.txt"
        if not (args.missing and path.exists()):
            write_stl(path.with_suffix(".stl"), cambered_mesh(name))
            write_wing(path, prepare(read_stl(path.with_suffix(".stl"))))
        wings[name] = path
    jobs = {(case, cells, which): (args.exe, dict(settings, cells=cells, fit=number)) for cells in reversed(CELLS)
            for case, settings in CASES.items() for which, number in FITS.items()}
    if args.before:                                             # the coarse grid is enough for the same digits
        jobs |= {(case, 64, "before"): (args.before, dict(CASES[case], cells=64)) for case in ("section", "straight")}
    jobs |= {(name, 64, which): (args.exe, dict(cells=64, first=.0625, fit=number)) for name in CAMBERED for which, number in FITS.items()}
    if args.jump:
        jobs["NACA 43013", 64, "jump"] = (args.jump, dict(cells=64, first=.0625))
    pool = Processors(args.jobs)

    def run(key):
        exe, settings = jobs[key]
        prefix = out/"-".join(map(str, key)).replace(" ", "-")
        stored = prefix.with_suffix(".json")
        if args.missing and stored.exists():
            return key, json.loads(stored.read_text(encoding="utf-8"))
        if key[0] in wings:
            settings = dict(settings, mesh=(wings[key[0]] if key[2] != "jump" else out/"jump.txt").as_posix())
        for old in prefix.parent.glob(prefix.name+"-wall-*.csv"):
            old.unlink()
        found = pool.run(8, lambda: solve(exe.resolve(), 8, settings, prefix))
        stored.write_text(json.dumps(found), encoding="utf-8", newline="\n")
        print(*key, f"{found['geometry_seconds']+found['sheet_seconds']+found['solve_seconds']:.0f} s", flush=True)
        return key, found
    with ThreadPoolExecutor(len(jobs)) as threads:
        found = dict(threads.map(run, jobs))

    table = []

    def add(name, value, limit=None, above=False):
        """A limit is met if the size of the value is not above it, or with `above` if it is."""
        word = "" if limit is None else "met" if (abs(value) > limit) == above else "not met"
        table.append((name, f"{value:.6g}", "" if limit is None else f"above {limit}" if above else limit, word))
        print(*table[-1], sep=" | ")
    for case in CASES:
        for k, angle in enumerate(CASES[case].get("alpha", (ALPHA,))):
            name = f"{case}, {angle:g} degrees"
            errors = {}
            for cells in CELLS:
                last = cells == CELLS[-1]
                for which in FITS:
                    r = found[case, cells, which]
                    run_, new = r["runs"][k], which == "new"
                    here = f"{name}, {cells} cells, {which} fit"
                    lift, by_pressure, drag = (run_[v] for v in ("cl_circulation", "cl_pressure", "cd_pressure"))
                    exact = 0. if case == "section" or angle == 0 else induced_drag(run_, _tip(r, wings.get(case)), r["area"])
                    errors[cells, which] = abs(drag-exact)
                    add(f"{here}: drag coefficient from the pressure", drag, .0005 if new and last and not exact else None)
                    if exact:
                        add(f"{here}: induced drag coefficient from the circulation", exact)
                        add(f"{here}: drag from the pressure over the induced drag - 1", drag/exact-1, .1 if new and last else None)
                    if angle:
                        add(f"{here}: lift from the pressure over that from the circulation - 1", by_pressure/lift-1, .01 if new and last else None)
                a, b = (found[case, cells, which]["runs"][k] for which in FITS)
                add(f"{name}, {cells} cells: digits of lift and load that the new fit changes", sum(a[v] != b[v] for v in ("cl_circulation", "circulation")), 0)
                add(f"{name}, {cells} cells: error of the drag, new fit over old", errors[cells, "new"]/errors[cells, "old"], .33 if cells == 64 else None)
    for case in CASES:
        for cells in CELLS:
            r = found[case, cells, "new"]
            add(f"{case}, {cells} cells: pieces of wall without a fit", r["failed_fits"], 0)
            add(f"{case}, {cells} cells: pieces of wall fitted by a plane, of {r['wall_pieces']}", r["plane_fits"])
    for case, cells, which in jobs:
        if which == "before":
            a, b = found[case, cells, "before"], found[case, cells, "old"]
            files = [[p.read_bytes() for p in sorted(out.glob(f"{case}-{cells}-{w}-wall-*.csv"))] for w in ("before", "old")]
            add(f"{case}, {cells} cells: results that differ between the program before and the old fit", (a["runs"] != b["runs"])+(files[0] != files[1]), 0)
    profile = []
    for cells in CELLS:
        size = {}
        speeds = {}
        for which in FITS:
            x, z, area, speed, exact = section_speed(out/f"section-{cells}-{which}")
            size[which] = math.sqrt((area*(speed-exact)**2).sum()/(area*exact**2).sum())
            add(f"section, 4 degrees, {cells} cells, {which} fit: error of the speed on the first 10%", size[which])
            speeds[which] = speed
        add(f"section, 4 degrees, {cells} cells: error of the speed, new fit over old", size["new"]/size["old"], .33)
        profile += [(cells, *(f"{v:.5g}" for v in row)) for row in zip(x, z, exact, speeds["old"], speeds["new"])]
    wing, size = read_wing(wings["turboprop"]), {}
    for which in FITS:
        part, off = change(*(wing_pressure(out/f"turboprop-{cells}-{which}", wing, cells) for cells in CELLS), wing.tip)
        front = off[part < FRONT]
        size[which], most = math.sqrt((front**2).mean()), np.abs(front).max()
        add(f"turboprop, {which} fit: change of the pressure coefficient from 64 to 128 cells, first 10%, root mean square", size[which])
        add(f"turboprop, {which} fit: change of the pressure coefficient from 64 to 128 cells, first 10%, largest", most)
        for low, high in BANDS:
            band = off[(part >= low) & (part < high)]
            here = f"turboprop, {which} fit: change from 64 to 128 cells, {100*low:g}% to {100*high:g}% of the chord"
            add(f"{here}, root mean square", math.sqrt((band**2).mean()))
            add(f"{here}, largest", np.abs(band).max())
    add("turboprop: change from 64 to 128 cells, new fit over old", size["new"]/size["old"], .33)
    for name in CAMBERED:
        wing = read_wing(wings[name])
        old = wing_pressure(out/f"{name.replace(' ', '-')}-64-old", wing, 64)
        for which in ("new", "jump"):
            if (name, 64, which) in found:
                _, place, y, cp = wing_pressure(out/f"{name.replace(' ', '-')}-64-{which}", wing, 64)
                off = np.abs(cp-old[3])[(place**2 >= AGREE[0]) & (place**2 < AGREE[1]) & (y < .98*wing.tip)].max()
                word = "new fit" if which == "new" else "new fit before the change"
                add(f"{name}, 4 degrees, 64 cells: largest difference of the pressure coefficient from the old fit, 15% to 50% of the chord, {word}", off, .02, above=which == "jump")
        for which in FITS:
            run_ = found[name, 64, which]["runs"][0]
            add(f"{name}, 4 degrees, 64 cells, {which} fit: drag coefficient from the pressure", run_["cd_pressure"])
            add(f"{name}, 4 degrees, 64 cells, {which} fit: lift from the pressure over that from the circulation - 1", run_["cl_pressure"]/run_["cl_circulation"]-1)
        add(f"{name}, 4 degrees, 64 cells: induced drag coefficient from the circulation", induced_drag(run_, wing.tip, found[name, 64, "new"]["area"]))
        add(f"{name}, 4 degrees, 64 cells: pieces of wall without a fit", found[name, 64, "new"]["failed_fits"], 0)
    for name, head, rows in (("fit-results.csv", ("quantity", "value", "limit", "result"), table),
                             ("fit-profile.csv", ("cells", "x", "z", "exact", "old", "new"), profile)):
        with (HERE/name).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(head)
            writer.writerows(rows)


def _tip(found, mesh):
    return read_wing(mesh).tip if mesh else found["aspect"]/2


if __name__ == "__main__":
    main()
