"""Run wings read from surface meshes, score them against the limits, and store the results.

python surface.py EXE [--jobs 8] [--reference] [--missing]

EXE is the MPI build of README.md. Every mesh is written to an STL file and read back before it is prepared for the program. `--reference` solves
the 3D panel method for the turboprop-like wing (about 20 minutes, 6 GB) and writes mesh-reference.csv, `--missing` runs only the cases that
mesh-results.json does not have. The limits are in verification/wing/cut-cell-wing-mesh-limits.md. Not part of `aero verify`.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import tempfile
import threading

import numpy as np
from scipy.spatial import Delaunay

from measure import HERE, Processors, solve
from sweep import largest, limit_of
from aeroflow.surface_mesh import SurfaceMesh, prepare, read_stl, right_half, section, surface_points, tip_faces, wing_mesh, write_stl, write_wing
from aeroflow.thick_panel import lift_coefficient, lofted_wing, tapered_wing
from thickness import ALPHA, STATIONS, at_stations

FORMULA = {"straight": {}, "all three": dict(sweep=20., twist=-4., dihedral=5.)}
SHAPES = {name: dict(aspect=6., thickness=.12, **angles) for name, angles in FORMULA.items()}
SHAPES["turboprop"] = dict(aspect=11., thickness=.18, sweep=3., twist=-3., dihedral=3., taper=.5, thinning=.13/.18)
# name: wing, panels along each side of the chord, irregular
MESHES = {**{name: (name, 96, False) for name in SHAPES},
          "all three, irregular": ("all three", 96, True),
          "all three, 48 panels": ("all three", 48, False),
          "all three, 24 panels": ("all three", 24, False)}
SHEET = dict(first=.0625)                                    # the second setting of step 2
# name: processes, mesh or None, settings
CASES = {
    "turboprop 128": (8, "turboprop", dict(cells=128)),
    "all three 128": (8, "all three", dict(cells=128)),
    "all three 128, formula": (8, None, dict(cells=128, **FORMULA["all three"])),
    "turboprop 64": (8, "turboprop", dict(cells=64)),
    "turboprop 32": (8, "turboprop", dict(cells=32)),
    **{f"{mesh.split(',')[0]} 64{mesh[len(mesh.split(',')[0]):]}": (8, mesh, dict(cells=64)) for mesh in MESHES if mesh != "turboprop"},
    **{f"{wing} 64, formula": (8, None, dict(cells=64, **angles)) for wing, angles in FORMULA.items()},
}


def irregular_mesh(aspect, thickness, chordwise, strips=40, *, taper=1., seed=1, **shape):
    """The same wing as `wing_mesh` with points at random places on its surface, but for those on the trailing edge, the root and the tip."""
    semispan, around = aspect*(1+taper)/4, 2*chordwise
    # In the plane of (angle around the section, span), measured in the regular mesh's spacings.
    random = np.random.default_rng(seed)
    wide = 1.09                                              # no more points than the regular mesh
    row = wide*math.sqrt(3)/2
    u, v = np.meshgrid(np.arange(0, around+1, wide), np.arange(1, int(strips/row))*row, indexing="ij")
    u = u+.5*wide*(np.arange(u.shape[1])%2)
    inner = np.column_stack([u.ravel(), v.ravel()])+random.uniform(-.3, .3, (u.size, 2))
    inner = inner[(inner[:, 0] > .8) & (inner[:, 0] < around-.8) & (inner[:, 1] > .6) & (inner[:, 1] < strips-.6)]
    y, ring = np.arange(strips+1.), np.arange(1., around)
    border = [np.column_stack([0*y, y]), np.column_stack([ring, 0*ring]), np.column_stack([ring, 0*ring+strips]), np.column_stack([0*y+around, y])]
    flat = np.concatenate([*border, inner])
    faces = Delaunay(flat).simplices
    a, b, c = (flat[faces[:, k]] for k in range(3))
    turn = (b[:, 0]-a[:, 0])*(c[:, 1]-a[:, 1])-(b[:, 1]-a[:, 1])*(c[:, 0]-a[:, 0])
    faces = np.where((turn > 0)[:, None], faces[:, ::-1], faces)[np.abs(turn) > 1e-9]
    points = surface_points(flat[:, 0]*math.pi/chordwise, flat[:, 1]*semispan/strips, semispan, thickness, taper=taper, **shape)
    n = strips+1
    second_tail = n+2*(around-1)                             # the lower side ends in the same trailing edge
    faces = np.where((faces >= second_tail) & (faces < second_tail+n), faces-second_tail, faces)
    faces = np.concatenate([faces, tip_faces(np.r_[strips, n+around-1+np.arange(around-1)])])
    return SurfaceMesh(points, faces, np.zeros(len(faces), int))


def make(name, folder):
    """The mesh, written to a file and read back."""
    wing, panels, irregular = MESHES[name]
    shape = dict(SHAPES[wing])
    maker = irregular_mesh if irregular else wing_mesh
    mesh = maker(shape.pop("aspect"), shape.pop("thickness"), panels, **shape)
    path = Path(folder)/f"{name.replace(', ', '-').replace(' ', '-')}.stl"
    write_stl(path, mesh)
    return read_stl(path)


def section_error(name, mesh):
    """Largest distance of the points of cut sections from the formula's section, over the chord."""
    from aeroflow.thick_panel import lofted_section, naca
    shape = dict(SHAPES[MESHES[name][0]])
    aspect, thickness = shape.pop("aspect"), shape.pop("thickness")
    semispan, half, worst = aspect*(1+shape.get("taper", 1.))/4, right_half(mesh), 0.
    x = .5*(1-np.cos(np.linspace(0, math.pi, 4001)))
    for part in (.013, .21, .37, .5, .68, .83, .97):
        y = part*semispan
        lead, chord, up = lofted_section(y, semispan, **shape)
        exact = np.concatenate([lead+x[:, None]*chord+sign*naca(x, thickness)[:, None]*up for sign in (1, -1)])
        curve = section(half, y)
        a, d = curve, np.roll(curve, -1, axis=0)-curve
        t = np.clip(((exact[:, None]-a)*d).sum(2)/np.maximum((d*d).sum(1), 1e-300), 0, 1)       # the formula's points to the curve's straight pieces
        off = np.linalg.norm(exact[:, None]-a-t[:, :, None]*d, axis=2).min(axis=1)
        worst = max(worst, off.max()/np.linalg.norm(chord))
    return float(worst)


def grid_values(chordwise, strips):
    shape = dict(SHAPES["turboprop"])
    aspect, thickness, taper = shape.pop("aspect"), shape.pop("thickness"), shape["taper"]
    y, edge, g = lofted_wing(aspect, thickness, ALPHA, chordwise, strips, wake_angle=0., root=True, **shape)
    print(f"turboprop, {chordwise} x {strips}: lift {lift_coefficient(edge, g, taper):.6f}", flush=True)
    return np.r_[lift_coefficient(edge, g, taper), at_stations(y, g, aspect*(1+taper)/4)]


def write_reference():
    """Nine grids and a tenth as a check, as in sweep.py, and tapered wings against the earlier function."""
    counts = (24, 48, 96)
    grid = [[grid_values(c, s) for s in counts] for c in counts]
    limit = limit_of(*(limit_of(*line) for line in grid))
    shorter = 2*(2*grid[2][2]-grid[2][1])-(2*grid[1][2]-grid[1][1])
    a, b, c = grid[1]
    columns = [*(v for line in grid for v in line), limit, shorter, (a-7*b+14*c)/8, grid_values(48, 192)]
    rows = [["turboprop", name, *line] for name, line in zip(["lift", *(f"{s:g}" for s in STATIONS)], np.array(columns).T)]
    for name, taper, (root, tip) in (("taper 0.5, thickness 12%", .5, (.12, .12)), ("no taper, thickness 18% to 13%", 1., (.18, .13))):
        old, new = [], []
        for c, s in ((12, 8), (24, 16), (48, 32)):
            old.append(lift_coefficient(*tapered_wing(6., taper, (root, tip), ALPHA, c, s, wake_angle=0.)[1:], taper))
            new.append(lift_coefficient(*lofted_wing(6., root, ALPHA, c, s, taper=taper, thinning=tip/root, wake_angle=0.)[1:], taper))
        rows.append([name, "lift / tapered_wing - 1", *[""]*9, limit_of(*new)/limit_of(*old)-1, "", "", ""])
    with (HERE/"mesh-reference.csv").open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["wing", "quantity", *(f"{c}x{s}" for c in counts for s in counts), "limit", "limit of two grids", "48x192 predicted", "48x192"])
        out.writerows([*row[:2], *(v if isinstance(v, str) else f"{v:.8g}" for v in row[2:])] for row in rows)


def read_reference():
    with (HERE/"mesh-reference.csv").open(encoding="utf-8") as stream:
        return {(r["wing"], r["quantity"]): {k: float(v) for k, v in r.items() if k not in ("wing", "quantity") and v} for r in csv.DictReader(stream)}


def score(found, shapes):
    """Rows of (quantity, value, limit or None, uncertainty of the reference)."""
    rows, at = [], np.array(STATIONS)
    inboard = at <= .9

    def add(name, value, limit=None, doubt=0.):
        rows.append((name, value, limit, doubt))

    def load(name):
        run = found[name]["runs"][0]
        return at_stations(run["y"], run["circulation"], run["tip"])

    def lift(name, key="cl_circulation"):
        """Over the nominal area, as the reference. The program divides by the mesh's own, which is a hair smaller with twist."""
        wing = CASES[name][1]
        shape = SHAPES[MESHES[wing][0]] if wing else SHAPES["straight"]
        return found[name]["runs"][0][key]*found[name]["area"]/(shape["aspect"]*(1+shape.get("taper", 1.))**2/8)
    for name, base, limit in (("straight 64", "straight 64, formula", .001), ("all three 64", "all three 64, formula", .001), ("all three 128", "all three 128, formula", .001),
                              ("all three 64, irregular", "all three 64, formula", .002), ("all three 64, 48 panels", "all three 64, formula", None),
                              ("all three 64, 24 panels", "all three 64, formula", None)):
        off = (load(name)-load(base))/load(base).max()
        add(f"{name}: lift, mesh / formula - 1", lift(name)/lift(base)-1, limit)
        add(f"{name}: load inboard of 90%, mesh - formula, over the peak, largest", largest(off[inboard]), limit)
        add(f"{name}: load at 95% and 98%, mesh - formula, over the peak, largest", largest(off[~inboard]))
        add(f"{name}: lift from the pressure, mesh / formula - 1", lift(name, "cl_pressure")/lift(base, "cl_pressure")-1, .005 if limit == .001 else None)
        add(f"{name}: volume, mesh / formula - 1", found[name]["solid"]/found[base]["solid"]-1)
    reference = read_reference()
    for (name, quantity), r in reference.items():
        if quantity.endswith("tapered_wing - 1"):
            add(f"reference, {name}: {quantity}", r["limit"], .002)
    lifts = reference["turboprop", "lift"]
    loads = {k: np.array([reference["turboprop", f"{s:g}"][k] for s in STATIONS]) for k in lifts}
    peak = loads["limit"].max()
    add("turboprop, reference: lift, predicted for the grid 48 x 192 / found - 1", lifts["48x192 predicted"]/lifts["48x192"]-1, .002)
    add("turboprop, reference: load inboard of 90%, predicted - found, over the peak, largest", largest((loads["48x192 predicted"]-loads["48x192"])[inboard])/peak, .003)
    doubt = {"lift": max(abs(lifts["limit of two grids"]/lifts["limit"]-1), abs(lifts["48x192 predicted"]/lifts["48x192"]-1)),
             "load": max(np.abs((loads[p]-loads[q])[inboard]).max()/peak for p, q in (("limit of two grids", "limit"), ("48x192 predicted", "48x192")))}
    add("turboprop, reference: its uncertainty, lift", doubt["lift"])
    add("turboprop, reference: its uncertainty, load inboard of 90%, over the peak", doubt["load"])
    for n in (32, 64, 128):
        name, top = f"turboprop {n}", n == 128
        off = (load(name)-loads["limit"])/peak
        add(f"{name} cells: lift / reference - 1", lift(name)/lifts["limit"]-1, .005 if top else None, doubt["lift"])
        add(f"{name} cells: load inboard of 90% - reference, over the peak, largest", largest(off[inboard]), .01 if top else None, doubt["load"])
        add(f"{name} cells: load at the root - reference, over the peak", off[0])
        add(f"{name} cells: load at 95% and 98% - reference, over the peak, largest", largest(off[~inboard]))
        add(f"{name} cells: lift from the pressure / from the circulation - 1", lift(name, "cl_pressure")/lift(name)-1, .02 if top else None)
        add(f"{name} cells: drag coefficient from the pressure", lift(name, "cd_pressure"))
        add(f"{name} cells: flow around the edge left after the Kutta condition", found[name]["runs"][0]["edge_left"])
    add("turboprop: change of lift from 64 to 128 cells", lift("turboprop 128")/lift("turboprop 64")-1, .005)
    add("turboprop 128 cells: lift / the reference's finest grid - 1", lift("turboprop 128")/lifts["96x96"]-1)
    for name, (_, mesh, settings) in CASES.items():
        if mesh and settings["cells"] == max(s["cells"] for _, m, s in CASES.values() if m == mesh):
            add(f"{name}: volume on the grid / of the mesh - 1", found[name]["solid"]/found[name]["mesh_volume"]-1, .005)
    for name, error in shapes.items():
        add(f"{name}: sections cut from the mesh against the formula, largest distance over the chord", error, .0005 if MESHES[name][1:] == (96, False) else None)
    add("largest mass imbalance of a cell, all wings", max(f["imbalance"] for f in found.values()), 1e-8)
    add("largest change of the potential in the last pass, all wings", max(f["change"] for f in found.values()), 1e-6)
    add("pieces of wall fitted by a plane, all wings", sum(f["plane_fits"] for f in found.values()))
    add("pieces of wall without a fit of the speed, all wings", sum(f["failed_fits"] for f in found.values()))
    return rows


def write_scores(found, shapes):
    with (HERE/"mesh-results.csv").open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["quantity", "value", "limit", "result"])
        for name, value, limit, doubt in score(found, shapes):
            result = "" if limit is None else "met" if abs(value)+doubt <= limit else "not met" if abs(value)-doubt > limit else "not decided"
            out.writerow([name, f"{value:.6g}", "" if limit is None else f"{limit:g}", result])
            print(f"{result:11s} {value:+.3e}  {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--reference", action="store_true")
    parser.add_argument("--missing", action="store_true", help="run only the cases that mesh-results.json does not have")
    args = parser.parse_args()
    if args.reference:
        write_reference()
    store = HERE/"mesh-results.json"
    stored = json.loads(store.read_text(encoding="utf-8")) if args.missing else {"runs": {}, "sections": {}}
    exe, room, found, shapes = args.exe.resolve(), Processors(args.jobs), stored["runs"], stored["sections"]
    todo, one = [name for name in CASES if name not in found], threading.Lock()

    def save():
        store.write_text(json.dumps({"runs": found, "sections": shapes}, separators=(",", ":"))+"\n", encoding="utf-8", newline="\n")
    with tempfile.TemporaryDirectory(prefix="wing") as folder:
        files, tips = {}, {}
        for name in {CASES[case][1] for case in todo if CASES[case][1]}:
            mesh = make(name, folder)
            wing = prepare(mesh)
            files[name], tips[name] = Path(folder)/f"{len(files)}.txt", wing.tip
            write_wing(files[name], wing)
            shapes[name] = section_error(name, mesh)

        def job(name):
            processes, mesh, settings = CASES[name]
            settings = {**SHEET, **settings, **({"mesh": files[mesh].as_posix()} if mesh else {})}
            got = room.run(processes, lambda: solve(exe, processes, settings))
            got["runs"][0]["tip"] = tips.get(mesh, 3.)
            print(f"{name}: {got['geometry_seconds']:.0f} s for the shape, {got['solve_seconds']:.0f} s for the solves", flush=True)
            with one:                                        # so that a stopped run can go on with --missing
                found[name] = got
                save()
        with ThreadPoolExecutor(len(CASES)) as pool:
            list(pool.map(job, todo))
    found = {name: found[name] for name in CASES}
    shapes = {name: shapes[name] for name in MESHES}
    save()
    write_scores(found, shapes)


if __name__ == "__main__":
    main()
