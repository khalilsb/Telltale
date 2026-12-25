"""`aero flow`: the flow around a wing from its surface mesh, solved on cut cells, and a page that shows it in 3D.

The solver is the trial program of prototypes/amrex-wing, which has to be built first. All lengths are in root chords, in the solver's axes: the
trailing edge of the root is at x = 1, y = 0, z = 0.
"""
import base64
from importlib.util import find_spec
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np

from .plotting import ROOT
from .surface_mesh import MeshError, normals, prepare, read_stl, section, two_sides, write_wing

SOLVER = ROOT/"build/amrex/wing-mpi/Release/amrex-wing.exe"
STATIONS = (.03, .1, .2, .3, .4, .5, .6, .7, .8, .85, .9, .95, .98)     # of the slices, over the semispan
BESIDE = (1.01, 1.05)                                           # more streamlines, past the tip
HEIGHTS = (-.4, -.28, -.2, -.14, -.1, -.07, -.045, -.02, .005, .03, .06, .1, .16, .25)     # of the streamlines' starts, half a chord in front
RINGS = np.r_[0, np.geomspace(.004, .8, 31)]+.002               # distances of a slice's points from the section, in its chords
SIDE, FAN = 48, 25                                              # points along each side of a section, and directions around its tail
AROUND = 2*SIDE+FAN                                             # directions of a slice in all
WIDEST = 12                                                     # semispan in root chords that the solver's box has room for
BEHIND, GRID = 1., .05                                          # the plane across the wake: chords behind the root's trailing edge, and its spacing


class FlowError(RuntimeError):
    """The solver is missing, or it stopped."""


def slice_points(wing, shape, y):
    """Points around the section at `y`, rings by directions, (n rings, n directions, 3). The first ring lies just off the wall."""
    tail = np.array([1+wing.lean*y, wing.rise*y])
    e, upper, lower = two_sides(section(shape, y, tail))
    chord, up = float(np.linalg.norm(e)), np.array([-e[1], e[0]])
    along = .5*(1+np.cos(np.linspace(0, math.pi, SIDE+1)))      # tail to nose

    def side(points):
        order = np.argsort(points[:, 0])
        return tail-e+along[:, None]*e+np.interp(along, points[order, 0], points[order, 1])[:, None]*up
    top, bottom = side(upper), side(lower)
    curve = np.concatenate([top, bottom[-2::-1]])               # tail, upper side, nose, lower side, tail
    step = np.gradient(curve, axis=0)
    step[0], step[-1] = curve[1]-curve[0], curve[-1]-curve[-2]
    angle = np.unwrap(np.arctan2(step[:, 1], step[:, 0]))-math.pi/2     # out of a curve that turns to the left
    around = np.linspace(angle[-1], angle[0]+2*math.pi, FAN)    # behind the tail, from the lower side's direction to the upper side's
    curve, angle = np.concatenate([curve, np.repeat(tail[None], FAN-2, axis=0), curve[:1]]), np.concatenate([angle, around[1:-1], angle[:1]+2*math.pi])
    out = curve[None]+chord*RINGS[:, None, None]*np.column_stack([np.cos(angle), np.sin(angle)])[None]
    return np.stack([out[..., 0], np.full(out.shape[:2], y), out[..., 1]], axis=-1)


def line_starts(wing):
    """Where the streamlines start, (stations, heights, 3)."""
    out = []
    for part in (*STATIONS, *BESIDE):
        y = part*wing.tip
        nose = 1+wing.lean*y-np.interp(y, wing.stations[:, 0], wing.stations[:, 1])
        out.append([(nose-.5, y, wing.rise*y+z) for z in HEIGHTS])
    return np.array(out)


def behind(wing):
    """Place along x of the plane across the wake."""
    return 1+max(0., wing.lean*wing.tip)+BEHIND


def wake_points(wing):
    y, z = np.arange(0, 1.25*wing.tip+GRID, GRID), np.arange(-1, 1+GRID/2, GRID)+.5*wing.rise*wing.tip
    gy, gz = np.meshgrid(y, z, indexing="ij")
    return np.stack([np.full(gy.shape, behind(wing)), gy, gz], axis=-1)


def in_space(wing):
    """The prepared mesh with its height given back; the solver's file has it over the plane of the trailing edge."""
    shape = wing.mesh
    points = shape.points.copy()
    points[:, 2] += wing.rise*points[:, 1]
    return type(shape)(points, shape.faces, shape.part, shape.names)


def answer(done):
    """The solver's report. What it prints when it fails is not always JSON."""
    said = done.stdout
    if '{"error": "' in said:
        raise FlowError("the solver stopped: "+said.split('{"error": "', 1)[1].splitlines()[0].removesuffix('"}'))
    report = [line for line in said.splitlines() if line.startswith("{")]
    if "nan" in "".join(report):                                # said first: the solver may also fail after this
        raise FlowError("the solver found no solution for this wing: its lift is not a number")
    if done.returncode or not report:
        raise FlowError(f"the solver stopped with code {done.returncode}: "+(done.stderr or said).strip()[-500:])
    try:
        return json.loads(report[0])
    except json.JSONDecodeError:
        raise FlowError("the solver's report cannot be read") from None


def launcher(processes):
    if processes == 1:
        return []
    found = shutil.which("mpiexec") or Path(os.environ.get("MSMPI_BIN", "C:/Program Files/Microsoft MPI/Bin"))/"mpiexec.exe"
    if not Path(found).exists():
        raise FlowError("mpiexec is missing; install MPI or use --processes 1")
    return [str(found), "-n", str(processes)]


def solve(source, folder, *, cells=64, alpha=4., processes=8, solver=SOLVER, timeout=7200):
    """Check and prepare the mesh, run the solver, and leave its output in `folder`."""
    solver = Path(solver).resolve()
    if not solver.exists():
        raise FlowError(f"no solver at {solver}; build it as prototypes/amrex-wing/README.md says, or name it with --solver")
    wing = prepare(read_stl(source))
    if wing.tip >= WIDEST-1e-6:
        raise FlowError(f"the semispan is {wing.tip:.4g} root chords, and the solver has room for less than {WIDEST}")
    folder = Path(folder).resolve()
    folder.mkdir(parents=True, exist_ok=True)
    for old in (*folder.glob("flow-wall-*.csv"), *folder.glob("flow-lines-*.csv"), *folder.glob("flow-points.csv"), *folder.glob("flow.json"), *folder.glob("view.html")):
        old.unlink()                                            # so that a run that fails does not leave another wing's results
    write_wing(folder/"wing.txt", wing)
    shape = in_space(wing)
    points = np.concatenate([*(slice_points(wing, shape, part*wing.tip).reshape(-1, 3) for part in STATIONS), wake_points(wing).reshape(-1, 3)])
    np.savetxt(folder/"points.txt", points, fmt="%.9g")
    np.savetxt(folder/"starts.txt", line_starts(wing).reshape(-1, 3), fmt="%.9g")
    settings = dict(cells=cells, alpha=alpha, first=.0625, threads=1, mesh="wing.txt", points="points.txt", lines="starts.txt", until=max(5., round(behind(wing)+1, 6)), out="flow")
    try:
        done = subprocess.run([*launcher(processes), str(solver), *(f"{k}={v}" for k, v in settings.items())], cwd=folder, capture_output=True, encoding="utf-8", errors="replace", timeout=timeout)
    except subprocess.TimeoutExpired:
        raise FlowError(f"the solver did not finish within {timeout/60:g} minutes") from None
    run = answer(done)
    (folder/"flow.json").write_text(json.dumps(run)+"\n", encoding="utf-8", newline="\n")
    return run


def table(path):
    return np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))


def columns(rows, names):
    return np.column_stack([rows[n] for n in names])


def on_mesh(shape, at, out, size, value, h):
    """Value at each mesh point: a plane fitted to the pieces of wall around it that face the same way, or the nearest one."""
    from scipy.spatial import cKDTree
    facing = np.zeros_like(shape.points)
    across = normals(shape)
    for k in range(3):
        np.add.at(facing, shape.faces[:, k], across)
    facing /= np.maximum(np.linalg.norm(facing, axis=1), 1e-300)[:, None]
    result = np.empty(len(shape.points))
    count = min(40, len(at))
    for start in range(0, len(result), 2000):
        p, n = shape.points[start:start+2000], facing[start:start+2000]
        near = cKDTree(at).query(p, k=count)[1].reshape(len(p), count)
        d = (at[near]-p[:, None])/h
        weight = size[near]*np.exp(-(d**2).sum(axis=2)/2.25)*(np.einsum("ijk,ik->ij", out[near], n) > .5)
        a = np.eye(3)[np.abs(n).argmin(axis=1)]
        s = np.cross(n, a)
        s /= np.linalg.norm(s, axis=1)[:, None]
        t = np.cross(n, s)
        basis = np.stack([np.ones(d.shape[:2]), np.einsum("ijk,ik->ij", d, s), np.einsum("ijk,ik->ij", d, t)], axis=2)
        m = np.einsum("ij,ijk,ijl->ikl", weight, basis, basis)
        total = weight.sum(axis=1)
        good = total > 1e-12*size.max()
        m += (1e-3*np.maximum(total, 1e-300))[:, None, None]*np.eye(3)*np.array([0, 1, 1])
        m[~good] = np.eye(3)
        found = np.linalg.solve(m, np.einsum("ij,ijk,ij->ik", weight, basis, value[near])[..., None])[:, 0, 0]
        seen = np.where(weight > 0, value[near], np.nan)
        with np.errstate(all="ignore"):
            low, high = np.nanmin(np.where(good[:, None], seen, 0), axis=1), np.nanmax(np.where(good[:, None], seen, 0), axis=1)
        result[start:start+2000] = np.where(good, np.clip(found, low, high), value[near[:, 0]])
    return result


def text(array, kind):
    return base64.b64encode(np.asarray(array).astype(kind).tobytes()).decode("ascii")


def pressure(velocity):
    return 1-(velocity**2).sum(axis=1)


def small(values):
    """Pressure coefficients as whole numbers of 1/8000, -32768 where there is none."""
    return text(np.where(np.isfinite(values), np.clip(np.nan_to_num(values), -4, 1)*8000, -32768), "<i2")


def mesh_data(shape):
    return dict(position=text(shape.points, "<f4"), index=text(shape.faces, "<u4"), triangles=len(shape.faces), tip=float(shape.points[:, 1].max()))


def results(folder):
    """What the page needs from the output of one run."""
    folder = Path(folder)
    if not (folder/"flow.json").exists():
        raise FlowError(f"no results in {folder}")
    run = json.loads((folder/"flow.json").read_text(encoding="utf-8"))
    wing = read_wing(folder/"wing.txt")
    shape, first, h = in_space(wing), run["runs"][0], 1/run["cells_per_chord"]
    wall = np.concatenate([table(f) for f in sorted(folder.glob("flow-wall-*.csv"))])
    at, area = columns(wall, "xyz"), columns(wall, ("area_x", "area_y", "area_z"))
    size, value = np.linalg.norm(area, axis=1), pressure(columns(wall, "uvw"))
    out = -area/np.maximum(size, 1e-300)[:, None]
    points = table(folder/"flow-points.csv")
    speed = columns(points, "uvw")
    speed[points["cell"] < 0] = np.nan
    place, cuts, start = columns(points, "xyz"), [], 0
    rows = np.unique(np.floor(at[:, 1]/h).astype(int))
    for part in STATIONS:
        y = part*wing.tip
        many = len(RINGS)*AROUND
        # The pieces of wall in the row of cells nearest to the section.
        row = rows[np.abs((rows+.5)*h-y).argmin()]
        here = (np.floor(at[:, 1]/h).astype(int) == row) & (size > .05*h*h) & (np.abs(out[:, 1]) < .9)
        middle = (row+.5)*h
        e = np.array([np.interp(middle, wing.stations[:, 0], wing.stations[:, c]) for c in (1, 2)])
        d = columns(wall[here], "xz")-[1+wing.lean*middle, wing.rise*middle]
        along, above = 1+d@e/(e@e), out[here, 2]*e[0]-out[here, 0]*e[1] > 0
        sides = [np.round(np.column_stack([along, value[here]])[side][np.argsort(along[side])], 4).tolist() for side in (above, ~above)]
        cuts.append(dict(part=part, y=y, rings=len(RINGS), around=AROUND, position=text(place[start:start+many], "<f4"), value=small(pressure(speed[start:start+many])),
                         upper=sides[0], lower=sides[1]))
        start += many
    angle = math.radians(first["alpha"])
    down = speed[start:, 2]*math.cos(angle)-speed[start:, 0]*math.sin(angle)     # across the flight path, upwards
    wide = len(np.unique(place[start:, 1]))
    wake = dict(rings=wide, around=len(down)//wide, position=text(place[start:], "<f4"), up=text(np.nan_to_num(down), "<f4"), across=text(np.nan_to_num(speed[start:, 1]), "<f4"))
    lines = np.concatenate([table(f) for f in sorted(folder.glob("flow-lines-*.csv"))])
    kept = []
    for k in range((len(STATIONS)+len(BESIDE))*len(HEIGHTS)):
        line = lines[lines["line"] == k]
        if len(line) < 2:
            continue
        p = columns(line, "xyz")
        far = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
        step = np.unique(np.r_[np.searchsorted(far, np.arange(0, far[-1], .03)), len(p)-1])
        kept.append(dict(station=k//len(HEIGHTS), height=k%len(HEIGHTS), position=text(p[step], "<f4")))
    low, span = at.min(axis=0), np.ptp(at, axis=0)
    return dict(mesh=mesh_data(shape)|dict(value=small(on_mesh(shape, at, out, size, value, h))),
                cells=dict(low=low.tolist(), span=span.tolist(), size=h, position=text((at-low)/span*65535, "<u2"), value=small(value)),
                cuts=cuts, wake=wake, lines=kept, load=np.round(np.column_stack([np.array(first["y"])/wing.tip, 2*np.array(first["circulation"])]), 5).tolist(),
                run=dict(alpha=first["alpha"], lift=first["cl_circulation"], aspect=run["aspect"], cells=run["cells"], chord=run["cells_per_chord"], pieces=len(at), fit=run.get("fit", 0)))       # results from before the better fit at the nose do not name it


def read_wing(path):
    """The wing that `write_wing` wrote."""
    from .surface_mesh import SurfaceMesh, Wing
    words = iter(Path(path).read_text(encoding="utf-8").split())
    kind = next(words, ""), next(words, "")
    if kind not in (("telltale-wing", "1"), ("telltale-wing", "2")):
        raise FlowError(f"not a prepared wing: {path}")

    def numbers(rows, columns, kind=float):
        return np.array([kind(next(words)) for _ in range(rows*columns)]).reshape(rows, columns)
    tip, lean, rise, area, sheet = numbers(1, 5)[0]
    stations = numbers(int(next(words)), 5 if kind[1] == "1" else 7)       # the first version had no nose
    points = numbers(int(next(words)), 3)
    faces = numbers(int(next(words)), 3, int)
    return Wing(SurfaceMesh(points, faces, np.zeros(len(faces), int)), tip, lean, rise, area, sheet, stations)


def write_page(path, data, name):
    """One file with everything in it, which opens without a network."""
    page = (Path(__file__).with_name("viewer.html")).read_text(encoding="utf-8")
    data = json.dumps(dict(data, name=name), separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
    Path(path).write_text(page.replace("/*DATA*/null", data), encoding="utf-8", newline="\n")


def run(source, folder, **settings):
    """What `aero flow` does: solve, or with no `source` only write the page again. Returns the lines to print."""
    folder = Path(folder)
    if find_spec("scipy") is None:
        raise FlowError("this needs scipy: python -m pip install scipy")
    if source is not None:
        solve(source, folder, **settings)
    data = results(folder)
    write_page(folder/"view.html", data, Path(source).stem if source is not None else folder.resolve().name)
    r = data["run"]
    return [f"lift coefficient {r['lift']:.4f} at {r['alpha']:g} degrees, aspect ratio {r['aspect']:.4g}",
            f"{r['cells']} cells, {r['chord']} per root chord at the wing", f"Open {(folder/'view.html').resolve()}"]


__all__ = ["FlowError", "MeshError", "read_wing", "results", "run", "solve", "write_page"]
