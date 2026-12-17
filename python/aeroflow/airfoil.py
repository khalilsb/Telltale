"""Run native airfoil cases and check their inputs, ownership and balances."""
import cmath
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess

# Shipped cases live in the source tree (use an editable install).
CASES = Path(__file__).resolve().parents[2]/"verification"/"joukowski"


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def baseline():
    return json.loads((CASES/"fixed-trip.json").read_text())


def mapped(angle, geometry):
    offset = geometry["circle_offset"]
    zeta = (1 + offset)*cmath.exp(1j*angle) - offset
    return geometry["map_scale"]*(zeta + 1/zeta)


def polygon(case):
    """Closed wall vertices from the trailing edge over the upper side and back."""
    geom = case["geometry"]
    if geom["kind"] == "airfoil_points":
        vertices = [complex(x, y) for x, y in geom["points"]]
        return vertices+vertices[:1]
    n = geom["panels"]
    vertices = [mapped(math.tau*i/n, geom) for i in range(n+1)]
    vertices[-1] = vertices[0]
    vertices[n//2] = complex(vertices[n//2].real, 0.)
    return vertices


def solve_frame(case, vertices):
    """The wall vertices as the native solver places them, and its grid lines.

    The trailing_edge_bisector frame turns the section about its trailing edge until the
    bisector of its two walls points along -x (src/airfoil.cpp, solve_airfoil). With the nose
    given by index, the grid gains a line through the leftmost vertex, and always one at y=0.
    """
    geom = case["geometry"]
    vertices = list(vertices)
    if geom.get("frame") == "trailing_edge_bisector":
        te = vertices[0]
        walls = (vertices[1]-te)/abs(vertices[1]-te)+(vertices[-2]-te)/abs(vertices[-2]-te)
        spin = cmath.rect(1., -cmath.phase(-walls))
        vertices = [te]+[te+(z-te)*spin for z in vertices[1:-1]]+[te]
    return vertices, grid_lines(case, vertices)


def grid_lines(case, vertices):
    """Grid lines relative to the centre, as native grid() builds them for these vertices."""
    grid = []
    for axis,n in enumerate(case["grid"]["cells"]):
        a,b = case["domain"]["lower"][axis],case["domain"]["upper"][axis]
        h = (b-a)/n
        grid.append([a-case["geometry"]["center"][axis]+i*h for i in range(n+1)])
    h = max(f[1]-f[0] for f in grid)
    y = grid[1]
    lines = [0.]
    if case["geometry"].get("nose_index") is not None:
        front = min(vertices[:-1], key=lambda z: z.real).imag
        if abs(front) > 1e-9*h:
            lines.insert(0, front)
    for line in lines:
        nearest = min(range(len(y)), key=lambda i: abs(y[i]-line))
        if abs(y[nearest]-line) < 1e-9*h:
            y[nearest] = line
        else:
            y.append(line)
            y.sort()
    return grid


def check_ownership(case, vertices, dst, diag):
    case = dict(case, geometry=dict(case["geometry"], center=diag["center"]))
    vertices, grid = solve_frame(case, vertices)
    used = [0.]*len(case["wall_normal_speed"])
    rho = case["freestream"]["density"]
    fluxes = []
    for r in records(dst/"prescribed_wall_flux.csv"):
        p = int(r["panel"])
        length, flux = float(r["length"]), float(r["cv_mass_flux"])
        edge = vertices[p+1]-vertices[p]
        start = vertices[p]+edge*used[p]/abs(edge)
        end = start+edge*length/abs(edge)
        for k,faces,lo,hi in ((int(r["cell_i"]),grid[0],start.real,end.real),
                              (int(r["cell_j"]),grid[1],start.imag,end.imag)):
            assert 0 <= k < len(faces)-1
            assert faces[k]-1e-12 <= min(lo,hi) and max(lo,hi) <= faces[k+1]+1e-12
        assert length > 0
        assert abs(flux+length*rho*case["wall_normal_speed"][p]) < 1e-14
        used[p] += length
        fluxes.append(flux)
    assert all(abs(length-abs(b-a))<1e-12 for length,a,b in zip(used,vertices,vertices[1:]))
    assert abs(math.fsum(fluxes)-diag["wall_mass_flux"]) < 1e-12


def run(exe, root, case, vertices, name, speeds, *, replay=None):
    cfg, dst = root/f"{name}.json", root/name
    case = dict(case, case_id=name)
    if speeds is not None:
        case["wall_normal_speed"] = speeds
    if replay is None:
        cfg.write_text(json.dumps(case, indent=2), encoding="utf-8")
        subprocess.run([exe, "--case", cfg, "--out", dst], check=True)
    else:
        saved = replay/cfg.name
        if json.loads(saved.read_text(encoding="utf-8"))!=case:
            raise ValueError(f"Feedback replay diverged at {saved}")
        shutil.copyfile(saved,cfg)
        shutil.copytree(replay/name,dst)
    result = json.loads((dst/"result.json").read_text())
    diag = json.loads((dst/"diagnostics.json").read_text())
    assert result["status"] == "converged"
    if speeds is not None:
        check_ownership(case, vertices, dst, diag)
    residual = result["convergence"]
    assert residual["outer_residual"] <= case["solver"]["nonlinear_tolerance"]
    assert max(residual[k] for k in ("kutta_residual","wake_jump_residual")) < 1e-10
    wake_flux = diag.get("viscous_wake_mass_flux",0.)
    assert abs(diag["wall_mass_flux"]+diag["farfield_mass_flux"]+wake_flux) <= case["solver"]["mass_balance_tolerance"]
    if "displacement" in case["wake"]:
        wake = case["wake"]["displacement"]
        velocities = wake["normal_speed"]
        volume = wake["length_over_c"]*case["reference"]["length"]*math.fsum(velocities)/len(velocities)
        assert abs(wake_flux+case["freestream"]["density"]*volume)<1.e-12
    surface = records(dst/"surface.csv")
    u = case["freestream"]["speed"]
    for i,r in enumerate(surface):
        vn = speeds[i] if speeds is not None else 0.
        assert abs(1-(float(r["tangential_speed"])/u)**2-(vn/u)**2-float(r["cp"])) < 1e-13
    return dict(**result["coefficients"], gamma=diag["circulation"], wall=diag["wall_mass_flux"],
                far=diag["farfield_mass_flux"], **residual), surface
