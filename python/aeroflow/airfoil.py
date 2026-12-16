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


def check_ownership(case, vertices, dst, diag):
    grid = []
    for axis,n in enumerate(case["grid"]["cells"]):
        a,b = case["domain"]["lower"][axis],case["domain"]["upper"][axis]
        h = (b-a)/n
        grid.append([a-diag["center"][axis]+i*h for i in range(n+1)])
    y = grid[1]
    nearest = min(range(len(y)), key=lambda i: abs(y[i]))
    if abs(y[nearest]) < 1e-9*max(f[1]-f[0] for f in grid):
        y[nearest] = 0.
    else:
        y.append(0.)
        y.sort()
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
