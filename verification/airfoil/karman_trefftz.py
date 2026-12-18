"""Check airfoils given by points against exact Kármán–Trefftz flows.

A Kármán–Trefftz section maps a circle to an airfoil with a finite
trailing-edge angle, and optionally camber. Its flow is known exactly, so the
lift condition at a wedge-shaped trailing edge and the free-air outer
boundary can be checked where no other exact answer exists.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import copy
import csv
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import mapped
from aeroflow.checks import check, order
from aeroflow.parallel import workers

ROOT = Path(__file__).resolve().parents[2]
SHIFTS = {"centered": [0, 0], "shifted": [.37, -.23], "shifted-2": [.1, .45]}


class Section:
    """z = k (n (1+r)/(1-r) + shift), r = ((ζ-1)/(ζ+1))^n, on |ζ - c| = R through ζ = 1."""

    def __init__(self, angle_deg, thickness=.1, camber=0., chord=4.):
        self.n = 2-math.radians(angle_deg)/math.pi
        self.c = complex(-thickness, camber)
        self.radius = abs(1-self.c)
        self.beta = math.asin(camber/self.radius)
        self.k, self.shift = 1., 0.
        # The nose is where the upper side crosses y = 0, found by bisection.
        upper = lambda t: self.raw(self.circle(t)).imag
        a, b = math.pi/2, 3*math.pi/2
        for _ in range(80):
            m = (a+b)/2
            a, b = (m, b) if upper(m) > 0 else (a, m)
        self.nose = b
        te, le = self.raw(1+0j).real, self.raw(self.circle(b)).real
        self.k, self.shift = chord/(te-le), -(te+le)/2

    def circle(self, t):
        return self.c+self.radius*np.exp(1j*(t-self.beta))

    def raw(self, q):
        r = ((q-1)/(q+1))**self.n
        return self.n*(1+r)/(1-r)

    def z(self, t):
        return self.k*(self.raw(self.circle(t))+self.shift)

    def circulation(self, alpha, speed=1.):
        return 4*math.pi*self.radius*self.k*speed*math.sin(alpha+self.beta)

    def cp(self, t, alpha):
        q = self.circle(t)
        w = q-self.c
        gamma = 4*math.pi*self.radius*math.sin(alpha+self.beta)
        flow = np.exp(-1j*alpha)-self.radius**2*np.exp(1j*alpha)/w**2+1j*gamma/(2*math.pi*w)
        r = (q-1)/(q+1)
        slope = 4*self.n**2*r**(self.n-1)/(q+1)**2/(1-r**self.n)**2
        return 1-abs(flow/slope)**2

    def points(self, count):
        """Vertices equally spaced in circle angle, and the exact Cp at panel midpoints."""
        t = np.r_[np.linspace(0, self.nose, count//2+1), np.linspace(self.nose, 2*math.pi, count//2+1)[1:-1]]
        z = self.z(t)
        pts = [[float(p.real), float(p.imag)] for p in z]
        pts[0][1] = pts[count//2][1] = 0.
        return pts, (t+np.r_[t[1:], 2*math.pi])/2


def joukowski_points(geometry):
    n = geometry["panels"]
    pts = [[p.real, p.imag] for p in (mapped(math.tau*k/n, geometry) for k in range(n))]
    pts[0][1] = pts[n//2][1] = 0.
    return pts


def solve(exe, root, name, case):
    config, out = root/f"{name}.json", root/name
    config.write_text(json.dumps(dict(case, case_id=name)), encoding="utf-8")
    proc = subprocess.run([exe, "--case", config, "--out", out], capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(f"{name}: {proc.stdout} {proc.stderr}")
    result = json.loads((out/"result.json").read_text(encoding="utf-8"))
    diag = json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))
    assert result["status"] == "converged"
    with (out/"surface.csv").open(newline="", encoding="utf-8") as stream:
        surface = list(csv.DictReader(stream))
    return result, diag, surface


def base_case(cells, shift, alpha_deg):
    case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
    del case["boundary_layer"]
    case["freestream"]["angle_of_attack_deg"] = alpha_deg
    case["grid"] = dict(cells=[cells, cells], translation_fraction=shift)
    case["domain"]["farfield"] = "free_air"
    return case


def section_run(exe, root, label, section, cells, placement, alpha_deg=5., panels=1024, frame=None):
    pts, theta = section.points(panels)
    case = base_case(cells, SHIFTS[placement], alpha_deg)
    case["reference"].update(length=4., area=4.)
    case["geometry"] = dict(kind="airfoil_points", center=[0, 0], points=pts, wall_tag="wall")
    if frame:
        case["geometry"].update(nose_index=panels//2, frame=frame)
    result, diag, surface = solve(exe, root, f"{label}-{cells}-{placement}-{frame or 'given'}", case)
    alpha = math.radians(alpha_deg)
    exact = section.circulation(alpha)
    cp = np.array([float(r["cp"]) for r in surface])
    error = cp-section.cp(theta, alpha)
    z = np.array([complex(*p) for p in pts])
    length = abs(np.roll(z, -1)-z)
    midpoints(surface, pts, diag)
    x = (np.array([float(r["x"]) for r in surface])-diag["center"][0]+2)/4
    body = (x > .02) & (x < .95)
    rms = lambda mask: float(np.sqrt((length*error**2)[mask].sum()/length[mask].sum()))
    return dict(gamma_error=(diag["circulation"]-exact)/exact, cp_rms=rms(body), cp_all=rms(x >= 0),
                trailing=float(1-x[(abs(error) > .05) & (x > .5)].min()), drag=result["coefficients"]["drag_pressure"],
                angle=diag["trailing_edge_angle_deg"], x=x, cp=cp, exact=cp-error, updates=diag["farfield_updates"],
                frame=diag.get("frame_angle_deg"))


def midpoints(surface, pts, diag):
    """Each surface row is the midpoint of the given panel, moved with the body."""
    cx, cy = diag["center"]
    assert len(surface) == len(pts)
    for r, a, b in zip(surface, pts, pts[1:]+pts[:1]):
        assert abs(float(r["x"])-cx-(a[0]+b[0])/2) < 1e-12 and abs(float(r["y"])-cy-(a[1]+b[1])/2) < 1e-12
        assert r["analytic_cp"] == ""


FAR_FIELDS = ("analytic", "free_air", "uniform_plus_circulation")


def far_field_runs(exe, root, pool):
    """Start far_field's solves in pool."""
    runs = {}
    for far in FAR_FIELDS:
        case = base_case(160, SHIFTS["shifted"], 5.)
        case["domain"]["farfield"] = far
        runs[far] = pool.submit(solve, exe, root, f"joukowski-{far}", case)
    # The same shape as points uses the wedge fit at a 0.07° trailing edge.
    case = base_case(160, SHIFTS["shifted"], 5.)
    pts = joukowski_points(case["geometry"])
    case["geometry"] = dict(kind="airfoil_points", center=[0, 0], points=pts, wall_tag="wall")
    case["solver"].pop("wall_velocity_fit")
    runs["points"] = pool.submit(solve, exe, root, "joukowski-points", case), pts
    return runs


def far_field(runs):
    """free_air on the Joukowski airfoil against the exact boundary and the plain vortex."""
    found = {}
    for far in FAR_FIELDS:
        result, diag, _ = runs[far].result()
        found[far] = (diag["circulation"], result["coefficients"]["lift"])
        exact_circulation = diag["analytic_circulation"]
    exact = found["analytic"]
    for far in ("free_air", "uniform_plus_circulation"):
        gamma, lift = found[far]
        limit = dict(below=2e-5) if far == "free_air" else {}
        check(f"Joukowski 160², 5°, {far} against the exact boundary: circulation, relative",
              (gamma-exact[0])/exact[0], **limit)
    points, pts = runs["points"]
    _, diag, surface = points.result()
    check("Joukowski 160², 5°, map with the cusp condition: circulation against exact, relative",
          found["free_air"][0]/exact_circulation-1)
    check("Joukowski 160², 5°, points with the wedge fit: circulation against exact, relative",
          diag["circulation"]/exact_circulation-1, below=3e-3)
    midpoints(surface, pts, diag)


SECTIONS = {"symmetric": Section(16.), "cambered": Section(16., camber=.05)}
# Like NLF(1)-0416 at its tail: a 6° wedge drooped 12° by camber, so its lower side rises above the
# chord line and both walls leave the trailing edge above it. Solved turned about the trailing edge.
DROOPED = Section(6., thickness=.12, camber=.12)


def drooped(exe, root, runs):
    rows = {(n, p): runs[n, p].result() for n in (160, 320) for p in ("centered", "shifted")}
    check("drooped section: frame angle (degrees)", rows[320, "centered"]["frame"], reference=12.03, below=.05)
    for (n, p), row in rows.items():
        name = f"drooped 6° section, 12% camber, {n}², {p}, 5°, trailing-edge frame"
        check(f"{name}: circulation, relative", row["gamma_error"], below=5e-3 if n == 160 else 2.5e-3)
        check(f"{name}: Cp RMS error from 2% to 95% chord", row["cp_rms"], below=6e-3 if n == 160 else 2e-3)
        check(f"{name}: chord fraction at the trailing edge with Cp error above 0.05", row["trailing"],
              below=.01 if n == 160 else .005)
        check(f"{name}: pressure drag, exact 0", row["drag"], below=1e-3)
    order("drooped section, shifted, trailing-edge frame: Cp RMS error from 2% to 95% chord", (160, 320),
          [rows[n, "shifted"]["cp_rms"] for n in (160, 320)])
    # In the chord frame both walls leave the edge above y = 0: refused, not wrong.
    try:
        section_run(exe, root, "drooped", DROOPED, 160, "centered", frame="chord")
        refused = 0
    except RuntimeError as error:
        refused = int("trailing_edge_bisector turns the section" in str(error))
    check("drooped section in the chord frame: refused with a pointer to the trailing-edge frame, 1 = yes",
          refused, reference=1, below=.5)


def experiment(exe, root):
    grids = [(n, p) for n in (320, 160) for p in ("centered", "shifted")]
    with ThreadPoolExecutor(workers(4*len(grids)+len(FAR_FIELDS)+1)) as pool:
        # Every solve starts now, the 320² ones first. Each check below waits for its own
        # runs, in the order it always made them.
        sections = {(label, n, p): pool.submit(section_run, exe, root, label, section, n, p)
                    for n, p in grids for label, section in SECTIONS.items()}
        drooping = {(n, p): pool.submit(section_run, exe, root, "drooped", DROOPED, n, p, frame="trailing_edge_bisector")
                    for n, p in grids}
        far_field(far_field_runs(exe, root, pool))
        checked_sections({label: {(n, p): sections[label, n, p] for n in (160, 320) for p in ("centered", "shifted")}
                          for label in SECTIONS})
        drooped(exe, root, drooping)


def checked_sections(runs):
    for label in SECTIONS:
        rows = {key: run.result() for key, run in runs[label].items()}
        check(f"{label} section: trailing-edge angle (degrees)", rows[320, "centered"]["angle"],
              reference=16., below=.2)
        for (n, p), row in rows.items():
            name = f"{label} 16° section, {n}², {p}, 5°"
            check(f"{name}: circulation, relative", row["gamma_error"], below=5e-3 if n == 160 else 2.5e-3)
            check(f"{name}: Cp RMS error from 2% to 95% chord", row["cp_rms"], below=6e-3 if n == 160 else 2e-3)
            check(f"{name}: chord fraction at the trailing edge with Cp error above 0.05", row["trailing"],
                  below=.01 if n == 160 else .005)
            check(f"{name}: pressure drag, exact 0", row["drag"], below=1e-3)
        order(f"{label} section, shifted: Cp RMS error from 2% to 95% chord", (160, 320),
              [rows[n, "shifted"]["cp_rms"] for n in (160, 320)])


def plot(exe, root, path):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.1), layout="constrained")
    fig.suptitle("Airfoils given by points against exact Kármán–Trefftz flows · 5°, free-air boundary")
    runs = {}

    def run(label, n, placement):
        if (label, n, placement) not in runs:
            runs[label, n, placement] = section_run(exe, root, label, SECTIONS[label], n, placement)
        return runs[label, n, placement]

    section = SECTIONS["cambered"]
    best = run("cambered", 320, "shifted")
    pts, _ = section.points(1024)
    xy = np.array(pts)
    ax = axes[0]
    ax.plot((xy[:, 0]+2)/4, xy[:, 1]/4, color=plotting.INK, lw=1.2)
    ax.fill((xy[:, 0]+2)/4, xy[:, 1]/4, color=plotting.GRID)
    ax.set(aspect="equal", xlabel="x/c", ylabel="y/c", title="Cambered section, 16° trailing edge")
    ax = axes[1]
    for side, mask, color in (("Upper", np.arange(len(best["x"])) < 512, plotting.BLUE),
                              ("Lower", np.arange(len(best["x"])) >= 512, plotting.ORANGE)):
        ax.plot(best["x"][mask], best["cp"][mask], color=color, label=side)
    ax.plot(best["x"], best["exact"], ls="none", marker=".", ms=1.5, color=plotting.INK, label="Exact")
    ax.invert_yaxis()
    ax.set(xlabel="x/c", ylabel="Pressure coefficient", title="Surface pressure, 320², shifted grid")
    ax.legend(frameon=False)
    ax = axes[2]
    grids = (120, 160, 240, 320)
    for label, color in zip(SECTIONS, (plotting.TEAL, plotting.PURPLE)):
        for placement, marker in (("centered", "o"), ("shifted", "s"), ("shifted-2", "^")):
            errors = [abs(run(label, n, placement)["gamma_error"]) for n in grids]
            ax.loglog(grids, errors, marker=marker, color=color, ls="-" if placement == "centered" else "--",
                      label=f"{label.capitalize()}, {placement.replace('-2', ' again')}")
    ax.loglog(grids, [3e-3*160/n for n in grids], color=plotting.MUTED, lw=1, ls=":", label="First order")
    ax.set(xlabel="Cells per side", ylabel="|Circulation error| / exact", title="Lift under refinement")
    ax.set_xticks(grids, [str(n) for n in grids])
    ax.minorticks_off()
    ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.02, .5))
    ax.grid(True, which="both", alpha=.3)
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    exe = args.executable.resolve()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        if args.plot:
            plot(exe, root, args.plot)
        else:
            experiment(exe, root)
