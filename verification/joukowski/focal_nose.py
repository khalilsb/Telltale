"""Check the square-root nose fit against the exact airfoil flow.

The replay below is written from the equations in docs/theory/05-leading-edge.md.
It uses the exported cell field and a QR solve, and shares no code or
intermediate data with the native fit.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import baseline, polygon
from aeroflow.checks import check, order
from aeroflow.parallel import workers
from nose_conditioning import configurations
from pressure_budget import panel_forces

REACH, ORDER, WALL_WEIGHT = 3.5, 3, 10.
FITS = dict(quadratic="tapered_shared_nose", combined="constrained_cubic_nose", focal="focal_nose")
# Incidence (degrees) and cells per side, beyond the 1° study.
INCIDENCES = ((1, 80), (1, 160), (5, 160), (5, 320), (8, 320))
PLACEMENTS = dict(centered=[0, 0], shifted=[.37, -.23])


def smooth(x):
    x = np.clip(x, 0., 1.)
    return x*x*(3.-2.*x)


def generate(solve, root, configs, fits=("focal_nose",), alpha=None):
    """Solve each configuration. Only the wall fit differs between cases.

    Giving alpha changes the incidence, drops the boundary layer and adds the
    incidence to the case name.
    """
    root.mkdir(parents=True, exist_ok=True)

    def one(job):
        (n, side, offset), fit = job
        case = baseline()
        case["grid"].update(cells=[n, n], translation_fraction=offset)
        case["case_id"] = f"{side}-{n}-{fit}"
        case["boundary_layer"]["transition_length_over_c"] = .01
        if alpha is not None:
            del case["boundary_layer"]
            case["freestream"]["angle_of_attack_deg"] = alpha
            case["case_id"] = f"a{alpha}-{case['case_id']}"
        case["solver"]["wall_velocity_fit"] = fit
        cfg = root/f"{case['case_id']}.json"
        cfg.write_text(json.dumps(case, indent=2))
        subprocess.run([solve, "--case", cfg, "--out", cfg.with_suffix(""), "--field", "--check-reconstruction"],
                       check=True, stdout=subprocess.DEVNULL)
    jobs = [(c, f) for c in configs for f in fits]
    with ThreadPoolExecutor(workers(len(jobs))) as pool:
        list(pool.map(one, jobs))


class Airfoil:
    """Exact flow about the symmetric Joukowski airfoil in body coordinates."""

    def __init__(self, case):
        geom, flow = case["geometry"], case["freestream"]
        self.scale, self.offset = geom["map_scale"], geom["circle_offset"]
        self.speed, self.alpha = flow["speed"], np.radians(flow["angle_of_attack_deg"])
        self.radius = 1+self.offset
        self.circulation = 4*np.pi*self.speed*self.scale*self.radius*np.sin(self.alpha)
        self.chord, self.area = case["reference"]["length"], case["reference"]["area"]
        self.vertices = np.asarray(polygon(case))
        edge = np.diff(self.vertices)
        self.mid, self.length = (self.vertices[1:]+self.vertices[:-1])/2, abs(edge)
        self.tangent = edge/self.length
        self.x = (self.mid.real-self.vertices.real.min())/self.chord
        self.theta = 2*np.pi*(np.arange(len(edge))+.5)/len(edge)

    def circle(self, z):
        q = z/(2*self.scale)
        root = np.sqrt(q*q-1+0j)
        a, b = q+root+self.offset, q-root+self.offset
        return np.where(abs(a) > abs(b), a, b)

    def potential(self, z):
        w = self.circle(z)
        field = self.scale*(w*np.exp(-1j*self.alpha)+self.radius**2*np.exp(1j*self.alpha)/w)
        return self.speed*field.real+self.circulation*(.5-np.mod(np.angle(w), 2*np.pi)/(2*np.pi))

    def wall_speed(self):
        w = self.radius*np.exp(1j*self.theta)
        zeta = w-self.offset
        slope = 1-1/zeta**2
        velocity = (self.speed*(np.exp(-1j*self.alpha)-np.exp(1j*self.alpha)*self.radius**2/w**2)
                    + 1j*self.circulation/(2*np.pi*self.scale*w))/slope
        tangent = slope*1j*w
        return (velocity*tangent/abs(tangent)).real

    def inside(self, z):
        a, b = self.vertices[:-1], self.vertices[1:]
        straddles = (a.imag > z.imag[:, None]) != (b.imag > z.imag[:, None])
        with np.errstate(divide="ignore", invalid="ignore"):
            cross = a.real+(z.imag[:, None]-a.imag)*(b-a).real/(b-a).imag
        return (straddles & (cross > z.real[:, None])).sum(1) % 2 == 1

    def focus(self):
        """Nose focus and inward axis from three vertices."""
        k = len(self.mid)//2
        nose, a, b = self.vertices[k], self.vertices[k-1]-self.vertices[k], self.vertices[k+1]-self.vertices[k]
        matrix = np.array([[a.real, a.imag], [b.real, b.imag]])
        centre = complex(*np.linalg.solve(matrix, [abs(a)**2/2, abs(b)**2/2]))
        return nose+centre/2, centre/abs(centre)


def nose_speed(airfoil, p, h, z, phi, wall_speed=None, focus=None, degree=ORDER, polynomial=False,
               reach=REACH, wall_weight=WALL_WEIGHT):
    """Tangential speed on panel p for each column of phi, and the noise gain."""
    point, axis = focus or airfoil.focus()
    mid, tangent = airfoil.mid[p], airfoil.tangent[p]
    if polynomial:
        def omega(v): return (v-mid)/h
        def slope(v): return np.full_like(v, 1/h)
    else:
        def omega(v): return np.sqrt(-(v-point)/(axis*h))
        def slope(v): return -1/(2*axis*h*omega(v))
    scale = 1/(h*slope(np.array([mid]))[0]*tangent)
    def local(v): return (omega(v)-omega(mid))*scale
    r = abs(z-mid)/h
    near = r < reach
    q = np.flatnonzero(abs(airfoil.mid-mid)/h < reach)
    wall = airfoil.mid[q]
    normal = -1j*airfoil.tangent[q]
    k = np.arange(1, degree+1)
    cells = local(z[near])[:, None]**k
    walls = k*local(wall)[:, None]**(k-1)*(slope(wall)*scale*h*normal)[:, None]
    def split(values): return np.stack((values.real, values.imag), -1).reshape(len(values), -1)
    root = np.sqrt(np.concatenate((smooth(reach-r[near])/(1+r[near]**2),
                                   wall_weight*airfoil.length[q]/h*smooth(reach-abs(wall-mid)/h))))
    matrix = np.vstack((np.column_stack((np.ones(near.sum()), split(cells))),
                        np.column_stack((np.zeros(len(q)), split(walls)))))
    unitary, upper = np.linalg.qr(root[:, None]*matrix)
    row = np.linalg.solve(upper, unitary.T)[1]*root
    phi = np.atleast_2d(phi.T).T
    value = row[:near.sum()]@phi[near]
    if wall_speed is not None:
        value = value+row[near.sum():]@(h*wall_speed[q])
    return value/h, np.linalg.norm(row[:near.sum()])


def load(path):
    case = json.loads(path.with_suffix(".json").read_text())
    airfoil = Airfoil(case)
    n = case["grid"]["cells"][0]
    h = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/n
    diag = json.loads((path/"diagnostics.json").read_text())
    result = json.loads((path/"result.json").read_text())
    assert result["status"] == "converged" and diag["cells"] == [n, n]
    x, y, phi = np.genfromtxt(path/"field.csv", skip_header=1, delimiter=",", usecols=(2, 3, 8)).T
    z = x+1j*y-complex(*diag["center"])
    near = (z.real < airfoil.vertices.real.min()+.1*airfoil.chord+5*h) & (abs(z-airfoil.mid[airfoil.x.argmin()]) < .2*airfoil.chord+5*h)
    z, phi = z[near], phi[near]
    fluid = ~airfoil.inside(z)
    return case, airfoil, h, z[fluid], phi[fluid], diag, result


def loads(airfoil, speed):
    """Pressure drag and lift coefficients of a tangential speed."""
    cp = 1-(speed/airfoil.speed)**2
    total = (panel_forces(airfoil.vertices, 1., airfoil.alpha, airfoil.area)@cp)
    return total.real, total.imag


def analyze(path, tolerance=1.e-9):
    """Replay one case. Return its row and the leading-edge speeds."""
    case, airfoil, h, z, phi, diag, result = load(path)
    speed, cp = np.loadtxt(path/"surface.csv", skiprows=1, delimiter=",", usecols=(4, 5)).T
    exact = airfoil.wall_speed()
    core = np.flatnonzero(airfoil.x <= .05)
    fits = [nose_speed(airfoil, p, h, z, np.column_stack((phi, airfoil.potential(z)))) for p in core]
    replayed = np.array([f[0] for f in fits])
    check(f"1° {path.name}, replayed wall speed against C++, largest difference",
          abs(replayed[:, 0]-speed[core]).max(), below=tolerance)
    native_exact = np.loadtxt(path/"reconstruction.csv", skiprows=1, delimiter=",", usecols=3)
    check(f"1° {path.name}, replayed exact-field pressure against C++, largest difference",
          abs(1-(replayed[:, 1]/airfoil.speed)**2-native_exact[core]).max(), below=tolerance)
    cl = 2*diag["analytic_circulation"]/(airfoil.area*airfoil.speed)
    drag, lift = loads(airfoil, speed)
    np.testing.assert_allclose((drag, lift), [result["coefficients"][k] for k in ("drag_pressure", "lift")],
                               rtol=0, atol=1.e-11)
    weights = panel_forces(airfoil.vertices, 1., airfoil.alpha, airfoil.area)
    return dict(pressure_drag=drag, lift_error=lift-cl, cp_rms=diag["cp_rms"],
                exact_drag=(weights@native_exact).real, exact_lift_error=(weights@native_exact).imag-cl,
                max_speed_error=abs(speed-exact)[core].max(),
                exact_max_speed_error=abs(replayed[:, 1]-exact[core]).max(),
                max_gain=max(f[1] for f in fits)), airfoil, speed, replayed[:, 1]


def check_wall_source():
    """Refine the fit of one source inside the nose, whose wall flux is known.

    The fit is linear in the potential and the wall flux, so this isolates the
    flux rows that carry displacement forcing. Errors are relative to the
    largest wall speed of the source.
    """
    airfoil = Airfoil(baseline())
    source = airfoil.focus()[0]+.1875
    velocity = 1/(airfoil.mid-source)
    normal, exact = (velocity*-1j*airfoil.tangent).real, (velocity*airfoil.tangent).real
    core = np.flatnonzero(airfoil.x < .02)
    cells, errors = (320, 640, 1280), []
    for n in cells:
        h = 10/n
        centres = (np.arange(-n//15, n//15)+.2)*h
        z = (centres[:, None]*1j+centres[:, None].T-2).ravel()
        z = z[~airfoil.inside(z)]
        phi = np.log(abs(z-source))
        with_flux, without = (max(abs(nose_speed(airfoil, p, h, z, phi, wall)[0][0]-exact[p]) for p in core)
                              / abs(exact[core]).max() for wall in (normal, None))
        errors.append(with_flux)
        check(f"Source inside the nose, {n} cells: relative wall speed error if its wall flux is ignored",
              without, above=.1)
    order("Source inside the nose: relative wall speed error with its wall flux", cells, errors, above=2.)


def incidence_rows(root):
    """Collect loads and pressure errors away from the 1° design case."""
    rows = []
    for alpha, n in INCIDENCES:
        for side in PLACEMENTS:
            for fit, name in FITS.items():
                path = root/f"a{alpha}-{side}-{n}-{name}"
                diag, result = (json.loads((path/f"{f}.json").read_text()) for f in ("diagnostics", "result"))
                assert result["status"] == "converged" and diag["wall_velocity_fit"] == name
                area, loads = diag["reference"]["area"], result["coefficients"]
                rows.append(dict(alpha=alpha, grid=n, placement=side, fit=fit, pressure_drag=loads["drag_pressure"],
                                 lift_error=loads["lift"]-2*diag["analytic_circulation"]/area, cp_rms=diag["cp_rms"]))
    return rows


def write(rows, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def study(root):
    rows, curves = [], {}
    earlier = Path(__file__).with_name("nose-conditioning.csv")
    with earlier.open(newline="") as stream:
        old = {(int(r["grid"]), r["placement"], r["fit"]): r for r in csv.DictReader(stream)}
    for n, side, _ in configurations():
        row, airfoil, speed, exact_fit = analyze(root/f"{side}-{n}-focal_nose")
        for fit in ("quadratic", "combined"):
            r = old[n, side, fit]
            rows.append(dict(grid=n, placement=side, fit=fit, **{k: float(r[k]) if k in r else "" for k in row}))
        rows.append(dict(grid=n, placement=side, fit="focal", **row))
        if (n, side) == (320, "centered"):
            curves["airfoil"], curves["focal_nose"], curves["exact_fit"] = airfoil, speed, exact_fit
    for fit in ("tapered_shared_nose", "constrained_cubic_nose"):
        curves[fit] = np.loadtxt(root/f"centered-320-{fit}/surface.csv", skiprows=1, delimiter=",", usecols=4)
    return rows, curves


LABELS = dict(quadratic="Quadratic", combined="Constrained cubic", focal="Square-root coordinate")
COLORS = dict(quadratic=plotting.ORANGE, combined=plotting.GOLD, focal=plotting.BLUE)


def plot_fits(rows, curves, path):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    fig.suptitle("Leading-edge wall speed with three fits · Joukowski airfoil at 1°")
    airfoil = curves["airfoil"]
    exact = airfoil.wall_speed()
    upper = (airfoil.mid.imag > 0) & (airfoil.x < .1)
    ax, err = axes[0]
    ax.plot(airfoil.x[upper], abs(exact[upper]), color=plotting.INK, lw=1.2, label="Exact", zorder=5)
    for name, fit in (("tapered_shared_nose", "quadratic"), ("constrained_cubic_nose", "combined"), ("focal_nose", "focal")):
        speed = curves[name]
        ax.plot(airfoil.x[upper], abs(speed[upper]), color=COLORS[fit], label=LABELS[fit])
        err.plot(airfoil.x[upper], 100*abs(speed-exact)[upper], color=COLORS[fit], label=LABELS[fit])
    ax.set(title="Upper surface, solved field, 320 × 320", xlabel="Chord position  x/c", ylabel="Wall speed / U∞", xlim=(0, .1))
    err.set(title="Size of the wall speed error", xlabel="Chord position  x/c", ylabel="Error, % of U∞", xlim=(0, .1),
            yscale="log", ylim=(1e-3, 20))
    ax.legend(); err.legend()
    ax, grid = axes[1]
    sides = ("centered", "shifted", "x_only", "y_only", "diagonal", "near_seam")
    for i, fit in enumerate(LABELS):
        values = [next(r["pressure_drag"] for r in rows if (r["grid"], r["placement"], r["fit"]) == (320, s, fit)) for s in sides]
        ax.plot(np.arange(6)+.12*(i-1), np.multiply(values, 1e3), "o", ms=6, color=COLORS[fit], label=LABELS[fit])
        for side, dash in (("centered", "o-"), ("shifted", "s--")):
            grid.loglog((240, 320, 400), [1e3*abs(next(r["pressure_drag"] for r in rows
                        if (r["grid"], r["placement"], r["fit"]) == (n, side, fit))) for n in (240, 320, 400)],
                        dash, color=COLORS[fit], label=f"{LABELS[fit]}, {side}", ms=5)
    ax.axhline(0, color=plotting.MUTED, lw=1)
    ax.set_xticks(range(6), ["Centered", "Shifted", "x only", "y only", "Diagonal", "Near seam"])
    ax.set(title="Six grid placements, 320 × 320", ylabel="Inviscid pressure drag × 10³ (exact 0)")
    ax.legend()
    grid.set_xticks((240, 320, 400), ["240", "320", "400"]); grid.minorticks_off()
    grid.set(title="Grid refinement", xlabel="Cells per side", ylabel="|Inviscid pressure drag| × 10³")
    grid.set_ylim(top=80)
    grid.legend(ncol=2, fontsize=7.5, loc="upper center")
    for ax in axes.flat:
        ax.grid(alpha=.5)
    plotting.save(fig, path)


def plot_theory(path):
    """Why the coordinate matters, using exact potentials only."""
    plt = plotting.pyplot()
    case = baseline()
    airfoil = Airfoil(case)
    point, axis = airfoil.focus()
    h = 10/320
    fig, axes = plt.subplots(2, 2, figsize=(11, 9), layout="constrained")
    fig.suptitle("The nose in physical and square-root coordinates")
    centres = (np.arange(-80, 40)+.5)*h
    z = (centres[:, None]*1j+centres[:, None].T).ravel()
    z = z[~airfoil.inside(z)]
    p = np.flatnonzero(airfoil.x < .004)[0]
    mid = airfoil.mid[p]
    near = abs(z-mid) < REACH*h
    t = np.linspace(.62, 1.38, 400)*np.pi
    w = airfoil.radius*np.exp(1j*t)-airfoil.offset
    wall = airfoil.scale*(w+1/w)
    ax, mapped = axes[0]
    nose = airfoil.vertices.real.min()
    ax.fill(((wall-nose)/h).real, (wall/h).imag, color=plotting.GRID)
    ax.plot(((wall-nose)/h).real, (wall/h).imag, color=plotting.INK)
    ax.plot(((z[near]-nose)/h).real, (z[near]/h).imag, "o", color=plotting.BLUE, ms=4, label="Cell centers in the fit")
    ax.add_patch(plt.Circle(((mid-nose).real/h, mid.imag/h), REACH, fill=False, ls="--", color=plotting.BLUE))
    distance = abs(mid-point)/h
    ax.add_patch(plt.Circle(((mid-nose).real/h, mid.imag/h), distance, color=plotting.ORANGE, alpha=.25, lw=0,
                            label="Taylor series converges"))
    ax.plot((mid-nose).real/h, mid.imag/h, "s", color=plotting.TEAL, ms=7, label="Panel")
    ax.plot((point-nose).real/h, 0, "*", color=plotting.ORANGE, ms=14, label="Focus")
    ax.set(title="Physical plane", xlabel="(x − nose) / h", ylabel="y / h", aspect="equal", xlim=(-5, 6), ylim=(-5, 5))
    ax.legend(fontsize=8, loc="lower right")
    def omega(v): return np.sqrt(-(v-point)/(axis*h))
    o = omega(wall)
    mapped.fill(np.append(o.real, [0, 0]), np.append(o.imag, [o.imag[-1], o.imag[0]]), color=plotting.GRID)
    mapped.plot(o.real, o.imag, color=plotting.INK)
    mapped.plot(omega(z[near]).real, omega(z[near]).imag, "o", color=plotting.BLUE, ms=4)
    mapped.plot(omega(mid).real, omega(mid).imag, "s", color=plotting.TEAL, ms=7)
    mapped.plot(0, 0, "*", color=plotting.ORANGE, ms=14, clip_on=False)
    mapped.set(title="Square-root plane: the wall is nearly straight", xlabel="Re ω", ylabel="Im ω", aspect="equal",
               xlim=(0, 3), ylim=(-2.2, 2.2))
    ax, sensitivity = axes[1]
    core = np.flatnonzero(airfoil.x <= .02)[::2]
    exact, phi = airfoil.wall_speed(), airfoil.potential(z)
    def worst(**kw): return 100*max(abs(nose_speed(airfoil, q, h, z, phi, **kw)[0][0]-exact[q]) for q in core)
    orders = range(1, 7)
    true = (complex(-2*airfoil.scale), 1.+0j)
    for label, kw, color, mark in (("Polynomial in z", dict(polynomial=True), plotting.ORANGE, "s-"),
                                   ("Polynomial in ω, focus from panels", dict(), plotting.BLUE, "o-"),
                                   ("Polynomial in ω, exact branch point", dict(focus=true), plotting.TEAL, "^--")):
        ax.semilogy(orders, [worst(degree=k, **kw) for k in orders], mark, color=color, label=label)
    ax.set(title="Exact cell potentials: error against order", xlabel="Polynomial order K", ylabel="Largest wall speed error, % of U∞")
    ax.legend(fontsize=8)
    estimate = (point.real-true[0].real)/h
    shifts = np.sort(np.concatenate(([0., estimate], *(s*np.geomspace(.003, .5, 14) for s in (-1, 1)))))
    sensitivity.semilogy(shifts, [worst(focus=(true[0]+s*h, 1.+0j)) for s in shifts], color=plotting.BLUE)
    sensitivity.axvline(estimate, color=plotting.TEAL, ls="--", label="Estimate from the panels")
    sensitivity.set(title="Sensitivity to the assumed focus, K = 3", xlabel="Focus displacement along the chord / h",
                    ylabel="Largest wall speed error, % of U∞")
    sensitivity.legend(fontsize=8)
    for ax in axes.flat:
        ax.grid(alpha=.5)
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solve", type=Path, help="run the cases with this executable")
    parser.add_argument("--study", type=Path, help="all ten configurations. With --solve, a new directory")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--incidence-csv", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--theory-plot", type=Path)
    args = parser.parse_args()
    if args.theory_plot:
        plot_theory(args.theory_plot)
    if args.study:
        if args.solve:
            generate(args.solve.resolve(), args.study, list(configurations()))
            generate(args.solve.resolve(), args.study, [(320, "centered", [0, 0])],
                     ("tapered_shared_nose", "constrained_cubic_nose"))
            for alpha, n in INCIDENCES:
                generate(args.solve.resolve(), args.study, [(n, k, v) for k, v in PLACEMENTS.items()],
                         FITS.values(), alpha)
        rows, curves = study(args.study)
        if args.csv:
            write(rows, args.csv)
        if args.incidence_csv:
            write(incidence_rows(args.study), args.incidence_csv)
        if args.plot:
            plot_fits(rows, curves, args.plot)
    elif args.solve:
        check_wall_source()
        with TemporaryDirectory() as tmp:
            configs = [(320, "centered", [0, 0]), (320, "shifted", [.37, -.23])]
            generate(args.solve.resolve(), Path(tmp), configs)
            for n, side, _ in configs:
                row = analyze(Path(tmp)/f"{side}-{n}-focal_nose")[0]
                check(f"1° {side}, square-root nose fit: inviscid pressure drag", row["pressure_drag"], reference=0, below=3.e-4)
                check(f"1° {side}, square-root nose fit: exact-field pressure drag", row["exact_drag"], reference=0, below=5.e-5)
                check(f"1° {side}, square-root nose fit: largest wall speed error, first 5% chord", row["max_speed_error"], below=1.e-2)
