"""Check a refined region against uniform grids that are fine everywhere.

Both grids have the same small cells around the airfoil and place it alike on
them. The refined region must conserve mass at its edge, and the wake that
leaves through that edge must not change lift by more than the grid error.
Wall pressure must be as good as on the uniform grid.
The grid error is the spread of the uniform results when the airfoil moves
across a cell.

`--rows` measures the published table and needs a build with AMReX. `--plot`
and `--theory` draw figures without one.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import time

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.checks import check
from karman_trefftz import SECTIONS, Section, base_case

# A thin section has the least room inside for the known flow that carries the wake's jump.
SECTIONS = dict(SECTIONS, thin=Section(4., thickness=.02))

SHIFTS = (0., .25, .37)          # in coarse cells, along the chord
FACES = (2.6, 3., 3.5, 4.5)      # downstream edge of the region. The airfoil ends near x = 2
LOWER, TOP = [-3., -1.5], 1.5
COLUMNS = ("section", "cells_per_side", "grid", "shift", "downstream_edge", "cells", "circulation",
           "circulation_error", "lift", "cp_error", "interface_imbalance", "iterations", "seconds")


def blunt(k):
    """A 5.7° wedge whose nose is a parabola x = -2 + k y², flat for small k. Its nose focus lies
    behind the trailing edge for k = 0.04, so the vortex sheet must start somewhere else."""
    upper = [[x, .05*(2-x)] for x in np.linspace(2, -1.99, 40)]+[[-2.+k*y*y, y] for y in (.15, .1, .05)]
    points = upper+[[-2., 0.]]+[[x, -y] for x, y in reversed(upper)][:-1]
    points[0][1] = 0.
    return points


def make_case(section, n, refined, shift, face):
    """`n` counts small cells along the box, so a refined case has n/2 large ones."""
    case = base_case(n//2 if refined else n, [shift if refined else 2*shift, 0.], 5.)
    if section == "joukowski":
        case["domain"]["farfield"] = "analytic"
    elif section.startswith("blunt"):
        case["reference"].update(length=4., area=4.)
        case["geometry"] = dict(kind="airfoil_points", center=[0, 0], points=blunt(float(section[5:])), wall_tag="wall")
    else:
        case["reference"].update(length=4., area=4.)
        case["geometry"] = dict(kind="airfoil_points", center=[0, 0],
                                points=SECTIONS[section].points(1024)[0], wall_tag="wall")
    case["solver"]["max_iterations"] = 6000
    if refined:
        case["grid"]["refined_region"] = dict(lower=LOWER, upper=[face, TOP])
    return case


def measure(exe, root, section, n, refined, shift, face=3., repeats=1):
    case, seconds = make_case(section, n, refined, shift, face), []
    for _ in range(repeats):
        with TemporaryDirectory(dir=root) as tmp:
            config, out = Path(tmp)/"case.json", Path(tmp)/"out"
            config.write_text(json.dumps(case), encoding="utf-8")
            start = time.perf_counter()
            proc = subprocess.run([exe, "--case", config, "--out", out], capture_output=True, text=True)
            seconds.append(time.perf_counter()-start)
            if proc.returncode:
                raise RuntimeError(f"{section} {n} refined={refined}: {proc.stdout} {proc.stderr}")
            result = json.loads((out/"result.json").read_text(encoding="utf-8"))
            diag = json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))
            with (out/"surface.csv").open(newline="", encoding="utf-8") as stream:
                surface = list(csv.DictReader(stream))
    assert result["status"] == "converged"
    gamma = diag["circulation"]
    if section.startswith("blunt"):
        return dict(section=section, grid="refined" if refined else "uniform", circulation=diag["circulation"])
    exact = diag["analytic_circulation"] if section == "joukowski" else SECTIONS[section].circulation(math.radians(5))
    x = (np.array([float(r["x"]) for r in surface])-diag["center"][0]+2)/4
    cp = np.array([float(r["cp"]) for r in surface])
    if section == "joukowski":
        wall = np.array([float(r["analytic_cp"]) for r in surface])
    else:
        wall = SECTIONS[section].cp(SECTIONS[section].points(1024)[1], math.radians(5))
    cells = n*n
    if refined:
        cells = (n//2)**2+diag["refined_cells"]*3//4  # the large cells below the region are not used
    return dict(section=section, cells_per_side=n, grid="refined" if refined else "uniform", shift=shift,
                downstream_edge=face if refined else "", cells=cells, circulation=gamma,
                circulation_error=gamma/exact-1, lift=result["coefficients"]["lift"],
                cp_error=float(abs(cp-wall)[(x > .2) & (x < .8)].max()),
                interface_imbalance=diag["interface_mass_imbalance"] if refined else "",
                iterations=result["convergence"]["iterations"], seconds=round(min(seconds), 3))


def outputs(exe, root, refined, n=320):
    """Velocity at the cell centers and the one-way boundary layers of one case."""
    case = make_case("joukowski", n, refined, .25, 3.)
    case["boundary_layer"] = dict(method="one_way_fixed_trip", trip_s_over_c=.1)
    config, out = root/f"outputs-{refined}.json", root/f"outputs-{refined}"
    config.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([exe, "--case", config, "--out", out, "--field"], capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stdout+proc.stderr)
    with (out/"field.csv").open(newline="", encoding="utf-8") as stream:
        velocity = {(round(float(r["x"]), 6), round(float(r["y"]), 6)): (float(r["u"]), float(r["v"]))
                    for r in csv.DictReader(stream) if r["u"]}
    layers = json.loads((out/"boundary_layer.json").read_text(encoding="utf-8"))
    return velocity, [layers[side]["momentum_thickness"] for side in ("upper", "lower")]


def compare(rows, section, n, tolerance):
    """The two requirements, for every airfoil position."""
    pick = lambda grid: {r["shift"]: r for r in rows if (r["section"], r["cells_per_side"], r["grid"]) == (section, n, grid)
                         and r["downstream_edge"] in ("", 3.)}
    uniform, refined = pick("uniform"), pick("refined")
    name = f"{section} section, {n}² cells, 5°"
    # The run already fails above the tolerance, so check against the 1e-12 the method reaches.
    # Without the fine fluxes on the edge it is 1e-5.
    check(f"{name}: largest mass imbalance of a cell around the refined region",
          max(r["interface_imbalance"] for r in refined.values()), below=min(tolerance, 1e-10))
    for key in ("circulation", "lift"):
        values = [r[key] for r in uniform.values()]
        spread = (max(values)-min(values))/np.mean(values)
        worst = max((refined[s][key]/uniform[s][key]-1 for s in SHIFTS), key=abs)
        check(f"{name}: {key}, refined against uniform, with the uniform grid's own spread as the limit",
              worst, below=spread)
    errors = [max(r["cp_error"] for r in rows.values()) for rows in (refined, uniform)]
    check(f"{name}: largest Cp error from 20 to 80% chord, refined, with 1.2 times the uniform one as the limit",
          errors[0], below=1.2*errors[1])


def experiment(exe, root):
    tolerance = make_case("joukowski", 160, True, 0., 3.)["solver"]["mass_balance_tolerance"]
    for section in ("joukowski", *SECTIONS):
        for n in (160, 320):
            rows = [measure(exe, root, section, n, refined, s) for s in SHIFTS for refined in (False, True)]
            compare(rows, section, n, tolerance)
    (speed, layers), (refined_speed, refined_layers) = (outputs(exe, root, r) for r in (False, True))
    assert len(refined_speed) > 16000 and refined_speed.keys() <= speed.keys()
    change = {k: math.dist(v, speed[k]) for k, v in refined_speed.items()}
    check("joukowski section, 320² cells: velocity, refined against uniform, 99th percentile over the region",
          np.percentile(list(change.values()), 99), below=2e-3)
    # The wake leaves the region along y = 0 behind x = 2, and the last stored cells lie next
    # to its edge. Neither may show a change.
    h = 10/320
    wake = [v for (x, y), v in change.items() if x > 2.1 and abs(y) < 3*h]
    edge = [v for (x, y), v in change.items() if abs(x) > 3-3*h or abs(y) > 1.5-3*h]
    check("joukowski section, 320² cells: velocity, refined against uniform, largest in the wake rows",
          max(wake), below=1e-3)
    check("joukowski section, 320² cells: velocity, refined against uniform, largest next to the region's edge",
          max(edge), below=1e-3)
    # A nose too blunt for its focus to lie inside: the sheet must still start inside the body.
    uniform, refined = (measure(exe, root, "blunt0.04", 160, r, 0.)["circulation"] for r in (False, True))
    check("blunt wedge, focus of the nose behind the trailing edge, 160² cells: circulation, refined against uniform",
          refined/uniform-1, below=2e-3)
    for side, a, b in zip(("upper", "lower"), refined_layers, layers):
        check(f"joukowski section, 320² cells: {side} momentum thickness at the trailing edge, "
              "refined against uniform", a/b-1, below=1e-3)
    base = measure(exe, root, "joukowski", 160, True, 0.)
    for face in (f for f in FACES if f != 3.):
        row = measure(exe, root, "joukowski", 160, True, 0., face)
        check(f"joukowski section, 160² cells: circulation with the region ending at x = {face:g}, "
              "relative to x = 3", row["circulation"]/base["circulation"]-1, below=1e-5)


def collect(exe, root, path):
    rows = []
    for section, grids in (("joukowski", (160, 320, 640)), *((s, (160, 320)) for s in SECTIONS)):
        for n in grids:
            for shift in SHIFTS:
                for refined in (False, True):
                    rows.append(measure(exe, root, section, n, refined, shift, repeats=3))
                    print(*rows[-1].values(), flush=True)
    for n in (160, 320, 640):
        rows += [measure(exe, root, "joukowski", n, True, 0., face, repeats=3) for face in FACES if face != 3.]
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def collect_field(exe, root, path):
    uniform, refined = (outputs(exe, root, r, 160)[0] for r in (False, True))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("x", "y", "u", "v", "u_uniform", "v_uniform"))
        for k, v in sorted(refined.items()):
            writer.writerow((*k, *(f"{q:.6f}" for q in (*v, *uniform[k]))))


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    for row in rows:
        for key in set(COLUMNS)-{"section", "grid"}:
            row[key] = float(row[key]) if row[key] else ""
    return rows


def plot(rows, path):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2), layout="constrained")
    fig.suptitle("One refined region against uniform grids with the same small cells · Joukowski airfoil, 5°")
    rows = [r for r in rows if r["section"] == "joukowski"]
    grids = sorted({r["cells_per_side"] for r in rows})
    pick = lambda n, grid: [r for r in rows if r["cells_per_side"] == n and r["grid"] == grid
                            and r["downstream_edge"] in ("", 3.)]
    styles = (("uniform", plotting.BLUE, "o", "Uniform", .97), ("refined", plotting.ORANGE, "D", "Refined region", 1.03))
    ax = axes[0]
    for grid, color, marker, label, offset in styles:
        for n in grids:
            errors = [100*abs(r["circulation_error"]) for r in pick(n, grid)]
            ax.plot([n*offset]*len(errors), errors, ls="none", marker=marker, ms=7, mec="white", color=color,
                    label=label if n == grids[0] else None)
    ax.set(xscale="log", yscale="log", title="Error in circulation, three airfoil positions",
           ylabel="|Error| (%)", xlabel="Small cells along the box")
    ax.legend(frameon=False, loc="upper right")
    ax = axes[1]
    for n, color, marker in zip(grids, (plotting.TEAL, plotting.PURPLE, plotting.GOLD), "osD"):
        base = next(r for r in pick(n, "refined") if r["shift"] == 0)["circulation"]
        moved = sorted((r["downstream_edge"], 100*abs(r["circulation"]/base-1)) for r in rows
                       if r["cells_per_side"] == n and r["grid"] == "refined" and r["shift"] == 0
                       and r["downstream_edge"] != 3.)
        values = [r["circulation"] for r in pick(n, "uniform")]
        spread = 100*(max(values)-min(values))/np.mean(values)
        ax.axhline(spread, color=color, ls="--", lw=1.3)
        ax.plot(*zip(*moved), ls="none", marker=marker, ms=7, mec="white", color=color, label=f"{n:g}²")
    ax.set(yscale="log", title="Moving the edge the wake crosses", xlabel="Downstream edge of the region, x",
           ylabel="|Change in circulation| (%)")
    ax.text(.98, .79, "dashed: change when the airfoil\nmoves on the uniform grid", transform=ax.transAxes,
            ha="right", va="top", fontsize=8.5, color=plotting.MUTED)
    ax.legend(frameon=False, loc="center right")
    ax = axes[2]
    for grid, color, marker, label, _ in styles:
        times = [np.median([r["seconds"] for r in pick(n, grid)]) for n in grids]
        ax.plot(grids, times, marker=marker, ms=7, mec="white", color=color, label=label)
        ax.annotate(f"{times[-1]:.3g} s", (grids[-1], times[-1]), xytext=(-9, 5), textcoords="offset points",
                    ha="right", fontsize=9)
    ax.set(xscale="log", yscale="log", title="Time for one case", ylabel="Seconds", xlabel="Small cells along the box")
    ax.legend(frameon=False, loc="upper left")
    for ax in (axes[0], axes[2]):
        ax.set_xticks(grids, [f"{n:g}" for n in grids])
        ax.minorticks_off()
    for ax in axes:
        ax.grid(True, alpha=.5)
    plotting.save(fig, path)


def plot_field(source, path):
    """Speed and streamlines in the refined region, and the change from a uniform grid."""
    from matplotlib.colors import LogNorm
    plt = plotting.pyplot()
    data = np.genfromtxt(source, delimiter=",", names=True)
    h, shift = 10/160, .25*10/80
    xs, ys = np.arange(-3+h/2, 3, h), np.arange(-1.5+h/2, 1.5, h)
    table = np.full((4, len(ys), len(xs)), np.nan)
    i, j = np.rint((data["x"]+3)/h-.5).astype(int), np.rint((data["y"]+1.5)/h-.5).astype(int)
    for k, name in enumerate(("u", "v", "u_uniform", "v_uniform")):
        table[k, j, i] = data[name]
    speed = np.hypot(table[0], table[1])
    change = 100*np.hypot(table[0]-table[2], table[1]-table[3])
    circle = 1.1*np.exp(1j*np.linspace(0, math.tau, 721))-.1
    wall = circle+1/circle+shift
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 4.1), layout="constrained")
    fig.suptitle("The flow in the refined region · Joukowski airfoil, 5°, 160 small cells along the box")
    panels = ((speed, "viridis", dict(vmin=0, vmax=1.6), "Speed and streamlines", "Speed / freestream speed"),
              (change, "Blues", dict(norm=LogNorm(1e-3, 10)), "Change from a uniform grid of small cells",
               "% of freestream speed"))
    for ax, (field, cmap, scale, title, label) in zip(axes, panels):
        for line in np.arange(-5, 5.01, 2*h):
            ax.axvline(line, color=plotting.GRID, lw=.6, zorder=0)
            ax.axhline(line, color=plotting.GRID, lw=.6, zorder=0)
        image = ax.pcolormesh(xs, ys, np.ma.masked_invalid(field), cmap=cmap, shading="nearest", **scale)
        fig.colorbar(image, ax=ax, label=label, shrink=.85)
        ax.fill(wall.real, wall.imag, color="white", ec=plotting.INK, lw=1.2, zorder=4)
        ax.plot([-3, 3, 3, -3, -3], [-1.5, -1.5, 1.5, 1.5, -1.5], color=plotting.INK, lw=1.3)
        ax.set(xlim=(-3.5, 3.8), ylim=(-1.9, 1.9), aspect="equal", title=title, xlabel="x")
    start = np.arange(-1.3, 1.35, .2)
    axes[0].streamplot(xs, ys, np.nan_to_num(table[0]), np.nan_to_num(table[1]), color="white", linewidth=.8,
                       arrowsize=.7, density=4, start_points=np.c_[np.full(len(start), -2.85), start],
                       integration_direction="forward", broken_streamlines=False)
    axes[0].set(ylabel="y", xlim=(-3.5, 3.8), ylim=(-1.9, 1.9))
    plotting.save(fig, path)


def theory(path):
    """Split the exact unit circulation of the Joukowski airfoil into the vortex sheet and the rest."""
    plt = plotting.pyplot()
    b, d = 1., .1
    x, y = np.meshgrid(np.linspace(-3.6, 5.2, 1400), np.linspace(-2.3, 2.3, 736))
    z = x+1j*y
    q = z/(2*b)
    root = np.sqrt(q*q-1+0j)
    w = np.where(abs(q+root+d) > abs(q-root+d), q+root+d, q-root+d)
    inside = abs(w) < 1+d
    turn = lambda a: .5-np.mod(np.angle(a), math.tau)/math.tau
    wall = (1+d)*np.exp(1j*np.linspace(0, math.tau, 721))-d
    wall = b*(wall+1/wall)
    # The sheet runs from the focus of the nose, half its radius of curvature inside the wall.
    t = np.array([math.pi-1e-3, math.pi, math.pi+1e-3])
    nose = (1+d)*np.exp(1j*t)-d
    nose = b*(nose+1/nose)
    front = nose[1].real+abs(nose[2]-nose[0])**2/8/(abs((nose[0]+nose[2])/2-nose[1]))/2
    q = (z-(wall.real.max()+front)/2)/((wall.real.max()-front)/2)
    s = q+np.sqrt(q-1)*np.sqrt(q+1)
    known = turn(s)-np.imag(.75/s**2-.15/s**4+1/60/s**6)/math.tau
    whole, vortex = turn(w), known
    rest = whole-vortex
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 3.1), layout="constrained")
    fig.suptitle("Only the vortex sheet jumps across the wake, so the grids never see a jump")
    limit = float(np.ceil(abs(rest[~inside]).max()*100)/100)
    titles = (r"Unit circulation $\phi_1$", r"$=$ vortex sheet $\phi_v$, known exactly", r"$+$ remainder $r$, solved on the grids")
    for ax, field, title, top in zip(axes, (whole, vortex, rest), titles, (.5, .5, limit)):
        field = np.ma.masked_where(inside, field)
        image = ax.contourf(x, y, field, np.linspace(-top, top, 21), cmap="RdBu_r")
        ax.fill(wall.real, wall.imag, color=plotting.GRID, ec=plotting.INK, lw=1)
        if title != titles[2]:
            ax.plot([wall.real.max(), x.max()], [0, 0], color=plotting.INK, lw=1.4)
        ax.plot([-3, 3, 3, -3, -3], [-1.5, -1.5, 1.5, 1.5, -1.5], color=plotting.INK, lw=1.2, ls="--")
        ax.set(aspect="equal", title=title, xlabel="x")
        fig.colorbar(image, ax=ax, shrink=.75, ticks=[-top, 0, top])
    axes[1].plot([front, wall.real.max()], [0, 0], color=plotting.INK, lw=2)
    axes[0].set_ylabel("y")
    axes[0].text(-2.9, 1.58, "refined region", fontsize=8.5)
    axes[0].text(5.1, .08, "cut", fontsize=8.5, ha="right", color="white")
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("executable", type=Path, nargs="?", help="aero-solve from a build with AMReX")
    parser.add_argument("--rows", type=Path, help="table to write with an executable, or to read without")
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--csv", type=Path, help="copy of the table, for the published figures")
    parser.add_argument("--theory", type=Path)
    parser.add_argument("--flow", type=Path, help="flow picture, from refined-flow.csv beside the table")
    args = parser.parse_args()
    if args.executable:
        with TemporaryDirectory() as tmp:
            if args.rows:
                collect(args.executable.resolve(), Path(tmp), args.rows)
                collect_field(args.executable.resolve(), Path(tmp), args.rows.with_name("refined-flow.csv"))
            else:
                experiment(args.executable.resolve(), Path(tmp))
    if args.plot:
        plot(read(args.rows), args.plot)
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        args.csv.write_bytes(args.rows.read_bytes())
    if args.flow:
        plot_field(args.rows.with_name("refined-flow.csv"), args.flow)
    if args.theory:
        theory(args.theory)
