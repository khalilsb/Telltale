"""Draw the trailing-edge and outer-boundary figures used by docs/theory.

The trailing-edge flows come from the formulas in chapter 3. The box-size
study runs the solver on the Joukowski airfoil, where the exact outer
boundary is available for comparison.
"""
import argparse
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from karman_trefftz import SHIFTS, base_case, solve

plt = plotting.pyplot()
CHORDS = (2, 3, 4.5, 6, 9)
CELLS_PER_CHORD = 40


def trailing_edge():
    t = math.radians(40)
    k = math.pi/(2*math.pi-t)
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.1), layout="constrained", width_ratios=(1, 1, 1.1))
    fig.suptitle("Flow at a trailing edge with a finite angle (drawn at 40°)")
    r, a = np.meshgrid(np.linspace(1e-6, 1.5, 300), np.linspace(0, 2*math.pi-t, 600))
    x, y = r*np.cos(math.pi-t/2-a), r*np.sin(math.pi-t/2-a)
    wedge = np.array([[0, 0], [-2, 2*math.tan(t/2)], [-2, -2*math.tan(t/2)]])
    for ax, m, color, title in ((axes[0], 1, plotting.ORANGE, "m = 1: around the edge"),
                                (axes[1], 2, plotting.BLUE, "m = 2: leaves along the bisector")):
        psi = r**(m*k)*np.sin(m*k*a)
        levels = np.linspace(-1.2, 1.2, 17)
        ax.contour(x, y, psi, levels=levels[levels != 0], colors=color, linewidths=1.1, linestyles="solid")
        if m == 2:
            ax.plot([0, 1], [0, 0], color=color, lw=2)
        ax.fill(*wedge.T, color=plotting.GRID, ec=plotting.INK)
        ax.set(xlim=(-1, 1), ylim=(-1, 1), aspect="equal", title=title, xticks=[], yticks=[])
    ax = axes[2]
    r = np.geomspace(1e-3, 1, 200)
    for m, color in ((1, plotting.ORANGE), (2, plotting.BLUE), (3, plotting.TEAL)):
        ax.loglog(r, m*k*r**(m*k-1), color=color, label=f"m = {m},  speed ∝ $r^{{{m*k-1:.2f}}}$")
    ax.set(xlabel="Distance from the edge", ylabel="Speed of each mode", title="Only m = 1 is infinite at the edge")
    ax.legend(frameon=False)
    ax.grid()
    return fig


def turned_frame():
    """NLF(1)-0416 as given and turned about its trailing edge, with the grid lines at 128 per chord."""
    from aeroflow import coordinates
    from nlf0416 import DATA
    pts = np.array(coordinates.case(coordinates.load(DATA/"nlf0416.dat"), "frame")["geometry"]["points"])
    z = pts[:, 0]+1j*pts[:, 1]
    walls = (z[1]-z[0])/abs(z[1]-z[0])+(z[-1]-z[0])/abs(z[-1]-z[0])
    turn = -np.angle(-walls)
    turned = z[0]+(z-z[0])*np.exp(1j*turn)
    h = 1/128
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.3), layout="constrained", width_ratios=(1.5, 1, 1))
    fig.suptitle(f"NLF(1)-0416 turned about its trailing edge by {math.degrees(turn):.2f}°, "
                 "so that the grid line y = 0 runs between its walls where they are closer than a cell")
    ax = axes[0]
    ax.fill(z.real, z.imag, color=plotting.GRID, ec=plotting.MUTED, lw=1, label="As given")
    ax.plot(*np.c_[turned.real, turned.imag][np.r_[:len(z), 0]].T, color=plotting.BLUE, lw=1.6, label="Turned")
    ax.axhline(0, color=plotting.INK, lw=.8, ls="--")
    ax.plot(z[0].real, z[0].imag, "o", color=plotting.INK, ms=4)
    ax.annotate("trailing edge", (1, 0), (.72, .13), fontsize=8, color=plotting.INK,
                arrowprops=dict(arrowstyle="-", color=plotting.MUTED, lw=.8))
    ax.text(-.02, .015, "y = 0", fontsize=8, color=plotting.INK, ha="right")
    ax.set(xlim=(-.1, 1.08), ylim=(-.3, .2), aspect="equal", xlabel="x/c", ylabel="y/c", title="Whole section")
    ax.legend(frameon=False, loc="lower right")
    for ax, w, color, title in ((axes[1], z, plotting.MUTED, "As given: both walls above y = 0"),
                                (axes[2], turned, plotting.BLUE, "Turned: one wall on each side of y = 0")):
        for x in np.arange(.78, 1.02, h):
            ax.axvline(x, color=plotting.GRID, lw=.6, zorder=0)
        ax.axhline(0, color=plotting.INK, lw=1, ls="--")
        ax.fill(w.real, w.imag, color=plotting.GRID, alpha=.7, lw=0)
        ax.plot(*np.c_[w.real, w.imag][np.r_[:len(w), 0]].T, color=color, lw=1.6)
        ax.set(xlim=(.8, 1.01), ylim=(-.035, .055), xlabel="x/c", title=title)
    axes[1].set_ylabel("y/c")
    axes[2].text(.805, .049, "vertical lines: grid at 128 cells per chord", fontsize=7, color=plotting.MUTED)
    return fig


def turned_field(exe, root):
    """The --field export of NLF(1)-0416 at 0°: on the grid of the solve, and turned back with mesh.json's turn."""
    import csv
    import json
    import subprocess
    from aeroflow import coordinates
    from nlf0416 import DATA
    case = coordinates.case(coordinates.load(DATA/"nlf0416.dat"), "field", alpha=0., cells=320)
    config, out = root/"field.json", root/"field"
    config.write_text(json.dumps(case), encoding="utf-8")
    subprocess.run([str(exe), "--case", str(config), "--out", str(out), "--field"], check=True, capture_output=True)
    mesh = json.loads((out/"mesh.json").read_text(encoding="utf-8"))
    nx, ny = mesh["cells"]
    with (out/"field.csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    speed = np.array([math.hypot(float(r["u"]), float(r["v"])) if r["u"] else np.nan for r in rows]).reshape(ny, nx)
    origin = complex(*case["geometry"]["center"])
    faces = np.add.outer(1j*np.array(mesh["y_faces"]), np.array(mesh["x_faces"]))
    body = np.array([complex(*p) for p in mesh["body_vertices"]])
    pivot, turn = complex(*mesh["frame_pivot"]), math.radians(mesh["frame_angle_deg"])
    back = lambda z: pivot+(z-pivot)*np.exp(-1j*turn)-origin
    given = np.array([complex(*p) for p in case["geometry"]["points"]])
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), layout="constrained")
    fig.suptitle(f"NLF(1)-0416 at 0°, 128 cells per chord: --field on the grid of the solve, and turned back by "
                 f"{mesh['frame_angle_deg']:.2f}° with the angle and pivot of mesh.json")
    for ax, z, wall, title in ((axes[0], faces-origin, body-origin, "As written: the turned frame"),
                               (axes[1], back(faces), back(body), "Turned back: the frame of the case")):
        shown = ax.pcolormesh(z.real, z.imag, np.ma.masked_invalid(speed), cmap="Blues", vmin=0, vmax=1.6,
                              shading="flat", rasterized=True)
        ax.fill(wall.real, wall.imag, color=plotting.GRID, ec=plotting.INK, lw=1)
        ax.set(xlim=(-.25, 1.45), ylim=(-.55, .45), aspect="equal", xlabel="x/c", title=title)
    edge = pivot-origin
    axes[0].plot([edge.real, 1.45], [edge.imag]*2, color=plotting.ORANGE, lw=1.4, ls="--", label="cut and wake: +x of the solve")
    ahead = edge+np.array([0, .45])*np.exp(-1j*turn)
    axes[1].plot(ahead.real, ahead.imag, color=plotting.ORANGE, lw=1.4, ls="--", label="the same line: the bisector")
    axes[1].plot(*np.c_[given.real, given.imag][np.r_[:len(given), 0]].T, color=plotting.INK, lw=.8, ls=":",
                 label="points of the case")
    axes[0].set_ylabel("y/c")
    for ax in axes:
        ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.colorbar(shown, ax=axes, shrink=.85, label="Speed / free stream")
    return fig


def outer_boundary(exe, root):
    errors, pressure = {"uniform_plus_circulation": [], "free_air": []}, {}
    for chords in CHORDS:
        found = {}
        for far in ("analytic", *errors):
            case = base_case(round(chords*CELLS_PER_CHORD), SHIFTS["shifted"], 5.)
            half = chords*2.
            case["domain"].update(lower=[-half, -half], upper=[half, half], farfield=far)
            _, diag, surface = solve(exe, root, f"{far}-{chords}", case)
            found[far] = diag["circulation"]
            if chords == CHORDS[0]:
                cx = diag["center"][0]
                pressure[far] = np.array([[float(p["x"])-cx, float(p["cp"])] for p in surface])
        for far, series in errors.items():
            series.append(abs(found[far]/found["analytic"]-1))
    fig, (ax, cp) = plt.subplots(1, 2, figsize=(11.5, 4.2), layout="constrained")
    fig.suptitle(f"Effect of the outer boundary · Joukowski airfoil, 5°, {CELLS_PER_CHORD} cells per chord")
    names = {"uniform_plus_circulation": ("Uniform flow and vortex", plotting.ORANGE, "s"),
             "free_air": ("Free air", plotting.BLUE, "o")}
    for far, series in errors.items():
        name, color, marker = names[far]
        ax.loglog(CHORDS, series, color=color, marker=marker, label=name)
        print(far, ", ".join(f"{c}: {e:.2e}" for c, e in zip(CHORDS, series)))
    ax.set_xticks(CHORDS, [str(c) for c in CHORDS])
    ax.minorticks_off()
    ax.set(xlabel="Box width / chord", ylabel="Circulation, relative to the exact boundary",
           title="Error against box size")
    ax.legend(frameon=False)
    ax.grid()
    for far, style in (("uniform_plus_circulation", "-"), ("free_air", "-"), ("analytic", "--")):
        name, color, _ = names.get(far, ("Exact boundary", plotting.INK, None))
        x, value = pressure[far].T
        cp.plot((x-x.min())/(x.max()-x.min()), value, ls=style, color=color, lw=1.2 if far == "analytic" else 2.2, label=name)
    cp.invert_yaxis()
    cp.set(xlabel="x/c", ylabel="Pressure coefficient", title=f"Surface pressure in a box {CHORDS[0]} chords wide")
    cp.legend(frameon=False)
    cp.grid()
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    plotting.save(trailing_edge(), args.out/"trailing-edge.png")
    plotting.save(turned_frame(), args.out/"turned-frame.png")
    with TemporaryDirectory() as tmp:
        plotting.save(turned_field(args.executable.resolve(), Path(tmp)), args.out/"turned-field.png")
        plotting.save(outer_boundary(args.executable.resolve(), Path(tmp)), args.out/"outer-boundary.png")
