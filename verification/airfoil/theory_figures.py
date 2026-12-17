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
        plotting.save(outer_boundary(args.executable.resolve(), Path(tmp)), args.out/"outer-boundary.png")
