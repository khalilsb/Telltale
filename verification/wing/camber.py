"""Camber in the lattice: how many panels along the chord does its lift need? (#85)

The limits are in camber-limits.md, committed before the change was written. Checks, in order:

- A parabolic mean line in two dimensions, on which the lattice should be exact with any number of panels.
- The mean line of a NACA 24xx in two dimensions against thin-section theory, also with the slope taken from each
  panel's straight line, as the lattice did before.
- A rectangular wing with that mean line as the panels along the chord are refined.
- The same with the highest point elsewhere. Added after the review, without limits.

The independent lattice and the near and far field on a cranked, cambered wing are in lifting_line.py. Wings with
dihedral, and with sweep in sideslip, are in tests/cpp/wing.cpp. That wings without camber give the same bytes as before was checked by
hand, because it needs the program from before the change.

    python camber.py aero-wing [--csv table.csv] [--plot fig.png]
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow.checks import check

PARABOLA, SECTION, LIFT = 1e-6, .02, .01             # camber-limits.md
ROWS = (1, 2, 4, 8, 16, 32)
SMALL = 1e-4                                         # height of the parabola: its square is far below the limit
CAMBER, POSITION = .02, .4
ASPECT, ALPHA, STRIPS = 6., 4., 40
POSITIONS, FINE = (.1, .2, .3, .4, .5, .6, .7, .8, .9), 64


def height(x, m, p):
    return np.where(x < p, m/p**2*(2*p*x-x*x), m/(1-p)**2*(1-2*p+2*p*x-x*x))


def slope(x, m, p):
    return np.where(x < p, 2*m/p**2, 2*m/(1-p)**2)*(p-x)


def theory(m, p):
    """Zero-lift angle in degrees by thin-section theory, the integral split where the mean line's pieces meet."""
    kink = math.acos(1-2*p)
    nodes, weights = np.polynomial.legendre.leggauss(40)
    total = 0.
    for a, b in ((0., kink), (kink, math.pi)):
        theta = .5*(a+b)+.5*(b-a)*nodes
        total += .5*(b-a)*np.sum(weights*slope(.5*(1-np.cos(theta)), m, p)*(1-np.cos(theta)))
    return math.degrees(total/math.pi)


def flat_lattice(rows, m, p, at_control):
    """Zero-lift angle of a linearized two-dimensional lattice, every point on the chord line. The slope is the
    mean line's at the control points, or that of each panel's straight line."""
    edge = np.linspace(0, 1, rows+1)
    vortex, control = edge[:-1]+.25/rows, edge[:-1]+.75/rows
    wash = 1/(2*math.pi*(control[:, None]-vortex[None, :]))
    slopes = slope(control, m, p) if at_control else np.diff(height(edge, m, p))*rows
    from_camber, from_incidence = np.linalg.solve(wash, np.column_stack([-slopes, np.ones(rows)])).sum(axis=0)
    return math.degrees(-from_camber/from_incidence)


def run(exe, rows, m, p):
    """The rectangular wing without thickness, and the zero-lift angle of the lattice's own section."""
    case = {"sections": [{"y": 0, "chord": 1}, {"y": ASPECT/2, "chord": 1}], "camber": {"maximum": m, "position": p},
            "lattice": {"chordwise": rows, "spanwise": STRIPS}, "moment_reference": [.25, 0, 0], "alpha": ALPHA,
            "thickness": .12}
    thickness = wing.run(exe, case)["points"][0]["thickness"]
    return thickness["thin"], thickness["zero_lift_alpha"]["lattice"]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("wing", type=Path, help="aero-wing")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    exe = args.wing.resolve()

    exact = theory(SMALL, .5)
    check("Parabolic mean line: zero-lift angle by the integral / its closed form, -2 m radians, - 1",
          exact/math.degrees(-2*SMALL)-1, below=1e-12)
    for rows in ROWS[:4]:
        check(f"Parabolic mean line of height {SMALL:g}, {rows} panels: zero-lift angle / thin-section theory - 1",
              run(exe, rows, SMALL, .5)[1]/exact-1, below=PARABOLA)

    exact, table = theory(CAMBER, POSITION), []
    check("NACA 24xx: zero-lift angle by thin-section theory, degrees", exact)
    for rows in ROWS:
        loads, zero = run(exe, rows, CAMBER, POSITION)
        before = flat_lattice(rows, CAMBER, POSITION, False)
        check(f"NACA 24xx, {rows} panels: zero-lift angle / thin-section theory - 1", zero/exact-1,
              **({"below": SECTION} if rows >= 4 else {}))
        check(f"NACA 24xx, {rows} panels, slope of each panel's straight line: zero-lift angle / thin-section theory - 1",
              before/exact-1)
        table.append(dict(rows=rows, zero_lift=zero, zero_lift_linear=flat_lattice(rows, CAMBER, POSITION, True),
                          zero_lift_before=before, theory=exact, lift=loads["far_field"]["lift"],
                          pitching_moment=loads["moment"][1], root_bending=loads["root_bending"]))
    last = table[-1]
    name = f"Rectangular NACA 24xx wing, aspect ratio {ASPECT:g}, {ALPHA:g} degrees"
    for r in table[:-1]:
        check(f"{name}: lift with {r['rows']} panels along the chord / {last['rows']} - 1", r["lift"]/last["lift"]-1,
              **({"below": LIFT} if r["rows"] == 4 else {}))
        check(f"{name}: pitching moment about the quarter chord with {r['rows']} panels / {last['rows']} - 1",
              r["pitching_moment"]/last["pitching_moment"]-1)
        check(f"{name}: root bending with {r['rows']} panels / {last['rows']} - 1", r["root_bending"]/last["root_bending"]-1)

    for p in POSITIONS:
        fine = run(exe, FINE, CAMBER, p)[0]["far_field"]["lift"]
        for rows in (4, 8, 16):
            check(f"{name.replace(' NACA 24xx', '')}, 2% camber with its top at {p:g}: lift with {rows} panels / {FINE} - 1",
                  run(exe, rows, CAMBER, p)[0]["far_field"]["lift"]/fine-1)

    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" for k, v in r.items()} for r in table])
    if args.plot:
        plot(table, args.plot)


def plot(table, path):
    plt = plotting.pyplot()
    fig, (sketch, section, whole) = plt.subplots(1, 3, figsize=(15.5, 4.4), layout="constrained")
    x, rows = np.linspace(0, 1, 300), 2
    sketch.plot(x, height(x, CAMBER, POSITION), color=plotting.INK, lw=1.5, label="Mean line")
    edge = np.linspace(0, 1, rows+1)
    sketch.plot(edge, height(edge, CAMBER, POSITION), "--", color=plotting.ORANGE, lw=1.5, label="Panels: the slope before")
    control = edge[:-1]+.75/rows
    for k, c in enumerate(control):
        at = np.array([c-.16, min(c+.16, 1.04)])
        sketch.plot(at, height(c, CAMBER, POSITION)+slope(c, CAMBER, POSITION)*(at-c), color=plotting.BLUE, lw=2,
                    label="Slope at the control point: now" if k == 0 else None)
    sketch.plot(control, height(control, CAMBER, POSITION), "o", ms=7, color=plotting.BLUE)
    sketch.set(xlabel="x / c", ylabel="z / c, stretched", ylim=(-.004, .032), title="NACA 24xx mean line, two panels")

    n = [r["rows"] for r in table]
    section.loglog(n, [100*abs(r["zero_lift_before"]/r["theory"]-1) for r in table], "s--", ms=5, lw=1.2,
                   color=plotting.ORANGE, label="Slope of the panel")
    section.loglog(n, [100*abs(r["zero_lift"]/r["theory"]-1) for r in table], "o-", ms=5, lw=1.2, color=plotting.BLUE,
                   label="Slope at the control point")
    section.set(xlabel="Panels along the chord", ylabel="Error of the zero-lift angle (%)", title="NACA 24xx in two dimensions")
    for key, label, color, style in (("lift", "Lift", plotting.BLUE, "o-"), ("root_bending", "Root bending", plotting.ORANGE, "s--"),
                                     ("pitching_moment", "Pitching moment", plotting.INK, "^:")):
        whole.loglog(n[:-1], [100*abs(r[key]/table[-1][key]-1) for r in table[:-1]], style, ms=5, lw=1.2, color=color, label=label)
    whole.set(xlabel="Panels along the chord", ylabel=f"Difference from {n[-1]} panels (%)",
              title=f"Rectangular wing, aspect ratio {ASPECT:g}, {ALPHA:g}°")
    for ax, ticks in ((section, n), (whole, n[:-1])):
        ax.set_xticks(ticks, [str(v) for v in ticks])
        ax.minorticks_off()
    for ax in (sketch, section, whole):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


if __name__ == "__main__":
    main()
