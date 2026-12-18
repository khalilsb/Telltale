"""The vortex-lattice wing against lifting-line theory and an independent lattice (#17).

Checks, in order: the native lattice against the independent ring-vortex lattice in
`aeroflow.wing`; the Trefftz plane and the root bending on a prescribed elliptic load;
the span efficiency of elliptic wings; the lift slope against Prandtl's lifting line as
the aspect ratio grows; and near-field against far-field forces as the lattice is
refined. A swept, tapered, cambered wing with dihedral is measured as well, and a
45 degree swept wing is set beside a textbook lattice result.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow.checks import check, order
from aeroflow.parallel import workers

# A wing with every geometric feature: crank, sweep, taper, dihedral, twist, camber.
GENERAL = {"sections": [{"y": 0, "x_leading": 0, "z": 0, "chord": 1.2, "twist": 2},
                        {"y": 1.5, "x_leading": .4, "z": .15, "chord": .8, "twist": 0},
                        {"y": 3, "x_leading": 1, "z": .4, "chord": .4, "twist": -3}],
           "camber": {"maximum": .03, "position": .4}}
ALPHA = 2.                    # degrees, for the elliptic wings
FINE = (160, 8)               # spanwise, chordwise panels of the elliptic checks
ORDER_SPANS = (40, 80, 160, 320)
JOINT = ((20, 1), (40, 2), (80, 4), (160, 8))   # spanwise, chordwise, refined together
SLOPE_ASPECTS = (2, 4, 8, 20, 50, 200, 1000)
SLOPE_STEP = .5               # degrees either side of zero for the lift slope


STARTED = {}                  # aero-wing runs started at once, by their case


def key(case):
    return json.dumps(case, sort_keys=True)


def start(pool, exe, cases):
    """Start the runs of these cases, the largest lattices first. Each case runs once."""
    def size(case):
        lattice = case["lattice"]
        return lattice.get("spanwise", len(case["sections"]))*lattice["chordwise"]
    for case in sorted(cases, key=lambda case: -size(case)):
        if key(case) not in STARTED:
            STARTED[key(case)] = pool.submit(wing.run, exe, case)


def solved(exe, case):
    """The result of aero-wing on a case: from the run started for it, or run now."""
    started = STARTED.get(key(case))
    return started.result() if started else wing.run(exe, case)


def run(exe, case):
    return solved(exe, case)["points"]


def elliptic_case(aspect, spanwise, chordwise, alpha=ALPHA):
    return wing.elliptic(aspect, spanwise, chordwise, alpha=(alpha,))


def elliptic(exe, aspect, spanwise, chordwise, alpha=ALPHA):
    return run(exe, elliptic_case(aspect, spanwise, chordwise, alpha))[0]


def independent_cases():
    """The general wing in sideslip, with cosine spacing and with one strip between each pair of sections."""
    cases = {}
    for spacing, lattice in (("cosine", {"chordwise": 4, "spanwise": 24}),
                             ("sections", {"chordwise": 3, "spacing": "sections"})):
        case = dict(GENERAL, lattice=lattice, alpha=[5.], beta=4., panels=True)
        if spacing == "sections":
            case["sections"] = GENERAL["sections"][:1]+[
                {"y": .75, "x_leading": .2, "z": .075, "chord": 1., "twist": 1}]+GENERAL["sections"][1:]
        cases[spacing] = case
    return cases


def independent(exe):
    """The native lattice and the ring-vortex lattice on the general wing."""
    for spacing, case in independent_cases().items():
        result = solved(exe, case)
        native = result["points"][0]
        gamma, near, far, _ = wing.solve(case, 5., 4.)
        mine = np.array([p["circulation"] for p in native["panels"]])
        check(f"independent lattice, {spacing} spacing: largest circulation difference / largest circulation",
              np.abs(mine-gamma).max()/np.abs(gamma).max(), below=1e-10)
        worst = max(abs(native[field][k]-ref[k])/max(abs(ref[k]), 1e-3)
                    for field, ref in (("near_field", near), ("far_field", far)) for k in ("lift", "drag", "side"))
        check(f"independent lattice, {spacing} spacing: largest relative difference in a force", worst, below=1e-10)
        strips = sum(strip["lift"] for strip in native["strips"])/result["geometry"]["area"]
        check(f"{spacing} spacing: strip lifts summed / near-field lift - 1",
              strips/native["near_field"]["lift"]-1, below=1e-12)


def prescribed_case():
    """An exactly elliptic load of the size an AR 8 wing carries at 2 degrees."""
    n = FINE[0]
    theta = math.pi*(np.arange(n)+.5)/n
    case = wing.elliptic(8, n, 1)
    cl = 2*math.pi*8/10*math.radians(ALPHA)
    peak = cl*.5*(2**2/8)*4/(math.pi*2)        # CL q S = pi b G0 / 4, with b = 2
    case["circulation"] = list(peak*np.sin(theta))
    return case


def prescribed(exe):
    case = prescribed_case()
    flat = run(exe, dict(case, alpha=[0.]))[0]
    check("prescribed elliptic load, planar wake: span efficiency", flat["span_efficiency"],
          reference=1, below=1e-10)
    point = run(exe, dict(case, alpha=[ALPHA]))[0]
    check("prescribed elliptic load: root bending / (CL / 3 pi)",
          point["root_bending"]/(point["far_field"]["lift"]/(3*math.pi)), reference=1, below=1e-3)


def efficiency(exe):
    rows = {}
    for aspect in (4, 8, 20):
        point = elliptic(exe, aspect, *FINE)
        rows[aspect] = point
        e = check(f"elliptic wing, AR {aspect}, {FINE[0]} x {FINE[1]} panels: span efficiency",
                  point["span_efficiency"], reference=.9975, below=.0025)
        check(f"elliptic wing, AR {aspect}: CDi / (CL^2 / pi AR) - 1", 1/e-1)
    finer = elliptic(exe, 8, 2*FINE[0], FINE[1])
    check("elliptic wing, AR 8: change in span efficiency from 160 to 320 spanwise panels",
          finer["span_efficiency"]-rows[8]["span_efficiency"], below=2e-4)
    point = rows[8]
    check("elliptic wing, AR 8: root bending / (CL / 3 pi)",
          point["root_bending"]/(point["far_field"]["lift"]/(3*math.pi)))
    return rows


def slope_case(case):
    return dict(case, alpha=[-SLOPE_STEP, SLOPE_STEP])


def slope(exe, case):
    """Lift slope per radian by a central difference at +-SLOPE_STEP degrees: the wake
    follows the free stream, so lift is linear in incidence only near zero."""
    minus, plus = run(exe, slope_case(case))
    return (plus["far_field"]["lift"]-minus["far_field"]["lift"])/math.radians(2*SLOPE_STEP)


def lift_slope(exe):
    out = []
    for aspect in SLOPE_ASPECTS:
        vlm = slope(exe, wing.elliptic(aspect, 160, 4))
        line = wing.glauert(lambda y, a=aspect: 4*2/(math.pi*a)*np.sqrt(np.clip(1-y*y, 0, None)), 2.,
                            math.radians(ALPHA))[0]/math.radians(ALPHA)
        helmbold = 2*math.pi*aspect/(2+math.sqrt(aspect**2+4))
        out.append((aspect, vlm, line, helmbold))
        check(f"elliptic wing, AR {aspect}: lift slope / lifting line - 1", vlm/line-1)
    check("Glauert lifting line, elliptic AR 8: lift slope against 2 pi AR / (AR + 2)",
          out[2][2], reference=2*math.pi*8/10, below=1e-6)
    check("elliptic wing, AR 1000: |lift slope / lifting line - 1|", abs(out[-1][1]/out[-1][2]-1), below=2e-4)
    return out


SWEPT = [{"y": y, "x_leading": y, "chord": .2} for y in (0, .125, .25, .375, .5)]
SWEPT_CASES = ({"sections": SWEPT, "lattice": {"chordwise": 1, "spacing": "sections"}},
               {"sections": SWEPT[::4], "lattice": {"chordwise": 8, "spanwise": 160}})


def swept(exe):
    """Bertin and Cummings' 45 degree swept wing: span 1, chord 0.2, four horseshoes
    across each half and one along the chord. Their lift slope, 3.443 per radian, is
    quoted from the pySailingVLM validation pages (Table 4); the book was not seen, so
    the panel layout is assumed and the value is recorded, not required."""
    coarse = slope(exe, SWEPT_CASES[0])
    check("45 degree swept wing, 4 x 1 horseshoes per half: lift slope per radian (3.443 quoted)", coarse)
    fine = slope(exe, SWEPT_CASES[1])
    check("45 degree swept wing, 160 x 8 panels: lift slope per radian", fine)
    return coarse, fine


def general_case(spanwise, chordwise, **extra):
    return dict(GENERAL, lattice={"chordwise": chordwise, "spanwise": spanwise}, alpha=[5.], **extra)


def near_far(exe):
    ratios = []
    for n in ORDER_SPANS:
        point = elliptic(exe, 8, n, 1)
        ratios.append(point["near_field"]["drag"]/point["far_field"]["drag"])
    order("elliptic wing, AR 8, one chordwise panel: near-field drag / far-field drag - 1",
          ORDER_SPANS, [r-1 for r in ratios], above=.9)
    point = elliptic(exe, 8, *FINE)
    check(f"elliptic wing, AR 8, {FINE[0]} x {FINE[1]} panels: near-field drag / far-field drag",
          point["near_field"]["drag"]/point["far_field"]["drag"], reference=1, below=.02)
    check(f"elliptic wing, AR 8, {FINE[0]} x {FINE[1]} panels: near-field lift / far-field lift",
          point["near_field"]["lift"]/point["far_field"]["lift"], reference=1, below=1e-3)
    general = []
    for n in (40, 160, 320):
        p = run(exe, general_case(n, 4))[0]
        general.append((n, p))
        check(f"general wing, {n} x 4 panels: near-field drag / far-field drag",
              p["near_field"]["drag"]/p["far_field"]["drag"])
    check("general wing, 320 x 4 panels: near-field lift / far-field lift",
          general[-1][1]["near_field"]["lift"]/general[-1][1]["far_field"]["lift"], reference=1, below=.01)
    joint = []
    for n, c in JOINT:
        p = run(exe, general_case(n, c))[0]
        joint.append(p["near_field"]["drag"]/p["far_field"]["drag"])
        limit = {"reference": 1, "below": .03} if (n, c) == JOINT[-1] else {}
        check(f"general wing, {n} x {c} panels: near-field drag / far-field drag", joint[-1], **limit)
    order("general wing, spanwise and chordwise panels doubled together: near-field drag / far-field drag - 1",
          [n for n, _ in JOINT], [r-1 for r in joint], above=.8)
    plus, minus = (run(exe, general_case(48, 4, beta=b))[0] for b in (4., -4.))
    check("general wing in sideslip: side force + side force at the opposite sideslip",
          plus["far_field"]["side"]+minus["far_field"]["side"], below=1e-12)
    check("general wing in sideslip: rolling moment + rolling moment at the opposite sideslip",
          plus["moment"][0]+minus["moment"][0], below=1e-12)
    check("general wing, 48 x 4 panels, 4 degrees of sideslip: near-field side force / far-field side force",
          plus["near_field"]["side"]/plus["far_field"]["side"])
    return ratios, point, general


def plot(exe, folder, rows, slopes, ratios):
    plt = plotting.pyplot()
    folder = Path(folder)

    # The lattice of the general wing, coloured by the pressure jump.
    from matplotlib import cm, colors
    from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
    case = dict(GENERAL, lattice={"chordwise": 6, "spanwise": 32}, alpha=[5.], panels=True)
    point = run(exe, case)[0]
    lat = wing.lattice(case)
    jump = np.array([p["pressure_jump"] for p in point["panels"]]).reshape(lat.rows, lat.strips)
    nodes = lat.nodes
    quads = [[nodes[i, j], nodes[i, j+1], nodes[i+1, j+1], nodes[i+1, j]]
             for i in range(lat.rows) for j in range(lat.strips)]
    norm = colors.Normalize(0, float(jump.max()))
    fig = plt.figure(figsize=(9, 5.6))
    ax = fig.add_subplot(projection="3d")
    ax.add_collection3d(Poly3DCollection(quads, facecolors=cm.Blues(norm(jump.ravel())*.85+.1),
                                         edgecolors=plotting.MUTED, linewidths=.3))
    t = wing.freestream(5.)
    wake = [[nodes[-1, k], nodes[-1, k]+2*t] for k in range(0, lat.strips+1, 2)]
    ax.add_collection3d(Line3DCollection(wake, colors=plotting.ORANGE, linewidths=.6))
    bound = [[p["bound"][0], p["bound"][1]] for p in point["panels"]]
    ax.add_collection3d(Line3DCollection(bound, colors=plotting.INK, linewidths=.5))
    ax.set(xlim=(-.5, 3.5), ylim=(-3.2, 3.2), zlim=(-.5, 1), xlabel="x", ylabel="y", zlabel="z")
    ax.set_box_aspect((4, 6.4, 1.5))
    ax.set_zticks([-.5, 0, .5, 1])
    ax.view_init(elev=28, azim=-125)
    ax.set_title("Vortex lattice of a cranked, swept, tapered wing with dihedral, at 5°")
    bar = fig.colorbar(cm.ScalarMappable(norm=norm, cmap="Blues"), ax=ax, shrink=.6, pad=.08)
    bar.set_label("Pressure jump, lower minus upper Cp")
    fig.text(.02, .05, "Black: bound vortices on the quarter-chord line of each panel. "
             "Orange: the wake, along the free stream (every second line).", fontsize=8, color=plotting.MUTED)
    plotting.save(fig, folder/"wing-lattice.png")

    # Elliptic wings: span loading, span efficiency, and near against far field.
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    ax = axes[0]
    ax.axhline(1, color=plotting.MUTED, lw=1, ls="--")
    for (aspect, point), color in zip(rows.items(), plotting.SERIES):
        n = len(point["strips"])
        theta = math.pi*(np.arange(n)+.5)/n          # the strips' control points, y = -cos(theta)
        g = np.array([s["circulation"] for s in point["strips"]])
        edges = -np.cos(math.pi*np.arange(n+1)/n)
        peak = 4/math.pi*np.sum(g*np.diff(edges))/2  # the ellipse with the same lift
        right = slice(n//2, n-1)
        ratio = g/(peak*np.sin(theta))
        ax.plot(-np.cos(theta[right]), ratio[right], color=color, lw=1.5, label=f"AR {aspect}")
        ax.plot(-np.cos(theta[-1]), ratio[-1], "o", color=color, ms=5)
    ax.set(xlabel="2y / b", ylabel="Circulation / ellipse of the same lift",
           title="Span loading against the ellipse, 160 x 8")
    ax.legend(frameon=False, loc="lower left")
    ax.annotate("Dots: the tip strip, a triangle", (1, .98), (.45, .66), fontsize=8, color=plotting.MUTED,
                arrowprops={"arrowstyle": "-", "color": plotting.MUTED, "lw": .6})
    ax.grid(True)
    ax = axes[1]
    aspects = list(rows)
    ax.bar([str(a) for a in aspects], [1-rows[a]["span_efficiency"] for a in aspects],
           color=plotting.BLUE, width=.5)
    for k, a in enumerate(aspects):
        ax.text(k, 1-rows[a]["span_efficiency"], f"e = {rows[a]['span_efficiency']:.4f}",
                ha="center", va="bottom", fontsize=9)
    ax.set(xlabel="Aspect ratio", ylabel="1 - e", title="Span efficiency (lifting line: e = 1)")
    ax.grid(True, axis="y")
    ax = axes[2]
    ax.loglog(ORDER_SPANS, [1-r for r in ratios], "o-", color=plotting.BLUE, label="1 - near / far, one chordwise panel")
    ax.loglog(ORDER_SPANS, [(1-ratios[0])*ORDER_SPANS[0]/n for n in ORDER_SPANS], color=plotting.MUTED,
              lw=1, ls=":", label="First order")
    ax.set(xlabel="Spanwise panels", ylabel="Relative difference", title="Near-field against far-field drag, AR 8")
    ax.legend(frameon=False)
    ax.grid(True, which="both")
    fig.tight_layout()
    plotting.save(fig, folder/"wing-elliptic.png")

    # Lift slope against aspect ratio.
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    a, vlm, line, helm = (np.array(c) for c in zip(*slopes))
    ax = axes[0]
    ax.semilogx(a, vlm/(2*math.pi), "o-", color=plotting.BLUE, label="Vortex lattice, 160 x 4")
    ax.semilogx(a, line/(2*math.pi), color=plotting.INK, lw=1, ls="--", label="Lifting line, 2πAR/(AR+2)")
    ax.semilogx(a, helm/(2*math.pi), color=plotting.ORANGE, lw=1, ls=":", label="Helmbold's estimate")
    ax.set(xlabel="Aspect ratio", ylabel="Lift slope / 2π", title=f"Elliptic wings, slope at ±{SLOPE_STEP:g}°")
    ax.legend(frameon=False)
    ax.grid(True, which="both")
    ax = axes[1]
    ax.loglog(a, 1-vlm/line, "o-", color=plotting.BLUE)
    ax.set(xlabel="Aspect ratio", ylabel="1 - lattice / lifting line",
           title="The lattice approaches the lifting line")
    ax.grid(True, which="both")
    fig.tight_layout()
    plotting.save(fig, folder/"wing-lift-slope.png")


def planned():
    """Every aero-wing case of the checks, built as the checks build them."""
    prescribed = prescribed_case()
    return [*independent_cases().values(), dict(prescribed, alpha=[0.]), dict(prescribed, alpha=[ALPHA]),
            *(elliptic_case(aspect, *FINE) for aspect in (4, 8, 20)), elliptic_case(8, 2*FINE[0], FINE[1]),
            *(slope_case(wing.elliptic(aspect, 160, 4)) for aspect in SLOPE_ASPECTS),
            *(slope_case(case) for case in SWEPT_CASES),
            *(elliptic_case(8, n, 1) for n in ORDER_SPANS),
            *(general_case(n, 4) for n in (40, 160, 320)), *(general_case(n, c) for n, c in JOINT),
            *(general_case(48, 4, beta=b) for b in (4., -4.))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, help="aero-wing")
    parser.add_argument("--plot", type=Path, help="folder for the figures")
    args = parser.parse_args()
    cases = planned()
    with ThreadPoolExecutor(workers(len(cases), 4)) as pool:
        start(pool, args.executable, cases)
        independent(args.executable)
        prescribed(args.executable)
        rows = efficiency(args.executable)
        slopes = lift_slope(args.executable)
        coarse, fine = swept(args.executable)
        ratios, _, _ = near_far(args.executable)
    for aspect, vlm, line, helm in slopes:
        print(f"AR {aspect:5}: lift slope {vlm:.4f}, lifting line {line:.4f}, Helmbold {helm:.4f}")
    for n, r in zip(ORDER_SPANS, ratios):
        print(f"{n:4} spanwise panels: near / far drag {r:.5f}")
    print(f"45 degree swept wing: lift slope {coarse:.4f} (4 x 1 per half), {fine:.4f} (160 x 8)")
    if args.plot:
        plot(args.executable, args.plot, rows, slopes, ratios)

if __name__ == "__main__":
    main()
