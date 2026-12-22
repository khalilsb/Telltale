"""A propeller's slipstream in aero-wing: the slender limit with a profile, and PROWIM against Veldhuis (2005). (#81, piece 2)

The limits are in slipstream-limits.md ("Piece 2"), committed with the model before the code. Checks, in order:

- The slender-body limit, piece 1's wing of aspect ratio 0.2 through a centred tube of radius 1, with a profile whose two sides
  differ in speed and upwash and vary with the radius: the lift the profile adds, and the inboard half's load minus the outboard
  half's that it adds, against the exact solution in the plane across the stream, at 0.01, 4 and 8 degrees, with the tube at the
  free stream's speed and at (U_j/U)^2 = 1.851.
- PROWIM: the tube from the measured profiles of fig. 6.60 (prowim-slipstream.csv) by aeroflow.propeller; its thrust against the
  stated T_c; the jump J of the section lift across the slipstream at 0, 4 and 8 degrees against fig. 6.11 (prowim-span.csv); the
  spread of J as each count and the tube's length behind are doubled; J with the hub at the free stream and with the length ahead
  doubled; every row.

That cases without a profile give the same bytes as main's program, and a profile of the tube's own speed without upwash the
same as no profile, was checked by hand, because it needs the program from before the change. The mirror image, the sides and
the refused profiles are in tests/cpp/slipstream.cpp.

    python prowim.py aero-wing [--csv rows.csv] [--plot fig.png]
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting, propeller, wing
from aeroflow.checks import check
from slipstream import LAN_RATIO, cross_plane, rectangle

HERE = Path(__file__).resolve().parent
SLENDER = {1.: .02, LAN_RATIO: .03}          # slipstream-limits.md, piece 2: (U_j/U)^2 and the limit
J_LIMIT, SPREAD = .20, .05
J_MEASURED = {0.: .162, 4.: .185, 8.: .181}  # slipstream-limits.md, from prowim-span.csv
ALPHAS = (0., 4., 8.)
# Not met in the first run of piece 2 (6163f54), recorded and reported: J too high with the measured swirl and no recovery
# factor, as Veldhuis's own lattice needed about 0.5 (slipstream-limits.md, "First run of piece 2").
KNOWN_UNMET = {
    "PROWIM, 0 degrees: J / the measured 0.162 - 1": .416405,
    "PROWIM, 4 degrees: J / the measured 0.185 - 1": .466533,
    "PROWIM, 8 degrees: J / the measured 0.181 - 1": .616938,
}
# PROWIM (notes of piece 1, slipstream-limits.md): lengths in metres.
SEMISPAN, CHORD, R, AXIS, DISC, MEASURED, Q, RHO = .640, .240, .118, .300, .2018, .063, 1500., 1.2
BASE = dict(spanwise=80, rows=8, around=32, along=48, ahead=DISC, behind=10*CHORD)
INBOARD_ROWS, OUTBOARD_ROWS, NACELLE_ROWS, SCALE_ROWS = (4, 5, 6), (9, 10, 11), (7, 8), (14, 15, 16, 17)


def case(sections, alphas, *, spanwise, rows, tubes):
    return {"sections": sections, "alpha": list(alphas), "lattice": {"chordwise": rows, "spanwise": spanwise},
            "slipstreams": tubes}


def loads(result):
    """For each incidence, the strips' middles and their g = circulation x speed."""
    out = []
    for p in result["points"]:
        y = np.array([s["y"] for s in p["strips"]])
        g = np.array([s["circulation"]*s["speed"] for s in p["strips"]])
        out.append((y, g))
    return out


# The slender limit's profile: two sides that differ, each varying with the radius in speed and upwash, both of the tube's
# speed at its edge and equal speeds on the axis.
SLENDER_R = np.linspace(0, 1, 21)


def slender_profile(speed):
    return {"r": SLENDER_R.tolist(),
            "inboard": {"speed": (speed*(1+.1*(1-SLENDER_R**2))).tolist(), "upwash": (.03*np.sin(np.pi*SLENDER_R)).tolist()},
            "outboard": {"speed": (speed*(1+.1*(1-SLENDER_R)**2)).tolist(), "upwash": (-.08*SLENDER_R*(1-SLENDER_R)).tolist()}}


def slender_onset(speed, alpha, profiled):
    """psi_n on the slit, as aero-wing sets it at a control point of a flat wing: -U^2 sin(alpha) - U w cos(alpha)."""
    p = slender_profile(speed)
    a = math.radians(alpha)

    def onset(y):
        inside = np.abs(y) < 1
        if not profiled:
            u, w = np.where(inside, speed, 1.), 0*y
        else:
            side = lambda key, name: np.interp(np.abs(y), SLENDER_R, p[key][name])
            u = np.where(inside, np.where(y < 0, side("inboard", "speed"), side("outboard", "speed")), 1.)
            w = np.where(inside, np.where(y < 0, side("inboard", "upwash"), side("outboard", "upwash")), 0.)
        return -u*u*math.sin(a)-u*w*math.cos(a)
    return onset


def halves(y, g, semispan):
    """The integral of g over the span, and that over y < 0 minus that over y > 0, by the trapezoid with g = 0 at the tips."""
    y = np.concatenate([[-semispan], y, [semispan]])
    g = np.concatenate([[0.], g, [0.]])
    whole = float(np.sum(0.5*(g[1:]+g[:-1])*np.diff(y)))
    yy = np.linspace(-semispan, semispan, 20001)
    gg = np.interp(yy, y, g)
    left, right = yy <= 0, yy >= 0
    return whole, float(np.trapezoid(gg[left], yy[left])-np.trapezoid(gg[right], yy[right]))


def section_lift(y, g, rows_percent):
    """c_l = 2 g / c on the free stream's dynamic pressure, at the rows of taps, linear between the strips' middles."""
    keep = y > 0
    return np.interp(np.asarray(rows_percent)/100*SEMISPAN, y[keep], 2*g[keep]/CHORD)


def jump(cl, measured_cl, alpha):
    """J, with the computed section lift first scaled by the measured outboard rows at 4 and 8 degrees. Returns J and the
    scaled lift."""
    scale = 1. if alpha == 0 else np.mean(measured_cl[list(SCALE_ROWS)])/np.mean(cl[list(SCALE_ROWS)])
    s = scale*cl
    return float(np.mean(s[list(INBOARD_ROWS)])-np.mean(s[list(OUTBOARD_ROWS)])), s


def measured_profiles():
    rows = [r for r in csv.reader(line for line in (HERE/"prowim-slipstream.csv").open(encoding="utf-8") if not line.startswith("#"))][1:]
    out = {"dpt_pa": {}, "vt_ms": {}}
    for side in propeller.SIDES:
        for quantity in out:
            pts = sorted((float(r), float(v)) for s, q, r, v in rows if s == side and q == quantity)
            out[quantity][side] = (np.array([p[0] for p in pts]), np.array([p[1] for p in pts]))
    return out


def measured_span():
    rows = [r for r in csv.reader(line for line in (HERE/"prowim-span.csv").open(encoding="utf-8") if not line.startswith("#"))][1:]
    out = {}
    for alpha in ALPHAS:
        pts = sorted((float(s), float(c)) for a, s, c in rows if float(a) == alpha)
        out[alpha] = (np.array([p[0] for p in pts]), np.array([p[1] for p in pts]))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("wing", type=Path, help="aero-wing")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    exe = args.wing.resolve()
    failures = []

    def record(name, value, **limits):
        known = KNOWN_UNMET.get(name)
        try:
            check(name, value, known_unmet=known is not None, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None and abs(value) < limits["below"]:
            failures.append(f"{name}: now met ({value:.6g}); take it out of KNOWN_UNMET")
        elif known is not None and abs(value-known) > 1e-4:
            failures.append(f"{name}: {value:.6g} moved from the recorded {known:.6g}")

    # The slender limit. The lattice and the cross plane each get the profile at their own points; the load the profile adds is
    # the load with it minus that of the same tube without it.
    sections = rectangle(3., 30.)
    for ratio, limit in SLENDER.items():
        speed = math.sqrt(ratio)
        plain = {"y": 0., "radius": 1., "speed": speed, "ahead": 20., "behind": 20., "panels": {"around": 24, "along": 96}}
        runs = [loads(wing.run(exe, case(sections, (.01, 4., 8.), spanwise=36, rows=16,
                                         tubes=[{**plain, **({"profile": slender_profile(speed)} if p else {})}])))
                for p in (False, True)]
        for k, alpha in enumerate((.01, 4., 8.)):
            (y, g0), (_, g1) = runs[0][k], runs[1][k]
            # The cross plane's jump of psi has the opposite sign to aero-wing's g: positive incidence gives it negative, which
            # is why piece 1 takes its size. The first run compared them without the minus (slipstream-limits.md).
            ey, e0 = cross_plane(ratio, 3., 1., None, onset=slender_onset(speed, alpha, False))
            _, e1 = cross_plane(ratio, 3., 1., None, onset=slender_onset(speed, alpha, True))
            added, exact = g1-g0, -(e1-e0)
            lift, side = halves(y, added, 3.)
            exact_lift, exact_side = halves(ey, exact, 3.)
            label = f"Slender limit, (U_j/U)^2 = {ratio:.4g}, a profile, {alpha:g} degrees"
            record(f"{label}: lift the profile adds / the exact one - 1", lift/exact_lift-1, below=limit)
            record(f"{label}: inboard minus outboard load it adds / the exact one - 1", side/exact_side-1, below=limit)
            record(f"{label}: largest difference of the load it adds, over the largest exact one",
                   np.abs(np.interp(y, ey, exact)-added).max()/np.abs(exact).max())

    # PROWIM.
    data = measured_profiles()
    span = measured_span()
    pressure, swirl = data["dpt_pa"], data["vt_ms"]

    def tube(hub="held", ahead=BASE["ahead"], behind=BASE["behind"], around=BASE["around"], along=BASE["along"]):
        return propeller.slipstream(y=AXIS, radius=R, x_measured=MEASURED, x_wing=DISC+CHORD/4, q=Q, density=RHO,
                                    pressure=pressure, swirl=swirl, up="inboard", ahead=ahead, behind=behind,
                                    panels={"around": around, "along": along}, hub=hub)

    def prowim(alphas=ALPHAS, *, spanwise=BASE["spanwise"], rows=BASE["rows"], **tube_options):
        s = tube(**tube_options)
        result = loads(wing.run(exe, case(rectangle(SEMISPAN, CHORD), alphas, spanwise=spanwise, rows=rows, tubes=[s.tube])))
        out = {}
        for alpha, (y, g) in zip(alphas, result):
            rows_percent, measured_cl = span[alpha]
            cl = section_lift(y, g, rows_percent)
            out[alpha] = (*jump(cl, measured_cl, alpha), cl)
        return s, out

    s, base = prowim()
    record("PROWIM: T_c from the profiles of total pressure rise, against the stated 0.168", s.thrust_coefficient, reference=.168)
    record("PROWIM: the uniform disc's induction a", s.induction)
    record("PROWIM: radius of the tube at the wing / the propeller's", s.radius/R)
    record("PROWIM: speed of the tube at the wing (the edge's condition), over the free stream's", s.speed)
    for alpha in ALPHAS:
        rows_percent, measured_cl = span[alpha]
        measured_j = jump(measured_cl, measured_cl, 0.)[0]
        record(f"PROWIM, {alpha:g} degrees: measured J from prowim-span.csv against the stated {J_MEASURED[alpha]}", measured_j,
               reference=J_MEASURED[alpha])
        j = base[alpha][0]
        record(f"PROWIM, {alpha:g} degrees: J / the measured {J_MEASURED[alpha]} - 1", j/J_MEASURED[alpha]-1, below=J_LIMIT)
        scaled = base[alpha][1]
        outside = [k for k in range(len(rows_percent)) if k not in NACELLE_ROWS]
        record(f"PROWIM, {alpha:g} degrees: largest difference of a row, scaled, from the measured, nacelle's rows left out",
               np.abs(scaled-measured_cl)[outside].max())
        for k in NACELLE_ROWS:
            record(f"PROWIM, {alpha:g} degrees: row beside the nacelle at {rows_percent[k]:.1f}%, scaled, minus the measured",
                   scaled[k]-measured_cl[k])

    # The spread of J at 4 degrees.
    j4 = [base[4.][0]]
    for change in (dict(spanwise=2*BASE["spanwise"]), dict(rows=2*BASE["rows"]), dict(around=2*BASE["around"]),
                   dict(along=2*BASE["along"]), dict(behind=2*BASE["behind"])):
        j4.append(prowim((4.,), **change)[1][4.][0])
    record("PROWIM, 4 degrees: spread of J as strips, chordwise panels, tube panels around and along and the length behind are "
           "each doubled, (largest - smallest) / J", (max(j4)-min(j4))/j4[0], below=SPREAD)
    free = prowim(hub="free")[1]
    longer = prowim(ahead=2*BASE["ahead"])[1]
    for alpha in ALPHAS:
        record(f"PROWIM, {alpha:g} degrees: J with the hub at the free stream / the measured - 1", free[alpha][0]/J_MEASURED[alpha]-1)
        record(f"PROWIM, {alpha:g} degrees: J with the length ahead doubled / the measured - 1", longer[alpha][0]/J_MEASURED[alpha]-1)

    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.writer(stream, lineterminator="\n")
            out.writerow(["alpha_deg", "span_percent", "measured", "computed", "computed_scaled"])
            for alpha in ALPHAS:
                rows_percent, measured_cl = span[alpha]
                for k in range(len(rows_percent)):
                    out.writerow([f"{alpha:g}", f"{rows_percent[k]:.2f}", f"{measured_cl[k]:.4f}", f"{base[alpha][2][k]:.4f}",
                                  f"{base[alpha][1][k]:.4f}"])
    if args.plot:
        plot(args.plot, s, span, base)
    if failures:
        raise AssertionError("\n".join(failures))


def plot(path, s, span, base):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.2), layout="constrained")
    profile = s.tube["profile"]
    r = np.array(profile["r"])
    left = axes[0]
    for side, sign, color in (("inboard", -1, plotting.BLUE), ("outboard", 1, plotting.ORANGE)):
        y = (AXIS+sign*np.concatenate([r, [s.radius]]))/SEMISPAN*100
        speed = np.concatenate([profile[side]["speed"], [profile[side]["speed"][-1]]])
        upwash = np.concatenate([profile[side]["upwash"], [profile[side]["upwash"][-1]]])
        left.plot(y, speed-1, color=color, lw=1.5, label=f"Speed - 1, {side}")
        left.plot(y, np.degrees(np.arctan(upwash/speed))/10, "--", color=color, lw=1.2, label=f"Swirl angle (°) / 10, {side}")
    left.set(xlabel="Span (%)", ylabel="At the wing", title=f"The slipstream at the wing: T_c = {s.thrust_coefficient:.3f}")
    for ax, alpha in zip(axes[1:], ALPHAS):
        rows_percent, measured_cl = span[alpha]
        ax.plot(rows_percent, measured_cl, "o", mfc="none", ms=6, color=plotting.INK, label="Veldhuis (2005), fig. 6.11")
        ax.plot(rows_percent, base[alpha][1], "s-", ms=3.5, lw=1.2, color=plotting.BLUE,
                label="aero-wing" + ("" if alpha == 0 else ", scaled by the outboard rows"))
        for k in NACELLE_ROWS:
            ax.plot(rows_percent[k], measured_cl[k], "x", color=plotting.ORANGE, ms=8)
        ax.set(xlabel="Span (%)", ylabel="Section lift c_l", title=f"PROWIM, propeller on, {alpha:g}°")
    for ax in axes:
        for edge in (AXIS-s.radius, AXIS+s.radius):
            ax.axvline(edge/SEMISPAN*100, color=plotting.INK, lw=.6, ls=":")
        ax.grid(True)
        ax.legend(frameon=False, fontsize=7)
    plotting.save(fig, path)


if __name__ == "__main__":
    main()
