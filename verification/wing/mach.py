"""The wing at a Mach number, by Goethert's rule, against what linear subsonic theory gives elsewhere. (#79)

The limits are in mach-limits.md, committed before the first such wing was run. Checks, in order:

- Mach 0 against no Mach number.
- The middle of a very long flat wing, straight and swept, against simple sweep theory.
- Elliptic wings against the lifting line: the lift slope, and the span efficiency, which should not change.
- A cranked wing with camber, twist and dihedral against the rule applied here, outside the program.
- With thickness: the lift gained, the section's lift slope against Kaplan's second-order theory and the trend of the
  measurements McCroskey reviewed, and the Mach number at which the section reaches the speed of sound. No limits.

    python mach.py aero-wing [--csv table.csv] [--plot fig.png]
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow.checks import check
from lifting_line import GENERAL

STRAIGHT, SWEPT, LINE, EFFICIENCY, OUTSIDE = .001, .005, .005, .005, 1e-10     # mach-limits.md
MACHS = (.3, .5, .7)
SWEEP = 30.
STEP = .5                                            # degrees either side of zero for a lift slope
THICKNESS, ASPECT = .12, 11.                         # the wing with thickness, about as slender as a regional turboprop's
LIFTS = (0., .2, .4, .6)
GAMMA = 1.4


def stretch(mach):
    return math.sqrt(1-mach*mach)


def points(exe, case, mach=None, **extra):
    return wing.run(exe, dict(case, **extra, **({} if mach is None else {"mach": mach})))["points"]


def long_slope(exe, sweep, mach):
    """Section lift slope per radian in the middle of one half of a very long wing, on its streamwise chord."""
    far = 1e6
    case = {"sections": [{"y": 0, "chord": 1}, {"y": far, "x_leading": far*math.tan(math.radians(sweep)), "chord": 1}],
            "lattice": {"chordwise": 4, "spacing": "sections"}, "alpha": [-STEP, STEP]}
    low, high = (2*p["strips"][0]["circulation"] for p in points(exe, case, mach))
    return (high-low)/math.radians(2*STEP)


def sweep_theory(sweep, mach):
    c = math.cos(math.radians(sweep))
    return 2*math.pi*c/math.sqrt(1-(mach*c)**2)


def slope(exe, aspect, mach):
    low, high = (p["far_field"]["lift"] for p in points(exe, wing.elliptic(aspect, 160, 4, alpha=(-STEP, STEP)), mach))
    return (high-low)/math.radians(2*STEP)


def outside(exe, mach):
    """The cranked wing's loads by the rule: stretch the case here, solve it without a Mach number, scale the result."""
    b, alpha, about = stretch(mach), 5., (.3, 0, -.5)
    case = dict(GENERAL, lattice={"chordwise": 4, "spanwise": 24}, alpha=[alpha], moment_reference=list(about), panels=True)
    flow = dict(case, alpha=[b*alpha], camber=dict(case["camber"], maximum=b*case["camber"]["maximum"]),
                sections=[dict(s, y=b*s["y"], z=b*s["z"], twist=b*s["twist"]) for s in case["sections"]])
    stretched, real = wing.run(exe, flow), wing.run(exe, dict(case, mach=mach))
    there, here = stretched["points"][0], real["points"][0]
    worst = 0.
    # Forces and moments, not coefficients: the two wings have different areas. A width adds one power of b, a lever across
    # the span another.
    before, after = stretched["geometry"], real["geometry"]
    for field in ("far_field", "near_field"):
        for name, power in (("lift", 3), ("drag", 4)):
            worst = max(worst, abs(here[field][name]*after["area"]/(there[field][name]*before["area"]/b**power)-1))
    worst = max(worst, abs(here["root_bending"]*after["area"]*after["span"]/(there["root_bending"]*before["area"]*before["span"]/b**4)-1))
    # The pitching moment from the independent lattice, which keeps the forces along x and z apart.
    near = wing.solve(flow, b*alpha)[1]
    pitch = (near["z_fx"]-b*about[2]*near["x"])/b**5-(near["x_fz"]-about[0]*near["z"])/b**3
    worst = max(worst, abs(here["moment"][1]*after["area"]*after["mean_chord"]/(pitch*before["area"])-1))
    worst = max(worst, abs(here["span_efficiency"]/there["span_efficiency"]-1))
    for name in ("circulation", "pressure_jump"):
        mine, rule = (np.array([p[name] for p in q["panels"]]) for q in (here, there))
        worst = max(worst, np.abs(mine-rule/b**2).max()/np.abs(mine).max())
    plain = points(exe, case)[0]
    for a, r in zip(here["strips"], plain["strips"]):        # the strips are those of the real wing
        worst = max(worst, abs(a["y"]-r["y"]), abs(a["chord"]-r["chord"]))
    return worst, sum(s["lift"] for s in here["strips"])/after["area"]/here["near_field"]["lift"]-1, here["far_field"]["lift"]/plain["far_field"]["lift"]-1


def kaplan(mach, gain):
    """Lift of a thick section over its lift at Mach 0, to second order (NACA Report 834, eq. 53, on an ellipse).

    An ellipse of thickness ratio t has a lift slope of 2 pi (1 + t), so t is read here as the gain of the slope at Mach 0.
    That is how the report carries its result over to other symmetrical sections (eq. 56)."""
    m = 1/stretch(mach)
    return m+gain/(1+gain)*(m*(m-1)+(GAMMA+1)/4*(m*m-1)**2)


def thick(exe, table):
    """Lift with thickness at each Mach number, and where the section reaches the speed of sound."""
    case = {"sections": [{"y": 0, "chord": 1}, {"y": ASPECT/2, "chord": 1}], "alpha": 4., "thickness": THICKNESS}
    name = f"Rectangular NACA 0012 wing, aspect ratio {ASPECT:g}, 4 degrees"
    for mach in (0., *MACHS):
        p = points(exe, case, mach)[0]
        assert p["thickness"]["converged"]
        gain = p["far_field"]["lift"]/p["thickness"]["thin"]["far_field"]["lift"]-1
        check(f"{name}, Mach {mach:g}: part of the lift gained by thickness", gain)
        table.append(dict(group="thickness", name="gain", mach=mach, result=gain, reference=math.nan))
    still = points(exe, case, 0.)[0]["far_field"]["lift"]
    check(f"{name}: lift at Mach 0.5 / Mach 0 - 1", points(exe, case, .5)[0]["far_field"]["lift"]/still-1)

    long = {"sections": [{"y": 0, "chord": 1}, {"y": 1e6, "chord": 1}], "lattice": {"spacing": "sections"}, "thickness": THICKNESS}

    def section_slope(mach):
        low, high = (2*p["strips"][0]["circulation"] for p in points(exe, long, mach, alpha=[-STEP, STEP]))
        return (high-low)/math.radians(2*STEP)
    still = section_slope(0.)
    table.append(dict(group="section slope", name="per radian", mach=0., result=still, reference=2*math.pi))
    for mach in MACHS:
        rise, second = section_slope(mach)/still, kaplan(mach, still/(2*math.pi)-1)
        check(f"NACA 0012 section, Mach {mach:g}: rise of the lift slope times b - 1 (measured below Mach 0.5: 0 within 0.02)",
              rise*stretch(mach)-1)
        check(f"NACA 0012 section, Mach {mach:g}: rise of the lift slope / Kaplan's second-order theory - 1", rise/second-1)
        table.append(dict(group="section", name="rise", mach=mach, result=rise, reference=second))

    # The critical Mach number of the section at a given lift, from a very long wing.
    for lift in LIFTS:
        low, high = .05, .95
        while high-low > 1e-3:
            mach = .5*(low+high)
            zero, one = points(exe, long, mach, alpha=[0., 1.])
            per_degree = 2*(one["strips"][0]["circulation"]-zero["strips"][0]["circulation"])
            at = points(exe, long, mach, alpha=lift/per_degree)[0]
            low, high = (low, mach) if at["mach"]["reaches_sound"] else (mach, high)
        check(f"NACA 0012 section, lift coefficient {lift:g}: Mach number at which it reaches the speed of sound", .5*(low+high))
        table.append(dict(group="critical", name=f"{lift:g}", mach=.5*(low+high), result=lift, reference=math.nan))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("wing", type=Path, help="aero-wing")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    exe, table = args.wing.resolve(), []

    general = dict(GENERAL, lattice={"chordwise": 4, "spanwise": 24}, alpha=[0., 5.], panels=True)
    for label, case in (("", general), (" with thickness", dict(general, thickness=THICKNESS))):
        check(f"Cranked wing{label}: results that differ between Mach 0 and no Mach number",
              float(points(exe, case, 0.) != points(exe, case)), below=.5)

    for sweep, limit in ((0., STRAIGHT), (SWEEP, SWEPT)):
        for mach in (0., *MACHS):
            mine, wanted = long_slope(exe, sweep, mach), sweep_theory(sweep, mach)
            check(f"Very long wing swept by {sweep:g} degrees, Mach {mach:g}: section lift slope / simple sweep theory - 1",
                  mine/wanted-1, **({"below": limit} if mach else {}))
            table.append(dict(group="long", name=f"{sweep:g}", mach=mach, result=mine, reference=wanted))

    for aspect in (50, 20):
        still = slope(exe, aspect, 0.)
        for mach in MACHS:
            mine, wanted = slope(exe, aspect, mach)/still, (aspect+2)/(stretch(mach)*aspect+2)
            check(f"Elliptic wing, aspect ratio {aspect}, Mach {mach:g}: rise of the lift slope / lifting line - 1", mine/wanted-1,
                  **({"below": LINE} if aspect == 50 else {}))
            table.append(dict(group="elliptic", name=f"{aspect}", mach=mach, result=mine, reference=wanted))
    still = points(exe, wing.elliptic(8, 160, 8, alpha=(2.,)), 0.)[0]["span_efficiency"]
    for mach in MACHS:
        mine = points(exe, wing.elliptic(8, 160, 8, alpha=(2.,)), mach)[0]["span_efficiency"]
        check(f"Elliptic wing, aspect ratio 8, Mach {mach:g}: change of the span efficiency", mine-still, below=EFFICIENCY)

    for mach in MACHS:
        worst, strips, rise = outside(exe, mach)
        check(f"Cranked wing, Mach {mach:g}: largest relative difference from the rule applied outside the program", worst, below=OUTSIDE)
        check(f"Cranked wing, Mach {mach:g}: strip lifts summed / near-field lift - 1", strips, below=1e-12)
        check(f"Cranked wing, Mach {mach:g}: part of the lift gained", rise)

    thick(exe, table)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in table])
    if args.plot:
        plot(table, args.plot)


def plot(table, path):
    plt = plotting.pyplot()
    fig, ((long, line), (section, sound)) = plt.subplots(2, 2, figsize=(11.5, 8.4), layout="constrained")
    m = np.linspace(0, .75, 150)
    for sweep, color in ((0., plotting.BLUE), (SWEEP, plotting.ORANGE)):
        rows = [r for r in table if r["group"] == "long" and r["name"] == f"{sweep:g}"]
        long.plot(m, [sweep_theory(sweep, v) for v in m], color=color, lw=1.2, label=f"Simple sweep theory, {sweep:g}°")
        long.plot([r["mach"] for r in rows], [r["result"] for r in rows], "o", ms=6, color=color, label=f"aero-wing, {sweep:g}°")
    long.set(xlabel="Mach number", ylabel="Section lift slope per radian", title="Middle of a very long wing")
    for aspect, color in ((50, plotting.BLUE), (20, plotting.ORANGE)):
        rows = [r for r in table if r["group"] == "elliptic" and r["name"] == f"{aspect}"]
        line.plot(m, [(aspect+2)/(stretch(v)*aspect+2) for v in m], color=color, lw=1.2, label=f"Lifting line, aspect ratio {aspect}")
        line.plot([r["mach"] for r in rows], [r["result"] for r in rows], "o", ms=6, color=color, label=f"aero-wing, aspect ratio {aspect}")
    line.plot(m, 1/np.sqrt(1-m*m), ":", color=plotting.MUTED, lw=1.2, label="Section alone, 1/b")
    line.set(xlabel="Mach number", ylabel="Lift slope / its value at Mach 0", title="Elliptic wings")
    rows = [r for r in table if r["group"] == "section"]
    gain = next(r["result"] for r in table if r["group"] == "section slope")/(2*math.pi)-1
    section.plot(m, 1/np.sqrt(1-m*m), ":", color=plotting.MUTED, lw=1.5, label="Measured trend below Mach 0.5, 1/b")
    section.plot(m, [kaplan(v, gain) for v in m], "--", color=plotting.ORANGE, lw=1.2, label="Kaplan, second order")
    section.plot([r["mach"] for r in rows], [r["result"] for r in rows], "o", ms=6, color=plotting.BLUE, label="aero-wing")
    section.set(xlabel="Mach number", ylabel="Lift slope / its value at Mach 0", title="NACA 0012 section, with thickness")
    rows = [r for r in table if r["group"] == "critical"]
    sound.plot([r["result"] for r in rows], [r["mach"] for r in rows], "o-", ms=6, lw=1.2, color=plotting.BLUE,
               label="First sonic point, linear theory")
    sound.axhline(.5, color=plotting.MUTED, lw=1, ls="--", label="Mach 0.5")
    sound.set(xlabel="Section lift coefficient", ylabel="Mach number", ylim=(.3, .9), title="NACA 0012: where the flow reaches the speed of sound")
    for ax in (long, line, section, sound):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


if __name__ == "__main__":
    main()
