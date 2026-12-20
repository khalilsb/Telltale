"""Wing strips whose thickness acts on the lift: do they gain the lift they should? (#78)

The limits are in thickness-limits.md, committed before the first such wing was run. Checks, in order:

- The 3D panel method of aeroflow.thick_panel by itself: exact flows, the mirrored half against the whole wing, and the
  section's two-dimensional lift in the middle of a very long wing.
- A rectangular NACA 0012 wing of aspect ratio 6 against that method (thick-panel.csv, made with --reference).
- Where the two differ: the error against the distance from the tip, at two aspect ratios and two thicknesses
  (thick-tip.csv, made with --tip-reference). Added after the first comparison, without limits.
- The same wing as its thickness goes to zero, and with camber and more panels along the chord.
- An elliptic wing of aspect ratio 20 against Prandtl's lifting line with the thick section's lift curve.
- A very long wing with thickness and layers against its section, and that section's lift slope against Ladson.

    python thickness.py aero-wing aero-verify [--csv table.csv] [--plot fig.png]
    python thickness.py --reference thick-panel.csv            three grids; minutes, and about 10 GB of memory
    python thickness.py --tip-reference thick-tip.csv          the same
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow.checks import check
from aeroflow.panel import Panels
from aeroflow.thick_panel import lift_coefficient, naca, rectangular_wing, spheroid_error
from coupled_wing import LAYER, couple

REFERENCE = Path(__file__).resolve().with_name("thick-panel.csv")
TIP_REFERENCE = Path(__file__).resolve().with_name("thick-tip.csv")
LADSON = Path(__file__).resolve().parents[1]/"airfoil/ladson-development.csv"
THICKNESS, ASPECT, ALPHA = .12, 6., 4.               # the wing that both methods solve
GRIDS = ((30, 15), (60, 30), (120, 60))              # panels along each side of the chord, strips on each half
SETTLED_LIFT, SETTLED_LOAD = .003, .005              # thickness-limits.md, from here down
LIFT, LOAD, GAIN, ZERO, SLOPE = .01, .02, .003, .001, .05
STATIONS = (0., .1, .2, .3, .4, .5, .6, .7, .8, .85, .9, .95, .98)
SCORED = .9                                          # of the semispan
THIN = (.03, .06, .12)
DISTANCES = (.06, .15, .3, .45, .6, .9, 1.2, 1.8, 2.4, 3.)              # chords from the tip
# Aspect ratio, thickness, and the coarsest of three grids, each twice as fine as the one before. A thinner section needs
# more panels along the chord before its three grids can be extrapolated.
TIP_WINGS = ((6., .12, (20, 15)), (6., .06, (40, 10)), (12., .12, (20, 18)))
# Missed in the first run. They stay as they came out.
LATTICE = (80, 8)
NAME = f"Rectangular NACA 0012 wing, aspect ratio {ASPECT:g}, {ALPHA:g} degrees, lattice {LATTICE[0]} x {LATTICE[1]}"
UNMET = {f"{NAME}: lift / 3D panel method - 1": -.0112074,
         f"{NAME}: section load / 3D panel method - 1 inboard of 90%, largest": .0378298}
KNOWN_DRIFT = .0005


def known(name, value, below):
    """A limit that was missed: recorded as such, and it must stay where it was."""
    check(name, value, below=below, known_unmet=True)
    if abs(value) < below or abs(value-UNMET[name]) > KNOWN_DRIFT:
        raise AssertionError(f"{name}: {value:.6g}, and {UNMET[name]:.6g} in the first run")


def points(thickness=THICKNESS, half=200):
    """The symmetric section as `Panels` wants it."""
    x = .5*(1+np.cos(np.linspace(0, math.pi, half+1)))
    y = naca(x, thickness)
    y[0] = 0.
    return np.vstack([np.column_stack([x, y]), np.column_stack([x[::-1], -y[::-1]])[1:-1]])


def section_curve(thickness=THICKNESS):
    """Incidence in degrees at which the thick section has a given lift, from the independent 2D panel method."""
    section = Panels(points(thickness))
    zero, ninety = (2*section.solve(a)[1] for a in (0., 90.))
    return lambda cl: np.degrees(np.arcsin(cl/math.hypot(zero, ninety))-math.atan2(zero, ninety))


def at_stations(y, circulation, semispan, stations=STATIONS):
    """2 G / (U c) at parts of the semispan. In the angle asin(y/semispan) the load is smooth: even about the root, odd about the tip."""
    t = np.arcsin(np.asarray(y)/semispan)
    g = np.asarray(circulation)
    f = CubicSpline(np.r_[-t[::-1], t, np.pi-t[::-1]], np.r_[g[::-1], g, -g[::-1]])
    return 2*f(np.arcsin(stations))


# ---------------------------------------------------------------- the 3D panel method

def panel_wing(chordwise, spanwise):
    y, edge, g = rectangular_wing(ASPECT, THICKNESS, ALPHA, chordwise, spanwise)
    return np.r_[lift_coefficient(edge, g), at_stations(y, g, ASPECT/2)]


def extrapolated(a, b, c):
    """The limit of a geometric sequence."""
    return c+(c-b)/((b-a)/(c-b)-1)


def write_reference(path):
    found = []
    for grid in GRIDS:
        found.append(panel_wing(*grid))
        print(f"{grid[0]} x {grid[1]}: lift {found[-1][0]:.6f}", flush=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["quantity", *(f"{c}x{s}" for c, s in GRIDS), "extrapolated"])
        for name, *values in zip(["lift", *(f"{s:g}" for s in STATIONS)], *found):
            out.writerow([name, *(f"{v:.8f}" for v in [*values, extrapolated(*values)])])


def tip_stations(aspect):
    return 1-2*np.array(DISTANCES)/aspect


def tip_load(aspect, thickness, chordwise, spanwise):
    y, _, g = rectangular_wing(aspect, thickness, ALPHA, chordwise, spanwise)
    return at_stations(y, g, aspect/2, tip_stations(aspect))


def write_tip_reference(path):
    with path.open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["aspect", "thickness", "chords_from_tip", "coarse", "middle", "fine", "extrapolated"])
        for aspect, thickness, (chordwise, spanwise) in TIP_WINGS:
            found = []
            for finer in (1, 2, 4):
                found.append(tip_load(aspect, thickness, finer*chordwise, finer*spanwise))
                print(f"aspect ratio {aspect:g}, thickness {thickness:g}, {finer*chordwise} panels a side: solved", flush=True)
            for d, *values in zip(DISTANCES, *found):
                out.writerow([f"{aspect:g}", f"{thickness:g}", f"{d:g}", *(f"{v:.8f}" for v in [*values, extrapolated(*values)])])


def panel_method():
    """Checks of the reference; returns its lift and its section load at STATIONS."""
    for name, options in (("sphere", {}), ("half a sphere and its image", dict(mirror=True)),
                          ("spheroid a tenth as thick, stream across it", dict(flat=.1, along="z")),
                          ("spheroid a tenth as thick, stream along it", dict(flat=.1))):
        coarse, fine = (spheroid_error(rings, **options) for rings in (16, 32))
        check(f"3D panel method, {name}: largest error of the potential, 32 rings", fine, below=.01)
        check(f"3D panel method, {name}: error with 16 rings / with 32", coarse/fine, above=2.5)
    half, whole = (rectangular_wing(ASPECT, THICKNESS, ALPHA, 12, 6, whole=w)[2] for w in (False, True))
    check("3D panel method, mirrored half against whole wing: circulation", np.abs(np.r_[half[::-1], half]-whole).max(), below=1e-10)
    # In the middle of a wing of aspect ratio A the two tip vortices take G/(pi b) off the flow.
    aspect, section = 200., 2*Panels(points()).solve(1.)[1]
    middle = []
    for chordwise in (20, 40, 80):
        g = rectangular_wing(aspect, THICKNESS, 1., chordwise, 20)[2][0]
        middle.append(math.degrees(math.asin(2*g/section*math.sin(math.radians(1.)))+g/(math.pi*aspect))-1)
    check("3D panel method, middle of a wing of aspect ratio 200: lift / 2D section - 1, 80 panels a side", middle[-1])
    check("3D panel method, middle of a wing of aspect ratio 200: the same, extrapolated", extrapolated(*middle), below=SETTLED_LIFT)
    with REFERENCE.open(encoding="utf-8") as stream:
        rows = [[float(v) for v in list(r.values())[1:]] for r in csv.DictReader(stream)]
    rows = np.array(rows)
    again = panel_wing(*GRIDS[0])
    check("thick-panel.csv against its coarsest grid, solved again", np.abs(again-rows[:, 0]).max(), below=1e-7)
    change = np.abs(rows[:, 2]/rows[:, 1]-1)
    inboard = np.r_[False, np.array(STATIONS) <= SCORED]
    check("3D panel method: change of lift between its two finest grids", change[0], below=SETTLED_LIFT)
    check("3D panel method: the same for the section load inboard of 90%, largest", change[inboard].max(), below=SETTLED_LOAD)
    return rows[0, 3], rows[1:, 3]


# ---------------------------------------------------------------- the strips

def rectangular(exe, thickness, *, camber=0., lattice=(40, 4), aspect=ASPECT):
    """(wing with thickness, the same thin) at ALPHA."""
    case = {"sections": [{"y": 0, "chord": 1}, {"y": aspect/2, "chord": 1}], "alpha": ALPHA, "thickness": thickness,
            "lattice": {"spanwise": lattice[0], "chordwise": lattice[1]}}
    if camber:
        case["camber"] = {"maximum": camber}
    point = wing.run(exe, case)["points"][0]
    assert point["thickness"]["converged"]
    return point, point["thickness"]["thin"]


def gain(point, thin):
    return point["far_field"]["lift"]/thin["far_field"]["lift"]-1


def against_panels(exe, table):
    lift, load = panel_method()
    name = f"Rectangular NACA 0012 wing, aspect ratio {ASPECT:g}, {ALPHA:g} degrees"
    spans = {"stations": STATIONS, "3D panel method": load}
    ratio = Panels(points()).solve(90.)[1]/math.pi       # of the thick section's lift to a flat plate's
    for lattice in (LATTICE, (160, 16)):
        point, thin = rectangular(exe, THICKNESS, lattice=lattice)
        n = lattice[0]
        # The strips' own control points lie midway in angle.
        y = ASPECT/2*np.sin(math.pi*(np.arange(n//2)+.5)/n)
        mine = at_stations(y, [s["circulation"] for s in point["strips"]][n//2:], ASPECT/2)
        error = mine/load-1
        inboard = np.array(STATIONS) <= SCORED
        judged = lattice == LATTICE
        size = f"{name}, lattice {n} x {lattice[1]}"
        for what, value, limit in (("lift / 3D panel method - 1", point["far_field"]["lift"]/lift-1, LIFT),
                                   ("section load / 3D panel method - 1 inboard of 90%, largest", np.abs(error[inboard]).max(), LOAD)):
            if judged:
                known(f"{size}: {what}", value, limit)
            else:
                check(f"{size}: {what}", value)
        check(f"{size}: the same at 98% of the semispan", error[-1])
        check(f"{size}: lift without thickness / 3D panel method - 1", thin["far_field"]["lift"]/lift-1)
        check(f"{size}: lift without thickness, raised by the ratio of the section slopes, / 3D panel method - 1",
              ratio*thin["far_field"]["lift"]/lift-1)
        check(f"{size}: passes", point["thickness"]["passes"])
        if judged:
            bare = wing.run(exe, {"sections": [{"y": 0, "chord": 1}, {"y": ASPECT/2, "chord": 1}], "alpha": ALPHA,
                                  "lattice": {"spanwise": n, "chordwise": lattice[1]}})["points"][0]
            spans["strips, thick"] = mine
            spans["strips, thin"] = at_stations(y, [s["circulation"] for s in bare["strips"]][n//2:], ASPECT/2)
        table.append(dict(group="panel", name=f"{n}x{lattice[1]}", value=THICKNESS, result=point["far_field"]["lift"], reference=lift))
    for s, mine, theirs in zip(STATIONS, spans["strips, thick"], load):
        table.append(dict(group="load", name="80x8", value=s, result=mine, reference=theirs))
    return spans


def near_the_tip(exe, table):
    """Strips against the panel method by distance from the tip."""
    with TIP_REFERENCE.open(encoding="utf-8") as stream:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(stream)]
    n = LATTICE[0]
    for aspect, thickness, grid in TIP_WINGS:
        point, _ = rectangular(exe, thickness, lattice=LATTICE, aspect=aspect)
        y = aspect/2*np.sin(math.pi*(np.arange(n//2)+.5)/n)
        mine = at_stations(y, [s["circulation"] for s in point["strips"]][n//2:], aspect/2, tip_stations(aspect))
        wing_rows = [r for r in rows if (r["aspect"], r["thickness"]) == (aspect, thickness)]
        name = f"Rectangular wing, aspect ratio {aspect:g}, thickness {thickness:g}"
        check(f"{name}: thick-tip.csv against its coarsest grid, solved again",
              max(abs(a-r["coarse"]) for a, r in zip(tip_load(aspect, thickness, *grid), wing_rows)), below=1e-7)
        check(f"{name}: section load, change between the two finest grids of the 3D panel method, largest",
              max(abs(r["fine"]/r["middle"]-1) for r in wing_rows))
        for r, load in zip(wing_rows, mine):
            table.append(dict(group=f"tip {aspect:g} {thickness:g}", name="load", value=r["chords_from_tip"], result=load,
                              reference=r["extrapolated"]))
            if r["chords_from_tip"] in (.15, .6, 3.):
                check(f"{name}: section load / 3D panel method - 1, "
                      f"{r['chords_from_tip']:g} chords from the tip", load/r["extrapolated"]-1)


def to_zero(exe, table):
    for camber, section in ((0., "NACA 00xx"), (.02, "NACA 24xx")):
        gains = [gain(*rectangular(exe, t, camber=camber)) for t in THIN]
        left = float(np.polyval(np.polyfit(THIN, gains, 2), 0.))
        check(f"{section} wing, aspect ratio {ASPECT:g}: change of lift as the thickness goes to zero", left,
              **({} if camber else dict(below=ZERO)))
        table += [dict(group=section, name="thickness", value=t, result=g, reference=math.nan) for t, g in zip((0., *THIN), (left, *gains))]
    # The flow condition takes the slope of the mean line at each control point, so few panels are enough (#85).
    for rows in (2, 4, 8, 16, 32):
        point, thin = rectangular(exe, THICKNESS, camber=.02, lattice=(40, rows))
        zero = point["thickness"]["zero_lift_alpha"]
        name = f"NACA 2412 wing, {rows} panels along the chord"
        check(f"{name}: zero-lift angle of the lattice's section, degrees", zero["lattice"])
        check(f"{name}: lift without thickness", thin["far_field"]["lift"])
        check(f"{name}: lift with thickness", point["far_field"]["lift"])
        table.append(dict(group="camber", name="zero lift", value=rows, result=zero["lattice"], reference=zero["section"]))
        table.append(dict(group="camber", name="lift", value=rows, result=thin["far_field"]["lift"], reference=point["far_field"]["lift"]))


def lifting_line(aspect):
    """Part of the lift gained by Prandtl's lifting line, whose sections meet the flow at the thick section's incidence."""
    span = 2.
    root = 4*span/(math.pi*aspect)

    def chord(y):
        return root*np.sqrt(np.maximum(0., 1-(2*y/span)**2))
    curve = section_curve()
    y = span/2*np.sin(np.linspace(0, math.radians(85), 18))
    lowered = np.zeros(len(y))
    plain = wing.glauert(chord, span, math.radians(ALPHA))[0]
    for _ in range(50):
        cl, _, _, _, circulation = wing.glauert(chord, span, math.radians(ALPHA),
                                                twist=lambda at: -np.radians(np.interp(np.abs(at), y, lowered)))
        local = 2*circulation(y)/chord(y)
        new = curve(local)-np.degrees(np.arcsin(local/(2*math.pi)))
        if np.abs(new-lowered).max() < 1e-10:
            return cl/plain-1
        lowered = new
    raise RuntimeError("the lifting line did not settle")


def elliptic(exe, table):
    for aspect in (20, 10, 6):
        point = wing.run(exe, dict(wing.elliptic(aspect, 40, 4, alpha=(ALPHA,)), thickness=THICKNESS))["points"][0]
        assert point["thickness"]["converged"]
        mine, line = gain(point, point["thickness"]["thin"]), lifting_line(aspect)
        check(f"Elliptic wing, aspect ratio {aspect}, {ALPHA:g} degrees: part of the lift gained", mine, reference=line,
              **(dict(below=GAIN) if aspect == 20 else {}))
        table.append(dict(group="elliptic", name="gain", value=aspect, result=mine, reference=line))


def slopes(exe, verify, table):
    alpha = [1., 2., 3., 4., 5.]
    rows = couple(verify, thickness=THICKNESS, **LAYER, alpha=alpha)
    assert all(r["converged"] for r in rows)
    with_layers, bare = (float(np.polyfit(alpha, [r[k] for r in rows], 1)[0]) for k in ("lift", "lift_one_way"))
    layer = dict(section_thickness=THICKNESS, reynolds=LAYER["reynolds"], trip_x_over_c=LAYER["trip"],
                 transition_length_over_c=LAYER["transition_length"], coupling="displacement")
    long = {"sections": [{"y": 0, "chord": 1}, {"y": 1e6, "chord": 1}], "lattice": {"spacing": "sections"}, "alpha": alpha}

    def lifts(**options):
        result = wing.run(exe, dict(long, boundary_layer=layer, **options))["points"]
        assert all(p["boundary_layer"]["coupling"]["converged"] for p in result)
        return [2*p["strips"][0]["circulation"] for p in result]
    strip, thin = lifts(thickness=THICKNESS), lifts()
    # Above about 4.5 degrees the coupled section itself does not settle on one answer to better than about 0.1% in lift
    # (issue #86). The limit went to 5 degrees at first, and was missed there for that reason.
    apart = [abs(a-r["lift"]) for a, r in zip(strip, rows)]
    name = "Strip of a very long wing with thickness and layers against its section"
    check(f"{name}, 1 to 4 degrees: largest difference in lift", max(apart[:-1]), below=1e-4)
    check(f"{name}, 5 degrees: difference in lift", apart[-1])
    thin_slope = float(np.polyfit(alpha, thin, 1)[0])
    with LADSON.open(encoding="utf-8") as stream:
        measured = [(float(r["alpha"]), float(r["measured_lift"])) for r in csv.DictReader(stream)]
    ladson = float(np.polyfit(*zip(*measured), 1)[0])
    check("NACA 0012 at 6 million: lift slope per degree, thick with layers", with_layers)
    check("NACA 0012 at 6 million: lift slope per degree, Ladson, -4 to 4 degrees", ladson)
    check("NACA 0012 at 6 million: lift slope, thick with layers / Ladson - 1", with_layers/ladson-1, below=SLOPE)
    table += [dict(group="slope", name=n, value=6e6, result=v, reference=ladson) for n, v in (
        ("thin", float(np.polyfit(alpha, 2*np.pi*np.sin(np.radians(alpha)), 1)[0])), ("thick", bare),
        ("thin with layers", thin_slope), ("thick with layers", with_layers))]


def plot(table, spans, path):
    plt = plotting.pyplot()
    fig, ((load, miss, tip), (thin, camber, slope)) = plt.subplots(2, 3, figsize=(15.5, 8.2), layout="constrained")
    styles = {"strips, thin": (plotting.ORANGE, "--"), "strips, thick": (plotting.BLUE, "-")}
    load.plot(STATIONS, spans["3D panel method"], "o", ms=5, color=plotting.INK, label="3D panel method")
    for name, (color, dash) in styles.items():
        label = name.replace("strips", "Strips")
        load.plot(STATIONS, spans[name], dash, color=color, lw=1.5, label=label)
        miss.plot(STATIONS, 100*(spans[name]/spans["3D panel method"]-1), dash, marker="o", ms=4, color=color, lw=1.2, label=label)
    load.set(xlabel="Distance from the root / semispan", ylabel="Section lift coefficient", ylim=(0, None),
             title=f"Rectangular NACA 0012 wing, aspect ratio {ASPECT:g}, {ALPHA:g}°")
    miss.fill_between((0, SCORED), -100*LOAD, 100*LOAD, color=plotting.MUTED, alpha=.15, lw=0)
    miss.axhline(0, color=plotting.MUTED, lw=1)
    miss.set(xlabel="Distance from the root / semispan", ylabel="Strips / 3D panel method − 1 (%)",
             title="The same; shaded: the limit of 2%")
    for (aspect, thickness, _), color, dash in zip(TIP_WINGS, (plotting.BLUE, plotting.ORANGE, plotting.BLUE), ("-", "-", "--")):
        rows = [r for r in table if r["group"] == f"tip {aspect:g} {thickness:g}"]
        tip.plot([r["value"] for r in rows], [100*(r["result"]/r["reference"]-1) for r in rows], dash, marker="o", ms=4, lw=1.2,
                 mfc=color if dash == "-" else "white", color=color, label=f"Aspect ratio {aspect:g}, {100*thickness:g}% thick")
    tip.axhline(0, color=plotting.MUTED, lw=1)
    tip.set(xlabel="Distance from the tip (chords)", ylabel="Strips / 3D panel method − 1 (%)", title="The miss belongs to the tip")
    for group, color in (("NACA 00xx", plotting.BLUE), ("NACA 24xx", plotting.ORANGE)):
        rows = [r for r in table if r["group"] == group]
        t = np.linspace(0, THIN[-1], 50)
        fit = np.polyfit([r["value"] for r in rows[1:]], [r["result"] for r in rows[1:]], 2)
        thin.plot(100*t, 100*np.polyval(fit, t), color=color, lw=1.2)
        thin.plot([100*r["value"] for r in rows[1:]], [100*r["result"] for r in rows[1:]], "o", ms=6, color=color, label=group)
    thin.set(xlabel="Thickness (% of the chord)", ylabel="Change of lift (%)", ylim=(0, None), xlim=(0, None),
             title="As the thickness goes to zero, 4 panels along the chord")
    for name, marker, key, color, label in (("lift", "o", "result", plotting.ORANGE, "Thin lattice"),
                                            ("lift", "o", "reference", plotting.BLUE, "With thickness")):
        rows = [r for r in table if r["group"] == "camber" and r["name"] == name]
        camber.semilogx([r["value"] for r in rows], [r[key] for r in rows], marker+"-", ms=5, lw=1.2, color=color, label=label)
    camber.set(xlabel="Panels along the chord", ylabel="Lift coefficient", xticks=[2, 4, 8, 16, 32],
               xticklabels=["2", "4", "8", "16", "32"], title=f"NACA 2412 wing, aspect ratio {ASPECT:g}, {ALPHA:g}°")
    camber.minorticks_off()
    rows = [r for r in table if r["group"] == "slope"]
    names = {"thin": "Thin", "thick": "Thick", "thin with layers": "Thin,\nwith layers", "thick with layers": "Thick,\nwith layers"}
    slope.axhline(rows[0]["reference"], color=plotting.INK, lw=1.2, label="Ladson, measured")
    slope.plot(range(len(rows)), [r["result"] for r in rows], "o", ms=8, color=plotting.BLUE, label="Section")
    for k, r in enumerate(rows):
        slope.annotate(f"{r['result']:.4f}", (k, r["result"]), xytext=(0, 9), textcoords="offset points", ha="center", fontsize=8)
    slope.set(xticks=range(len(rows)), xticklabels=[names[r["name"]] for r in rows], xlim=(-.5, 3.5), ylim=(.095, .128),
              ylabel="Lift slope per degree", title="NACA 0012 section at 6 million")
    for ax in (load, miss, tip, thin, camber, slope):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("wing", type=Path, nargs="?", help="aero-wing")
    parser.add_argument("verify", type=Path, nargs="?", help="aero-verify")
    parser.add_argument("--reference", type=Path, metavar="TABLE", help="solve the 3D panel method's three grids and write them")
    parser.add_argument("--tip-reference", type=Path, metavar="TABLE", help="the same for the loads near the tip")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    if args.reference:
        return write_reference(args.reference)
    if args.tip_reference:
        return write_tip_reference(args.tip_reference)
    if not args.verify:
        parser.error("give aero-wing and aero-verify")
    exe, verify, table = args.wing.resolve(), args.verify.resolve(), []
    spans = against_panels(exe, table)
    near_the_tip(exe, table)
    to_zero(exe, table)
    elliptic(exe, table)
    slopes(exe, verify, table)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in table])
    if args.plot:
        plot(table, spans, args.plot)


if __name__ == "__main__":
    main()
