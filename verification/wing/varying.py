"""Wings whose camber and thickness vary along the span: does every strip get its own section? (#79)

The limits are in varying-limits.md, committed before the change was written. Checks, in order:

- The same section at every station against one section for the whole wing.
- The native lattice against the independent one, with a mean line that varies along a cranked wing.
- A very long wing: every strip against the two-dimensional panel method for its own section.
- The same with two mean lines whose highest points differ, which is no four-digit line. Added later, without a limit.
- The same wing with layers, against the coupled section of each strip.
- An elliptic wing of aspect ratio 20 with camber that grows towards the tip, against Prandtl's lifting line.
- A tapered wing, 18% thick at the root and 12% at the tip, against the 3D panel method of aeroflow.thick_panel
  (tapered-panel.csv, made with --reference).

    python varying.py aero-wing aero-verify [--csv table.csv] [--plot fig.png]
    python varying.py --reference tapered-panel.csv            three grids; minutes, and about 10 GB of memory
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow.checks import check
from aeroflow.panel import Panels
from aeroflow.thick_panel import lift_coefficient, naca, tapered_wing
from camber import height, slope, theory
from coupled_wing import LAYER, couple
from lifting_line import GENERAL
from thickness import STATIONS, at_stations, extrapolated

REFERENCE = Path(__file__).resolve().with_name("tapered-panel.csv")
SAME, INDEPENDENT, SECTION, LINE_LIFT, LINE_DRAG, COUPLED, TAPERED = 1e-12, 1e-10, .002, .02, .03, 1e-4, .02  # varying-limits.md
THICKNESS, CAMBER, POSITION = (.18, .12), (0., .02), .4      # root, tip
ALPHA = 4.
ASPECT, TAPER = 6., .5                               # the tapered wing
SEMISPAN = ASPECT*(1+TAPER)/4
GRIDS = ((30, 15), (60, 30), (120, 60))              # panels along each side of the chord, strips on each half
LATTICE = (80, 8)                                    # spanwise, chordwise
SCORED = .9                                          # of the semispan


def between(ends, part):
    return ends[0]+part*(ends[1]-ends[0])


def points(camber, thickness, half=200, other=None, part=0.):
    """A four-digit section as `Panels` wants it: the thickness laid off square to the mean line.

    With `other`, (camber, position), the line is mixed with that one, `part` of the way."""
    def mixed(of_line, x):
        line = of_line(x, camber, POSITION)
        return line if other is None else (1-part)*line+part*of_line(x, *other)
    x = .5*(1+np.cos(np.linspace(0, math.pi, half+1)))
    y = naca(x, thickness)
    y[0] = 0.
    line, angle = mixed(height, x), np.arctan(mixed(slope, x))
    upper = np.column_stack([x-np.sin(angle)*y, line+np.cos(angle)*y])
    lower = np.column_stack([x+np.sin(angle)*y, line-np.cos(angle)*y])
    return np.vstack([upper, lower[::-1][1:-1]])


def numbers(value, path=""):
    """Every number of a result by its place, with places in a list taken together."""
    out = {}
    if isinstance(value, dict):
        for key, v in value.items():
            for k, n in numbers(v, f"{path}/{key}").items():
                out.setdefault(k, []).extend(n)
    elif isinstance(value, list):
        for v in value:
            for k, n in numbers(v, path).items():
                out.setdefault(k, []).extend(n)
    elif isinstance(value, (int, float)) and not isinstance(value, bool):
        out[path] = [value]
    return out


def same_everywhere(exe):
    layer = dict(reynolds=LAYER["reynolds"], trip_x_over_c=LAYER["trip"], transition_length_over_c=LAYER["transition_length"],
                 coupling="displacement")
    base = dict({k: v for k, v in GENERAL.items() if k != "camber"}, lattice={"spanwise": 24, "chordwise": 4}, alpha=[1., 3.])
    camber = {"maximum": .03, "position": .4}
    for name, options, own_layer in (("thin", {}, None), ("thick at Mach 0.5", {"thickness": .12, "mach": .5}, None),
                                     ("thick with layers", {"thickness": .12}, layer)):
        once = dict(base, camber=camber, **options)
        each = dict(base, **{k: v for k, v in options.items() if k != "thickness"},
                    sections=[dict(s, camber=camber, **({"thickness": .12} if "thickness" in options else {})) for s in base["sections"]])
        if own_layer:
            once["boundary_layer"], each["boundary_layer"] = dict(own_layer, section_thickness=.12), own_layer
        a, b = (wing.run(exe, c)["points"] for c in (once, each))
        for p in a+b:                                        # given per strip in one and once in the other
            for key in ("zero_lift_alpha", "section_thickness"):
                p.get("thickness", {}).pop(key, None)
        a, b = numbers(a), numbers(b)
        assert a.keys() == b.keys()
        worst = max(np.abs(np.subtract(a[k], b[k])).max()/max(np.abs(a[k]).max(), 1e-300) for k in a)
        check(f"Cranked wing, {name}: the same section at every station against one for the wing, largest relative difference",
              worst, below=SAME)


def independent(exe):
    lines = ({"maximum": 0.}, {"maximum": .03, "position": .3}, {"maximum": .05, "position": .5})
    sections = [dict(s, camber=c) for s, c in zip(GENERAL["sections"], lines)]
    for spacing, lattice in (("cosine", {"chordwise": 4, "spanwise": 24}), ("sections", {"chordwise": 3, "spacing": "sections"})):
        case = {"sections": sections, "lattice": lattice, "alpha": [5.], "beta": 4., "panels": True}
        native = wing.run(exe, case)["points"][0]
        gamma = wing.solve(case, 5., 4.)[0]
        mine = np.array([p["circulation"] for p in native["panels"]])
        check(f"Cranked wing with a varying mean line, {spacing} spacing: circulation against the independent lattice",
              np.abs(mine-gamma).max()/np.abs(gamma).max(), below=INDEPENDENT)


def long_wing(strips):
    """Strips far from each other and from the tips, and the part of the way from root to tip of each."""
    sections = [{"y": 1e6*k, "chord": 1, "camber": {"maximum": between(CAMBER, k/strips), "position": POSITION},
                 "thickness": between(THICKNESS, k/strips)} for k in range(strips+1)]
    return {"sections": sections, "lattice": {"spacing": "sections"}}, (np.arange(strips)+.5)/strips


def against_sections(exe, table):
    case, middle = long_wing(6)
    flows = [Panels(points(between(CAMBER, m), between(THICKNESS, m))) for m in middle]
    for alpha in (0., ALPHA):
        point = wing.run(exe, dict(case, alpha=alpha))["points"][0]
        assert point["thickness"]["converged"]
        lift = [2*s["circulation"] for s in point["strips"]][len(middle):]
        wanted = [2*f.solve(alpha)[1] for f in flows]
        check(f"Very long wing, {alpha:g} degrees: lift of a strip / its own section by the 2D panel method - 1, largest",
              max(abs(a/b-1) for a, b in zip(lift, wanted)), below=SECTION)
        ends = [2*Panels(points(between(CAMBER, e), between(THICKNESS, e))).solve(alpha)[1] for e in (0., 1.)]
        check(f"Very long wing, {alpha:g} degrees: section lift at the tip - at the root", ends[1]-ends[0])
        table += [dict(group=f"section {alpha:g}", value=m, result=a, reference=b) for m, a, b in zip(middle, lift, wanted)]


def two_positions(exe):
    """From a 2% line with its top at 0.4 to a 3% line with its top at 0.15: lattice of 32 rows, so that its own error is small."""
    other = (.03, .15)
    case = {"sections": [{"y": 0, "chord": 1, "camber": {"maximum": .02, "position": POSITION}},
                         {"y": 1e6, "chord": 1, "camber": {"maximum": other[0], "position": other[1]}}],
            "thickness": .12, "lattice": {"spacing": "sections", "chordwise": 32}}
    flow = Panels(points(.02, .12, other=other, part=.5))
    for alpha in (0., ALPHA):
        point = wing.run(exe, dict(case, alpha=alpha))["points"][0]
        assert point["thickness"]["converged"]
        check(f"Very long wing, mean lines with their tops at 0.4 and 0.15, {alpha:g} degrees: lift of the strip / the mixed section by "
              "the 2D panel method - 1", 2*point["strips"][1]["circulation"]/(2*flow.solve(alpha)[1])-1)
    ends = [2*Panels(points(m, .12, other=(m, p), part=1.)).solve(0.)[1] for m, p in ((.025, .275), (.025, .4))]
    mixed = 2*flow.solve(0.)[1]
    check("The same at 0 degrees: lift of the four-digit section with the mean camber and position / the mixed section - 1", ends[0]/mixed-1)
    check("The same at 0 degrees: lift with the mean camber and the position 0.4 / the mixed section - 1", ends[1]/mixed-1)


def against_coupled(exe, verify, table):
    case, middle = long_wing(3)
    alpha = [1., 2., 3., 4.]
    layer = dict(reynolds=LAYER["reynolds"], trip_x_over_c=LAYER["trip"], transition_length_over_c=LAYER["transition_length"],
                 coupling="displacement")
    result = wing.run(exe, dict(case, boundary_layer=layer, alpha=alpha))["points"]
    assert all(p["boundary_layer"]["coupling"]["converged"] for p in result)
    for k, m in enumerate(middle):
        rows = couple(verify, thickness=between(THICKNESS, m), camber=between(CAMBER, m), position=POSITION, **LAYER, alpha=alpha)
        assert all(r["converged"] for r in rows)
        lift = [2*p["strips"][len(middle)+k]["circulation"] for p in result]
        check(f"Very long wing with layers, strip {k+1} of 3, {100*between(THICKNESS, m):g}% thick, 1 to 4 degrees: largest difference "
              "in lift from its coupled section", max(abs(a-r["lift"]) for a, r in zip(lift, rows)), below=COUPLED)
        table += [dict(group=f"coupled {k+1}", value=a, result=b, reference=r["lift"]) for a, b, r in zip(alpha, lift, rows)]


def lifting_line(exe, table):
    aspect, span = 20, 2.
    case = wing.elliptic(aspect, 40, 4, alpha=(ALPHA,))
    for s in case["sections"]:
        s["camber"] = {"maximum": between(CAMBER, 2*s["y"]/span), "position": POSITION}
    point = wing.run(exe, case)["points"][0]
    root, zero = 4*span/(math.pi*aspect), theory(CAMBER[1], POSITION)

    def chord(y):
        return root*np.sqrt(np.maximum(0., 1-(2*y/span)**2))
    lift, drag, efficiency, _, circulation = wing.glauert(chord, span, math.radians(ALPHA),
                                                          twist=lambda y: -math.radians(zero)*2*np.abs(y)/span)
    name = f"Elliptic wing, aspect ratio {aspect}, camber from 0 at the root to 2% at the tip, {ALPHA:g} degrees"
    check(f"{name}: lift / lifting line - 1", point["far_field"]["lift"]/lift-1, below=LINE_LIFT)
    check(f"{name}: induced drag / lifting line - 1", point["far_field"]["drag"]/drag-1, below=LINE_DRAG)
    flat = wing.run(exe, wing.elliptic(aspect, 40, 4, alpha=(ALPHA,)))["points"][0]["far_field"]
    plain = wing.glauert(chord, span, math.radians(ALPHA))
    check("The same wing without camber: lift / lifting line - 1", flat["lift"]/plain[0]-1)
    check(f"{name}: span efficiency", point["far_field"]["lift"]**2/(math.pi*aspect*point["far_field"]["drag"]), reference=efficiency)
    n = len(point["strips"])
    y = -span/2*np.cos(math.pi*(np.arange(n)+.5)/n)
    for at, s, line in list(zip(y, point["strips"], circulation(y)))[n//2:]:
        table.append(dict(group="lifting line", value=2*at/span, result=s["circulation"], reference=float(line)))


def panel_wing(chordwise, spanwise):
    """Lift, then 2 G at STATIONS; divided by neither the chord nor the mean chord."""
    y, edge, g = tapered_wing(ASPECT, TAPER, THICKNESS, ALPHA, chordwise, spanwise)
    return np.r_[lift_coefficient(edge, g, TAPER), at_stations(y, g, SEMISPAN)]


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


def strips(exe, thickness):
    """Lift and 2 G at STATIONS of the tapered wing by the strips; `thickness` root and tip, or None."""
    ends = [{"y": 0, "x_leading": 0, "chord": 1}, {"y": SEMISPAN, "x_leading": .25*(1-TAPER), "chord": TAPER}]
    if thickness:
        ends = [dict(e, thickness=t) for e, t in zip(ends, thickness)]
    point = wing.run(exe, {"sections": ends, "alpha": ALPHA, "lattice": {"spanwise": LATTICE[0], "chordwise": LATTICE[1]}})["points"][0]
    assert not thickness or point["thickness"]["converged"]
    n = LATTICE[0]
    y = SEMISPAN*np.sin(math.pi*(np.arange(n//2)+.5)/n)
    return point["far_field"]["lift"], at_stations(y, [s["circulation"] for s in point["strips"]][n//2:], SEMISPAN)


def tapered(exe, table):
    with REFERENCE.open(encoding="utf-8") as stream:
        rows = np.array([[float(v) for v in list(r.values())[1:]] for r in csv.DictReader(stream)])
    check("tapered-panel.csv against its coarsest grid, solved again", np.abs(panel_wing(*GRIDS[0])-rows[:, 0]).max(), below=1e-7)
    inboard = np.array(STATIONS) <= SCORED
    change = np.abs(rows[:, 2]/rows[:, 1]-1)
    check("3D panel method, tapered wing: change of lift between its two finest grids", change[0])
    check("3D panel method, tapered wing: the same for the load inboard of 90%, largest", change[1:][inboard].max())
    lift, load = rows[0, 3], rows[1:, 3]
    name = f"Tapered wing, aspect ratio {ASPECT:g}, {100*THICKNESS[0]:g}% to {100*THICKNESS[1]:g}% thick, {ALPHA:g} degrees"
    mean = THICKNESS[0]+(THICKNESS[1]-THICKNESS[0])*(1+2*TAPER)/(3*(1+TAPER))        # over the area
    for label, thickness in (("", THICKNESS), (", one mean thickness everywhere", (mean, mean)), (", thin", None),
                             (", root and tip thickness swapped", THICKNESS[::-1])):
        mine, spanwise = strips(exe, thickness)
        error = spanwise/load-1
        judged = dict(below=TAPERED) if not label else {}
        check(f"{name}{label}: lift / 3D panel method - 1", mine/lift-1, **judged)
        check(f"{name}{label}: load / 3D panel method - 1 at the root", error[0])
        check(f"{name}{label}: load / 3D panel method - 1 inboard of 90%, largest", np.abs(error[inboard]).max())
        table += [dict(group="tapered"+label, value=s, result=a, reference=b) for s, a, b in zip(STATIONS, spanwise, load)]


def plot(table, path):
    plt = plotting.pyplot()
    fig, ((section, coupled), (line, taper)) = plt.subplots(2, 2, figsize=(11.5, 8.2), layout="constrained")

    def rows(group):
        return [np.array([r[k] for r in table if r["group"] == group]) for k in ("value", "result", "reference")]
    for alpha, color in ((0., plotting.ORANGE), (ALPHA, plotting.BLUE)):
        at, mine, theirs = rows(f"section {alpha:g}")
        section.plot(at, mine, "-", color=color, lw=1.5, label=f"Strips, {alpha:g}°")
        section.plot(at, theirs, "o", color=color, ms=6, mfc="white", label=f"2D panel method, {alpha:g}°")
    section.set(xlabel="Distance from the root / semispan", ylabel="Section lift coefficient", xlim=(0, 1), ylim=(0, None),
                title="Very long wing: 18% thick, no camber to 12% and 2%")
    for k, color in enumerate((plotting.ORANGE, plotting.BLUE, plotting.INK)):
        at, mine, theirs = rows(f"coupled {k+1}")
        thickness = 100*between(THICKNESS, (k+.5)/3)
        coupled.plot(at, mine, "-", color=color, lw=1.5, label=f"Strip, {thickness:g}% thick")
        coupled.plot(at, theirs, "o", color=color, ms=6, mfc="white", label="Its coupled section")
    coupled.set(xlabel="Incidence (degrees)", ylabel="Section lift coefficient", xticks=[1, 2, 3, 4],
                title="The same wing with layers, at 6 million")
    at, mine, theirs = rows("lifting line")
    line.plot(at, mine, "-", color=plotting.BLUE, lw=1.5, label="Strips")
    line.plot(at, theirs, "--", color=plotting.INK, lw=1.2, label="Lifting line")
    line.set(xlabel="Distance from the root / semispan", ylabel="Circulation / (speed × semispan)", xlim=(0, 1), ylim=(0, None),
             title="Elliptic wing, aspect ratio 20, camber 0 to 2%")
    for group, color, dash, label in (("tapered", plotting.BLUE, "-", "Thickness from 18% to 12%"),
                                      ("tapered, one mean thickness everywhere", plotting.ORANGE, "--", "The mean thickness everywhere"),
                                      ("tapered, thin", plotting.INK, ":", "Thin")):
        at, mine, theirs = rows(group)
        taper.plot(at, 100*(mine/theirs-1), dash, marker="o", ms=4, lw=1.2, color=color, label=label)
    taper.axhline(0, color=plotting.MUTED, lw=1)
    taper.set(xlabel="Distance from the root / semispan", ylabel="Load of the strips / 3D panel method − 1 (%)",
              title=f"Tapered wing, aspect ratio {ASPECT:g}, {ALPHA:g}°")
    for ax in (section, coupled, line, taper):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("wing", type=Path, nargs="?", help="aero-wing")
    parser.add_argument("verify", type=Path, nargs="?", help="aero-verify")
    parser.add_argument("--reference", type=Path, metavar="TABLE", help="solve the 3D panel method's three grids and write them")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    if args.reference:
        return write_reference(args.reference)
    if not args.verify:
        parser.error("give aero-wing and aero-verify")
    exe, verify, table = args.wing.resolve(), args.verify.resolve(), []
    same_everywhere(exe)
    independent(exe)
    against_sections(exe, table)
    two_positions(exe)
    against_coupled(exe, verify, table)
    lifting_line(exe, table)
    tapered(exe, table)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in table])
    if args.plot:
        plot(table, args.plot)


if __name__ == "__main__":
    main()
