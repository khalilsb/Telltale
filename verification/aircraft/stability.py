"""Derivatives, the neutral point and trim of `aero-aircraft` against independent runs and theory (#80).

The limits are in stability-limits.md, committed before the change was written. Checks, in order:

- Every derivative of the example aircraft against differences of the independent lattice in Python.
- The pitching moment about the neutral point, from new runs, and a trimmed state run again as an ordinary case.
- The neutral point of an elliptic wing alone, and how far a small tail moves it.
- Dihedral and a fin in sideslip.
- Derivatives and trim in sideslip with few strips on the fin and with many, and trim in another unit. Added after the review.

That cases without the new fields give the same bytes as before was checked by hand, because it needs the program from before.

    python stability.py aero-aircraft aero-wing [--csv table.csv] [--plot fig.png]
"""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import aircraft, plotting, wing
from aeroflow.checks import check

DERIVATIVES, NEUTRAL, TRIMMED = 1e-6, 1e-4, 1e-9                    # stability-limits.md
QUARTER, TAIL, DIHEDRAL, FIN = .01, .02, .03, 1e-3
EXAMPLE = Path(__file__).resolve().parents[2]/"examples/aircraft.json"
ALPHA, BETA, LIFT = 3., 2., .5
ASPECT, STRIPS = 20., 40
FIN_STRIPS, NEAR_FAR, SAME_TRIM, UNITS = .02, .02, .02, 1e-6
SIDESLIP = dict(alpha=4., beta=5.)
FORCES = ("lift", "drag", "side")


def row(near, far, moment):
    return np.array([*(near[k] for k in FORCES), *(far[k] for k in FORCES), *moment])


def coarse(case):
    """The example with fewer strips, for the lattice in Python."""
    return dict(case, surfaces=[dict(s, lattice=dict(chordwise=2, spanwise=n)) for s, n in zip(case["surfaces"], (16, 10, 6))])


def python_loads(case, alpha, beta):
    s = aircraft.solve(case, alpha, beta)
    near = {k: sum(x["near_field"][k] for x in s["surfaces"]) for k in FORCES}
    return row(near, s["far_field"], sum(x["moment"] for x in s["surfaces"]))


def derivatives(exe, case):
    case = dict(coarse(case), reference=dict(area=54.5, chord=2.2, span=24.6), alpha=ALPHA, beta=BETA, derivatives=True)
    mine = aircraft.run(exe, case)["points"][0]["derivatives"]

    def turned(k, by):
        surfaces = [dict(s, setting=s.get("setting", 0.)+(by if i == k else 0.)) for i, s in enumerate(case["surfaces"])]
        return python_loads(dict(case, surfaces=surfaces), ALPHA, BETA)

    variables = {"incidence": (mine["alpha"], lambda h: python_loads(case, ALPHA+h, BETA)), "sideslip": (mine["beta"], lambda h: python_loads(case, ALPHA, BETA+h))}
    for k, s in enumerate(case["surfaces"]):
        if "joined_to" in s:                                          # no setting of its own
            continue
        variables[f"setting of the {s['name']}"] = (mine["setting"][s["name"]], lambda h, k=k: turned(k, h))
    for name, (slopes, at) in variables.items():
        once, twice = ((at(h)-at(-h))/(2*h) for h in (.1, .2))
        theirs = (4*once-twice)/3
        ours = row(slopes["near_field"], slopes["far_field"], slopes["moment"])
        check(f"Example aircraft with fewer panels, derivatives with the {name}, against the independent lattice: largest difference / largest derivative",
              np.abs(ours-theirs).max()/np.abs(theirs).max(), below=DERIVATIVES)


def neutral_and_trim(exe, case):
    case = dict(case, alpha=ALPHA)
    whole = aircraft.run(exe, dict(case, derivatives=True, trim=dict(surface="tailplane", lift=LIFT)))
    point = whole["points"][0]
    x = point["neutral_point"]["x"]
    ends = aircraft.run(exe, dict(case, alpha=[ALPHA-.5, ALPHA+.5], moment_reference=[x, *case["moment_reference"][1:]]))["points"]
    slopes = [ends[1]["moment"][1]-ends[0]["moment"][1], ends[1]["far_field"]["lift"]-ends[0]["far_field"]["lift"]]
    check("Example aircraft: change of the pitching moment about the neutral point / change of the lift", slopes[0]/slopes[1], below=NEUTRAL)
    check("Example aircraft: neutral point behind the reference point / mean chord", point["neutral_point"]["behind_reference"])
    tail = [dict(s, setting=whole["trim"]["setting"]) if s["name"] == "tailplane" else s for s in case["surfaces"]]
    again = aircraft.run(exe, dict(case, surfaces=tail, alpha=whole["trim"]["point"]["alpha"]))["points"][0]
    check("Example aircraft, trimmed state run again: lift minus the one asked for", again["far_field"]["lift"]-LIFT, below=TRIMMED)
    check("Example aircraft, trimmed state run again: pitching moment", again["moment"][1], below=TRIMMED)
    check("Example aircraft, trimmed: passes", whole["trim"]["passes"])


def wing_and_tail(exe):
    elliptic = wing.elliptic(ASPECT, STRIPS, 4, span=1.)
    main = dict(name="wing", sections=elliptic["sections"], lattice=elliptic["lattice"])
    lat = wing.lattice(main)
    reference = dict(area=lat.area, chord=lat.area, span=1.)         # the span is 1
    alone = aircraft.run(exe, dict(surfaces=[main], alpha=0., derivatives=True, reference=reference))["points"][0]
    start = alone["neutral_point"]["x"]
    check(f"Elliptic wing, aspect ratio {ASPECT:g}: neutral point behind the quarter-chord line / mean chord", start/lat.area, below=QUARTER)
    tail = dict(name="tail", sections=[dict(y=0, chord=.01), dict(y=.025, chord=.01)], lattice=dict(chordwise=1, spanwise=8))
    behind = 20.
    both = aircraft.run(exe, dict(surfaces=[main, dict(tail, position=[behind, 0., 0.])], alpha=0., derivatives=True, reference=reference))["points"][0]
    own = aircraft.run(exe, dict(surfaces=[tail], alpha=0., derivatives=True, reference=reference))["points"][0]
    a, a_tail = (p["derivatives"]["alpha"]["near_field"]["lift"] for p in (alone, own))
    kept = a_tail*(1-2*math.degrees(a)/(math.pi*ASPECT))
    arm = behind+own["neutral_point"]["x"]-start
    check(f"Elliptic wing with a small tail {behind:g} spans behind: shift of the neutral point / formula - 1",
          (both["neutral_point"]["x"]-start)/(arm*kept/(a+kept))-1, below=TAIL)


def sideslip(exe, exe_wing):
    angle = 5.
    elliptic = wing.elliptic(ASPECT, STRIPS, 4, span=2.)
    # Dihedral about the middle, the span between the tips kept at 2.
    sections = [dict(s, z=s["y"]*math.tan(math.radians(angle))) for s in elliptic["sections"]]
    point = aircraft.run(exe, dict(surfaces=[dict(name="wing", sections=sections, lattice=elliptic["lattice"])], alpha=0., derivatives=True))["points"][0]
    mine = point["derivatives"]["beta"]["moment"][0]
    root = 4*2/(math.pi*ASPECT)

    def chord(y):
        return root*np.sqrt(np.maximum(1-np.asarray(y)**2, 1e-30))

    small = math.radians(1.)*math.radians(angle)                     # incidence per degree of sideslip, up on the right half
    circulation = wing.glauert(chord, 2., 0., twist=lambda y: small*np.sign(y), terms=400)[4]
    theta = np.pi*(np.arange(4000)+.5)/4000
    y = -np.cos(theta)
    roll = 2*np.sum(circulation(y)*y*np.sin(theta))*np.pi/4000       # int G y dy over q S b = S, with S the area and b = 2
    theirs = roll/(wing.lattice(elliptic).area*2)
    check(f"Elliptic wing, aspect ratio {ASPECT:g}, {angle:g} degrees of dihedral: rolling moment from sideslip / lifting line - 1", mine/theirs-1, below=DIHEDRAL)

    plate = dict(sections=[dict(y=0, chord=1), dict(y=1.5, chord=1)], lattice=dict(chordwise=4, spanwise=20))
    flat = wing.run(exe_wing, dict(plate, alpha=[-.01, .01]))["points"]
    centre = -(flat[1]["moment"][1]-flat[0]["moment"][1])/(flat[1]["near_field"]["lift"]-flat[0]["near_field"]["lift"])     # chord 1, about its leading edge
    fin = dict(name="fin", sections=[dict(y=0, chord=1), dict(y=3, chord=1)], lattice=plate["lattice"], position=[4, 0, 0], vertical=True)
    slopes = aircraft.run(exe, dict(surfaces=[fin], alpha=0., derivatives=True, reference=dict(area=3., chord=1., span=1.)))["points"][0]["derivatives"]["beta"]
    check("Fin alone: yawing moment from sideslip / side force times the distance of its neutral point - 1",
          slopes["moment"][2]/(slopes["near_field"]["side"]*(4+centre))-1, below=FIN)


def many_strips(exe, case):
    """In sideslip the fin is loaded, and its joint with the tailplane matters."""
    runs = []
    for factor in (1, 4):
        surfaces = [dict(s, lattice=dict(s["lattice"], spanwise=(factor if s["name"] == "fin" else 1)*s["lattice"]["spanwise"])) for s in case["surfaces"]]
        r = aircraft.run(exe, dict(case, **SIDESLIP, surfaces=surfaces, derivatives=True, trim=dict(surface="tailplane", lift=LIFT)))
        runs.append((r["points"][0]["derivatives"]["setting"]["tailplane"], r["trim"]["setting"]))
        near, far = (runs[-1][0][k]["lift"] for k in ("near_field", "far_field"))
        check(f"Example in 5 degrees of sideslip, {factor*12} strips on the fin: lift with the setting of the tailplane, near field / far field - 1", near/far-1, below=NEAR_FAR)
    (few, trimmed), (many, trimmed_many) = runs
    check("The same, 48 strips on the fin against 12: change of the lift with the setting / before - 1", many["near_field"]["lift"]/few["near_field"]["lift"]-1, below=FIN_STRIPS)
    check("The same: change of the pitching moment with the setting / before - 1", many["moment"][1]/few["moment"][1]-1, below=FIN_STRIPS)
    check("The same, trimmed: setting of the tailplane minus before, degrees", trimmed_many-trimmed, below=SAME_TRIM)
    check("The same, trimmed: setting of the tailplane, degrees", trimmed)


def other_units(exe, case):
    def scaled(v):
        return {k: 1000*x if k in ("y", "x_leading", "z", "chord") else x for k, x in v.items()}

    small = dict(case, alpha=0., moment_reference=[1000*x for x in case["moment_reference"]], reference=dict(area=1., chord=1., span=1.),
                 surfaces=[dict(s, sections=[scaled(v) for v in s["sections"]], position=[1000*x for x in s.get("position", [0., 0., 0.])]) for s in case["surfaces"]])
    metres = aircraft.run(exe, dict(case, alpha=0., trim=dict(surface="tailplane", lift=LIFT)))
    area = 1e6*metres["reference"]["area"]
    theirs = aircraft.run(exe, dict(small, trim=dict(surface="tailplane", lift=LIFT*area)))["trim"]
    check("Example trimmed in millimetres with a reference of 1: setting minus that in metres, degrees", theirs["setting"]-metres["trim"]["setting"], below=UNITS)


def sweep(exe, case):
    """Settings and incidences that trim the example over a range of lift, for two positions of the reference point."""
    table = []
    chord = aircraft.run(exe, case)["reference"]["chord"]
    for behind in (0., .25):
        about = [case["moment_reference"][0]+behind*chord, *case["moment_reference"][1:]]
        for lift in np.linspace(.1, .9, 9):
            r = aircraft.run(exe, dict(case, alpha=0., moment_reference=about, trim=dict(surface="tailplane", lift=float(lift))))["trim"]
            table.append(dict(reference_moved_back=behind, lift=lift, incidence=r["point"]["alpha"], setting=r["setting"], drag=r["point"]["far_field"]["drag"]))
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("aircraft", type=Path, help="aero-aircraft")
    parser.add_argument("wing", type=Path, help="aero-wing")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    exe, case = args.aircraft.resolve(), json.loads(EXAMPLE.read_text(encoding="utf-8"))
    derivatives(exe, case)
    neutral_and_trim(exe, case)
    wing_and_tail(exe)
    sideslip(exe, args.wing.resolve())
    many_strips(exe, case)
    other_units(exe, case)
    if not (args.csv or args.plot):
        return
    table = sweep(exe, case)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" for k, v in r.items()} for r in table])
    if args.plot:
        plot(exe, case, table, args.plot)


def plot(exe, case, table, path):
    plt = plotting.pyplot()
    fig, (moment, setting) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    alphas = [float(a) for a in range(-2, 7)]
    reference = {k: v for k, v in aircraft.run(exe, case)["reference"].items() if k != "point"}
    for parts, label, color in ((("wing",), "Wing alone", plotting.INK), (("wing", "tailplane", "fin"), "With tailplane and fin", plotting.BLUE)):
        points = aircraft.run(exe, dict(case, reference=reference, alpha=alphas, surfaces=[s for s in case["surfaces"] if s["name"] in parts]))["points"]
        moment.plot([p["far_field"]["lift"] for p in points], [p["moment"][1] for p in points], "o-", ms=4, lw=1.5, color=color, label=label)
    moment.axhline(0, color=plotting.INK, lw=.8)
    moment.set(xlabel="Lift coefficient", ylabel="Pitching moment about a point near the quarter chord", title="Tailplane at its setting of 0°")
    for behind, color in ((0., plotting.BLUE), (.25, plotting.ORANGE)):
        rows = [r for r in table if r["reference_moved_back"] == behind]
        setting.plot([r["lift"] for r in rows], [r["setting"] for r in rows], "o-", ms=4, lw=1.5, color=color,
                     label="Centre of gravity near the quarter chord" if not behind else f"{behind:g} chords further back")
    setting.set(xlabel="Lift coefficient", ylabel="Setting of the tailplane (degrees)", title="Setting that trims the aircraft")
    for ax in (moment, setting):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


if __name__ == "__main__":
    main()
