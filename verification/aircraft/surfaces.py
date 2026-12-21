"""Several lifting surfaces in one case: `aero-aircraft` against `aero-wing`, an independent lattice and theory (#80).

The limits are in limits.md, committed before the program was written, and those of the joined surfaces before that change. Checks, in order:

- One surface alone, a setting angle, and a fin stood up from a flat wing, against `aero-wing`.
- Two wings 10,000 spans apart against two separate runs.
- Wing, tailplane and fin at incidence and sideslip against the independent lattice.
- Two elliptic loads one above the other against Prandtl's interference factor, and Munk's theorem on their stagger.
- The downwash of an elliptic wing at a small tail far behind, in the wake and moved through it, against the continuous sheet.
- The same with the tail beside the middle, across one of the wing's vortex lines. Added after the first run: in the middle
  the wing sheds nothing, so that case says little about the lines. Without the factor one height is wrong by 72%.
- A fin cut in two and joined again, and a fin on a wide plate with the load of a fin and its mirror image.
- Two wings close together, and the example aircraft in sideslip, with few strips and with many.
- The loads of a winglet, and of the fin and the tailplane of the example, with few strips and with many.

The layouts that the program has to refuse are in tests/cpp/aircraft.cpp and tests/python/test_aircraft.py.

That `aero-wing` gives the same bytes as before was checked by hand, because it needs the program from before the change.

    python surfaces.py aero-aircraft aero-wing [--csv table.csv] [--plot fig.png]
"""
import argparse
import csv
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import aircraft, plotting, wing
from aeroflow.checks import check

ALONE, TURNED, APART, INDEPENDENT = 1e-12, 1e-10, 1e-6, 1e-10       # limits.md
BIPLANE, MUNK, NEAR_FAR = .01, 1e-12, .02
DOWNWASH, THROUGH = .02, .04
CUT, ON_PLATE, CLOSE, FIN_STRIPS, ALL_STRIPS = 1e-10, .02, .005, .02, .03
TURNED_TAIL, ON_CAMBER = .03, .03
SHARED, ADDED = .05, 1e-12
EXAMPLE = Path(__file__).resolve().parents[2]/"examples/aircraft.json"

CRANKED = dict(sections=[dict(y=0, chord=1, twist=2), dict(y=1, x_leading=.2, z=.05, chord=.8), dict(y=2.5, x_leading=.7, z=.3, chord=.4, twist=-2)],
               camber=dict(maximum=.03, position=.3), lattice=dict(chordwise=4, spanwise=20))
TAILPLANE = dict(name="tailplane", sections=[dict(y=0, chord=.6), dict(y=1, x_leading=.1, chord=.4)], lattice=dict(chordwise=3, spanwise=12),
                 position=[5, 0, 1.3], setting=-1)
FIN = dict(name="fin", sections=[dict(y=0, chord=.9), dict(y=1.2, x_leading=.5, chord=.6)], lattice=dict(chordwise=3, spanwise=7),
           position=[4.5, 0, .1], vertical=True, joined_to="tailplane")
GAPS, SPANS_BEHIND = (.05, .1, .2, .3, .5), (1, 2, 5, 10)
ASPECT, ALPHA, BEHIND, STRIPS = 20., 4., 20, 40
HEIGHTS = np.linspace(-.1, .1, 81)
LINE = .5*math.sin(3*math.pi/STRIPS)                                # the third strip edge from the middle
BESIDE = LINE+.004      # middle of the tail. Centred on the line, the line's two sides would cancel


def named(force):
    return [force[k] for k in ("lift", "drag", "side")]


def loads(point):
    """Every load of a run as one row of numbers."""
    return np.array([*named(point["near_field"]), *named(point["far_field"]), *point["moment"]])


def difference(a, b):
    return np.abs(np.asarray(a)-np.asarray(b)).max()/np.abs(b).max()


def against_one_wing(exe, exe_wing):
    for beta in (0., 7.):
        shared = dict(alpha=5., beta=beta, moment_reference=[.3, 0., -.5])
        mine = aircraft.run(exe, dict(shared, surfaces=[dict(CRANKED, name="wing")]))["points"][0]
        theirs = wing.run(exe_wing, dict(CRANKED, **shared))["points"][0]
        strips = [[s["circulation"] for s in p] for p in (mine["surfaces"][0]["strips"], theirs["strips"])]
        check(f"Cranked wing alone, sideslip {beta:g}: every load against aero-wing, largest relative difference",
              max(difference(loads(mine), loads(theirs)), difference(*strips)), below=ALONE)
    # Forces along and across the stream do not see whether the wing or the stream was turned.
    turned = aircraft.run(exe, dict(alpha=2., surfaces=[dict(CRANKED, name="wing", setting=3., position=[7., 1., -2.])]))["points"][0]
    theirs = wing.run(exe_wing, dict(CRANKED, alpha=5.))["points"][0]
    check("Cranked wing set at 3 degrees: forces against 3 degrees more incidence, largest relative difference",
          max(difference(named(turned[k]), named(theirs[k])) for k in ("near_field", "far_field")), below=TURNED)
    fin = dict(name="fin", sections=[dict(y=0, chord=1), dict(y=3, chord=1)], lattice=dict(chordwise=4, spanwise=20), vertical=True, position=[0, 0, 2])
    upright = aircraft.run(exe, dict(alpha=0., beta=6., surfaces=[fin]))["points"][0]
    flat = wing.run(exe_wing, dict(alpha=6., sections=[dict(y=0, chord=1), dict(y=1.5, chord=1)], lattice=fin["lattice"]))["points"][0]
    check("Rectangular fin in 6 degrees of sideslip: forces against the same plate laid flat, largest relative difference",
          max(difference([-upright[k]["side"], upright[k]["drag"], upright[k]["lift"]], [flat[k]["lift"], flat[k]["drag"], 0.])
              for k in ("near_field", "far_field")), below=TURNED)


def far_apart(exe):
    for name, away in (("sideways", [0, 5e4, 0]), ("in height", [0, 0, 5e4])):
        both = [dict(CRANKED, name="first"), dict(CRANKED, name="second", position=away, setting=2.)]
        shared = dict(alpha=4., beta=3., reference=dict(area=3., chord=.7, span=5.))
        s = aircraft.run(exe, dict(shared, surfaces=both))["points"][0]
        parts = [aircraft.run(exe, dict(shared, surfaces=[w]))["points"][0] for w in both]
        worst = [difference(named(s["far_field"]), sum(np.array(named(p["far_field"])) for p in parts))]
        for one, p in zip(s["surfaces"], parts):
            worst += [difference(named(one["near_field"]), named(p["near_field"])), difference(one["moment"], p["moment"])]
        check(f"Two wings 10,000 spans apart {name}: every load against separate runs, largest relative difference", max(worst), below=APART)


def independent(exe):
    case = dict(surfaces=[dict(CRANKED, name="wing"), TAILPLANE, FIN], alpha=4., beta=5., reference=dict(area=3.5, chord=.7, span=5.),
                moment_reference=[.5, 0., .2])
    mine, theirs = aircraft.run(exe, case)["points"][0], aircraft.solve(case, 4., 5.)
    summed = [np.array(g).reshape(s["lattice"]["chordwise"], -1).sum(axis=0) for g, s in zip(theirs["circulation"], case["surfaces"])]
    largest = max(np.abs(g).max() for g in summed)
    check("Wing, tailplane and fin: circulation of every strip against the independent lattice, largest difference / largest circulation",
          max(np.abs([s["circulation"] for s in one["strips"]]-g).max() for one, g in zip(mine["surfaces"], summed))/largest, below=INDEPENDENT)
    worst = [difference(named(mine["far_field"]), named(theirs["far_field"]))]
    for one, other in zip(mine["surfaces"], theirs["surfaces"]):
        worst += [difference(named(one["near_field"]), named(other["near_field"])), difference(one["moment"], other["moment"])]
    check("Wing, tailplane and fin: forces and moments against the independent lattice, largest relative difference", max(worst), below=INDEPENDENT)


def elliptic_load(name, position, strips=STRIPS, size=.1):
    """A flat plate of span 1 and small chord with an elliptic load on its one row of panels."""
    load = size*np.sin(np.pi*(np.arange(strips)+.5)/strips)
    return dict(name=name, sections=[dict(y=0, chord=.05), dict(y=.5, chord=.05)], lattice=dict(chordwise=1, spanwise=strips),
                position=list(position), circulation=list(load))


def two_loads(exe):
    table = []
    reference = dict(area=1., chord=1., span=1.)

    def drag(*surfaces):
        return aircraft.run(exe, dict(alpha=0., surfaces=list(surfaces), reference=reference))["points"][0]

    one = drag(elliptic_load("a", (0, 0, 0)))["far_field"]["drag"]
    for gap in GAPS:
        two = drag(elliptic_load("a", (0, 0, 0)), elliptic_load("b", (0, 0, gap)))["far_field"]["drag"]
        mine, theirs = (two-2*one)/(2*one), aircraft.biplane_factor(gap)
        check(f"Two elliptic loads {gap:g} spans apart in height: drag from each other / Prandtl's integral - 1", mine/theirs-1,
              **({"below": BIPLANE} if gap in (.1, .2, .5) else {}))
        table.append(dict(group="biplane", value=gap, result=mine, reference=theirs))
    start = None
    for behind in SPANS_BEHIND:
        # The small load lies in the wake of the large one's middle, at a slightly different height.
        tail = dict(elliptic_load("tail", (0, 0, 0), 20, .03), sections=[dict(y=0, chord=.05), dict(y=.15, chord=.05)], position=[behind, 0, .03])
        p = drag(elliptic_load("wing", (0, 0, 0)), tail)
        far, gap = p["far_field"]["drag"], p["near_field"]["drag"]-p["far_field"]["drag"]
        start = start or (far, gap)
        if behind > SPANS_BEHIND[0]:
            check(f"Tail load {behind} spans behind: far-field drag / one span behind - 1 (Munk)", far/start[0]-1, below=MUNK)
            check(f"Tail load {behind} spans behind: near field minus far field, change / drag", (gap-start[1])/far, below=NEAR_FAR)
        else:
            check("Tail load one span behind: near field / far field drag - 1", gap/far)
    return table


def downwash(exe):
    case = wing.elliptic(ASPECT, STRIPS, 4, span=1.)
    main = dict(name="wing", sections=case["sections"], lattice=case["lattice"])
    t = wing.freestream(ALPHA, 0.)
    up = np.array([-t[2], 0., t[0]])
    tail = dict(name="tail", sections=[dict(y=0, chord=.01), dict(y=.025, chord=.01)], lattice=dict(chordwise=1, spanwise=8))
    reference = dict(area=wing.lattice(main).area, chord=1., span=1.)

    def lift(surfaces):
        return aircraft.run(exe, dict(alpha=ALPHA, surfaces=surfaces, reference=reference))["points"][0]["surfaces"]

    alone = [lift([dict(tail, setting=s)])[0]["near_field"]["lift"] for s in (0., -1.)]

    # The wake leaves at the trailing edge, and the tail feels the flow at its control points.
    trailing, below = wing.lattice(main).nodes[-1], .75*.01*t[2]

    def at(height, side=0.):
        wake = np.interp(side, trailing[:, 1], trailing@up)
        both = lift([main, dict(tail, position=list(BEHIND*t+(height+wake+below)*up+np.array([0., side, 0.])))])
        return both[0]["near_field"]["lift"], (alone[0]-both[1]["near_field"]["lift"])/(alone[0]-alone[1])

    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(at, HEIGHTS))
    middle = len(HEIGHTS)//2
    cl, centre = results[middle]
    far = math.degrees(2*cl/(math.pi*ASPECT))
    name = f"Elliptic wing, aspect ratio {ASPECT:g}, tail {BEHIND} spans behind"
    check(f"{name}: downwash in the plane of the wake, degrees", centre)
    check(f"{name}: downwash in the plane of the wake / (2 CL / (pi A)) - 1", centre/far-1, below=DOWNWASH)
    sheet = far*aircraft.wake_of_elliptic_load(1e-9, np.abs(HEIGHTS)+1e-12)
    mine = np.array([r[1] for r in results])
    check(f"{name}, moved through the wake: downwash minus that of the continuous sheet / downwash in the plane, largest",
          np.abs(mine-sheet).max()/far, below=THROUGH)
    table = [dict(group="downwash", value=h, result=m/far, reference=s/far) for h, m, s in zip(HEIGHTS, mine, sheet)]
    with ThreadPoolExecutor(4) as pool:
        mine = np.array([r[1] for r in pool.map(lambda h: at(h, BESIDE), HEIGHTS)])
    sheet = far*aircraft.wake_of_elliptic_load(BESIDE, np.abs(HEIGHTS)+1e-12)
    check(f"The same with the tail across a vortex line, {LINE:.3f} spans beside the middle of the wing: largest",
          np.abs(mine-sheet).max()/far, below=THROUGH)
    return table+[dict(group="across a line", value=h, result=m/far, reference=s/far) for h, m, s in zip(HEIGHTS, mine, sheet)]


def cut_in_two(exe):
    """A fin of two joined surfaces against one fin with the same panels."""
    for low, high in ((10, 10), (20, 4)):
        edges = [np.sin(np.pi*np.arange(n+1)/(2*n))**2 for n in (low, high)]

        def fin(name, at, **more):
            return dict(name=name, sections=[dict(y=float(y-at[0]), chord=1.) for y in at], lattice=dict(chordwise=4, spacing="sections"),
                        position=[0., 0., float(at[0])], vertical=True, **more)

        shared = dict(alpha=2., beta=5., reference=dict(area=2., chord=1., span=2.), moment_reference=[.3, 0., .4])
        parts = [fin("low", edges[0]), fin("high", 1+edges[1], joined_to="low")]
        a = aircraft.run(exe, dict(shared, surfaces=parts))["points"][0]
        b = aircraft.run(exe, dict(shared, surfaces=[fin("whole", np.concatenate([edges[0], 1+edges[1][1:]]))]))["points"][0]
        check(f"Fin cut into {low} and {high} strips and joined again: every load against the whole fin, largest relative difference",
              difference(loads(a), loads(b)), below=CUT)


def on_a_plate(exe):
    """Far downstream a fin on a wide plate and its mirror image are one elliptic load. The plate carries the jump in potential."""
    n, growth = 40, 1.12
    z = np.sin(np.pi*(np.arange(n)+.5)/(2*n))**2
    y = np.concatenate([[0.], np.cumsum(.005*growth**np.arange(62))])
    middle = .5*(y[1:]+y[:-1])
    load = .5*(np.sqrt(1+middle**2)-middle)
    plate = dict(name="plate", sections=[dict(y=float(v), chord=.05) for v in y], lattice=dict(chordwise=1, spacing="sections"),
                 circulation=[*load[::-1], *-load])
    fin = dict(name="fin", sections=[dict(y=0, chord=.05), dict(y=1, chord=.05)], lattice=dict(chordwise=1, spanwise=n), vertical=True,
               joined_to="plate", circulation=list(np.sqrt(1-z**2)))
    p = aircraft.run(exe, dict(alpha=0., surfaces=[plate, fin], reference=dict(area=2., chord=1., span=1.)))["points"][0]
    check(f"Fin with an elliptic load on a plate of semispan {y[-1]:.0f} fin heights: far-field drag / (pi/16) - 1", p["far_field"]["drag"]/(math.pi/16)-1, below=ON_PLATE)


def strips(exe):
    def lift(n):
        plate = dict(sections=[dict(y=0, chord=1), dict(y=10, chord=1)], lattice=dict(chordwise=2, spanwise=n))
        return aircraft.run(exe, dict(alpha=4., surfaces=[dict(plate, name="low"), dict(plate, name="high", position=[0, 0, .5])]))["points"][0]["far_field"]["lift"]

    check("Two wings half a chord apart: lift with 40 strips / with 160 - 1", lift(40)/lift(160)-1, below=CLOSE)
    case = json.loads(EXAMPLE.read_text(encoding="utf-8"))

    def example(**factor):
        surfaces = [dict(s, lattice=dict(s["lattice"], spanwise=factor.get(s["name"], 1)*s["lattice"]["spanwise"])) for s in case["surfaces"]]
        p = aircraft.run(exe, dict(case, surfaces=surfaces, alpha=ALPHA, beta=5.))["points"][0]
        return {"drag": p["far_field"]["drag"], "drag in the near field": p["near_field"]["drag"], "lift": p["far_field"]["lift"], "side force": p["far_field"]["side"], "side force in the near field": p["near_field"]["side"],
                "pitching moment": p["moment"][1], "yawing moment": p["moment"][2]}

    start = example()
    check("Example aircraft in 5 degrees of sideslip: side force in the near field / in the far field - 1", start["side force in the near field"]/start["side force"]-1)
    for name, limit, more in (("four times the strips on the fin", FIN_STRIPS, example(fin=4)),
                              ("all strips doubled", ALL_STRIPS, example(wing=2, tailplane=2, fin=2))):
        for key, value in more.items():
            # The limits leave out the drag: the wakes of wing and fin cross in sideslip, and there it depends on the strips.
            check(f"The same with {name}: {key} / before - 1", value/start[key]-1, **({} if "drag" in key else {"below": limit}))


def turned_tail(exe):
    """The fin of the example follows its tailplane, also far from the usual settings and with narrow strips."""
    case = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    for setting in (15., -15.):
        for factor in (1, 2, 4):
            surfaces = [dict(s, setting=setting) if s["name"] == "tailplane" else dict(s, lattice=dict(s["lattice"], spanwise=factor*s["lattice"]["spanwise"]))
                        for s in case["surfaces"] if s["name"] != "wing"]
            p = aircraft.run(exe, dict(case, surfaces=surfaces, alpha=0., beta=5.))["points"][0]
            check(f"Tailplane at {setting:g} degrees and fin with {surfaces[1]['lattice']['spanwise']} strips in sideslip: lift in the near field / in the far field - 1",
                  p["near_field"]["lift"]/p["far_field"]["lift"]-1, below=TURNED_TAIL)


def on_a_wing(exe):
    def loads_of(camber, rows, strips, alpha):
        host = dict(name="wing", sections=[dict(y=0, chord=1), dict(y=3, chord=1)], lattice=dict(chordwise=rows, spanwise=strips), camber=dict(maximum=camber, position=.4))
        fin = dict(name="fin", sections=[dict(y=0, chord=1), dict(y=1, chord=1)], lattice=dict(chordwise=rows, spanwise=strips//2), vertical=True, joined_to="wing")
        p = aircraft.run(exe, dict(surfaces=[host, fin], alpha=alpha, beta=5.))["points"][0]
        return p["far_field"]["side"], p["surfaces"][1]["strips"][0]["circulation"], p["near_field"]["side"]/p["far_field"]["side"]-1

    four, eight = loads_of(.02, 4, 24, 0.), loads_of(.02, 8, 24, 0.)
    for k, what in enumerate(("side force", "circulation of the strip at the foot")):
        check(f"Fin on a wing with 2% camber, in sideslip: {what} with 4 panels along the chord / with 8 - 1", four[k]/eight[k]-1, below=ON_CAMBER)
    # On a wing with lift the near field needs narrower panels along the chord as well. Reported, without a limit.
    for rows, n in ((4, 24), (4, 48), (8, 48), (16, 48)):
        check(f"Fin on a wing at 8 degrees, in sideslip, {rows} panels along the chord and {n//2} strips: side force in the near field / in the far field - 1", loads_of(0., rows, n, 8.)[2])


def shared_edges(exe):
    """The loads of single surfaces that are joined. Each used to be charged with the force on its own line at the joint, and that grew with the strips."""
    def solved(case):
        p = aircraft.run(exe, case)["points"][0]
        added = max(abs(sum(s["near_field"][k] for s in p["surfaces"])-p["near_field"][k]) for k in p["near_field"])
        return {s["name"]: s["near_field"] for s in p["surfaces"]}, added

    def winglets(rows, wing_strips, n):
        def surface(name, height, strips, **more):
            return dict(name=name, sections=[dict(y=0, chord=1), dict(y=height, chord=1)], lattice=dict(chordwise=rows, spanwise=strips), **more)
        tips = [surface(name, .5, n, vertical=True, joined_to="wing", position=[0., y, 0.]) for name, y in (("left", -3.), ("right", 3.))]
        return solved(dict(surfaces=[surface("wing", 3, wing_strips), *tips], alpha=5.))

    first, largest = winglets(4, 24, 8)
    check("Wing at 5 degrees with upright winglets, 4 panels along the chord and 8 strips on each: near-field side force of one", first["right"]["side"])
    check("The same: near-field lift of one, over its side force", first["right"]["lift"]/first["right"]["side"])
    for lattice in ((4, 48, 16), (4, 96, 32), (8, 48, 16)):
        loads_of, added = winglets(*lattice)
        largest = max(largest, added)
        check(f"The same with {lattice[0]} panels along the chord and {lattice[2]} strips: side force of one winglet / before - 1", loads_of["right"]["side"]/first["right"]["side"]-1, below=SHARED)
    case = json.loads(EXAMPLE.read_text(encoding="utf-8"))

    def example(factor):
        surfaces = [s if s["name"] == "wing" else dict(s, lattice=dict(s["lattice"], spanwise=factor*s["lattice"]["spanwise"])) for s in case["surfaces"]]
        return solved(dict(case, surfaces=surfaces, alpha=ALPHA, beta=5.))

    first, added = example(1)
    for factor in (2, 4):
        loads_of, more = example(factor)
        largest = max(largest, added, more)
        for name, key, what in (("fin", "side", "side force of the fin"), ("tailplane", "lift", "lift of the tailplane")):
            check(f"Example aircraft in sideslip, {factor} times the strips on tailplane and fin: {what} in the near field / before - 1", loads_of[name][key]/first[name][key]-1, below=SHARED)
    check("The same cases: forces of the surfaces added up, minus the near field of the whole, largest", largest, below=ADDED)


def canted(exe):
    fin = dict(name="fin", sections=[dict(y=0, chord=1), dict(y=.5, z=-.5, chord=1)], lattice=dict(chordwise=3, spanwise=8), vertical=True, joined_to="plate")
    plate = dict(name="plate", sections=[dict(y=0, chord=1), dict(y=2, chord=1)], lattice=dict(chordwise=3, spanwise=14), setting=5.)
    case = dict(surfaces=[plate, fin], alpha=2., beta=5., reference=dict(area=2., chord=1., span=2.))
    mine, theirs = aircraft.run(exe, case)["points"][0], aircraft.solve(case, 2., 5.)
    summed = [np.array(g).reshape(3, -1).sum(axis=0) for g in theirs["circulation"]]
    check("Fin with 45 degrees of cant on a plate set at 5 degrees: circulation against the independent lattice, largest difference / largest circulation",
          max(np.abs([s["circulation"] for s in one["strips"]]-g).max() for one, g in zip(mine["surfaces"], summed))/max(np.abs(g).max() for g in summed), below=INDEPENDENT)


def fin_loads(exe):
    """Lift coefficients along the example's fin in sideslip, alone and with its tailplane."""
    case = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    fin = next(s for s in case["surfaces"] if s["name"] == "fin")
    alone = {k: v for k, v in fin.items() if k != "joined_to"}
    out = []
    for group, surfaces in (("fin alone", [alone]), ("fin under a tailplane", [s for s in case["surfaces"] if s["name"] != "wing"])):
        p = aircraft.run(exe, dict(case, surfaces=surfaces, alpha=0., beta=5.))["points"][0]["surfaces"][-1]
        out += [dict(group=group, value=s["at"][2], result=2*s["circulation"]/s["chord"], reference=math.nan) for s in p["strips"]]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("aircraft", type=Path, help="aero-aircraft")
    parser.add_argument("wing", type=Path, help="aero-wing")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    exe, exe_wing = args.aircraft.resolve(), args.wing.resolve()
    against_one_wing(exe, exe_wing)
    far_apart(exe)
    independent(exe)
    cut_in_two(exe)
    on_a_plate(exe)
    strips(exe)
    turned_tail(exe)
    on_a_wing(exe)
    canted(exe)
    shared_edges(exe)
    table = two_loads(exe)+downwash(exe)+fin_loads(exe)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: v if isinstance(v, str) else "" if math.isnan(v) else f"{v:.6g}" for k, v in r.items()} for r in table])
    if args.plot:
        plot(table, args.plot)


def plot(table, path):
    plt = plotting.pyplot()
    fig, (near, pair, joint) = plt.subplots(1, 3, figsize=(16, 4.8), layout="constrained", width_ratios=(1.25, 1, 1))
    rows = [r for r in table if r["group"] == "across a line"]
    h = np.array([r["value"] for r in rows])
    # The same lines without the factor, at two points of the tail close to the line it lies across.
    edge = -.5*np.cos(np.pi*np.arange(STRIPS+1)/STRIPS)
    load = np.sin(np.pi*(np.arange(STRIPS)+.5)/STRIPS)
    shed, fine = np.diff(load, prepend=0., append=0.), np.linspace(h[0], h[-1], 1600)
    for y, label in ((LINE-.002, "Lines as they are, 0.002 spans to either side of one"), (LINE+.002, None)):
        bare = (shed*(y-edge)/((y-edge)**2+fine[:, None]**2)).sum(axis=1)/(2*np.pi)
        near.plot(fine, bare, color=plotting.ORANGE, lw=1.1, label=label)
    near.plot(h, [r["reference"] for r in rows], "--", color=plotting.INK, lw=1.5, label="Continuous sheet")
    near.plot(h, [r["result"] for r in rows], "o", ms=3.5, color=plotting.BLUE, label="aero-aircraft")
    near.set(xlabel="Height of the tail above the wake / span", ylabel="Downwash / its value in the plane of the wake", ylim=(-.6, 2.9),
             title=f"Small tail {BEHIND} spans behind an elliptic wing, across a vortex line")
    rows = [r for r in table if r["group"] == "biplane"]
    gaps = np.linspace(.02, .55, 60)
    pair.plot(gaps, [aircraft.biplane_factor(g) for g in gaps], color=plotting.INK, lw=1.5, label="Prandtl's integral")
    pair.plot([r["value"] for r in rows], [r["result"] for r in rows], "o", ms=6, color=plotting.BLUE, label="aero-aircraft")
    pair.set(xlabel="Gap / span", ylabel="Drag from the other wing / a wing's own", title="Two equal elliptic loads, one above the other",
             xlim=(0, .57), ylim=(0, 1))
    for group, style, color in (("fin alone", "--", plotting.INK), ("fin under a tailplane", "-", plotting.BLUE)):
        rows = [r for r in table if r["group"] == group]
        joint.plot([r["result"] for r in rows], [r["value"] for r in rows], style, marker="o", ms=4, lw=1.5, color=color, label=group.capitalize())
    joint.set(xlabel="Lift coefficient of the strip", ylabel="Height (m)", xlim=(0, None), title="Fin of the example in 5\u00b0 of sideslip")
    for ax in (near, pair, joint):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


if __name__ == "__main__":
    main()
