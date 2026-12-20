"""Several lifting surfaces in one case: `aero-aircraft` against `aero-wing`, an independent lattice and theory (#80).

The limits are in limits.md, committed before the program was written. Checks, in order:

- One surface alone, a setting angle, and a fin stood up from a flat wing, against `aero-wing`.
- Two wings 10,000 spans apart against two separate runs.
- Wing, tailplane and fin at incidence and sideslip against the independent lattice.
- Two elliptic loads one above the other against Prandtl's interference factor, and Munk's theorem on their stagger.
- The downwash of an elliptic wing at a small tail far behind, in the wake and moved through it, against the continuous sheet.
- The same with the tail beside the middle, across one of the wing's vortex lines. Added after the first run: in the middle
  the wing sheds nothing, so that case says little about the lines. Without the factor this one is wrong by 10%.

That `aero-wing` gives the same bytes as before was checked by hand, because it needs the program from before the change.

    python surfaces.py aero-aircraft aero-wing [--csv table.csv] [--plot fig.png]
"""
import argparse
import csv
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

CRANKED = dict(sections=[dict(y=0, chord=1, twist=2), dict(y=1, x_leading=.2, z=.05, chord=.8), dict(y=2.5, x_leading=.7, z=.3, chord=.4, twist=-2)],
               camber=dict(maximum=.03, position=.3), lattice=dict(chordwise=4, spanwise=20))
TAILPLANE = dict(name="tailplane", sections=[dict(y=0, chord=.6), dict(y=1, x_leading=.1, chord=.4)], lattice=dict(chordwise=3, spanwise=12),
                 position=[5, 0, 1.3], setting=-1)
FIN = dict(name="fin", sections=[dict(y=0, chord=.9), dict(y=1.2, x_leading=.5, chord=.6)], lattice=dict(chordwise=3, spanwise=7),
           position=[4.5, 0, .1], vertical=True)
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

    def at(height, side=0.):
        both = lift([main, dict(tail, position=list(BEHIND*t+height*up+np.array([0., side, 0.])))])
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
    table = two_loads(exe)+downwash(exe)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: v if isinstance(v, str) else f"{v:.6g}" for k, v in r.items()} for r in table])
    if args.plot:
        plot(table, args.plot)


def plot(table, path):
    plt = plotting.pyplot()
    fig, (near, pair) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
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
    for ax in (near, pair):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


if __name__ == "__main__":
    main()
