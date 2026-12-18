"""Boundary-layer strips on the finite wing: are the sections, layers and sums right? (#41)

Checks, in order: each strip's edge speeds against the independent panel method in
`aeroflow.panel`; each strip's drag against the same layers replayed through
`aero-verify --transition` from those speeds, with the Squire-Young sum written again
here; wings whose profile drag is known from one section; what is reported when strips
fail, and how that depends on the station the drag is taken at; and how the drag moves with
the panels, the strips and that station.
The section drag is then set beside Ladson's NACA 0012 measurements.

    python strips.py aero-wing aero-verify [--plot folder]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow.checks import check
from aeroflow.coordinates import naca4
from aeroflow.panel import Panels
from aeroflow.parallel import workers

sys.path.append(str(Path(__file__).resolve().parents[1]/"airfoil"))
from ladson import DATA, LADSON_RE, TRANSITION, TRIP, zones  # noqa: E402

# The wing of chapter 11: crank, sweep, taper, dihedral, twist and camber, as a NACA 3412.
GENERAL = {"sections": [{"y": 0, "x_leading": 0, "z": 0, "chord": 1.2, "twist": 2},
                        {"y": 1.5, "x_leading": .4, "z": .15, "chord": .8, "twist": 0},
                        {"y": 3, "x_leading": 1, "z": .4, "chord": .4, "twist": -3}],
           "camber": {"maximum": .03, "position": .4}, "lattice": {"chordwise": 4, "spanwise": 24}}
CODE = "3412"
RECTANGLE = {"sections": [{"y": 0, "chord": 1}, {"y": 3, "chord": 1}],
             "lattice": {"chordwise": 4, "spanwise": 24}}
LAYER = {"section_thickness": .12, "reynolds": 3e6}
TRIPPED = dict(LAYER, trip_x_over_c=.05)
STATION = .98                 # the default drag station
STATIONS = (.95, .97, .98, .99)
PANELS = (100, 200, 400, 800)
STRIPS = (20, 40, 80, 160)
DOUBTFUL = {"tip", "root", "kink", "sweep", "spanwise_flow", "low_reynolds"}
FAILING = 16.                 # degrees, where the rectangular wing's inner strips separate


def points(exe, case, layer, alpha):
    result = wing.run(exe, dict(case, alpha=alpha, boundary_layer=layer))
    return result["points"]


def polar(exe, lifts, layer):
    """Section drag at each lift coefficient: a unit-chord wing with that circulation on
    each strip, so every strip is one section and the lattice solves nothing. A strip's
    layers depend only on its own lift and Reynolds number, so the right half-wing takes
    the first half of the lifts and the left half the rest, and each lift is marched once."""
    lifts = [float(c) for c in lifts]
    n = (len(lifts)+1)//2
    right, left = lifts[:n], lifts[n:]
    left += lifts[-1:]*(n-len(left))       # an odd count: one lift is marched twice
    case = {"sections": [{"y": k, "chord": 1} for k in range(n+1)],
            "lattice": {"chordwise": 1, "spacing": "sections"},
            "circulation": [.5*c for c in left[::-1]+right]}
    strips = points(exe, case, layer, 0.)[0]["boundary_layer"]["strips"]
    return (strips[n:]+strips[n-1::-1])[:len(lifts)]


class Section:
    """The same section from the independent panel method."""

    def __init__(self, code, panels):
        self.panels = Panels(naca4(code, panels//2)[:-1])
        z = self.panels.z
        self.x = z.real
        self.arc = np.r_[0., np.cumsum(abs(np.diff(z)))]

    def sides(self, alpha, station):
        """(s, speed) from stagnation to x/c = station, upper then lower; the arc length to
        the trip on each; and the lift."""
        gamma, circulation = self.panels.solve(alpha)
        k = int(np.flatnonzero((gamma[:-1] > 0) & (gamma[1:] <= 0))[0])
        f = gamma[k]/(gamma[k]-gamma[k+1])
        s0 = self.arc[k]+f*(self.arc[k+1]-self.arc[k])
        out, trips = [], []
        for index in (np.arange(k, -1, -1), np.arange(k+1, len(gamma))):
            s, u, x = abs(self.arc[index]-s0), abs(gamma[index]), self.x[index]
            nose = int(np.argmin(x))
            end = nose+int(np.argmax(x[nose:] >= station))
            g = (station-x[end-1])/(x[end]-x[end-1])
            out.append((np.r_[0., s[:end], s[end-1]+g*(s[end]-s[end-1])],
                        np.r_[0., u[:end], u[end-1]+g*(u[end]-u[end-1])]))
            trips.append(float(np.interp(TRIPPED["trip_x_over_c"], x[nose:], s[nose:])))
        return out, trips, 2*circulation


def replay(verify, sides, reynolds, trips=(None, None)):
    """Squire-Young drag of two layers marched by `aero-verify --transition`."""
    ends = []
    for (s, u), trip in zip(sides, trips):
        keep = np.r_[True, np.diff(s) > 1e-9]
        payload = dict(stations=s[keep].tolist(), speed=u[keep].tolist(), kinematic_viscosity=1/reynolds,
                       n_critical=9., amplification_shape="falkner_skan_wedge", at_laminar_separation="transition",
                       trip=trip)
        done = subprocess.run([str(verify), "--transition"], input=json.dumps(payload), capture_output=True,
                              text=True, check=True)
        ends.append(json.loads(done.stdout)["states"][-1])
    defect = sum(e["speed"]*e["delta_star"] for e in ends)
    speed = defect/sum(e["delta_star"] for e in ends)
    theta = sum(e["speed"]**2*e["theta"] for e in ends)/speed**2
    shape = defect/speed/theta
    return 2*theta*speed**((shape+5)/2)


def sections(exe, verify):
    point = points(exe, GENERAL, dict(LAYER, stations=True), 4.)[0]
    result = point["boundary_layer"]
    tripped = points(exe, GENERAL, TRIPPED, 4.)[0]["boundary_layer"]["strips"]
    mine = Section(CODE, 400)
    speed = lift = drag = with_trip = 0.
    found = [mine.sides(strip["section_alpha"], STATION) for strip in result["strips"]]
    # The replays are short aero-verify runs: all at once, read in the strips' order.
    with ThreadPoolExecutor(workers(2*len(found))) as pool:
        plain = [pool.submit(replay, verify, sides, strip["reynolds"]) for strip, (sides, _, _) in zip(result["strips"], found)]
        trip = [pool.submit(replay, verify, sides, strip["reynolds"], trips)
                for strip, (sides, trips, _) in zip(result["strips"], found)]
    for strip, load, other, (sides, trips, cl), a, b in zip(result["strips"], point["strips"], tripped, found, plain, trip):
        lift = max(lift, abs(cl-2*load["circulation"]/load["chord"]))
        for side, (s, u) in zip((strip["upper"], strip["lower"]), sides):
            speed = max(speed, float(np.abs(np.interp(side["edge"]["s"], s, u)-side["edge"]["speed"]).max()))
        drag = max(drag, abs(a.result()/strip["profile_drag"]-1))
        with_trip = max(with_trip, abs(b.result()/other["profile_drag"]-1))
    check("general wing: largest edge-speed difference from the independent panel method", speed, below=1e-9)
    check("general wing: largest difference between a strip's lift and its section's", lift, below=1e-9)
    check("general wing: largest relative difference of a strip's drag from its replayed layers", drag, below=1e-7)
    check("general wing, tripped at 0.05c: the same with the trip placed here", with_trip, below=1e-7)
    total = sum(s["profile_drag"]*s["area_fraction"] for s in result["strips"])
    check("general wing: strip drags summed / profile drag - 1", total/result["profile_drag"]-1, below=1e-12)
    return point


def known(exe):
    """Wings whose profile drag follows from one section."""
    flat = points(exe, RECTANGLE, TRIPPED, 0.)[0]["boundary_layer"]
    section = polar(exe, [0.], TRIPPED)[0]["profile_drag"]
    check("rectangular wing without lift: profile drag / section drag - 1", flat["profile_drag"]/section-1, below=1e-12)
    # An elliptic wing carries nearly the same lift coefficient everywhere, so its drag
    # is the section drag at that lift, weighted by chord along the span.
    case = wing.elliptic(20, 80, 4)
    point = points(exe, case, TRIPPED, 4.)[0]
    cl = point["far_field"]["lift"]
    n = 40
    theta = math.pi*(np.arange(n)+.5)/(2*n)        # y = sin(theta), chord = root cos(theta)
    layers = [dict(TRIPPED, reynolds=LAYER["reynolds"]*4/math.pi*math.cos(t)) for t in theta]
    with ThreadPoolExecutor(workers(n)) as pool:
        drag = list(pool.map(lambda layer: polar(exe, [cl], layer)[0]["profile_drag"], layers))
    weight = np.cos(theta)**2
    expected = float(np.sum(np.array(drag)*weight)/weight.sum())
    check("elliptic wing, AR 20, at 4 degrees: profile drag / section drag weighted by chord - 1",
          point["boundary_layer"]["profile_drag"]/expected-1, below=2e-3)


def failure(exe):
    point = points(exe, RECTANGLE, TRIPPED, FAILING)[0]["boundary_layer"]
    failed = [s for s in point["strips"] if s["failure"]]
    good = [s for s in point["strips"] if not s["failure"]]
    if point["profile_drag"] is not None or point["total_drag"] is not None:
        raise AssertionError("a wing with failed strips must not report a total")
    if any(s["profile_drag"] is not None or s["failure"]["side"] != "upper" for s in failed):
        raise AssertionError("a failed strip must name its upper side and carry no drag")
    check(f"rectangular wing at {FAILING:g} degrees: share of the area that marched", point["marched"]["area_fraction"],
          above=0, below=1)
    check("rectangular wing: marched drag - sum over the good strips",
          point["marched"]["profile_drag"]-sum(s["profile_drag"]*s["area_fraction"] for s in good), below=1e-15)
    check("rectangular wing: lowest lift coefficient of a strip that failed", min(s["lift_coefficient"] for s in failed))
    check("rectangular wing: highest lift coefficient of a strip that marched", max(s["lift_coefficient"] for s in good))
    for x in STATIONS:
        area = points(exe, RECTANGLE, dict(TRIPPED, drag_station_x_over_c=x), FAILING)[0]["boundary_layer"]["marched"]["area_fraction"]
        check(f"rectangular wing at {FAILING:g} degrees, drag taken at x/c = {x}: share of the area that marched", area)


def first_failure(exe):
    """The lowest lift coefficient at which a NACA 0012 strip fails. It depends on where the
    march ends, so it is a limit of the method and not a prediction of stall."""
    lifts = np.arange(0, 1.6005, .01)
    for model in ("head", "energy_shear_lag"):
        for x in STATIONS:
            strips = polar(exe, lifts, dict(section_thickness=.12, reynolds=LADSON_RE, trip_x_over_c=TRIP,
                                            turbulent_model=model, drag_station_x_over_c=x))
            failed = [(c, s["failure"]) for c, s in zip(lifts, strips) if s["failure"]]
            name = f"NACA 0012 at 6 million, {model}, drag taken at x/c = {x}"
            if not failed:
                check(f"{name}: no strip fails up to a lift coefficient of", lifts[-1])
                continue
            check(f"{name}: lowest lift coefficient that fails ({failed[0][1]['side']} side)", failed[0][0])
            check(f"{name}: x/c of that failure", failed[0][1]["x_over_c"])


def pointed_tip(exe):
    """A wing tapered to a point: its last strips have almost no chord, and so no Reynolds number."""
    for n in STRIPS:
        case = {"sections": [{"y": 0, "chord": 1.5}, {"y": 3, "chord": 0}], "lattice": {"chordwise": 4, "spanwise": n}}
        layer = points(exe, case, TRIPPED, 4.)[0]["boundary_layer"]
        failed = [s for s in layer["strips"] if s["failure"]]
        if not all("low_reynolds" in s["flags"] for s in failed):
            raise AssertionError("a strip failed at a pointed tip without the low_reynolds flag")
        check(f"pointed wing, {n} strips: strips that failed", len(failed))
        check(f"pointed wing, {n} strips: share of the area that marched", layer["marched"]["area_fraction"], above=.999)


def convergence(exe):
    for name, layer in (("tripped", TRIPPED), ("free transition", LAYER)):
        by_panels = [points(exe, GENERAL, dict(layer, section_panels=n), 4.)[0]["boundary_layer"]["profile_drag"]
                     for n in PANELS]
        for n, d in zip(PANELS[:-1], by_panels):
            check(f"general wing, {name}: profile drag, {n} section panels / {PANELS[-1]} - 1", d/by_panels[-1]-1,
                  **({"below": 5e-3} if n == 400 else {}))
        by_strips = [points(exe, dict(GENERAL, lattice={"chordwise": 4, "spanwise": n}), layer, 4.)[0]
                     ["boundary_layer"]["profile_drag"] for n in STRIPS]
        for n, d in zip(STRIPS[:-1], by_strips):
            check(f"general wing, {name}: profile drag, {n} strips / {STRIPS[-1]} - 1", d/by_strips[-1]-1,
                  **({"below": 5e-3} if n == 40 else {}))
        by_station = [points(exe, GENERAL, dict(layer, drag_station_x_over_c=x), 4.)[0]["boundary_layer"]["profile_drag"]
                      for x in STATIONS]
        for x, d in zip(STATIONS, by_station):
            if x != STATION:
                check(f"general wing, {name}: profile drag taken at x/c = {x} / at {STATION} - 1",
                      d/by_station[STATIONS.index(STATION)]-1)


def mean_line_break(exe):
    """With free transition, strips whose upper layer separates where the mean line's
    curvature jumps: the gradient there is singular, so refining the section adds strips."""
    drag, upper = [], []
    for n in (100, 400, 1600):
        layer = points(exe, dict(GENERAL, lattice={"chordwise": 4, "spanwise": 40}), dict(LAYER, section_panels=n), 4.)[0]["boundary_layer"]
        count = sum(s["upper"]["transition_cause"] == "laminar_separation" for s in layer["strips"][20:])
        check(f"general wing, free transition, {n} section panels: strips per side separating on the upper surface", count)
        drag.append(layer["profile_drag"])
        upper.append(np.array([s["profile_drag"] for s in layer["strips"]]))
    check("general wing, free transition: profile drag, 100 section panels / 1600 - 1", drag[0]/drag[-1]-1)
    check("general wing, free transition: largest change of a strip's drag, 100 section panels / 1600 - 1",
          float(np.abs(upper[0]/upper[-1]-1).max()))


def ladson(exe):
    """Section drag at the measured lift, Re 6 million, tripped. Every point was already
    compared with the two-dimensional solver in chapter 10: this is not a blind test."""
    layer = dict(section_thickness=.12, reynolds=LADSON_RE, trip_x_over_c=TRIP, transition_length_over_c=TRANSITION,
                 turbulent_model="energy_shear_lag")
    default = dict(section_thickness=.12, reynolds=LADSON_RE, trip_x_over_c=TRIP)
    for name, settings in (("default settings", default), ("the settings of chapter 10", layer)):
        rows = []
        for grit, table in zones(DATA/"CLCD_Ladson_expdata.dat").items():
            table = table[np.abs(table[:, 0]) <= 8.3]
            for (alpha, cl, cd), strip in zip(table, polar(exe, table[:, 1], settings)):
                rows.append((grit, cl, cd, strip["profile_drag"]))
        error = np.array([d/cd-1 for _, _, cd, d in rows if d is not None])
        check(f"NACA 0012 at 6 million, {name}, Ladson's points up to 8.3 degrees: points compared", len(rows))
        check(f"NACA 0012 at 6 million, {name}: points where a layer failed", sum(d is None for *_, d in rows))
        check(f"NACA 0012 at 6 million, {name}: section drag / measured - 1, mean", error.mean())
        check(f"NACA 0012 at 6 million, {name}: section drag / measured - 1, lowest", error.min())
        check(f"NACA 0012 at 6 million, {name}: section drag / measured - 1, highest", error.max())
    lifts = np.linspace(-.6, 1.1, 35)
    curve = [s["profile_drag"] for s in polar(exe, lifts, layer)]
    return rows, lifts, curve


def plot(exe, folder, rows, lifts, curve):
    plt = plotting.pyplot()
    from matplotlib.patches import Patch
    folder = Path(folder)
    case = dict(GENERAL, lattice={"chordwise": 4, "spanwise": 80})
    runs = {"Free transition": (points(exe, case, dict(LAYER, stations=True), 4.)[0], plotting.BLUE),
            "Tripped at 0.05c": (points(exe, case, TRIPPED, 4.)[0], plotting.ORANGE)}

    # Where the layers are laminar on the planform, and the section loads.
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), width_ratios=(1.25, 1, 1))
    ax = axes[0]
    point = runs["Free transition"][0]
    strips = point["boundary_layer"]["strips"]
    sec = GENERAL["sections"]
    leading = lambda y: np.interp(abs(y), [s["y"] for s in sec], [s["x_leading"] for s in sec])
    chord = lambda y: np.interp(abs(y), [s["y"] for s in sec], [s["chord"] for s in sec])
    edges = -3*np.cos(np.pi*np.arange(81)/80)
    for k, strip in enumerate(strips):
        # Right half: upper side. Left half: lower side.
        x = strip["upper" if strip["y"] > 0 else "lower"]["transition_x_over_c"]
        y = edges[k:k+2]
        le, c = leading(y), chord(y)
        ax.fill_between(y, le, le+x*c, color=plotting.BLUE, alpha=.30, lw=0)
        ax.fill_between(y, le+x*c, le+c, color=plotting.GRID, lw=0)
        ax.plot(y, le+x*c, color=plotting.BLUE, lw=2)
    y = np.array([-3, -1.5, 0, 1.5, 3])
    ax.plot(y, leading(y), color=plotting.INK, lw=1)
    ax.plot(y, leading(y)+chord(y), color=plotting.INK, lw=1)
    ax.axvline(0, color=plotting.INK, lw=.8, ls=":")
    ax.text(-1.5, -.22, "Lower side", ha="center")
    ax.text(1.5, -.22, "Upper side", ha="center")
    ax.set(xlim=(-3.1, 3.1), ylim=(1.9, -.45), xlabel="y", ylabel="x, downstream", title="Transition on the planform, 4°")
    ax.set_aspect("equal")
    ax.legend(handles=[Patch(color=plotting.BLUE, alpha=.30, label="Laminar"), Patch(color=plotting.GRID, label="Turbulent")],
              frameon=False, loc="upper center", bbox_to_anchor=(.5, -.2), ncols=2)
    right = [s for s in strips if s["y"] > 0]
    axes[1].plot([s["y"] for s in right], [s["lift_coefficient"] for s in right], color=plotting.INK)
    axes[1].set(xlabel="y", ylabel="Section lift coefficient", title="Lift each strip's section is matched to", ylim=(0, None))
    for name, (point, color) in runs.items():
        right = [s for s in point["boundary_layer"]["strips"] if s["y"] > 0]
        axes[2].plot([s["y"] for s in right], [s["profile_drag"] for s in right], color=color, label=name)
    axes[2].set(xlabel="y", ylabel="Section profile drag coefficient", title="Profile drag of each strip", ylim=(0, None))
    axes[2].legend(frameon=False, loc="lower left")
    for ax in axes[1:]:
        for k, strip in enumerate(strips):
            if strip["y"] > 0 and set(strip["flags"]) & DOUBTFUL:
                ax.axvspan(*edges[k:k+2], color=plotting.GOLD, alpha=.15, lw=0)
        ax.grid(True)
    axes[1].text(.02, .05, "Shaded: strips flagged root, kink,\nspanwise_flow or tip", transform=axes[1].transAxes,
                 fontsize=8, color=plotting.MUTED)
    fig.tight_layout()
    plotting.save(fig, folder/"wing-strips.png")

    # One strip's edge speeds and layers, and the wing's drag polar.
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    strip = min(strips, key=lambda s: abs(s["y"]-1.))
    for side, color in (("upper", plotting.BLUE), ("lower", plotting.ORANGE)):
        edge, layer, name = strip[side]["edge"], strip[side]["layer"], side.capitalize()
        axes[0].plot(edge["x"], edge["speed"], color=color, label=name)
        axes[1].plot(layer["x"], 1e3*np.array(layer["theta"]), color=color, label=name)
        at = strip[side]["transition_x_over_c"]
        axes[1].plot(at, 1e3*np.interp(at, layer["x"], layer["theta"]), "o", color=color, ms=7, mec="white")
    axes[0].set(xlabel="x/c", ylabel="Edge speed / free stream", ylim=(0, None),
                title=f"Strip at y = {strip['y']:.2f}: edge speed, lift {strip['lift_coefficient']:.2f}")
    axes[1].set(xlabel="x/c", ylabel="1000 θ / c", title="Momentum thickness (dot: transition)", ylim=(0, None))
    for ax in axes[:2]:
        ax.legend(frameon=False)
        ax.grid(True)
    ax = axes[2]
    angles = list(np.arange(-4, 13, 1.))
    polars = points(exe, case, TRIPPED, angles)
    lift = np.array([p["far_field"]["lift"] for p in polars])
    induced = np.array([p["far_field"]["drag"] for p in polars])
    profile = np.array([np.nan if p["boundary_layer"]["profile_drag"] is None else p["boundary_layer"]["profile_drag"]
                        for p in polars])
    ax.plot(induced, lift, color=plotting.BLUE, label="Induced")
    ax.plot(profile, lift, color=plotting.ORANGE, label="Profile")
    ax.plot(induced+profile, lift, color=plotting.INK, label="Total")
    ax.set(xlabel="Drag coefficient", ylabel="Lift coefficient", title="Drag polar, tripped at 0.05c", xlim=(0, None))
    ax.legend(frameon=False, loc="lower right")
    ax.grid(True)
    fig.tight_layout()
    plotting.save(fig, folder/"wing-profile-drag.png")

    # Section drag against measurements.
    fig, ax = plt.subplots(figsize=(7, 4.4))
    ax.plot(lifts, [np.nan if d is None else d for d in curve], color=plotting.BLUE, label="One strip's section")
    for grit, marker, color in zip(dict.fromkeys(r[0] for r in rows), "os^", plotting.SERIES[1:]):
        mine = [r for r in rows if r[0] == grit]
        ax.plot([r[1] for r in mine], [r[2] for r in mine], marker, color=color, ms=6, mec="white", label=f"Ladson, {grit}")
    ax.set(xlabel="Section lift coefficient", ylabel="Section profile drag coefficient", ylim=(0, None),
           title="NACA 0012, 6 million, tripped at 0.05c")
    ax.legend(frameon=False, loc="lower right")
    ax.grid(True)
    fig.tight_layout()
    plotting.save(fig, folder/"strip-section-drag.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wing", type=Path, help="aero-wing")
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("--plot", type=Path, help="folder for the figures")
    args = parser.parse_args()
    exe, verify = args.wing.resolve(), args.verify.resolve()
    sections(exe, verify)
    known(exe)
    failure(exe)
    first_failure(exe)
    pointed_tip(exe)
    convergence(exe)
    mean_line_break(exe)
    rows, lifts, curve = ladson(exe)
    for grit, cl, measured, drag in rows:
        print(f"{grit:>9}: lift {cl:+.4f}, measured drag {measured:.5f}, "
              f"section {'failed' if drag is None else f'{drag:.5f}'}")
    if args.plot:
        plot(exe, args.plot, rows, lifts, curve)


if __name__ == "__main__":
    main()
