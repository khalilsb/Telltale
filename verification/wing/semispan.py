"""The vortex-lattice wing against the NACA 0012 semispan wing of NASA TM-110148 (#42).

The data, the held-back runs, the metric, the tolerance and every setting used here are in
experiment/README.md, committed before any measured load was computed. The development set
may be run as often as needed; the held-back set is run once, with --held-back.

    python semispan.py aero-wing [--held-back] [--csv table.csv] [--plot fig.png] [--chordwise fig.png] [--walls fig.png]
    python semispan.py aero-wing --coupled | --thick [--csv table.csv] [--plot fig.png]

With --coupled the strips' boundary layers displace the flow (#75). The scored held-back runs are then compared
with and without that. With --thick the section's thickness acts on the lift as well (#78). The runs had been seen
before, so neither is a blind test; see coupled-limits.md and thickness-limits.md.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow.checks import check
from aeroflow.panel import Panels
from aeroflow.parallel import workers
from aeroflow.tunnel import Tunnel, upwash

DATA = Path(__file__).resolve().parent/"experiment"
CHORD = 39.37                                     # in; every length below is in chords
SEMISPAN = 116.01/CHORD
TUNNEL = Tunnel(14.5*12/CHORD, 21.75*12/CHORD)
STRIPS, CHORDWISE = 80, 8
DEVELOPMENT = ("on", 30)                          # suction, psf; from -4 to 4 degrees
SCORED = ("on", 60)
ATTACHED = 8                                      # degrees; above it, published but not scored
OUTERMOST = .96                                   # stations beyond it have no limit
MACH = {q: math.sqrt(2*q/.002377)/1116.5 for q in (15, 30, 60)}      # sea-level density and sound speed
MEDIAN_LIMIT, MAX_LIMIT, BENDING_LIMIT = .05, .10, .07
# Limits the one held-back run (of c05318b) did not meet, with their values; a change of
# more than KNOWN_DRIFT, or a change in which limits are unmet, fails the test.
KNOWN_UNMET = {
    "semispan wing, held back, 60 psf, suction on, 4 to 8 degrees: median |error| in section load": .0600214,
    "semispan wing, held back, 60 psf, suction on, 4 to 8 degrees: largest |error| in section load": .154798,
    "semispan wing, held back, 60 psf, suction on, -4 degrees: error in root bending": .0824399,
}
KNOWN_DRIFT = .002


# ---------------------------------------------------------------- measurements

def measurements():
    """{(suction, q, alpha): {eta: {"upper": [(x, cp)], "lower": [...]}}}, the shared taps on both."""
    runs = defaultdict(lambda: defaultdict(dict))
    with open(DATA/"tm110148_cruise.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            taps = [(float(k), float(v)) for k, v in r.items() if k[0].isdigit() and v]
            runs[r["suction"], int(r["q_psf"]), int(r["alpha"])][float(r["eta"])][r["surface"]] = taps
    for stations in runs.values():
        for s in stations.values():
            shared = [t for t in s["lower"] if t[0] in (0., 1.)]
            s["upper"] = sorted(s["upper"]+shared)
    return runs


def section_load(station):
    """Integral over x/c of lower minus upper Cp, trapezoid rule over each surface's own taps."""
    side = {k: np.trapezoid([cp for _, cp in v], [x for x, _ in v]) for k, v in station.items()}
    return side["lower"]-side["upper"]


def span_integral(eta, load, moment):
    """Integral over the semispan of load (or load*eta): a shape-preserving cubic through the
    stations, constant inboard of the first and zero at the tip."""
    f = PchipInterpolator(np.r_[0., eta, 1.], np.r_[load[0], load, 0.])
    x = np.linspace(0, 1, 4001)
    return np.trapezoid(f(x)*(x if moment else 1), x)


def root_bending(eta, load):
    return span_integral(eta, load, True)/4


# ---------------------------------------------------------------- the lattice

def solve(exe, alpha, *, walls=True, mach=0., strips=STRIPS, chordwise=CHORDWISE, layer=None, thickness=None, twist=None):
    """Section load against eta, and the panels' pressure jump, for the wing at alpha.

    The walls' upwash is added as a twist and iterated, from `twist` if given. Mach number enters by the
    Prandtl-Glauert transformation: spans, tunnel and angles shrink by beta, and the
    pressures of that flow are divided by beta^2."""
    beta = math.sqrt(1-mach**2)
    semi = beta*SEMISPAN
    tunnel = Tunnel(beta*TUNNEL.height, beta*TUNNEL.width)
    y = semi*np.sin(np.linspace(0, math.pi/2, 33))
    edges = -semi*np.cos(math.pi*np.arange(strips+1)/strips)
    stations = semi*np.linspace(0, 1, 17)
    twist = np.zeros(17) if twist is None else twist
    for _ in range(30):
        local = PchipInterpolator(stations, twist)(y)
        case = {"sections": [{"y": float(a), "chord": 1, "twist": float(b)} for a, b in zip(y, local)],
                "lattice": {"chordwise": chordwise, "spanwise": strips}, "alpha": [beta*alpha], "panels": True}
        if layer:
            case["boundary_layer"] = layer
        if thickness:
            case["thickness"] = thickness
        point = wing.run(exe, case)["points"][0]
        if not walls:
            break
        g = [s["circulation"] for s in point["strips"]]
        new = np.degrees(upwash(TUNNEL if beta == 1 else tunnel, edges, g,
                                np.column_stack([np.full(17, .75), stations])))
        change = np.abs(new-twist).max()
        twist = new
        if change < (1e-5 if layer else 1e-6):      # degrees; coupled strips stand still to 1e-4
            break
    else:
        raise RuntimeError("the wall upwash did not converge")
    if thickness and not point["thickness"]["converged"] or layer and not point["boundary_layer"]["coupling"]["converged"]:
        raise RuntimeError(f"the strips did not converge at {alpha:g} degrees")
    jump = np.array([p["pressure_jump"] for p in point["panels"]]).reshape(chordwise, strips)/beta**2
    at = np.array([s["y"] for s in point["strips"]])/semi
    right = at > 0
    at, jump = at[right], jump[:, right]

    def across(values):                     # symmetric about the root
        return PchipInterpolator(np.r_[-at[0], at], np.r_[values[0], values])
    return across(jump.mean(axis=0)), [across(row) for row in jump], twist/beta


class Model:
    """The lattice at each angle, with the variants the protocol publishes."""

    def __init__(self, exe):
        self.exe, self.cache, self.failed = exe, {}, {}

    def load(self, alpha, eta, walls=True, mach=0.):
        if alpha == 0:
            return np.zeros(len(eta))        # flat wing
        key = alpha, walls, mach
        if key in self.failed:              # a prefetched solve fails where it was asked for
            raise self.failed.pop(key)
        if key not in self.cache:
            self.cache[key] = solve(self.exe, alpha, walls=walls, mach=mach)
        return self.cache[key][0](eta)

    def prefetch(self, keys):
        """Solve these (alpha, walls, mach) at once, in a pool; load still solves any other."""
        keys = [k for k in dict.fromkeys(keys) if k[0] != 0 and k not in self.cache]

        def attempt(key):
            try:
                return solve(self.exe, key[0], walls=key[1], mach=key[2]), None
            except Exception as error:      # noqa: BLE001 - raised again by load
                return None, error
        with ThreadPoolExecutor(workers(len(keys))) as pool:
            for key, (found, error) in zip(keys, pool.map(attempt, keys)):
                if error is None:
                    self.cache[key] = found
                else:
                    self.failed[key] = error


# ---------------------------------------------------------------- the tap rule

def naca0012(x):
    """Half thickness of Table 1's section: the NACA 0012 with a closed trailing edge."""
    return .6*(.2969*np.sqrt(x)-.126*x-.3516*x**2+.2843*x**3-.1036*x**4)


def tap_rule_error(runs, alpha=4.):
    """Relative error of the tap rule on an exact section pressure, by station."""
    n = 400
    x = .5*(1+np.cos(np.linspace(0, math.pi, n+1)))      # trailing edge to nose
    upper = np.column_stack([x, naca0012(x)])
    points = np.vstack([upper, np.column_stack([x[::-1], -naca0012(x[::-1])])[1:-1]])
    cp, _ = Panels(points).cp(alpha)                     # trailing edge, upper side, nose, lower side, trailing edge
    top, bottom = cp[:n+1][::-1], cp[n:]
    xs = x[::-1]
    exact = np.trapezoid(bottom-top, xs)
    out = {}
    for eta, station in next(iter(runs.values())).items():
        sampled = {side: [(t, float(np.interp(t, xs, cp))) for t, _ in station[side]]
                   for side, cp in (("upper", top), ("lower", bottom))}
        out[eta] = section_load(sampled)/exact-1
    return out


# ---------------------------------------------------------------- comparison

def chosen(runs, held_back):
    """The runs of a set that have a 0 degree run to subtract; 0 degrees itself is not compared."""
    keys = []
    for suction, q, alpha in sorted(runs):
        development = (suction, q) == DEVELOPMENT and abs(alpha) <= 4
        if alpha != 0 and development != held_back:
            keys.append((suction, q, alpha))
    return keys


def wanted(runs, held_back):
    """The lattice solves that compare, slopes, sensitivity and main will ask the model for."""
    keys = []
    for suction, q, alpha in chosen(runs, held_back):
        keys += [(alpha, True, 0.), (alpha, False, 0.), (alpha, True, MACH[q])]
    for suction, q in sorted({k[:2] for k in runs}):
        if ((suction, q) == DEVELOPMENT) != held_back:
            limit = ATTACHED if held_back else 4
            keys += [(a, walls, 0.) for s, p, a in sorted(runs) if (s, p) == (suction, q) and abs(a) <= limit
                     for walls in (True, False)]
    keys += [(a, True, 0.) for a in (-4, 4, 6, 8)] if held_back else [(4, True, 0.)]
    return keys


def compare(model, runs, held_back):
    rows, wings = [], []
    for suction, q, alpha in chosen(runs, held_back):
        run, zero = runs[suction, q, alpha], runs[suction, q, 0]
        eta = np.array(sorted(run))
        offset = np.array([section_load(zero[e]) for e in eta])
        measured = np.array([section_load(run[e]) for e in eta])-offset
        loads = {"walls": model.load(alpha, eta), "free_air": model.load(alpha, eta, walls=False),
                 "compressible": model.load(alpha, eta, mach=MACH[q])}
        scored = held_back and (suction, q) == SCORED and abs(alpha) <= ATTACHED and alpha != -2 and alpha != 2
        for i, e in enumerate(eta):
            rows.append(dict(suction=suction, q_psf=q, alpha=alpha, eta=e, cn_at_zero=offset[i],
                             measured=measured[i], **{k: v[i] for k, v in loads.items()},
                             error=loads["walls"][i]/measured[i]-1, scored=scored and e < OUTERMOST))
        bending = root_bending(eta, measured)
        wings.append(dict(suction=suction, q_psf=q, alpha=alpha, scored=scored, bending=bending,
                          normal=span_integral(eta, measured, False),
                          **{k: root_bending(eta, v)/bending-1 for k, v in loads.items()}))
    return rows, wings


def slopes(model, runs, held_back):
    """Diagnostics added after the first development run, published without a limit: the
    least-squares slope of section load over every attached angle of a run set, which does
    not lean on the one run at 0 degrees, lattice / measured - 1, by station."""
    out = {}
    for suction, q in sorted({k[:2] for k in runs}):
        if ((suction, q) == DEVELOPMENT) == held_back:
            continue
        limit = ATTACHED if held_back else 4
        angles = [a for s, p, a in sorted(runs) if (s, p) == (suction, q) and abs(a) <= limit]
        eta = np.array(sorted(runs[suction, q, 0]))
        measured = np.array([[section_load(runs[suction, q, a][e]) for e in eta] for a in angles])
        lattice = np.array([model.load(a, eta) for a in angles])
        free = np.array([model.load(a, eta, walls=False) for a in angles])
        fit = [np.polyfit(angles, v, 1)[0] for v in (measured, lattice, free)]
        out[suction, q] = eta, fit[1]/fit[0]-1, fit[2]/fit[0]-1
    return out


def without_tap(runs, key, eta, x):
    """Measured load from zero at one station with one tap left out of both runs."""
    def load(station):
        return section_load({side: [t for t in v if t[0] != x] for side, v in station.items()})
    return load(runs[key][eta])-load(runs[(*key[:2], 0)][eta])


def sensitivity(model, runs, rows):
    """Diagnostics added after the held-back run, without limits: the scored points with the
    variants, with the zero load taken from a line fit instead of the 0 degree run, and the
    pressures at 0 degrees at each speed against those at 60 psf."""
    label = "semispan wing, held back, 60 psf, suction on, 4 to 8 degrees"
    scored = [r for r in rows if r["scored"]]
    for key, name in (("free_air", "without tunnel walls"), ("compressible", "with Prandtl-Glauert")):
        error = np.array([r[key]/r["measured"]-1 for r in scored])
        check(f"{label}, {name}: median |error| in section load", np.median(np.abs(error)))
        check(f"{label}, {name}: largest |error| in section load", np.abs(error).max())
    eta = np.array(sorted(runs[(*SCORED, 0)]))
    inner = eta < OUTERMOST
    angles = [a for s, q, a in sorted(runs) if (s, q) == SCORED and abs(a) <= ATTACHED]
    load = {a: np.array([section_load(runs[(*SCORED, a)][e]) for e in eta]) for a in angles}
    for name, used in (("a line fit", angles), ("a line fit without the 0 degree run", [a for a in angles if a])):
        zero = np.polyfit(used, np.array([load[a] for a in used]), 1)[1]
        error, bending = [], {}
        for a in (-4, 4, 6, 8):
            lattice = model.load(a, eta)
            error.append((lattice/(load[a]-zero)-1)[inner])
            bending[a] = root_bending(eta, lattice)/root_bending(eta, load[a]-zero)-1
        check(f"{label}, zero load from {name}: median |error| in section load", np.median(np.abs(error)))
        check(f"{label}, zero load from {name}: largest |error| in section load", np.abs(error).max())
        for a, v in bending.items():
            check(f"semispan wing, held back, 60 psf, suction on, {a} degrees, zero load from {name}: error in root bending", v)

    def pressures(suction, q, alpha):
        return {(e, side, x): cp for e, s in runs[suction, q, alpha].items() if e < OUTERMOST
                for side in ("upper", "lower") for x, cp in s[side]}
    for alpha in (0, 4):
        for suction in ("on", "off"):
            best = pressures(suction, 60, alpha)
            mine = pressures(suction, 15, alpha)
            common = [k for k in mine if k in best]
            scale = np.polyfit([best[k] for k in common], [mine[k] for k in common], 1)[0]
            check(f"semispan wing, suction {suction}, {alpha} degrees: slope of Cp at 15 psf against Cp at 60 psf", scale)


def summary(rows, wings, held_back):
    label = "semispan wing, held back" if held_back else "semispan wing, development"
    failures = []

    def record(name, value, **limits):
        known = name in KNOWN_UNMET
        try:
            check(name, value, known_unmet=known, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known:
            if abs(value) < limits["below"]:
                failures.append(f"{name}: now met ({value:.6g}); take it out of KNOWN_UNMET")
            elif abs(value-KNOWN_UNMET[name]) > KNOWN_DRIFT:
                failures.append(f"{name}: {value:.6g} moved from the held-back run's {KNOWN_UNMET[name]:.6g}")

    groups = defaultdict(list)
    for r in rows:
        if r["eta"] < OUTERMOST and 4 <= abs(r["alpha"]) <= ATTACHED:
            groups[r["suction"], r["q_psf"]].append(r)
    for (suction, q), mine in sorted(groups.items()):
        error = np.array([r["error"] for r in mine])
        judged = held_back and (suction, q) == SCORED
        where = f"{label}, {q} psf, suction {suction}, 4 to {ATTACHED if held_back else 4} degrees"
        record(f"{where}: median |error| in section load", np.median(np.abs(error)),
               **(dict(below=MEDIAN_LIMIT) if judged else {}))
        record(f"{where}: largest |error| in section load", np.abs(error).max(),
               **(dict(below=MAX_LIMIT) if judged else {}))
        record(f"{where}: mean error in section load", error.mean())
    for w in wings:
        if 4 <= abs(w["alpha"]):
            record(f"{label}, {w['q_psf']} psf, suction {w['suction']}, {w['alpha']} degrees: error in root bending",
                   w["walls"], **(dict(below=BENDING_LIMIT) if w["scored"] else {}))
    if failures:
        raise AssertionError("\n".join(failures))


# ---------------------------------------------------------------- coupled strips

# Reynolds number on the chord at 60 psf, from the report's body text; its trip; the rest as in two dimensions.
COUPLED = dict(section_thickness=.12, reynolds=4.71e6, trip_x_over_c=.05, transition_length_over_c=.01,
               coupling="displacement")
# The limit the first run, of d78279d, did not meet: at 8 degrees and 95% of the semispan.
COUPLED_UNMET = {"4 to 8 degrees: largest |error| in section load": .131590}
THICK_UNMET = {
    "-4 degrees: error in root bending": .0985574,
    "4 to 8 degrees: median |error| in section load": .0736456,
    "4 to 8 degrees: largest |error| in section load": .174228,
}


def coupled(exe, runs, args):
    kind, thickness, unmet = ("thick, coupled", COUPLED["section_thickness"], THICK_UNMET) if args.thick else ("coupled", None, COUPLED_UNMET)
    rows, label, failures = [], f"semispan wing, {kind} strips, 60 psf, suction on", []

    def record(name, value, below):
        known = unmet.get(name)
        try:
            check(f"{label}, {name}", value, below=below, known_unmet=known is not None)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None and not (abs(value) >= below and abs(value-known) < KNOWN_DRIFT):
            failures.append(f"{name}: {value:.6g}, and {known:.6g} in the first run")

    def both(alpha):
        one_way, _, twist = solve(exe, alpha)
        return one_way, solve(exe, alpha, layer=COUPLED, thickness=thickness, twist=twist)[0]
    angles = (4, 6, 8)
    with ThreadPoolExecutor(len(angles)) as pool:
        found = dict(zip(angles, pool.map(both, angles)))
    for alpha in (-4, 4, 6, 8):
        run, zero = runs[(*SCORED, alpha)], runs[(*SCORED, 0)]
        eta = np.array(sorted(run))
        measured = np.array([section_load(run[e])-section_load(zero[e]) for e in eta])
        # The wing is symmetric: at -4 degrees it carries the load of 4 degrees the other way.
        plain, with_layers = (math.copysign(1, alpha)*load(eta) for load in found[abs(alpha)])
        for name, load in (("one-way", plain), (kind, with_layers)):
            error = load/measured-1
            rows += [dict(alpha=alpha, eta=e, strips=name, measured=m, load=v, error=d)
                     for e, m, v, d in zip(eta, measured, load, error)]
            if name == kind:
                record(f"{alpha} degrees: error in root bending", root_bending(eta, load)/root_bending(eta, measured)-1, BENDING_LIMIT)
        print(alpha, "one-way", np.round(100*(plain/measured-1), 1), kind, np.round(100*(with_layers/measured-1), 1), flush=True)
    error = np.array([r["error"] for r in rows if r["strips"] == kind and r["eta"] < OUTERMOST])
    record("4 to 8 degrees: median |error| in section load", np.median(np.abs(error)), MEDIAN_LIMIT)
    record("4 to 8 degrees: largest |error| in section load", np.abs(error).max(), MAX_LIMIT)
    check(f"{label}, 4 to 8 degrees: mean error in section load", error.mean())
    if args.csv:
        write(args.csv, rows)
    if args.plot:
        plot_coupled(rows, args.plot, kind)
    if failures:
        raise AssertionError("\n".join(failures))


def plot_coupled(rows, path, kind):
    plt = plotting.pyplot()
    fig, (load, miss) = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    styles = {"one-way": (plotting.ORANGE, "--"), kind: (plotting.BLUE, "-")}
    for alpha in (4, 6, 8):
        some = [r for r in rows if r["alpha"] == alpha]
        tap = [r for r in some if r["strips"] == kind]
        load.plot([r["eta"] for r in tap], [r["measured"] for r in tap], "o", color=plotting.INK, ms=5, label="Measured" if alpha == 4 else None)
        for name, (color, dash) in styles.items():
            mine = [r for r in some if r["strips"] == name]
            load.plot([r["eta"] for r in mine], [r["load"] for r in mine], dash, color=color, lw=1.4,
                      label=f"Strips, {name}" if alpha == 4 else None)
        load.text(.03, tap[0]["measured"]+.015, f"{alpha}°", fontsize=9)
    load.set(xlabel="Distance from the root / semispan", ylabel="Section load, from zero incidence", ylim=(0, None),
             title="NACA 0012 semispan wing, 60 psf")
    load.legend(frameon=False, fontsize=8, loc="lower left")
    for name, (color, _) in styles.items():
        mine = [r for r in rows if r["strips"] == name and r["eta"] < OUTERMOST]
        miss.plot([r["eta"] for r in mine], [100*r["error"] for r in mine], "o", ms=5, color=color, label=f"Strips, {name}")
    miss.axhspan(-100*MAX_LIMIT, 100*MAX_LIMIT, color=plotting.MUTED, alpha=.12, lw=0)
    miss.axhline(0, color=plotting.MUTED, lw=1)
    miss.set(xlabel="Distance from the root / semispan", ylabel="Section load, model / measured − 1 (%)",
             title="Error at −4°, 4°, 6° and 8°; band: the limit of 10%")
    miss.legend(frameon=False, fontsize=8, loc="lower left")
    for ax in (load, miss):
        ax.grid(True)
    plotting.save(fig, path)


# ---------------------------------------------------------------- output

def write(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(rows[0].keys())
        for r in rows:
            out.writerow([f"{v:.5f}" if isinstance(v, float) and k != "eta" else f"{v:.3f}" if k == "eta" else v
                          for k, v in r.items()])


def plot_span(path, model, rows, held_back):
    plt = plotting.pyplot()
    alphas = (4, 8) if held_back else (2, 4)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), width_ratios=(1.25, 1))
    ax = axes[0]
    fine = np.linspace(0, .999, 300)
    for k, alpha in enumerate(alphas):
        ax.plot(fine, model.load(alpha, fine), color=plotting.BLUE, label="Lattice with tunnel walls" if not k else None)
        ax.plot(fine, model.load(alpha, fine, walls=False), color=plotting.BLUE, lw=1, ls="--",
                label="Lattice in free air" if not k else None)
        ax.annotate(f"{alpha}°", (.02, model.load(alpha, np.array([.02]))[0]), xytext=(0, 5),
                    textcoords="offset points", fontsize=9)
    sets = sorted({(r["suction"], r["q_psf"]) for r in rows}, key=lambda s: (s[1], s[0]))
    markers = {15: "o", 30: "s", 60: "D"}
    for suction, q in sets:
        mine = [r for r in rows if (r["suction"], r["q_psf"]) == (suction, q) and r["alpha"] in alphas]
        ax.plot([r["eta"] for r in mine], [r["measured"] for r in mine], markers[q], ms=5, mew=1.1,
                color=plotting.ORANGE, mfc=plotting.ORANGE if suction == "on" else "none",
                label=f"{q} psf, suction {suction}")
    ax.set(xlabel="Station 2y / b", ylabel="Section load, less its value at 0°", title="Section load along the span",
           xlim=(0, 1), ylim=(0, None))
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.grid(True)
    ax = axes[1]
    ax.axhline(0, color=plotting.MUTED, lw=1)
    suction, q = SCORED if held_back else DEVELOPMENT
    ax.axhspan(-100*MAX_LIMIT, 100*MAX_LIMIT, color=plotting.MUTED, alpha=.12, lw=0)
    angles = [a for a in (-4, 4, 6, 8) if any(r["alpha"] == a and r["q_psf"] == q and r["suction"] == suction for r in rows)]
    for alpha, color, marker in zip(angles, plotting.SERIES, "osD^"):
        mine = [r for r in rows if (r["suction"], r["q_psf"], r["alpha"]) == (suction, q, alpha)]
        ax.plot([r["eta"] for r in mine], [100*r["error"] for r in mine], color=color, marker=marker, ms=5, lw=1.2,
                label=f"{alpha}°")
    ax.set(xlabel="Station 2y / b", ylabel="Lattice / measured − 1, %", xlim=(0, 1),
           title=f"Error at {q} psf, suction {suction}" + ("; band: the 10% limit" if held_back else ""))
    ax.legend(frameon=False, fontsize=9)
    ax.grid(True)
    fig.tight_layout()
    plotting.save(fig, path)


def plot_chord(path, exe, runs, held_back):
    """Pressure jump along the chord at four stations."""
    plt = plotting.pyplot()
    suction, q = SCORED if held_back else DEVELOPMENT
    alpha = 4
    run, zero = runs[suction, q, alpha], runs[suction, q, 0]
    _, jump, _ = solve(exe, alpha, chordwise=24)
    x = (np.arange(24)+.5)/24
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.8), sharey=True)
    for ax, eta in zip(axes, (.185, .601, .894, .988)):
        both = [t for t, _ in run[eta]["lower"] if t in {u for u, _ in run[eta]["upper"]}]
        cp = {k: {s: dict(r[eta][s]) for s in ("upper", "lower")} for k, r in (("run", run), ("zero", zero))}
        dots = [(cp["run"]["lower"][t]-cp["run"]["upper"][t])-(cp["zero"]["lower"][t]-cp["zero"]["upper"][t]) for t in both]
        ax.plot(both, dots, "o", color=plotting.ORANGE, ms=4, label="Measured")
        ax.plot(x, [f(eta) for f in jump], color=plotting.BLUE, label="Lattice with tunnel walls")
        ax.set(title=f"2y / b = {eta}", xlabel="x / c", xlim=(0, 1), ylim=(-.1, 2))
        ax.grid(True)
    axes[0].set_ylabel("Pressure jump, less its value at 0°")
    axes[0].legend(frameon=False, fontsize=9)
    fig.suptitle(f"Pressure jump along the chord at {alpha}°, {q} psf, suction {suction}", y=1.0)
    fig.tight_layout()
    plotting.save(fig, path)


def plot_walls(path, exe):
    """The images that stand for the tunnel walls, and the incidence they add."""
    from matplotlib.patches import Rectangle
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), width_ratios=(1.1, 1))
    ax = axes[0]
    height, width = TUNNEL.height, TUNNEL.width
    for n in (-1, 0, 1):
        for m in (-1, 0, 1):
            y, z, up = 2*n*height, m*width, m % 2 == 0
            color = plotting.INK if (n, m) == (0, 0) else plotting.BLUE if up else plotting.ORANGE
            ax.plot([z, z], [y-SEMISPAN, y+SEMISPAN], color=color, lw=3)
            ax.annotate("", (z+(1.3 if up else -1.3), y), (z, y),
                        arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.4})
    ax.add_patch(Rectangle((-width/2, 0), width, height, fc=plotting.MUTED, alpha=.18, lw=0))
    ax.add_patch(Rectangle((-width/2, 0), width, height, fill=False, ec=plotting.INK, lw=1.2))
    ax.set(xlabel="Along the lift, z / c", ylabel="Along the span, y / c", xlim=(-1.6*width, 1.6*width),
           ylim=(-2*height-SEMISPAN-.6, 2*height+SEMISPAN+.6),
           title="The tunnel (shaded), the wing, and its nearest images")
    ax.set_aspect("equal")
    ax = axes[1]
    eta = np.linspace(0, 1, 17)
    for alpha, color in zip((2, 4, 8), plotting.SERIES):
        _, _, twist = solve(exe, alpha)
        ax.plot(eta, twist, color=color, label=f"{alpha}°")
    ax.set(xlabel="Station 2y / b", ylabel="Added incidence, degrees", xlim=(0, 1), ylim=(0, None),
           title="Incidence the walls add to the test wing")
    ax.legend(frameon=False, title="Incidence", loc="center", bbox_to_anchor=(.85, .64))
    ax.grid(True)
    fig.text(.02, .01, "Arrows: direction of the lift. The floor and ceiling copy it; the side walls reverse it.",
             fontsize=8, color=plotting.MUTED)
    fig.tight_layout(rect=(0, .03, 1, 1))
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("executable", type=Path, help="aero-wing")
    parser.add_argument("--held-back", action="store_true", help="run the held-back set (once, when frozen)")
    parser.add_argument("--coupled", action="store_true", help="the scored runs with strips whose layers displace the flow")
    parser.add_argument("--thick", action="store_true", help="the same, with the section's thickness in the lift")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--chordwise", type=Path)
    parser.add_argument("--walls", type=Path)
    args = parser.parse_args()
    exe = args.executable.resolve()
    if args.coupled or args.thick:
        return coupled(exe, measurements(), args)
    runs, model = measurements(), Model(exe)
    model.prefetch(wanted(runs, args.held_back))
    rule = tap_rule_error(runs)
    worst = max(rule, key=lambda e: abs(rule[e]))
    check("tap rule on an exact NACA 0012 pressure at 4 degrees: largest error over the stations", rule[worst])
    rows, wings = compare(model, runs, args.held_back)
    for w in wings:
        mine = [r for r in rows if all(r[k] == w[k] for k in ("suction", "q_psf", "alpha"))]
        print(f"{w['q_psf']} psf, suction {w['suction']:3}, {w['alpha']:3}°: error %",
              " ".join(f"{100*r['error']:6.1f}" for r in mine),
              f"| bending {100*w['walls']:5.1f} (free air {100*w['free_air']:5.1f}, compressible {100*w['compressible']:5.1f})")
    if args.csv:
        write(args.csv, rows)
    if args.plot:
        plot_span(args.plot, model, rows, args.held_back)
    if args.chordwise:
        plot_chord(args.chordwise, exe, runs, args.held_back)
    if args.walls:
        plot_walls(args.walls, exe)
    if not args.held_back:
        eta = np.array(sorted(next(iter(runs.values()))))
        fine = np.linspace(0, 1-1e-9, 4001)
        load = model.load(4, fine)
        exact = np.trapezoid(load*fine, fine)/4
        check("root bending from the ten stations / from the whole span, lattice at 4 degrees, - 1",
              root_bending(eta, model.load(4, eta))/exact-1)
    label = "semispan wing, held back" if args.held_back else "semispan wing, development"
    for (suction, q), (eta, walls, free) in slopes(model, runs, args.held_back).items():
        print(f"{q} psf, suction {suction:3}: slope error %", " ".join(f"{100*v:6.1f}" for v in walls))
        inner = eta < OUTERMOST
        check(f"{label}, {q} psf, suction {suction}: mean error in the slope of section load", walls[inner].mean())
        check(f"{label}, {q} psf, suction {suction}: the same without tunnel walls", free[inner].mean())
        check(f"{label}, {q} psf, suction {suction}: the same without tunnel walls, highest station", free[inner].max())
        check(f"{label}, {q} psf, suction {suction}: the same without tunnel walls, lowest station", free[inner].min())
    key = (*(SCORED if args.held_back else DEVELOPMENT), 4)
    row = next(r for r in rows if (r["suction"], r["q_psf"], r["alpha"], r["eta"]) == (*key, .894))
    check(f"{label}, station 0.894 at 4 degrees, without the faulty tap x/c = 0.6716: error in section load",
          row["walls"]/without_tap(runs, key, .894, .6716)-1)
    if args.held_back:
        sensitivity(model, runs, rows)
    summary(rows, wings, args.held_back)


if __name__ == "__main__":
    main()
