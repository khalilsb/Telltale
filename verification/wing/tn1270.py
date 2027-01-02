"""The vortex-lattice wing against the seven tapered NACA 44-series wings of NACA TN 1270 (#99).

The data, every setting and the limits are in tn1270-limits.md, committed before aero-wing was run on any of the seven
planforms. Three models are run: the thin lattice and the lattice with thickness, on all seven wings and with the Mach
number of the test, and thickness with coupled layers and a trip on the two wings whose roots are thin enough for the
layers to couple on nearly all of the area. Only the last is compared with a limit on the measured slope, as a bracket
between the rough and the smooth wing.

Added after the review, without limits: the number of passes of the coupling, which an incidence that counts must now
keep below the program's ceiling, and the same wings with the tip drawn as Fig. 1 has it, tangent to both edges.

Added with issue #100: two more wings, whose roots of 18.4% and 20% the coupled section's gentle start can find. Their
limits were committed before their coupled slope was run.

    python tn1270.py aero-wing [--csv table.csv] [--plot fig.png]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow.checks import check
from aeroflow.parallel import workers

DATA = Path(__file__).resolve().parent/"experiment"
SEMISPAN = 7.5                                         # ft; every length is in feet
TIP = .05                                              # the parabolic tip's share of the semispan
TANGENT = .4                                           # where the tip touches the construction tip chord, Fig. 1
STRIPS, CHORDWISE = 80, 8
ALPHAS = (-4., -3., -2., -1.)                          # degrees, of the root chord
CAMBER = {"maximum": .04, "position": .4}
TIP_THICKNESS = .12
LAYERS = dict(trip_x_over_c=.08, transition_length_over_c=.01, coupling="displacement")
COUPLED = ("2.5-8-44,16", "3.5-8-44,14.7")             # roots of 16% or thinner
# Added with issue #100, whose gentle start couples them: scored by the same rule, on the frozen settings only.
ADDED = ("2.5-10-44,20", "3.5-10-44,18.4")
PAIR = ("2.5-8-44,24", "2.5-12-44,24")                 # one root thickness, aspect ratios 8 and 12
SECTION_PAIR = ("2.5-8-44,16", "2.5-8-44,24")          # one planform, roots of 16% and 24%
AREA_LIMIT, MAC_LIMIT, COUNT_LIMIT, BRACKET_LIMIT, RATIO_LIMIT = .002, .01, 3, .02, .03
COUPLED_AREA = .995
PARTLY_COUPLED_PASSES = 10                             # issue #103: coupled-start-limits.md, the cost of a strip that fails
MAX_PASSES = 40                                        # CoupledWing::max_passes: the loop stops there, settled or not
# Limits that are not met: the coupled slope lies above the smooth wing's. A change of more than KNOWN_DRIFT, or a change in
# which limits are unmet, fails the test. The values are those since transition ahead of the trip no longer feels its own
# switch (switch-limits.md). They were 0.0290812 and 0.0393222 in the first run (of 4d10e6d), and 0.0250539 and 0.0410244
# in that of the two added wings (the program of 1635af6, the limits of 7981984).
KNOWN_UNMET = {
    "2.5-8-44,16, coupled with a trip: slope outside the bracket from the rough 0.0774 to the smooth 0.082, over the smooth": .0322307,
    "3.5-8-44,14.7, coupled with a trip: slope outside the bracket from the rough 0.0785 to the smooth 0.0812, over the smooth": .0420868,
    "2.5-10-44,20, coupled with a trip: slope outside the bracket from the rough 0.0796 to the smooth 0.086, over the smooth": .0267982,
    "3.5-10-44,18.4, coupled with a trip: slope outside the bracket from the rough 0.079 to the smooth 0.0852, over the smooth": .0428986,
}
KNOWN_DRIFT = .002


def numbers(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def measurements():
    """{wing: Table I}, and {(wing, surface): a row of Table II or III}, as numbers where there is one."""
    def value(v):
        try:
            return float(v)
        except ValueError:
            return v or None
    wings = {r["wing"]: {k: value(v) for k, v in r.items()} for r in numbers(DATA/"tn1270_wings.csv")}
    tables = {(r["wing"], r["surface"]): {k: value(v) for k, v in r.items()} for r in numbers(DATA/"tn1270_characteristics.csv")}
    return wings, tables


# ---------------------------------------------------------------- the planform

def taper_chord(w, eta):
    """Chord of the straight taper over the root chord."""
    return 1-(1-1/w["taper_ratio"])*eta


def factor(eta, tip="vertex"):
    """Share of the taper's chord that the parabolic tip leaves. `vertex` is the frozen planform: a parabola with its
    vertex at the tip, which meets the straight edges at an angle. `tangent` is the tip as Fig. 1 draws it, found by the
    review: each edge turns along a parabola that leaves it tangentially and touches the tip chord tangentially."""
    u = np.sqrt(np.clip(1-eta, 0, None)/TIP)
    return np.where(eta <= 1-TIP, 1., u if tip == "vertex" else 1-(1-u)**2)


def root_chord(w, tip="vertex"):
    """The root chord for which the planform has the area of Table I."""
    k = 1-1/w["taper_ratio"]
    if tip == "vertex":
        inner = (1-TIP)-k*(1-TIP)**2/2
        end = TIP*((1-k)*2/3+k*TIP*2/5)                # the integral of (1 - k (1 - TIP u)) sqrt(u) TIP du from 0 to 1
        return w["area_sqft"]/(2*SEMISPAN*(inner+end))
    eta = np.r_[np.linspace(0, 1-TIP, 2001), 1-TIP*np.linspace(1, 0, 200001)[1:]**2]
    return w["area_sqft"]/(2*SEMISPAN*np.trapezoid(taper_chord(w, eta)*factor(eta, tip), eta))


def mean_aerodynamic_chord(w, tip="vertex"):
    eta = np.r_[np.linspace(0, 1-TIP, 2001), 1-TIP*np.linspace(1, 0, 200001)[1:]**2]
    c = root_chord(w, tip)*taper_chord(w, eta)*factor(eta, tip)
    return 2*SEMISPAN*np.trapezoid(c*c, eta)/w["area_sqft"]


def stations(tip="vertex"):
    edge = np.array([.9, .8, .7, .6, .5, .4, .3, .2, .1])           # the chord factors of the stations in the tip
    u = edge if tip == "vertex" else 1-np.sqrt(1-edge)
    return np.r_[np.linspace(0, 1-TIP, 20), 1-TIP*np.square(u), 1.]


def sections(w, reading, thick, tip="vertex"):
    """The right half-wing. `reading` is how the washout and the thickness vary: along straight lines between the
    root and the construction tip, or linearly with the span."""
    cs = root_chord(w, tip)
    root_thickness = float(str(w["root_section"])[2:])/100
    out = []
    for eta in stations(tip):
        c = taper_chord(w, eta)
        f = max(float(factor(eta, tip)), TIP)          # 0.05 at the tip itself
        if reading == "straight":
            twist = w["washout_deg"]*eta/(w["taper_ratio"]*c)
            thickness = (root_thickness*(1-eta)+TIP_THICKNESS*eta/w["taper_ratio"])/c
        else:
            twist = w["washout_deg"]*eta
            thickness = root_thickness+(TIP_THICKNESS-root_thickness)*eta
        section = {"y": float(SEMISPAN*eta), "x_leading": float(cs*(.25-.25*c+TANGENT*c*(1-f))), "z": 0.,
                   "chord": float(cs*c*f), "twist": float(-twist)}
        if thick:
            section["thickness"] = float(thickness)
        out.append(section)
    return out


# ---------------------------------------------------------------- the runs

def solve(exe, w, *, reading="straight", thick=False, mach=0., layers=None, strips=STRIPS, chordwise=CHORDWISE, alphas=ALPHAS,
          tip="vertex"):
    """The result of aero-wing for one wing and one model."""
    case = {"sections": sections(w, reading, thick, tip), "camber": CAMBER, "lattice": {"chordwise": chordwise, "spanwise": strips},
            "alpha": list(alphas), "moment_reference": [.25*root_chord(w, tip), 0, 0]}
    if mach:
        case["mach"] = mach
    if layers:
        case["boundary_layer"] = layers
    return wing.run(exe, case)


def line(w, result, keep=None):
    """Slope per degree, angle of zero lift, and the pitching moment at zero lift and its slope with the lift, from
    the least-squares line through the points. Coefficients on the area and the mean aerodynamic chord of Table I."""
    geometry = result["geometry"]
    points = [p for i, p in enumerate(result["points"]) if keep is None or keep[i]]
    alpha = np.array([p["alpha"] for p in points])
    lift = np.array([p["far_field"]["lift"] for p in points])*geometry["area"]/w["area_sqft"]
    slope, intercept = np.polyfit(alpha, lift, 1)
    out = dict(slope=float(slope), alpha0=float(-intercept/slope), area=geometry["area"])
    if all(p["moment"] is not None for p in points):
        moment = np.array([p["moment"][1] for p in points])*geometry["area"]*geometry["mean_chord"]/(w["area_sqft"]*w["mac_ft"])
        out["cm_slope"], out["cm0"] = (float(v) for v in np.polyfit(lift, moment, 1))
    return out


def counts(point):
    """Whether an incidence counts: the thickness converged, nearly all of the area coupled, only strips of the
    rounded tip failed, and the coupling stopped before the program's ceiling on its passes. The program's own
    `converged` cannot be used: it is false as soon as one strip fails, and the last strips of the rounded tip do. The
    ceiling was added after the review: without it a loop that stopped unsettled would have counted."""
    layer = point["boundary_layer"]
    inside = [s for s in layer["strips"] if s["failure"] and abs(s["y"]) <= (1-TIP)*SEMISPAN]
    return bool(point["thickness"]["converged"] and layer["coupling"]["coupled_area_fraction"] >= COUPLED_AREA and not inside
                and layer["coupling"]["passes"] < MAX_PASSES)


def reynolds(w, table):
    """aero-wing takes the Reynolds number on the mean chord; the tables give it on the mean aerodynamic chord."""
    return 1e6*table["reynolds_millions"]*w["area_sqft"]/(2*SEMISPAN)/w["mac_ft"]


def run(exe):
    wings, tables = measurements()
    jobs = {}
    for name, w in wings.items():
        mach = tables[name, "smooth"]["mach_fig3"]
        jobs[name, "thin"] = lambda w=w, mach=mach: solve(exe, w, mach=mach)
        jobs[name, "thick"] = lambda w=w, mach=mach: solve(exe, w, thick=True, mach=mach)
        jobs[name, "thin, linear"] = lambda w=w, mach=mach: solve(exe, w, reading="linear", mach=mach)
        jobs[name, "thick, linear"] = lambda w=w, mach=mach: solve(exe, w, reading="linear", thick=True, mach=mach)
        jobs[name, "thin, fine"] = lambda w=w, mach=mach: solve(exe, w, mach=mach, strips=2*STRIPS, chordwise=2*CHORDWISE)
        jobs[name, "thin, tangent tip"] = lambda w=w, mach=mach: solve(exe, w, mach=mach, tip="tangent")
        layers = dict(LAYERS, reynolds=reynolds(w, tables[name, "rough"]))
        if name in COUPLED:
            rough = tables[name, "rough"]["mach_fig3"]
            jobs[name, "thick, Mach 0"] = lambda w=w: solve(exe, w, thick=True)
            jobs[name, "thick, rough Mach"] = lambda w=w, rough=rough: solve(exe, w, thick=True, mach=rough)
            jobs[name, "coupled"] = lambda w=w, layers=layers: solve(exe, w, thick=True, layers=layers)
            jobs[name, "coupled, linear"] = lambda w=w, layers=layers: solve(exe, w, reading="linear", thick=True, layers=layers)
            jobs[name, "coupled, tangent tip"] = lambda w=w, layers=layers: solve(exe, w, thick=True, layers=layers, tip="tangent")
        elif name in ADDED:
            rough = tables[name, "rough"]["mach_fig3"]
            jobs[name, "thick, Mach 0"] = lambda w=w: solve(exe, w, thick=True)
            jobs[name, "thick, rough Mach"] = lambda w=w, rough=rough: solve(exe, w, thick=True, mach=rough)
            jobs[name, "coupled"] = lambda w=w, layers=layers: solve(exe, w, thick=True, layers=layers)
        else:
            jobs[name, "coupled"] = lambda w=w, layers=layers: solve(exe, w, thick=True, layers=layers, alphas=(-2.,))
    order = sorted(jobs, key=lambda key: "coupled" not in key[1])        # the long ones first
    with ThreadPoolExecutor(workers(len(jobs))) as pool:
        found = dict(zip(order, pool.map(lambda key: jobs[key](), order)))
    return wings, tables, found


# ---------------------------------------------------------------- the comparison

def compare(wings, tables, found):
    rows, failures = [], []

    def record(name, value, **limits):
        known = KNOWN_UNMET.get(name)
        try:
            check(f"TN 1270, {name}", value, known_unmet=known is not None, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None and not (abs(value) >= limits["below"] and abs(value-known) < KNOWN_DRIFT):
            failures.append(f"{name}: {value:.6g}, and {known:.6g} is recorded")

    thin = {}
    for name, w in wings.items():
        smooth, rough = tables[name, "smooth"], tables[name, "rough"]
        record(f"{name}: area of the lattice / Table I - 1", found[name, "thin"]["geometry"]["area"]/w["area_sqft"]-1, below=AREA_LIMIT)
        record(f"{name}: mean aerodynamic chord of the planform / Table I - 1", mean_aerodynamic_chord(w)/w["mac_ft"]-1, below=MAC_LIMIT)
        root_thickness = float(str(w["root_section"])[2:])/100
        for tip in ("vertex", "tangent"):
            label = "the frozen planform" if tip == "vertex" else "the tip tangent to both edges"
            record(f"{name}, {label}: span over the root's thickness (the report: 35, and 23.3 for 2.5-8-44,24)",
                   2*SEMISPAN/(root_thickness*root_chord(w, tip)))
        record(f"{name}, the tip tangent to both edges: mean aerodynamic chord / Table I - 1", mean_aerodynamic_chord(w, "tangent")/w["mac_ft"]-1)
        for model in ("thin", "thick", "thin, linear", "thick, linear", "thin, fine", "thin, tangent tip"):
            fit = line(w, found[name, model])
            rows.append(dict(wing=name, model=model, incidences=len(ALPHAS), coupled_area="", **fit,
                             slope_smooth=smooth["slope_measured"], slope_rough=rough["slope_measured"],
                             slope_report=smooth["slope_generalized"], alpha0_smooth=smooth["alpha0_measured"],
                             cm0_smooth=smooth["cm0_measured"], cm_slope_smooth=smooth["cm_slope_measured"]))
            if model in ("thin", "thick"):
                record(f"{name}, {model}: slope / the measured smooth {smooth['slope_measured']} - 1", fit["slope"]/smooth["slope_measured"]-1)
                record(f"{name}, {model}: angle of zero lift less the measured smooth {smooth['alpha0_measured']}, degrees",
                       fit["alpha0"]-smooth["alpha0_measured"])
                record(f"{name}, {model}: pitching moment at zero lift less the measured smooth {smooth['cm0_measured']}",
                       fit["cm0"]-smooth["cm0_measured"])
            if model == "thin":
                thin[name] = fit["slope"]
                record(f"{name}, thin: slope on 160 by 16 / on 80 by 8 - 1", line(w, found[name, "thin, fine"])["slope"]/fit["slope"]-1)
                record(f"{name}, thin: angle of zero lift, linear reading less straight lines, degrees",
                       line(w, found[name, "thin, linear"])["alpha0"]-fit["alpha0"])
                record(f"{name}, thin: slope with the tip tangent to both edges / with the frozen planform - 1",
                       line(w, found[name, "thin, tangent tip"])["slope"]/fit["slope"]-1)
        if name not in COUPLED+ADDED:
            share = found[name, "coupled"]["points"][0]["boundary_layer"]["coupling"]["coupled_area_fraction"]
            share = 0. if share is None else share
            record(f"{name}: share of the area that couples at -2 degrees, with a trip", share)
            layer = found[name, "coupled"]["points"][0]["boundary_layer"]
            record(f"{name}: passes of the coupling at -2 degrees, with a trip", layer["coupling"]["passes"], below=PARTLY_COUPLED_PASSES+.5)
            record(f"{name}: updates of all strips at -2 degrees, with a trip", sum(s["updates"] for s in layer["strips"]))
            record(f"{name}: of these, updates of the strips that fail in the end", sum(s["updates"] for s in layer["strips"] if s["failure"]))
            rows.append(dict(wing=name, model="coupled", incidences=0, coupled_area=share, slope_smooth=smooth["slope_measured"],
                             slope_rough=rough["slope_measured"], slope_report=smooth["slope_generalized"]))

    measured = tables[PAIR[1], "smooth"]["slope_measured"]/tables[PAIR[0], "smooth"]["slope_measured"]
    record(f"thin: slope of {PAIR[1]} over {PAIR[0]}, against the measured smooth ratio {measured:.4f}, minus 1",
           thin[PAIR[1]]/thin[PAIR[0]]/measured-1, below=RATIO_LIMIT)
    a, b = SECTION_PAIR
    for model in ("thin", "thick"):
        slopes = [r["slope"] for r in rows if r["model"] == model and r["wing"] in SECTION_PAIR]
        record(f"{model}: slope of {b} over {a}, minus 1 (measured smooth "
               f"{tables[b, 'smooth']['slope_measured']/tables[a, 'smooth']['slope_measured']-1:+.3f})", slopes[1]/slopes[0]-1)

    for name in COUPLED+ADDED:
        w, smooth, rough = wings[name], tables[name, "smooth"]["slope_measured"], tables[name, "rough"]["slope_measured"]
        mach = line(w, found[name, "thick, rough Mach"])["slope"]/line(w, found[name, "thick, Mach 0"])["slope"]
        record(f"{name}: thick slope at the rough wing's Mach number over that at Mach 0, minus 1", mach-1)
        for model in ("coupled", "coupled, linear", "coupled, tangent tip") if name in COUPLED else ("coupled",):
            result = found[name, model]
            keep = [counts(p) for p in result["points"]]
            share = min(p["boundary_layer"]["coupling"]["coupled_area_fraction"] for p in result["points"])
            if model == "coupled":
                record(f"{name}, coupled with a trip: incidences that count, of {len(ALPHAS)}", sum(keep), above=COUNT_LIMIT-.5)
                record(f"{name}, coupled with a trip: smallest share of the area that couples", share)
                record(f"{name}, coupled with a trip: most passes of the coupling at an incidence, of at most {MAX_PASSES}",
                       max(p["boundary_layer"]["coupling"]["passes"] for p in result["points"]))
            if sum(keep) < COUNT_LIMIT:
                rows.append(dict(wing=name, model=model, incidences=sum(keep), coupled_area=share, slope_smooth=smooth, slope_rough=rough))
                if model == "coupled":
                    failures.append(f"{name}: the coupled slope was not obtained, {sum(keep)} incidences count")
                continue
            fit = line(w, result, keep)
            fit["slope"] *= mach
            rows.append(dict(wing=name, model=model, incidences=sum(keep), coupled_area=share, **fit, slope_smooth=smooth, slope_rough=rough,
                             slope_report=tables[name, "smooth"]["slope_generalized"], alpha0_smooth=tables[name, "smooth"]["alpha0_measured"],
                             cm0_smooth=tables[name, "smooth"]["cm0_measured"], cm_slope_smooth=tables[name, "smooth"]["cm_slope_measured"]))
            label = {"coupled": "coupled with a trip", "coupled, linear": "coupled with a trip, linear reading",
                     "coupled, tangent tip": "coupled with a trip, the tip tangent to both edges"}[model]
            record(f"{name}, {label}: slope / the measured smooth {smooth} - 1", fit["slope"]/smooth-1)
            record(f"{name}, {label}: slope / the measured rough {rough} - 1", fit["slope"]/rough-1)
            if model == "coupled":
                outside = max(fit["slope"]/smooth-1, (rough-fit["slope"])/smooth, 0.)
                record(f"{name}, coupled with a trip: slope outside the bracket from the rough {rough} to the smooth {smooth}, over the smooth",
                       outside, below=BRACKET_LIMIT)
                record(f"{name}, coupled with a trip: angle of zero lift less the measured smooth, degrees",
                       fit["alpha0"]-tables[name, "smooth"]["alpha0_measured"])
                record(f"{name}, coupled with a trip: angle of zero lift less the measured rough, degrees",
                       fit["alpha0"]-tables[name, "rough"]["alpha0_measured"])
            if model == "coupled, linear":
                record(f"{name}, coupled with a trip, linear reading: angle of zero lift less the measured smooth, degrees",
                       fit["alpha0"]-tables[name, "smooth"]["alpha0_measured"])
    return rows, failures


COLUMNS = ("wing", "model", "incidences", "coupled_area", "slope", "slope_smooth", "slope_rough", "slope_report", "alpha0", "alpha0_smooth",
           "cm0", "cm0_smooth", "cm_slope", "cm_slope_smooth")


def write(path, rows):
    def cell(v):
        return "" if v is None or v == "" else f"{v:.5f}" if isinstance(v, float) else str(v)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n", encoding="utf-8") as f:
        f.write(",".join(COLUMNS)+"\n")
        for r in rows:
            f.write(",".join(f'"{r[k]}"' if k in ("wing", "model") else cell(r.get(k)) for k in COLUMNS)+"\n")


def plot(path, wings, rows):
    plt = plotting.pyplot()
    fig, (slope, zero) = plt.subplots(1, 2, figsize=(13.5, 5.6), layout="constrained")
    names = list(wings)
    at = np.arange(len(names))

    def series(model, key):
        by = {r["wing"]: r.get(key) for r in rows if r["model"] == model}
        return np.array([np.nan if by.get(n) in (None, "") else by[n] for n in names], dtype=float)

    slope.bar(at, series("thin", "slope_smooth")-series("thin", "slope_rough"), bottom=series("thin", "slope_rough"), width=.62,
              color=plotting.INK, alpha=.16, label="Measured, from rough to smooth")
    slope.plot(at, series("thin", "slope_smooth"), "_", ms=22, mew=2, color=plotting.INK, label="Measured, smooth")
    slope.plot(at, series("thin", "slope_report"), "x", ms=7, color=plotting.INK, label="The report's own calculation, smooth")
    slope.plot(at-.16, series("thick", "slope"), "^", ms=7, color=plotting.ORANGE, label="aero-wing, thickness without layers")
    slope.plot(at, series("thin", "slope"), "s", ms=6, mfc="none", color=plotting.BLUE, label="aero-wing, thin")
    slope.plot(at+.16, series("coupled", "slope"), "o", ms=8, color=plotting.BLUE, label="aero-wing, thickness and coupled layers, trip")
    slope.set_ylabel("Lift slope per degree")
    slope.set_ylim(.072, .108)
    zero.plot(at, series("thin", "alpha0_smooth"), "_", ms=22, mew=2, color=plotting.INK, label="Measured, smooth")
    zero.plot(at-.1, series("thin", "alpha0"), "s", ms=6, mfc="none", color=plotting.BLUE, label="aero-wing, thin, straight lines")
    zero.plot(at+.1, series("thin, linear", "alpha0"), "D", ms=5, mfc="none", color=plotting.ORANGE, label="aero-wing, thin, linear washout")
    zero.plot(at-.1, series("thick", "alpha0"), "^", ms=7, color=plotting.BLUE, label="aero-wing, thickness, straight lines")
    zero.set_ylabel("Angle of zero lift of the root chord, degrees")
    for ax in (slope, zero):
        ax.set_xticks(at, names, rotation=20, ha="right", fontsize=8)
        ax.grid(True, axis="y")
        ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(.5, -.2), ncols=2)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("wing", help="path to aero-wing")
    parser.add_argument("--csv")
    parser.add_argument("--plot")
    args = parser.parse_args()
    wings, tables, found = run(args.wing)
    rows, failures = compare(wings, tables, found)
    for r in rows:
        print(f"{r['wing']:16s} {r['model']:16s}", " ".join(f"{k}={r[k]:.4f}" for k in ("slope", "alpha0", "cm0", "cm_slope") if isinstance(r.get(k), float)),
              f"smooth={r['slope_smooth']} rough={r['slope_rough']}", f"n={r['incidences']} area={r['coupled_area']}", flush=True)
    if args.csv:
        write(args.csv, rows)
    if args.plot:
        plot(args.plot, wings, rows)
    if failures:
        raise AssertionError("\n".join(failures))


if __name__ == "__main__":
    main()
