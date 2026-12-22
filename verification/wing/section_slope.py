"""The lift slope of the NACA 44-series sections with coupled layers, against NACA Report 824, and what it brings to a wing.

With thickness and coupled layers aero-wing is 2.5% to 4.1% above the measured smooth lift slope on four wings of NACA
TN 1270 (tn1270.py). This compares the section behind the strips with the same section measured in two dimensions, then
carries the difference to those wings with Prandtl's lifting line. The limits are in section-slope-limits.md, committed
before this script was written. The wings' slopes are read from wing-tn1270.csv, which tn1270.py writes.

    python section_slope.py aero-verify [--csv table.csv] [--plot fig.png]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess

import numpy as np

import _aeroflow  # noqa: F401
import tn1270
from aeroflow import checks, plotting
from aeroflow.parallel import workers

HERE = Path(__file__).resolve().parent
TRIP = dict(trip=.08, transition_length=.01)
SECTIONS = (.12, .15, .18)
CARRIED = (.12, .14, .16, .18, .20)                    # thicknesses of the section slopes the lifting line uses
SCORED, DESIGN, TRACED = (-4., 0.), (-1., 2.), (-3., 1.)       # degrees
WINGS = tn1270.COUPLED+tn1270.ADDED
LADSON = .1080                                         # NACA 0012, tripped, 6 million, -4 to 4 degrees: chapter 12
THIN = 2*math.pi*math.pi/180                           # per degree
SLOPE, LEFT, ELLIPTIC, RISE = .02, .025, 1e-3, .015    # section-slope-limits.md
# Limits that the first run did not meet, with its values (the limits of e4e69ce, the programs of 6251f64). A change of
# more than KNOWN_DRIFT fails the test. It is wider than in tn1270.py because the NACA 4418 is near the end of what
# converges: 0 degrees failed in the first run between two incidences that converge, and with it the slope would be 0.2%
# to 0.3% lower. Another compiler may find it.
KNOWN_UNMET = {
    f"Section slope, NACA {name}, 6 million: outside the bracket from the rough to the smooth slope, over the smooth one": value
    for name, value in (("4412", .0441852), ("4415", .0529362), ("4418", .0544948))}
KNOWN_DRIFT = .005


def table(name):
    with open(HERE/"experiment"/name, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


# ---------------------------------------------------------------- the sections

def couple(verify, thickness, reynolds, alphas, camber=.04):
    case = dict(camber=camber, position=.4, thickness=thickness, reynolds=reynolds, alpha=list(alphas), **TRIP)
    done = subprocess.run([verify, "--coupled-section"], input=json.dumps(case), capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"thickness {thickness:g}, Reynolds number {reynolds:g}, incidence {alphas}: {done.stderr}")
    return [dict(thickness=thickness, camber=camber, reynolds=reynolds, alpha=r["alpha"], converged=r["converged"],
                 gentle=r["gentle_start"], lift=r["lift"] if r["converged"] else math.nan, lift_no_layers=r["lift_one_way"])
            for r in json.loads(done.stdout)]


def line(points, span, key="lift"):
    """(slope per degree, angle of zero lift, points) of the least-squares line over a range of incidence, or None if
    fewer than three points of it are there."""
    p = [(r["alpha"], r[key]) for r in points if span[0] <= r["alpha"] <= span[1] and not math.isnan(r[key])]
    if len(p) < 3:
        return None
    slope, intercept = np.polyfit(*np.array(p).T, 1)
    return float(slope), float(-intercept/slope), len(p)


def run(verify):
    """{(camber, thickness, Reynolds number): cases}, one case per call so that they share the cores."""
    wanted = [(.04, t, 6e6, a) for t in SECTIONS for a in range(-4, 3)]
    wanted += [(.04, t, 3e6, a) for t in SECTIONS for a in range(-4, 1)]
    wanted += [(.04, t, 4e6, a) for t in CARRIED for a in (-4, -3, -2)]
    wanted += [(.04, t, 6e6, a) for t in CARRIED if t not in SECTIONS for a in (-4, -3, -2)]
    wanted += [(0., .12, 6e6, a) for a in (-4, -2, 0, 2, 4)]
    with ThreadPoolExecutor(workers(len(wanted))) as pool:
        found = list(pool.map(lambda w: couple(verify, w[1], w[2], [float(w[3])], w[0])[0], wanted))
    out = {}
    for (camber, t, re, _), r in zip(wanted, found):
        out.setdefault((camber, t, re), []).append(r)
    return out


# ---------------------------------------------------------------- the lifting line

def lifting_line(chord, area, span, slope, stations=100):
    """Lift slope per degree of an unswept wing, from Glauert's series with the odd terms. `chord` and `slope`, the
    section's per degree, are functions of the fraction of the semispan."""
    theta = (np.arange(stations)+.5)*math.pi/(2*stations)
    eta = np.cos(theta)
    mu = chord(eta)*slope(eta)*180/math.pi/(4*span)
    n = 2*np.arange(stations)+1
    matrix = np.sin(np.outer(theta, n))*(np.outer(mu, n)+np.sin(theta)[:, None])
    first = np.linalg.solve(matrix, mu*np.sin(theta))[0]
    return math.pi*span**2/area*first*math.pi/180


def on_wing(w, thicknesses, slopes):
    """The lifting line on a planform of TN 1270, with a section slope that follows the local thickness."""
    root, t_root = tn1270.root_chord(w), float(str(w["root_section"])[2:])/100

    def thickness(eta):
        return (t_root*(1-eta)+tn1270.TIP_THICKNESS*eta/w["taper_ratio"])/tn1270.taper_chord(w, eta)
    return lifting_line(lambda eta: root*tn1270.taper_chord(w, eta)*tn1270.factor(eta), w["area_sqft"], 2*tn1270.SEMISPAN,
                        lambda eta: np.interp(thickness(eta), thicknesses, slopes))


# ---------------------------------------------------------------- the comparison

def compare(found):
    """The rows of the table and the limits that are not met."""
    rows, failures = [], []

    def check(name, value, **limits):
        known = KNOWN_UNMET.get(name)
        try:
            checks.check(name, value, known_unmet=known is not None, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None and abs(value-known) > KNOWN_DRIFT:
            failures.append(f"{name}: {value:.6g}, and {known:.6g} in the first run")

    faired = {int(r["thickness_percent"])/100: (float(r["slope_smooth"]), float(r["slope_rough"])) for r in table("r824_slopes.csv")}
    traced = {}
    for r in table("r824_lift.csv"):
        traced.setdefault((int(r["section"][2:])/100, r["surface"]), []).append(dict(alpha=float(r["alpha_deg"]), lift=float(r["lift"])))

    for t in SECTIONS:
        name, (smooth, rough) = f"NACA 44{round(100*t)}", faired[t]
        points = found[.04, t, 6e6]
        fit = line(points, SCORED)
        counted = sum(r["converged"] for r in points if r["alpha"] <= SCORED[1])
        check(f"Section slope, {name}, 6 million: incidences from -4 to 0 degrees that converge, of 5", float(counted), above=2.5)
        if fit is None:
            continue
        slope = fit[0]
        check(f"Section slope, {name}, 6 million: outside the bracket from the rough to the smooth slope, over the smooth one",
              max(slope-smooth, rough-slope, 0.)/smooth, below=SLOPE)
        check(f"Section slope, {name}, 6 million: slope over the faired smooth one - 1", slope/smooth-1)
        check(f"Section slope, {name}, 6 million: slope over the faired rough one - 1", slope/rough-1)
        bare = line(points, SCORED, "lift_no_layers")[0]
        check(f"Section slope, {name}, without layers: slope over the faired smooth one - 1", bare/smooth-1)
        design, low = line(points, DESIGN), line(found[.04, t, 3e6], SCORED)
        if design:
            check(f"Section slope, {name}, 6 million, -1 to 2 degrees: slope over the faired smooth one - 1", design[0]/smooth-1)
        if low:
            check(f"Section slope, {name}, 3 million: slope over the faired smooth one - 1", low[0]/smooth-1)
        row = dict(section=name, slope=slope, slope_no_layers=bare, slope_design=design and design[0], slope_3_million=low and low[0],
                   faired_smooth=smooth, faired_rough=rough)
        mine = line(points, TRACED)
        for surface in ("smooth", "rough"):
            theirs = line(traced[t, surface], (TRACED[0]-.5, TRACED[1]+.5))
            row[f"traced_{surface}"], row[f"alpha0_{surface}"] = theirs[:2]
            if mine:
                check(f"Section slope, {name}, 6 million, -3 to 1 degrees: slope over the traced {surface} one - 1", mine[0]/theirs[0]-1)
                check(f"Section slope, {name}, 6 million: angle of zero lift less the traced {surface} one, degrees", fit[1]-theirs[1])
        row["alpha0"] = fit[1]
        rows.append(row)

    symmetric = line(found[0., .12, 6e6], (-4., 4.))
    if symmetric:
        check("Section slope, NACA 0012, 6 million, -4 to 4 degrees: slope over the faired smooth one at 12% - 1", symmetric[0]/faired[.12][0]-1)
        check("Section slope, NACA 0012, 6 million, -4 to 4 degrees: slope over Ladson's - 1", symmetric[0]/LADSON-1)
        check("Section slope, 12% thick: the faired smooth slope over Ladson's NACA 0012 - 1", faired[.12][0]/LADSON-1)
        rows.append(dict(section="NACA 0012", slope=symmetric[0], alpha0=symmetric[1], faired_smooth=faired[.12][0], faired_rough=faired[.12][1]))

    aspect, a0 = 8., 2*math.pi
    span = 2.
    elliptic = lifting_line(lambda eta: 4*span/(math.pi*aspect)*np.sqrt(1-eta**2), span**2/aspect, span, lambda eta: np.full_like(eta, a0*math.pi/180))
    check("Section slope, lifting line: slope of an elliptic wing of aspect ratio 8 over the exact one - 1",
          abs(elliptic*180/math.pi/(a0/(1+a0/(math.pi*aspect)))-1), below=ELLIPTIC)

    fits = {t: (line(found[.04, t, 4e6], (-4., -2.)), line(found[.04, t, 4e6], (-4., -2.), "lift_no_layers")) for t in CARRIED}
    usable = [t for t in CARRIED if fits[t][0]]
    # Every one of these 15 cases has to converge, and those at 18% and 20% are found only by the gentle start.
    failures += [f"NACA 44{round(100*t)} at 4 million fails at {r['alpha']:g} degrees, so nothing is carried to the wings"
                 for t in CARRIED for r in found[.04, t, 4e6] if not r["converged"]]
    check("Section slope: thicknesses from 12% to 20% with a slope at 4 million, of 5", float(len(usable)), above=4.5)
    six = {t: line(found[.04, t, 6e6], (-4., -2.)) for t in CARRIED}
    curves = [line(traced[t, "smooth"], (TRACED[0]-.5, TRACED[1]+.5))[0] for t in SECTIONS]
    curves.append(curves[-1]+(curves[-1]-curves[-2])*2/3)              # at 20%, along the last two
    wings, tables = tn1270.measurements()
    with open(HERE/"wing-tn1270.csv", newline="", encoding="utf-8") as f:
        solved = {(r["wing"], r["model"]): float(r["slope"]) for r in csv.DictReader(f) if r["slope"]}
    for name in WINGS if len(usable) == len(CARRIED) else ():
        w, label = wings[name], f"Section slope, wing {name}"
        carried = {"model": on_wing(w, CARRIED, [fits[t][0][0] for t in CARRIED]),
                   "no layers": on_wing(w, CARRIED, [fits[t][1][0] for t in CARRIED]),
                   "thin": on_wing(w, CARRIED, [THIN]*len(CARRIED)),
                   "smooth": on_wing(w, list(faired), [v[0] for v in faired.values()]),
                   "rough": on_wing(w, list(faired), [v[1] for v in faired.values()])}
        rise = carried["no layers"]/carried["thin"]/(solved[name, "thick"]/solved[name, "thin"])-1
        check(f"{label}: rise from thin to thick sections, lifting line over aero-wing - 1", rise)
        check(f"{label}: the same, either way", abs(rise), below=RISE)
        out = dict(wing=name)
        for surface in ("smooth", "rough"):
            excess = solved[name, "coupled"]/tables[name, surface]["slope_measured"]-1
            brought = carried["model"]/carried[surface]-1
            left = (1+excess)/(1+brought)-1
            check(f"{label}: coupled slope over the measured {surface} one - 1", excess)
            check(f"{label}: what its sections bring, against the faired {surface} slopes", brought)
            check(f"{label}: what is left for the wing, {surface}", left)
            if surface == "smooth":
                check(f"{label}: what is left for the wing, {surface}, either way", abs(left), below=LEFT)
            out |= {f"excess_{surface}": excess, f"sections_{surface}": brought, f"left_{surface}": left}
        # Without a limit, added after the review: how much what is left depends on the choices made.
        whole = 1+out["excess_smooth"]
        out["left_traced"] = whole/(carried["model"]/on_wing(w, (*SECTIONS, .20), curves))-1
        check(f"{label}: what is left for the wing, smooth, with the traced curves", out["left_traced"])
        if all(six.values()):
            slopes = np.array([six[t][0] for t in CARRIED])
            mach = 1/math.sqrt(1-tables[name, "rough"]["mach_fig3"]**2)
            out["left_6_million"] = whole/(on_wing(w, CARRIED, slopes)/carried["smooth"])-1
            out["left_6_million_mach"] = whole/(on_wing(w, CARRIED, mach*slopes)/carried["smooth"])-1
            check(f"{label}: what is left for the wing, smooth, sections at 6 million", out["left_6_million"])
            check(f"{label}: the same, sections also with the wing's Mach number", out["left_6_million_mach"])
        rows.append(out)
    return rows, fits, failures


COLUMNS = ("section", "slope", "slope_no_layers", "slope_design", "slope_3_million", "faired_smooth", "faired_rough", "traced_smooth",
           "traced_rough", "alpha0", "alpha0_smooth", "alpha0_rough", "wing", "excess_smooth", "sections_smooth", "left_smooth",
           "excess_rough", "sections_rough", "left_rough", "left_traced", "left_6_million", "left_6_million_mach")


def write(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(COLUMNS)
        for r in rows:
            values = [r.get(k) for k in COLUMNS]
            out.writerow(["" if v is None else f"{v:.5f}" if isinstance(v, float) else v for v in values])


def plot(path, rows):
    plt = plotting.pyplot()
    fig, (left, right) = plt.subplots(1, 2, figsize=(13.5, 5.4), layout="constrained")
    faired = [[float(v) for v in r.values()] for r in table("r824_slopes.csv")]
    t, smooth, rough = np.array(faired).T
    left.fill_between(t, rough, smooth, color=plotting.INK, alpha=.12, lw=0, label="Measured, from rough to smooth (faired lines)")
    left.plot(t, smooth, "-", lw=1.4, color=plotting.INK)
    left.plot(t, rough, "--", lw=1.4, color=plotting.INK)
    mine = [r for r in rows if r.get("section", "").startswith("NACA 44")]
    at = np.array([float(r["section"][-2:]) for r in mine])
    left.plot(at-.12, [r["traced_smooth"] for r in mine], "D", ms=6, mfc="none", color=plotting.INK, label="Measured, smooth, from the traced lift curves")
    left.plot(at, [r["slope_no_layers"] for r in mine], "^", ms=7, color=plotting.ORANGE, label="Section without layers")
    left.plot(at, [r["slope"] for r in mine], "o", ms=8, color=plotting.BLUE, label="Section with coupled layers, trip at 0.08c")
    left.axhline(THIN, color=plotting.INK, lw=.8, ls=":")
    left.annotate("Thin section", (21, THIN), xytext=(0, 4), textcoords="offset points", ha="right", fontsize=8)
    left.set(xlabel="Thickness (% of chord)", ylabel="Section lift slope per degree", xticks=range(12, 22, 3), ylim=(.09, .132),
             title="The sections, at a Reynolds number of 6 million")
    wings = [r for r in rows if "wing" in r]
    x = np.arange(len(wings))
    for shift, key, color, label in ((-.2, "excess_smooth", plotting.BLUE, "The wing in aero-wing, above the measured one"),
                                     (.2, "sections_smooth", plotting.ORANGE, "What its sections bring, by the lifting line")):
        bars = right.bar(x+shift, [100*r[key] for r in wings], width=.36, color=color, label=label)
        right.bar_label(bars, fmt="%.1f%%", fontsize=8, padding=2)
    right.set_xticks(x, [r["wing"] for r in wings], fontsize=8)
    right.set(ylabel="Lift slope above the measured smooth one (%)", ylim=(0, 5), title="The wings of NACA TN 1270")
    for ax in (left, right):
        ax.grid(True, axis="y")
        ax.set_axisbelow(True)
        ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(.5, -.13), ncols=2)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    found = run(str(args.verify.resolve()))
    for (camber, t, re), points in found.items():
        print(f"camber {camber:g} thickness {t:g} Re {re:.0e}", " ".join(
            f"{r['alpha']:+g}:{r['lift']:.5f}{'g' if r['gentle'] else ''}" for r in points))
    rows, _, failures = compare(found)
    if args.csv:
        write(args.csv, rows)
    if args.plot:
        plot(args.plot, rows)
    if failures:
        raise AssertionError("\n".join(failures))


if __name__ == "__main__":
    main()
