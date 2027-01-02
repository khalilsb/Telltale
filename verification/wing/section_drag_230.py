"""The drag of the NACA 23012, 23015 and 23018 with coupled layers, against NACA Report 824: sections without a break in the mean line.

As section_drag.py for the NACA 44-series, plus the lift at which the drag steps, because transition on the lower side leaves the nose. The limits are
in section-drag-230-limits.md, committed before this script was run.

    python section_drag_230.py aero-verify [--csv table.csv] [--plot fig.png] [--states fig.png]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator

import _aeroflow  # noqa: F401
from aeroflow import checks, plotting
from aeroflow.parallel import workers
from section_drag import computed
from section_slope import table

SECTIONS = {"23012": .12, "23015": .15, "23018": .18}
THIN = "23012"
REYNOLDS = {"23012": (3., 6., 8.8), "23015": (2.6, 6., 8.9), "23018": (3.1, 6., 8.9)}    # millions, as printed in the report
LIFTS = (-.4, -.2, 0., .2, .3)
DEGREES = [float(a) for a in range(-5, 6)]
HALVES = [-1.5, -.5, .5, 1.5, 2.5]
STEPPED, LEAVES = ("23012", "23015"), .2               # sections whose drag has a step, and x/c that transition on the lower side passes there
VARIED = [dict(n_critical=7.), dict(n_critical=11.), dict(panels=400), dict(panels=600), dict(panels=700),
          dict(only="gentle")]                         # the last one was added after the first run
MEAN, RATIO, LEAST, STEP_LIFT = .05, .03, 4, .1        # section-drag-230-limits.md
FOUR = (.04, .4)
# Station, upper and lower ordinate, % of the chord, from the tables of the report, page 101. Behind 50% its open trailing edge begins to count.
ORDINATES = {"23012": ((1.25, 2.67, -1.23), (10, 6.43, -2.92), (30, 7.55, -4.46), (50, 6.41, -4.17)),
             "23018": ((1.25, 4.09, -1.83), (10, 8.83, -5.22), (30, 10.55, -7.47), (50, 9.05, -6.81))}
# Limits that are not met. A change of more than KNOWN_DRIFT fails the test, as in section_drag.py. The values are those since transition no longer
# feels the switch (switch-limits.md). The first run, before that: the NACA 23012 and 23015 met the limit of the mean error, with 0.0362 and 0.0409, and
# the other four were 0.0670446, 0.0314203, 0.0466663 and 0.0731861.
KNOWN_UNMET = {"Section drag, NACA 23012, smooth, 6 million: mean error of the drag, either way": .0617598,
               "Section drag, NACA 23015, smooth, 6 million: mean error of the drag, either way": .0645301,
               "Section drag, NACA 23018, smooth, 6 million: mean error of the drag, either way": .0921032,
               "Section drag, NACA 23018, smooth, 6 million: error of the ratio, either way": .0371672,
               "Section drag, NACA 23015, rough, 6 million: error of the ratio, either way": .0505116,
               "Section drag, NACA 23018, rough, 6 million: error of the ratio, either way": .0796981}
KNOWN_DRIFT = .005
FIVE = (.2025, 15.957)                                 # the 230 mean line: where its curvature ends, and its constant k1


def mean_line(x, five=True):
    """Height and slope of the 230 mean line, or of that of the NACA 44-series."""
    if five:
        m, k = FIVE
        front = x < m
        return (np.where(front, k/6*(x**3-3*m*x**2+m**2*(3-m)*x), k*m**3/6*(1-x)),
                np.where(front, k/6*(3*x**2-6*m*x+m**2*(3-m)), -k*m**3/6))
    m, p = FOUR
    front = x < p
    return (np.where(front, m/p**2*(2*p*x-x**2), m/(1-p)**2*(1-2*p+2*p*x-x**2)),
            np.where(front, 2*m/p**2*(p-x), 2*m/(1-p)**2*(p-x)))


def sides(thickness, five=True, half=1000):
    """Upper and lower side as complex points from the tail to the nose, with the thickness form and the closed edge of the program."""
    x = .5*(1-np.cos(np.pi*np.arange(half+1)/half))
    y = 5*thickness*(.2969*np.sqrt(x)+x*(-.1260+x*(-.3516+x*(.2843-.1036*x))))
    y[-1] = 0
    height, slope = mean_line(x, five)
    normal = 1j*np.exp(1j*np.arctan(slope))
    middle = x+1j*height
    return (middle+y*normal)[::-1], (middle-y*normal)[::-1]


def spaced(both, panels=512, tail=.004, nose=.001):
    """The points of the program's default spacing: `respaced` in src/section.cpp, which takes four-digit sections only."""
    half = panels//2
    step = .5*(1-np.cos(np.pi*np.arange(half+1)/half))

    def near(length):
        first = 1
        while step[first]-step[first-1] < length:
            first += 1
        return first, max(1, int(math.floor(step[first]/length+.5)))

    (t, tails), (n, noses) = near(tail), near(nose)
    at = np.r_[step[t]*np.arange(tails)/tails, step[t:half-n], 1-step[n]*np.arange(noses, -1, -1)/noses]

    def walk(z):
        arc = np.r_[0, np.cumsum(abs(np.diff(z)))]
        out = []
        for s in at*arc[-1]:
            low = min(max(int(np.searchsorted(arc, s, side="right"))-2, 0), len(arc)-4)
            near4 = range(low, low+4)
            out.append(sum(z[i]*math.prod((s-arc[j])/(arc[i]-arc[j]) for j in near4 if j != i) for i in near4))
        return out

    upper, lower = (walk(z) for z in both)
    return [[float(z.real), float(z.imag)] for z in upper+lower[:-1][:0:-1]]


def call(verify, case, every=False):
    done = subprocess.run([verify, "--coupled-section"], input=json.dumps(case), capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"{ {k: v for k, v in case.items() if k != 'points'} }: {done.stderr}")
    return json.loads(done.stdout) if every else json.loads(done.stdout)[0]


def couple(verify, points, reynolds, alpha, trip=False, n_critical=9., only=None):
    case = dict(points=points, reynolds=1e6*reynolds, alpha=[alpha], transition_length=.01, n_critical=n_critical)
    if trip:
        case["trip"] = .08
    if only:
        case["only"] = only
    r = call(verify, case)
    good = r["converged"] and r["drag"] is not None
    return dict(alpha=alpha, lift=r["lift"] if good else math.nan, drag=r["drag"] if good else math.nan, gentle=r["gentle_start"],
                onset=[(r[side]["onset_x"], r[side]["onset_cause"]) for side in ("upper", "lower")] if good else None,
                n=[r[side]["onset_n"] for side in ("upper", "lower")] if good else None)


def run(verify):
    """{(section, surface, Reynolds number in millions, what is varied): cases in order of incidence}."""
    points = {(s, n): spaced(sides(t), n) for s, t in SECTIONS.items() for n in (400, 512, 600, 700)}
    wanted = []
    for s in SECTIONS:
        low, middle, high = REYNOLDS[s]
        wanted += [(s, "smooth", middle, "", a) for a in sorted(DEGREES+HALVES)]
        wanted += [(s, surface, re, "", a) for surface, re in (("rough", middle), ("smooth", low), ("smooth", high)) for a in DEGREES]
        wanted += [(s, "smooth", middle, json.dumps(v), a) for v in VARIED for a in DEGREES]

    def one(w):
        s, surface, re, varied, a = w
        v = json.loads(varied) if varied else {}
        return couple(verify, points[s, v.get("panels", 512)], re, a, surface == "rough", v.get("n_critical", 9.), v.get("only"))

    out = {}
    with ThreadPoolExecutor(workers(len(wanted), 8)) as pool:
        for (*key, _), r in zip(wanted, pool.map(one, wanted)):
            out.setdefault(tuple(key), []).append(r)
    return out


def measurements():
    """{(section, surface, Reynolds number in millions): (lift, drag) of the symbols}."""
    out = {}
    for r in table("r824_drag.csv"):
        if r["section"] in SECTIONS:
            out.setdefault((r["section"], r["surface"], float(r["reynolds_millions"])), []).append((float(r["lift"]), float(r["drag"])))
    return {key: np.array(sorted(p)).T for key, p in out.items()}


def measured_step(lift, drag):
    """The lift at which the drag is halfway from the symbol near a lift of -0.09 down to the lowest one."""
    first, last = int(np.argmin(abs(lift+.09))), int(np.argmin(drag))
    half = .5*(drag[first]+drag[last])
    for i in range(first, last):
        if drag[i] >= half >= drag[i+1]:
            return float(lift[i]+(lift[i+1]-lift[i])*(drag[i]-half)/(drag[i]-drag[i+1]))
    raise RuntimeError("the measured drag has no step")


def computed_step(points):
    """The lift at which transition on the lower side passes LEAVES, or None."""
    good = [(p["lift"], p["onset"][1][0]) for p in points if p["onset"]]
    for (la, xa), (lb, xb) in zip(good, good[1:]):
        if xa < LEAVES <= xb:
            return la+(lb-la)*(LEAVES-xa)/(xb-xa)
    return None


def geometry(verify):
    """The points of this script against those of the program on the NACA 4415, and against ordinates of Report 824."""
    mine = np.array(spaced(sides(.15, five=False)))
    mine = np.vstack((mine, mine[:1]))                 # the program gives the trailing edge twice
    theirs = np.array(call(verify, dict(camber=FOUR[0], position=FOUR[1], thickness=.15, reynolds=6e6, alpha=[-2.], transition_length=.01))["nodes"])
    checks.check("Section drag, NACA 4415: points of this script against the program's, chords", float(abs(mine-theirs).max()), below=1e-9)
    for s, stations in ORDINATES.items():
        upper, lower = sides(SECTIONS[s])
        worst = max(abs(100*np.interp(x/100, z.real[::-1], z.imag[::-1])-y) for x, *both in stations for z, y in zip((upper, lower), both))
        checks.check(f"Section drag, NACA {s}: ordinates against those of Report 824, largest difference, % of the chord", float(worst), below=.03)


def score(points, curve):
    """{lift: (computed, measured)}."""
    found = {lift: computed(points, lift) for lift in LIFTS}
    return {lift: (mine, float(curve(lift))) for lift, mine in found.items() if mine is not None}


def ratio(both, first):
    shared = [lift for lift in both if lift in first]
    if len(shared) < LEAST:
        return None
    return [float(np.mean([both[lift][k]/first[lift][k] for lift in shared])) for k in (0, 1)]


def compare(found, measured):
    rows, failures = [], []

    def check(name, value, **limits):
        known = KNOWN_UNMET.get(name)
        try:
            checks.check(name, value, known_unmet=known is not None, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None and abs(value-known) > KNOWN_DRIFT:
            failures.append(f"{name}: {value:.6g}, and {known:.6g} is recorded")

    both = {key: score(points, PchipInterpolator(*measured[key[:3]])) for key, points in found.items()}
    for (s, surface, re, varied), points in found.items():
        mine = both[s, surface, re, varied]
        v = json.loads(varied) if varied else {}
        label = f"Section drag, NACA {s}, {surface}, {re:g} million"+"".join(
            {"n_critical": f", critical amplification {x}", "panels": f", {x} panels", "only": ", gentle start"}[k] for k, x in v.items())
        main = re == 6 and not varied
        if main:
            check(f"{label}: lifts from -0.4 to 0.3 that can be compared, of 5", float(len(mine)), above=LEAST-.5)
        if not varied:
            for lift, (a, b) in mine.items():
                check(f"{label}, lift {lift:g}: drag over the measured one - 1", a/b-1)
                rows.append(dict(section=s, surface=surface, reynolds_millions=re, lift=lift, drag=a, measured=b))
        if len(mine) >= LEAST:
            mean = float(np.mean([a/b-1 for a, b in mine.values()]))
            check(f"{label}: drag over the measured one - 1, mean of {len(mine)} lifts", mean)
            if main and surface == "smooth":
                check(f"{label}: mean error of the drag, either way", abs(mean), below=MEAN)
        if main and surface == "rough":
            smooth = PchipInterpolator(*measured[s, "smooth", re])
            check(f"{label}: least distance of the tripped drag from the smooth and the rough one, over the rough one, below 0 outside",
                  min(min(a-float(smooth(lift)), b-a)/b for lift, (a, b) in mine.items()), above=0.)
        if s != THIN:
            place = REYNOLDS[s].index(re)
            pair = ratio(mine, both[THIN, surface, REYNOLDS[THIN][place], varied])
            if pair:
                check(f"{label}: drag over that of the NACA 23012 at the same lift, computed", pair[0])
                check(f"{label}: drag over that of the NACA 23012 at the same lift, measured", pair[1])
                check(f"{label}: the computed ratio over the measured one - 1", pair[0]/pair[1]-1)
                if main:
                    check(f"{label}: error of the ratio, either way", abs(pair[0]/pair[1]-1), below=RATIO)
        if surface == "smooth" and s in STEPPED and not varied:
            step, seen = computed_step(points), measured_step(*measured[s, surface, re])
            check(f"{label}: lift at the step of the drag, measured", seen)
            if step is None:
                print(f"{label}: transition on the lower side does not pass {LEAVES:g}c")
                if main:
                    failures.append(f"{label}: no step")
            else:
                check(f"{label}: lift at which transition on the lower side passes 0.2c, computed", step)
                if main:
                    check(f"{label}: error of the lift at the step, either way", abs(step-seen), below=STEP_LIFT)
        if main and surface == "smooth":
            causes = [cause for p in points if p["onset"] for _, cause in p["onset"]]
            check(f"{label}: part of the transitions that are called laminar separation, of {len(causes)}", causes.count("laminar_separation")/len(causes))
            for p in points:
                if p["onset"] and p["alpha"] in (-4, -2, -1, 1, 2):
                    for side, (x, _) in zip(("upper", "lower"), p["onset"]):
                        check(f"{label}, {p['alpha']:g} degrees: transition on the {side} side, x/c", x)
    # What the choice of lifts, of the start and of the critical amplification does to the ratio and the level. Added after the review.
    gentle = json.dumps(dict(only="gentle"))
    curve = {s: PchipInterpolator(*measured[s, "smooth", 6.]) for s in SECTIONS}
    for name, varied in (("default", ""), ("gentle", gentle)):
        three = {s: {lift: computed(found[s, "smooth", 6., varied], lift) for lift in (-.2, 0., .2)} for s in (THIN, "23018")}
        pair = [np.mean([a[lift]/b[lift] for lift in (-.2, 0., .2)]) for a, b in ((three["23018"], three[THIN]),)]
        seen = np.mean([curve["23018"](lift)/curve[THIN](lift) for lift in (-.2, 0., .2)])
        check(f"Section drag, NACA 23018 over NACA 23012, smooth, 6 million, {name} start, lifts of -0.2, 0 and 0.2: the computed ratio over the measured one - 1",
              float(pair[0]/seen-1))
    lifts = (-.39, *LIFTS[1:])                         # the NACA 23018 stops 0.0006 short of -0.4
    near = {s: [computed(found[s, "smooth", 6., ""], lift) for lift in lifts] for s in (THIN, "23018")}
    seen = {s: [float(curve[s](lift)) for lift in lifts] for s in near}
    check("Section drag, NACA 23018, smooth, 6 million, a lift of -0.39 for the missing -0.4: drag over the measured one - 1, mean of 5 lifts",
          float(np.mean(np.array(near["23018"])/seen["23018"]-1)))
    check("Section drag, NACA 23018, smooth, 6 million, a lift of -0.39 for the missing -0.4: the computed ratio over the measured one - 1",
          float(np.mean(np.array(near["23018"])/near[THIN])/np.mean(np.array(seen["23018"])/seen[THIN])-1))
    for s in SECTIONS:
        low, high = (both[s, "smooth", 6., json.dumps(dict(n_critical=n))] for n in (7., 11.))
        shared = [lift for lift in low if lift in high]
        check(f"Section drag, NACA {s}, smooth, 6 million: drag with a critical amplification of 7 less that with 11, over the measured one, mean of {len(shared)} lifts",
              float(np.mean([(low[lift][0]-high[lift][0])/low[lift][1] for lift in shared])))
        for name, varied in (("default", ""), ("gentle", gentle)):
            behind = [n for p in found[s, "smooth", 6., varied] if p["onset"] and p["alpha"] == round(p["alpha"]) for (x, _), n in zip(p["onset"], p["n"]) if x > .1]
            check(f"Section drag, NACA {s}, smooth, 6 million, {name} start: least amplification at transition behind 0.1c, of {len(behind)} sides", min(behind))
            check(f"Section drag, NACA {s}, smooth, 6 million, {name} start: part of those sides with less than 7", sum(n < 7 for n in behind)/len(behind))
    # The same cases from the other start of the program (docs/theory/12-wing-strips.md). Both converge, and not to the same state: see families().
    for s in SECTIONS:
        usual = {p["alpha"]: p for p in found[s, "smooth", 6., ""] if p["onset"] and not p["gentle"]}
        pairs = [(usual[p["alpha"]], p) for p in found[s, "smooth", 6., json.dumps(dict(only="gentle"))] if p["onset"] and p["alpha"] in usual]
        label = f"Section drag, NACA {s}, smooth, 6 million, gentle start against the standard one"
        change = [b["drag"]/a["drag"]-1 for a, b in pairs]
        check(f"{label}: incidences at which both converge", float(len(pairs)))
        check(f"{label}: change of the drag, mean", float(np.mean(change)))
        check(f"{label}: change of the drag, largest either way", max(map(abs, change)))
        check(f"{label}: largest move of transition, chords", max(abs(a["onset"][k][0]-b["onset"][k][0]) for a, b in pairs for k in (0, 1)))
    return rows, failures


STATES = {"NACA 23015, 1°, lower side": (dict(points=.15), 1., "lower"), "NACA 23018, 0°, lower side": (dict(points=.18), 0., "lower"),
          "NACA 0012, 2°, lower side": (dict(thickness=.12), 2., "lower"), "NACA 4412, −3°, upper side": (dict(camber=.04, position=.4, thickness=.12), -3., "upper")}


def states(verify):
    """Both converged states of a few cases, and the wall speed about the switch: {name: {start: (x, speed, x and N of transition)}}. With the
    treatment of transition from before switch-limits.md, which `onset_feels_switch` keeps for this: there is one state since."""
    wanted = [(name, only) for name in STATES for only in ("standard", "gentle")]

    def one(w):
        section, alpha, side = STATES[w[0]]
        if "points" in section:
            section = dict(points=spaced(sides(section["points"])))
        r = call(verify, dict(section, alpha=[alpha], only=w[1], reynolds=6e6, transition_length=.01, onset_feels_switch=True))
        if not r["converged"]:
            raise RuntimeError(f"{w}: not converged")
        x, speed = np.array(r[side]["x"]), np.array(r[side]["speed"])
        nose = int(np.argmin(x))
        return x[nose:], speed[nose:], r[side]["onset_x"], r[side]["onset_n"]

    with ThreadPoolExecutor(workers(len(wanted), 8)) as pool:
        found = dict(zip(wanted, pool.map(one, wanted)))
    for name in STATES:
        first = found[name, "standard"][2]             # the switch that lies further forward
        for only in ("standard", "gentle"):
            x, speed, onset, n = found[name, only]
            label = f"Section drag, {name}, 6 million, {only} start"
            checks.check(f"{label}: transition, x/c", onset)
            checks.check(f"{label}: amplification at transition, of 9", n)
            near = np.interp([first, first+.01], x, speed)
            checks.check(f"{label}: slope of the speed over 0.01c behind the switch of the standard start", float(near[1]-near[0])/.01)
    return found


FAMILIES = {"NACA 0012, 0°": (dict(thickness=.12), 0.), "NACA 23015, 1°": (dict(points=.15), 1.), "NACA 23018, 0°": (dict(points=.18), 0.)}
SEEDS = (5., 5.5, 6., 6.5, 7., 7.5, 8., 8.5, 9.5, 10., 11., 12., 14., 30.)


def families(verify):
    """States at a critical amplification of 9 reached from states at others, and what then happens at 30: {name: [(x lower, drag)]}. Added after the review.
    As states(), with the treatment of transition from before. one_answer.py does the same with the present one."""
    wanted = [(name, seed) for name in FAMILIES for seed in SEEDS]

    def one(w):
        section, alpha = FAMILIES[w[0]]
        if "points" in section:
            section = dict(points=spaced(sides(section["points"])))
        return call(verify, {**section, "alpha": [alpha]*3, "n_critical": [w[1], 9., 30.], "continue": True, "reynolds": 6e6, "transition_length": .01, "onset_feels_switch": True}, every=True)

    with ThreadPoolExecutor(workers(len(wanted), 8)) as pool:
        runs = dict(zip(wanted, pool.map(one, wanted)))
    out = {}
    for name in FAMILIES:
        kept, moved = [], []
        for seed in SEEDS:
            first, at9, at30 = runs[name, seed]
            if not (first["converged"] and at9["converged"]):
                continue
            kept.append((at9["lower"]["onset_x"], at9["drag"]))
            if at30["converged"]:
                moved += [abs(at30[side]["onset_x"]-at9[side]["onset_x"]) for side in ("upper", "lower") if at9[side]["onset_cause"] == "laminar_separation"]
        drags = sorted(d for _, d in kept)
        apart = 1+sum(b/a-1 > 5e-4 for a, b in zip(drags, drags[1:]))
        label = f"Section drag, {name}, smooth, 6 million, started from states at other critical amplifications"
        checks.check(f"{label}: runs that converge, of {len(SEEDS)}", float(len(kept)))
        checks.check(f"{label}: states whose drag differs by more than 0.05%", float(apart))
        checks.check(f"{label}: lowest drag", drags[0])
        checks.check(f"{label}: highest drag over the lowest - 1", drags[-1]/drags[0]-1)
        if moved:
            checks.check(f"{label}: largest move of a transition at separation when the critical amplification is then raised to 30, of {len(moved)}, chords", max(moved))
        print(name, " ".join(f"{x:.3f}/{1e4*d:.2f}" for x, d in sorted(kept)))
        out[name] = kept
    return out


def plot_states(path, found, family):
    plt = plotting.pyplot()
    shown = [name for name in STATES if "23018" not in name]
    fig, axes = plt.subplots(1, len(shown)+1, figsize=(15, 3.9), layout="constrained")
    ax = axes[-1]
    for (name, kept), color, mark in zip(family.items(), (plotting.INK, plotting.ORANGE, plotting.BLUE), "sD^"):
        x, drag = np.array(sorted(kept)).T
        ax.plot(x, 1e4*drag, mark, ms=6, color=color, label=name)
    ax.set(title="Converged states of three cases", xlabel="Transition on the lower side, x/c", ylabel="Section drag coefficient, times 10⁴")
    ax.title.set_fontsize(11)
    ax.legend(frameon=False, fontsize=8)
    ax.grid(True)
    for ax, name in zip(axes, shown):
        middle = .5*(found[name, "standard"][2]+found[name, "gentle"][2])
        for only, color, style in (("standard", plotting.BLUE, "-"), ("gentle", plotting.TEAL, "--")):
            x, speed, onset, n = found[name, only]
            part = abs(x-middle) < .16
            ax.plot(x[part], speed[part], style, lw=1.8, color=color, label=f"{only.capitalize()} start, and its switch to turbulent")
            ax.plot(onset, np.interp(onset, x, speed), "o", ms=7, color=color)
            ax.annotate(f"N = {n:.1f}", (onset, np.interp(onset, x, speed)), xytext=(6, 7), textcoords="offset points", fontsize=9)
        ax.set(title=name, xlabel="x/c")
        ax.title.set_fontsize(11)
        ax.grid(True)
    axes[0].set_ylabel("Speed at the wall over the free stream's")
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, fontsize=9, loc="outside lower left", ncols=2)
    plotting.save(fig, path)


def symmetric(verify):
    """The two starts on the NACA 0012, which has no mean line at all."""
    case = dict(thickness=.12, reynolds=6e6, transition_length=.01)
    wanted = [(a, only) for a in (0., 1., 2., 3.) for only in ("standard", "gentle")]
    with ThreadPoolExecutor(workers(len(wanted), 8)) as pool:
        found = dict(zip(wanted, pool.map(lambda w: call(verify, {**case, "alpha": [w[0]], "only": w[1]}), wanted)))
    pairs = [(found[a, "standard"], found[a, "gentle"]) for a in (0., 1., 2., 3.)]
    change = [b["drag"]/a["drag"]-1 for a, b in pairs if a["converged"] and b["converged"]]
    checks.check(f"Section drag, NACA 0012, smooth, 6 million, gentle start against the standard one, {len(change)} incidences: change of the drag, "
                 "largest either way", max(map(abs, change)))


def write(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(("section", "surface", "reynolds_millions", "lift", "drag", "measured"))
        for r in rows:
            out.writerow((r["section"], r["surface"], f"{r['reynolds_millions']:g}", f"{r['lift']:g}", f"{r['drag']:.6f}", f"{r['measured']:.6f}"))


def plot(path, found, measured, rows):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 4, figsize=(15, 4.9), layout="constrained", gridspec_kw=dict(width_ratios=(1, 1, 1, 1.05)))
    kinds = (("rough", "", plotting.ORANGE, "s", "-", "Trip at 0.08c, computed"), ("smooth", "", plotting.BLUE, "o", "-", "Predicted transition, computed"),
             ("smooth", json.dumps(dict(only="gentle")), plotting.TEAL, "D", "--", "The same from the gentle start"))
    for ax, s in zip(axes, SECTIONS):
        for surface, varied, color, mark, style, name in kinds:
            if not varied:
                lift, drag = measured[s, surface, 6.]
                fine = np.linspace(lift[0], lift[-1], 300)
                ax.plot(fine, 1e4*PchipInterpolator(lift, drag)(fine), "-", lw=.9, color=color, alpha=.5)
                ax.plot(lift, 1e4*drag, mark, ms=5.5, mfc="white", color=color, label=f"{surface.capitalize()}, measured")
            good, line = [p for p in found[s, surface, 6., varied] if not math.isnan(p["drag"])], []
            for a, b in zip([None, *good], good):
                if a and b["alpha"]-a["alpha"] > 2:    # no line over incidences that do not converge
                    line.append((math.nan, math.nan))
                line.append((b["lift"], 1e4*b["drag"]))
            ax.plot(*zip(*line), style+mark, ms=3.5, lw=1.6, color=color, label=name)
        ax.set(title=f"NACA {s}", xlabel="Section lift coefficient", xlim=(-.62, .82), ylim=(50, 150))
        ax.grid(True)
    axes[0].set_ylabel("Section drag coefficient, times 10⁴")
    ax = axes[3]
    value = {(r["section"], r["surface"], r["lift"]): (r["drag"], r["measured"]) for r in rows if r["reynolds_millions"] == 6}
    bars, labels = {0: [], 1: []}, []
    for surface in ("smooth", "rough"):
        for s in list(SECTIONS)[1:]:
            shared = [lift for lift in LIFTS if (s, surface, lift) in value and (THIN, surface, lift) in value]
            for k in (0, 1):
                bars[k].append(100*(np.mean([value[s, surface, lift][k]/value[THIN, surface, lift][k] for lift in shared])-1))
            labels.append(f"{s}\n{surface}")
    x = np.arange(len(labels))
    for k, shift, color, name in ((1, -.2, plotting.INK, "Measured"), (0, .2, plotting.TEAL, "Computed")):
        ax.bar_label(ax.bar(x+shift, bars[k], width=.36, color=color, label=name), fmt="%.1f%%", fontsize=8, padding=2)
    ax.set_xticks(x, labels, fontsize=9)
    ax.set(title="More drag than the NACA 23012\nat the same lift", ylabel="%", ylim=(0, 14))
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, fontsize=9, loc="outside lower left", ncols=5)
    ax.grid(True, axis="y")
    ax.set_axisbelow(True)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--states", type=Path)
    args = parser.parse_args()
    verify = str(args.verify.resolve())
    geometry(verify)
    found, measured = run(verify), measurements()
    for (s, surface, re, varied), points in found.items():
        print(f"NACA {s} {surface} {re:g} million {varied}", " ".join(
            f"{p['alpha']:+g}:{p['lift']:.3f}/{1e4*p['drag']:.1f}" for p in points if not math.isnan(p["drag"])))
    symmetric(verify)
    pairs, family = states(verify), families(verify)
    rows, failures = compare(found, measured)
    if args.csv:
        write(args.csv, rows)
    if args.plot:
        plot(args.plot, found, measured, rows)
    if args.states:
        plot_states(args.states, pairs, family)
    if failures:
        raise AssertionError("\n".join(failures))


if __name__ == "__main__":
    main()
