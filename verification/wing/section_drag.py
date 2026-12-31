"""The drag of the NACA 4412, 4415 and 4418 with coupled layers, against NACA Report 824, and the difference between the sections at the same lift.

Smooth sections are compared with predicted transition, rough ones with a trip at 0.08c. The limits are in section-drag-limits.md, committed
before this script was run.

    python section_drag.py aero-verify [--csv table.csv] [--plot fig.png]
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
from section_slope import table

SECTIONS = (.12, .15, .18)
LIFTS = (0., .2, .4, .6)
STEP = 2.                                              # degrees: the widest gap between converged incidences that is bridged
PANELS, BRIDGE = (400, 512, 600, 700), 4.             # 512 is the default; degrees bridged in that comparison, which has no limit
MEAN, RATIO, LEAST = .05, .03, 3                       # section-drag-limits.md
# Limits that the first run did not meet, with its values (the limits of 3a2bc38, the programs of 6235727). A change of more than KNOWN_DRIFT
# fails the test. It is as wide as in section_slope.py, because another compiler may find or lose an incidence of the NACA 4418.
# The values are those since transition no longer feels the switch (switch-limits.md). In the first run they were 0.0599866 and 0.0750579, and the
# NACA 4415 met its limit, with 0.0002.
KNOWN_UNMET = {"Section drag, NACA 4415, smooth, 6 million: mean error of the drag, either way": .052068,
               "Section drag, NACA 4418, smooth, 6 million: mean error of the drag, either way": .0933696,
               "Section drag, NACA 4418, smooth, 6 million: error of the ratio, either way": .0554319}
KNOWN_DRIFT = .005


def couple(verify, thickness, reynolds, alpha, trip, panels=None, only=None):
    case = dict(camber=.04, position=.4, thickness=thickness, reynolds=reynolds, alpha=[alpha], transition_length=.01)
    if trip:
        case["trip"] = .08
    if panels:
        case["panels"] = panels
    if only:
        case["only"] = only
    done = subprocess.run([verify, "--coupled-section"], input=json.dumps(case), capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"thickness {thickness:g}, Reynolds number {reynolds:g}, incidence {alpha:g}: {done.stderr}")
    r = json.loads(done.stdout)[0]
    good = r["converged"] and r["drag"] is not None
    return dict(alpha=alpha, lift=r["lift"] if good else math.nan, drag=r["drag"] if good else math.nan, gentle=r["gentle_start"],
                onset=[(r[side]["onset_x"], r[side]["onset_cause"]) for side in ("upper", "lower")] if good else None)


def run(verify):
    """{(thickness, surface, Reynolds number in millions): cases}, one case per call so that they share the cores."""
    wanted = [(t, surface, 6, a) for t in SECTIONS for surface in ("smooth", "rough") for a in range(-6, 9)]
    wanted += [(t, "smooth", re, a) for t in SECTIONS for re in (3, 9) for a in range(-6, 9, 2)]
    panels = [(t, n, a) for t in (SECTIONS[0], SECTIONS[-1]) for n in (*PANELS, "gentle") for a in range(-6, 4)]
    with ThreadPoolExecutor(workers(len(wanted), 8)) as pool:
        found = pool.map(lambda w: couple(verify, w[0], 1e6*w[2], float(w[3]), w[1] == "rough"), wanted)
        finer = pool.map(lambda w: couple(verify, w[0], 6e6, float(w[2]), False, *((None, "gentle") if w[1] == "gentle" else (w[1],))), panels)
        out, by_panels = {}, {}
        for (*key, _), r in zip(wanted, found):
            out.setdefault(tuple(key), []).append(r)
        for (*key, _), r in zip(panels, finer):
            by_panels.setdefault(tuple(key), []).append(r)
    return out, by_panels


def computed(points, lift, step=STEP):
    """Drag at a lift, between converged incidences at most `step` apart, or None."""
    good = [p for p in points if not math.isnan(p["drag"])]
    for a, b in zip(good, good[1:]):
        if a["lift"] <= lift <= b["lift"] and b["alpha"]-a["alpha"] <= step:
            return a["drag"]+(b["drag"]-a["drag"])*(lift-a["lift"])/(b["lift"]-a["lift"])
    return None


def measurements():
    """{(thickness, surface, Reynolds number in millions): (lift, drag) of the symbols}."""
    out = {}
    for r in table("r824_drag.csv"):
        if not r["section"].startswith("44"):
            continue
        out.setdefault((int(r["section"][2:])/100, r["surface"], int(r["reynolds_millions"])), []).append((float(r["lift"]), float(r["drag"])))
    return {key: np.array(sorted(p)).T for key, p in out.items()}


def compare(found, by_panels, measured):
    rows, failures = [], []

    def check(name, value, **limits):
        known = KNOWN_UNMET.get(name)
        try:
            checks.check(name, value, known_unmet=known is not None, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None and abs(value-known) > KNOWN_DRIFT:
            failures.append(f"{name}: {value:.6g}, and {known:.6g} is recorded")

    drag = {}
    for key, points in found.items():
        curve = PchipInterpolator(*measured[key])
        for lift in LIFTS:
            mine = computed(points, lift)
            if mine is not None:
                drag[(*key, lift)] = (mine, float(curve(lift)))
                rows.append(dict(section=f"44{round(100*key[0])}", surface=key[1], reynolds_millions=key[2], lift=lift, drag=mine, measured=float(curve(lift))))
    for (t, surface, re), points in found.items():
        if surface == "smooth" and re == 6:             # where the model puts transition, and why
            causes = [cause for p in points if p["onset"] for _, cause in p["onset"]]
            check(f"Section drag, NACA 44{round(100*t)}, smooth, 6 million: part of the transitions that are at laminar separation, of {len(causes)}",
                  causes.count("laminar_separation")/len(causes))
            for p in points:
                if p["onset"] and p["alpha"] in (-4, -2, 0, 2):
                    for side, (x, _) in zip(("upper", "lower"), p["onset"]):
                        check(f"Section drag, NACA 44{round(100*t)}, smooth, 6 million, {p['alpha']:g} degrees: transition on the {side} side, x/c", x)
        label = f"Section drag, NACA 44{round(100*t)}, {surface}, {re} million"
        both = {lift: drag[t, surface, re, lift] for lift in LIFTS if (t, surface, re, lift) in drag}
        if re == 6:
            check(f"{label}: lifts from 0 to 0.6 that can be compared, of 4", float(len(both)), above=LEAST-.5)
        for lift, (mine, theirs) in both.items():
            check(f"{label}, lift {lift:g}: drag over the measured one - 1", mine/theirs-1)
        if len(both) < LEAST:
            continue
        mean = float(np.mean([mine/theirs-1 for mine, theirs in both.values()]))
        check(f"{label}: drag over the measured one - 1, mean", mean)
        if surface == "smooth" and re == 6:
            check(f"{label}: mean error of the drag, either way", abs(mean), below=MEAN)
        if surface == "rough":
            smooth = [float(PchipInterpolator(*measured[t, "smooth", 6])(lift)) for lift in both]
            check(f"{label}: least distance of the tripped drag from the smooth and the rough one, over the rough one, below 0 outside",
                  min(min(mine-low, theirs-mine)/theirs for (mine, theirs), low in zip(both.values(), smooth)), above=0.)
        first = {lift: drag[SECTIONS[0], surface, re, lift] for lift in both if (SECTIONS[0], surface, re, lift) in drag}
        if t != SECTIONS[0] and len(first) >= LEAST:
            ratio = [np.mean([both[lift][k]/first[lift][k] for lift in first]) for k in (0, 1)]
            check(f"{label}: drag over that of the NACA 4412 at the same lift, computed", float(ratio[0]))
            check(f"{label}: drag over that of the NACA 4412 at the same lift, measured", float(ratio[1]))
            off = float(ratio[0]/ratio[1]-1)
            check(f"{label}: the computed ratio over the measured one - 1", off)
            if re == 6:
                check(f"{label}: error of the ratio, either way", abs(off), below=RATIO)
    for t in SECTIONS:
        shared = [lift for lift in LIFTS if all((t, "smooth", re, lift) in drag for re in (3, 9))]
        for k, name in enumerate(("computed", "measured")):
            if shared:
                check(f"Section drag, NACA 44{round(100*t)}, smooth: drag at 9 million over that at 3 million, {name}, mean of {len(shared)} lifts",
                      float(np.mean([drag[t, "smooth", 9, lift][k]/drag[t, "smooth", 3, lift][k] for lift in shared])))
    # How much of this depends on the number of panels. Fewer incidences converge at some counts, so wider gaps are bridged than above.
    thin, thick = SECTIONS[0], SECTIONS[-1]
    curve = {t: PchipInterpolator(*measured[t, "smooth", 6]) for t in (thin, thick)}
    mine = {(t, n, lift): computed(by_panels[t, n], lift, BRIDGE) for t in (thin, thick) for n in PANELS for lift in LIFTS}
    shared = [lift for lift in LIFTS if all(mine[t, n, lift] for t in (thin, thick) for n in PANELS)]
    print("Panels: lifts reached at every count", shared)
    for n in PANELS if shared else ():
        for t in (thin, thick):
            check(f"Section drag, NACA 44{round(100*t)}, smooth, 6 million, {n} panels: drag over the measured one - 1, mean of {len(shared)} lifts",
                  float(np.mean([mine[t, n, lift]/curve[t](lift)-1 for lift in shared])))
        ratio = [np.mean([mine[thick, n, lift]/mine[thin, n, lift] for lift in shared]), np.mean([curve[thick](lift)/curve[thin](lift) for lift in shared])]
        check(f"Section drag, NACA 4418 over NACA 4412, smooth, 6 million, {n} panels: the computed ratio over the measured one - 1", float(ratio[0]/ratio[1]-1))
        at = {p["alpha"]: p for p in by_panels[thin, n]}[-4.]
        if at["onset"]:
            check(f"Section drag, NACA 4412, smooth, 6 million, -4 degrees, {n} panels: drag", at["drag"])
            check(f"Section drag, NACA 4412, smooth, 6 million, -4 degrees, {n} panels: transition on the upper side, x/c", at["onset"][0][0])
    at = {p["alpha"]: p for p in by_panels[thin, "gentle"]}[-4.]
    check("Section drag, NACA 4412, smooth, 6 million, -4 degrees, gentle start: drag", at["drag"])
    check("Section drag, NACA 4412, smooth, 6 million, -4 degrees, gentle start: transition on the upper side, x/c", at["onset"][0][0])
    # The same cases from the other start of the program. Added with section_drag_230.py, which found that the two do not end in the same state.
    both = {(t, n): {lift: computed(by_panels[t, n], lift, BRIDGE) for lift in LIFTS} for t in (thin, thick) for n in (512, "gentle")}
    shared = [lift for lift in LIFTS if all(b[lift] for b in both.values())]
    for n, name in ((512, "default"), ("gentle", "gentle")):   # the default is the standard start, or the gentle one where that fails
        for t in (thin, thick):
            check(f"Section drag, NACA 44{round(100*t)}, smooth, 6 million, {name} start: drag over the measured one - 1, mean of {len(shared)} lifts",
                  float(np.mean([both[t, n][lift]/curve[t](lift)-1 for lift in shared])))
        ratio = [np.mean([both[thick, n][lift]/both[thin, n][lift] for lift in shared]), np.mean([curve[thick](lift)/curve[thin](lift) for lift in shared])]
        check(f"Section drag, NACA 4418 over NACA 4412, smooth, 6 million, {name} start, {len(shared)} lifts: the computed ratio over the measured one - 1",
              float(ratio[0]/ratio[1]-1))
    for t in (thin, thick):
        usual = {p["alpha"]: p for p in by_panels[t, 512] if p["onset"] and not p["gentle"]}
        pairs = [(usual[p["alpha"]], p) for p in by_panels[t, "gentle"] if p["onset"] and p["alpha"] in usual]
        label = f"Section drag, NACA 44{round(100*t)}, smooth, 6 million, gentle start against the standard one, {len(pairs)} incidences"
        check(f"{label}: change of the drag, largest either way", max(abs(b["drag"]/a["drag"]-1) for a, b in pairs))
        check(f"{label}: largest move of transition, chords", max(abs(a["onset"][k][0]-b["onset"][k][0]) for a, b in pairs for k in (0, 1)))
    return rows, failures


def write(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(("section", "surface", "reynolds_millions", "lift", "drag", "measured"))
        for r in rows:
            out.writerow((r["section"], r["surface"], r["reynolds_millions"], f"{r['lift']:g}", f"{r['drag']:.6f}", f"{r['measured']:.6f}"))


def plot(path, found, measured, rows):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 4, figsize=(15, 4.9), layout="constrained", gridspec_kw=dict(width_ratios=(1, 1, 1, 1.05)))
    kinds = (("rough", plotting.ORANGE, "s", "Rough", "Trip at 0.08c"), ("smooth", plotting.BLUE, "o", "Smooth", "Predicted transition"))
    for ax, t in zip(axes, SECTIONS):
        for surface, color, mark, theirs, mine in kinds:
            lift, drag = measured[t, surface, 6]
            fine = np.linspace(lift[0], lift[-1], 200)
            ax.plot(fine, 1e4*PchipInterpolator(lift, drag)(fine), "-", lw=.9, color=color, alpha=.5)
            ax.plot(lift, 1e4*drag, mark, ms=5.5, mfc="white", color=color, label=f"{theirs}, measured")
            good, line = [p for p in found[t, surface, 6] if not math.isnan(p["drag"])], []
            for a, b in zip([None, *good], good):
                if a and b["alpha"]-a["alpha"] > STEP:  # no line over incidences that do not converge
                    line.append((math.nan, math.nan))
                line.append((b["lift"], 1e4*b["drag"]))
            ax.plot(*zip(*line), "-"+mark, ms=4, lw=1.8, color=color, label=f"{mine}, computed")
        ax.set(title=f"NACA 44{round(100*t)}", xlabel="Section lift coefficient", xlim=(-.4, 1.35), ylim=(40, 160))
        ax.grid(True)
    axes[0].set_ylabel("Section drag coefficient, times 10⁴")
    ax = axes[3]
    x = np.arange(4)
    value = {(r["section"], r["surface"], r["lift"]): (r["drag"], r["measured"]) for r in rows if r["reynolds_millions"] == 6}
    bars, labels = {0: [], 1: []}, []
    for surface in ("smooth", "rough"):
        for section in ("4415", "4418"):
            shared = [lift for lift in LIFTS if (section, surface, lift) in value and ("4412", surface, lift) in value]
            for k in (0, 1):
                bars[k].append(100*(np.mean([value[section, surface, lift][k]/value["4412", surface, lift][k] for lift in shared])-1) if shared else math.nan)
            labels.append(f"{section}\n{surface}")
    for k, shift, color, name in ((1, -.2, plotting.INK, "Measured"), (0, .2, plotting.TEAL, "Computed")):
        ax.bar_label(ax.bar(x+shift, bars[k], width=.36, color=color, label=name), fmt="%.0f%%", fontsize=8, padding=2)
    ax.set_xticks(x, labels, fontsize=9)
    ax.set(title="More drag than the NACA 4412\nat the same lift", ylabel="%")
    ax.set_ylim(0, 19)
    ax.legend(frameon=False, fontsize=8, loc="upper right", ncols=2)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, fontsize=9, loc="outside lower left", ncols=4)
    ax.grid(True, axis="y")
    ax.set_axisbelow(True)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    (found, by_panels), measured = run(str(args.verify.resolve())), measurements()
    for (t, surface, re), points in found.items():
        print(f"NACA 44{round(100*t)} {surface} {re} million", " ".join(
            f"{p['alpha']:+g}:{p['lift']:.3f}/{1e4*p['drag']:.1f}{'g' if p['gentle'] else ''}" for p in points if not math.isnan(p["drag"])))
    rows, failures = compare(found, by_panels, measured)
    if args.csv:
        write(args.csv, rows)
    if args.plot:
        plot(args.plot, found, measured, rows)
    if failures:
        raise AssertionError("\n".join(failures))


if __name__ == "__main__":
    main()
