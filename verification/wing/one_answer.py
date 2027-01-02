"""Coupled sections with predicted transition have one answer per case, whatever the iteration starts from.

switch-limits.md says what was changed and has the limits, committed before this was run. The five sections here were not used to develop the
change. XFOIL's places of transition are a table that xfoil_reference.py wrote; XFOIL itself is not run.

    python one_answer.py aero-verify [--csv table.csv] [--plot fig.png]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import checks, plotting
from aeroflow.parallel import workers
from section_drag_230 import call, sides, spaced

SAME, SAME_ABRUPT, LEAST, SPREAD, SEEDED = .001, .005, 40, .002, 10        # switch-limits.md
FORWARD, BY_PANELS, PLACE, DRAG = .002, .02, .05, .05
BEHIND = .6                                            # a trip that transition does not reach; added after the review
# Limits that the first run did not meet (the limits and the program of e61e38d): {check: (value, how far it may move)}.
# The first is a count, 9 with the Windows compiler and 11 with the Linux one: the runs left over stop just short of the tolerance.
KNOWN_UNMET = {"One answer, NACA 2412 at 1°, 6 million, from other critical amplifications: runs that converge, of 14": (9., 2.),
               "One answer beside XFOIL: distance of transition, mean, chords": (.0586243, .005),
               "One answer beside XFOIL: difference of the drag, mean, either way": (.0898322, .005)}
SECTIONS = {"0015": (0., .15), "2412": (.02, .12), "2415": (.02, .15), "4415": (.04, .15), "23012": (None, .12)}
ALPHA, REYNOLDS = tuple(range(-4, 5)), (1, 3, 6, 9)
FAMILIES = {"23012": 0, "2412": 1, "4415": -1}
SEEDS = (5., 5.5, 6., 6.5, 7., 7.5, 8., 8.5, 9.5, 10., 11., 12., 14., 30.)
CRITICAL, FEW, PANELS = (5., 7., 9., 11.), (-2, 0, 2), (400, 512, 600, 700)
TABLE = Path(__file__).resolve().parent/"experiment"/"xfoil_transition.csv"


def section(code, panels=512):
    camber, thickness = SECTIONS.get(code, (int(code[0])/100, int(code[2:])/100))
    if camber is None:
        return dict(points=spaced(sides(thickness), panels))
    return dict(camber=camber, position=.4, thickness=thickness, panels=panels)


def runs(verify, wanted):
    """{key: rows}, the longest first so that no processor waits at the end."""
    def one(item):
        key, case = item
        return key, call(verify, {"transition_length": .01, "reynolds": 6e6, **case}, every=True)
    order = sorted(wanted.items(), key=lambda v: -len(v[1]["alpha"])/v[1].get("reynolds", 6e6))
    with ThreadPoolExecutor(workers(len(order), 8)) as pool:
        return dict(pool.map(one, order))


def cases():
    out = {}
    for code in SECTIONS:
        every = dict(section(code), alpha=[float(a) for a in ALPHA])
        few = dict(section(code), alpha=[float(a) for a in FEW])
        for only in ("standard", "gentle"):
            for m in REYNOLDS:
                out["both", code, m, only] = dict(every, reynolds=1e6*m, only=only)
            out["abrupt", code, only] = dict(every, transition_length=0., only=only)
        for m in REYNOLDS:
            out["before", code, m] = dict(every, reynolds=1e6*m, onset_feels_switch=True)
        for n in CRITICAL:
            out["critical", code, n] = dict(few, n_critical=n)
        for n in PANELS:
            out["panels", code, n] = dict(section(code, n), alpha=few["alpha"])
        for feels in (True, False):
            out["trip", code, feels] = dict(few, alpha=[-3., 0., 3.], trip=.02, onset_feels_switch=feels)
        out["behind", code] = dict(few, reynolds=3e6, trip=BEHIND)
    for code, alpha in FAMILIES.items():
        for seed in SEEDS:
            for feels in (True, False):
                out["seeded", code, seed, feels] = {**section(code), "alpha": [float(alpha)]*2, "n_critical": [seed, 9.], "continue": True, "onset_feels_switch": feels}
    for code in {r["section"] for r in xfoil()}:
        out["xfoil", code] = dict(section(code), alpha=[float(a) for a in FEW])
    return out


def xfoil():
    with TABLE.open(encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


FAILURES = []


def check(name, value, at_most=None, at_least=None):
    """Records every value, and goes on when a limit is missed, so that the first run shows all of them."""
    known = KNOWN_UNMET.get(name)
    if known and abs(value-known[0]) > known[1]:
        FAILURES.append(f"{name}: {value:.6g}, and {known[0]:.6g} is recorded")
    try:
        checks.check(name, value, below=at_most, above=None if at_least is None else at_least-1e-9, known_unmet=known is not None)
    except AssertionError as e:
        FAILURES.append(str(e))
    print(f"{name}: {value:.6g}"+("" if at_most is None else f"  (below {at_most:g})")+("" if at_least is None else f"  (at least {at_least:g})"))


def holds(name, true):
    check(name, float(true), at_least=1.)


def apart(a, b):
    return [abs(p["drag"]/q["drag"]-1) for p, q in zip(a, b) if p["converged"] and q["converged"]]


def compare(found):
    rows = []
    for m in REYNOLDS:
        count = dict(before=0, after=0)
        gaps = []
        for code in SECTIONS:
            a, b = (found["both", code, m, only] for only in ("standard", "gentle"))
            gaps += apart(a, b)
            count["after"] += sum(p["converged"] or q["converged"] for p, q in zip(a, b))
            count["before"] += sum(p["converged"] for p in found["before", code, m])
        label = f"One answer, {m} million"
        check(f"{label}: cases that converge before the change, of 45", float(count["before"]))
        check(f"{label}: cases that converge, of 45", float(count["after"]), **(dict(at_least=float(max(LEAST, count["before"]))) if m > 1 else {}))
        check(f"{label}: cases that converge from both starts, of 45", float(len(gaps)))
        if gaps:
            check(f"{label}: largest difference of the drag between the two starts", max(gaps), at_most=SAME)
        rows.append((m, count["before"], count["after"], len(gaps), max(gaps, default=0.)))
    gaps = [g for code in SECTIONS for g in apart(found["abrupt", code, "standard"], found["abrupt", code, "gentle"])]
    check("One answer, 6 million, no transition length: largest difference of the drag between the two starts", max(gaps), at_most=SAME_ABRUPT)
    check("One answer, 6 million, no transition length: cases that converge from both starts, of 45", float(len(gaps)))

    for code, alpha in FAMILIES.items():
        label = f"One answer, NACA {code} at {alpha}°, 6 million, from other critical amplifications"
        for feels in (True, False):
            drag = [at9["drag"] for seed in SEEDS for first, at9 in [found["seeded", code, seed, feels]] if first["converged"] and at9["converged"]]
            when = " before the change" if feels else ""
            check(f"{label}: runs that converge{when}, of {len(SEEDS)}", float(len(drag)), **({} if feels else dict(at_least=float(SEEDED))))
            if drag:
                check(f"{label}: highest drag over the lowest - 1{when}", max(drag)/min(drag)-1, **({} if feels else dict(at_most=SPREAD)))

    forward, pairs, share = 0., 0, 0
    for code in SECTIONS:
        for k in range(len(FEW)):
            at = [found["critical", code, n][k] for n in CRITICAL]
            for a, b in zip(at, at[1:]):
                if a["converged"] and b["converged"]:
                    for side in ("upper", "lower"):
                        move = b[side]["onset_x"]-a[side]["onset_x"]
                        forward, pairs, share = max(forward, -move), pairs+1, share+(move > FORWARD)
    check(f"One answer, 6 million: furthest that transition moves forward when the critical amplification is raised, of {pairs}, chords", forward, at_most=FORWARD)
    check("One answer, 6 million: part of those that move back by more than 0.002c", share/pairs)

    change = {n: [p["drag"]/q["drag"]-1 for code in SECTIONS for p, q in zip(found["panels", code, n], found["panels", code, 512])
                  if p["converged"] and q["converged"]] for n in PANELS if n != 512}
    for n, moved in change.items():
        check(f"One answer, 6 million, {n} panels: change of the drag against 512, largest either way, of {len(moved)}", max(map(abs, moved)), at_most=BY_PANELS)
        check(f"One answer, 6 million, {n} panels: change of the drag against 512, mean", float(np.mean(moved)))
    holds("One answer: runs with a trip at 0.02c give the same digits as before the change",
          all(found["trip", code, True] == found["trip", code, False] for code in SECTIONS))

    # A trip behind transition plays no part, so the case has to give what it gives without one. The first version failed on most of these.
    pairs = [(p, q) for code in SECTIONS for p, q in zip(found["behind", code], [found["both", code, 3, "standard"][ALPHA.index(a)] for a in FEW])
             if q["converged"] and max(q["upper"]["onset_x"], q["lower"]["onset_x"]) < BEHIND]
    check("One answer, 3 million, trip at 0.6c behind transition: cases that converge without the trip", float(len(pairs)))
    check("One answer, 3 million, trip at 0.6c behind transition: of these, cases that fail with it", float(sum(not p["converged"] for p, _ in pairs)), at_most=.5)
    check("One answer, 3 million, trip at 0.6c behind transition: largest difference of the drag from that without a trip", max(apart(*zip(*pairs))), at_most=SAME)

    place, drag, shown = [], [], []
    for r in xfoil():
        p = found["xfoil", r["section"]][FEW.index(int(float(r["alpha"])))]
        if not p["converged"]:
            continue
        both = [p[side]["onset_x"]-float(r[side]) for side in ("upper", "lower")]
        place += both
        drag.append(p["drag"]/float(r["drag"])-1)
        shown += [(r["section"], float(r["alpha"]), side, p[side]["onset_x"], float(r[side])) for side in ("upper", "lower")]
        name = f"One answer beside XFOIL, NACA {r['section']} at {float(r['alpha']):g}°"
        check(f"{name}: transition less XFOIL's, upper side, chords", both[0])
        check(f"{name}: transition less XFOIL's, lower side, chords", both[1])
        check(f"{name}: drag over XFOIL's - 1", drag[-1])
        check(f"{name}: lift less XFOIL's", p["lift"]-float(r["lift"]))
    check("One answer beside XFOIL: cases compared, of 9", float(len(drag)))
    check("One answer beside XFOIL: distance of transition, mean, chords", float(np.mean(np.abs(place))), at_most=PLACE)
    check("One answer beside XFOIL: transition less XFOIL's, mean, chords", float(np.mean(place)))
    check("One answer beside XFOIL: difference of the drag, mean, either way", abs(float(np.mean(drag))), at_most=DRAG)
    check("One answer beside XFOIL: difference of the drag, mean", float(np.mean(drag)))
    return rows, shown


def plot(path, found, shown):
    plt = plotting.pyplot()
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
    for (code, alpha), color, mark in zip(FAMILIES.items(), (plotting.INK, plotting.ORANGE, plotting.BLUE), "sD^"):
        for feels in (True, False):
            kept = [at9 for seed in SEEDS for first, at9 in [found["seeded", code, seed, feels]] if first["converged"] and at9["converged"]]
            left.plot([p["lower"]["onset_x"] for p in kept], [1e4*p["drag"] for p in kept], mark, color=color, ls="none", ms=6 if feels else 9,
                      mfc="none" if feels else color, label=f"NACA {code}, {alpha}°"+(", before" if feels else ""))
    left.set(xlabel="transition on the lower side, x/c", ylabel="drag coefficient × 10⁴", title="From 14 other critical amplifications")
    left.legend(fontsize=8)
    for side, mark, color in (("upper", "o", plotting.BLUE), ("lower", "s", plotting.ORANGE)):
        right.plot([x for _, _, s, _, x in shown if s == side], [m for _, _, s, m, _ in shown if s == side], mark, color=color, ls="none", label=f"{side} side")
    right.plot([0, 1], [0, 1], color=plotting.INK, lw=.8)
    right.set(xlabel="transition in XFOIL, x/c", ylabel="transition here, x/c", title="NACA 0012, 2412, 4415 at −2°, 0°, 2°", xlim=(0, 1), ylim=(0, 1), aspect="equal")
    right.legend(fontsize=8)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    found = runs(str(Path(args.verify).resolve()), cases())
    rows, shown = compare(found)
    if args.csv:
        with args.csv.open("w", encoding="utf-8", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(("reynolds_millions", "converged_before", "converged", "from_both_starts", "largest_difference_of_drag"))
            out.writerows((m, b, a, n, f"{g:.6f}") for m, b, a, n, g in rows)
    if args.plot:
        plot(args.plot, found, shown)
    if FAILURES:
        raise AssertionError("\n".join(FAILURES))


if __name__ == "__main__":
    main()
