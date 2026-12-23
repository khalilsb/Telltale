"""The two starts of the coupled section: what each finds, and whether they agree (#100).

A coupled section begins with the standard start and, if that fails, with a gentler one. The limits are in
coupled-start-limits.md, committed before this script was run. Two sets of sections are run:

- the development set, on which the gentle start was chosen: nothing measured on it tests that start, except that a
  case the standard start finds must not change when the gentle one is allowed behind it. Both sides of that are this
  program's: it guards the fallback, not the standard start itself;
- a second set of eight families that had not been run when the limits were written.

For each case: both starts allowed, the standard start alone, and, where the standard start finds the case, the gentle
start alone. On the second set a case that only the gentle start finds is also continued from its converged neighbour
1 degree lower, and two families are solved again for the lift that was found.

    python coupled_start.py aero-verify [--csv table.csv] [--plot fig.png]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess

import _aeroflow  # noqa: F401
from aeroflow import checks, plotting
from aeroflow.parallel import workers

LAYER = dict(trip=.08, transition_length=.01)
DEVELOPMENT = [dict(set="development", family=f"NACA {round(100*c)}{4 if c else 0}{round(100*t):02d}", camber=c, position=.4,
                    thickness=t, reynolds=4e6, alphas=[-4., -2., 0., 2., 4., 6., 8.])
               for c in (0., .02, .04) for t in (.12, .15, .18, .21, .24)]
STEPS = [float(a) for a in range(-4, 9)]
SECOND = [dict(set="second", family=name, camber=c, position=p, thickness=t, reynolds=re, alphas=STEPS) for name, c, p, t, re in (
    ("NACA 4414.7", .04, .4, .147, 4e6), ("NACA 4418.4", .04, .4, .184, 4e6), ("NACA 4420", .04, .4, .20, 4e6),
    ("NACA 4422.1", .04, .4, .221, 4e6), ("3% camber at 0.3c, 17% thick", .03, .3, .17, 4e6), ("NACA 6414", .06, .4, .14, 4e6),
    ("NACA 4415, 1 million", .04, .4, .15, 1e6), ("NACA 0018, 10 million", 0., .4, .18, 1e7))]
BY_LIFT = ("NACA 4418.4", "3% camber at 0.3c, 17% thick")
FOUND, SHAPE, LIFT, ANGLE = 60, 2.3, .002, .02          # coupled-start-limits.md
# The closure's attached branch ends where the energy shape factor has its minimum, at H = 3 + 400/Re_theta
# (src/turbulent.hpp). Re_theta is 1 to 2 times 10^4 at these trailing edges.
BRANCH_END = 3.03
# Limits of coupled-start-limits.md that the first run did not meet, with the values of that run. A change of more
# than KNOWN_DRIFT fails the test.
KNOWN_UNMET = {
    # 4 degrees fails between 3 and 5 degrees, which converge (first run: the program and the limits of 1635af6).
    "Coupled start, 3% camber at 0.3c, 17% thick: incidences that fail between two that converge": 1.,
}
KNOWN_DRIFT = .002
FAILED = 4000                                          # updates of all the cases that neither start finds (issue #103)


def couple(verify, family, **item):
    """Coupled sections from aero-verify, one per incidence or lift, without the long arrays."""
    case = {k: family[k] for k in ("camber", "position", "thickness", "reynolds")} | LAYER | item
    done = subprocess.run([verify, "--coupled-section"], input=json.dumps(case), capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(done.stderr)
    out = []
    for r in json.loads(done.stdout):
        ends = [r[side]["shape"][-1] for side in ("upper", "lower") if r[side]["shape"]]
        out.append(dict(converged=r["converged"], gentle=r["gentle_start"], updates=r["updates"], alpha=r["alpha"], lift=r["lift"],
                        shape=max(ends) if r["converged"] else math.nan, failure=r["failure"]))
    return out


def study(verify, families):
    """Rows of the table, one per case, with what each start gives."""
    def both(f): return couple(verify, f, alpha=f["alphas"])
    def standard(f): return couple(verify, f, alpha=f["alphas"], only="standard")
    with ThreadPoolExecutor(workers(2*len(families))) as pool:
        first, alone = pool.map(both, families), pool.map(standard, families)
        first, alone = list(first), list(alone)

    rows = []
    for f, with_both, with_standard in zip(families, first, alone):
        for a, r, s in zip(f["alphas"], with_both, with_standard):
            found = "none" if not r["converged"] else "gentle" if r["gentle"] else "standard"
            rows.append(dict(set=f["set"], family=f["family"], camber=f["camber"], position=f["position"], thickness=f["thickness"],
                             reynolds=f["reynolds"], alpha=a, found=found, lift=r["lift"] if r["converged"] else math.nan,
                             shape=r["shape"], updates=r["updates"], standard_converged=s["converged"],
                             standard_lift=s["lift"] if s["converged"] else math.nan, standard_updates=s["updates"],
                             gentle_lift=math.nan, continued_lift=math.nan, alpha_by_lift=math.nan))
    by_family = {f["family"]: f for f in families}

    def gentle(row):
        r, = couple(verify, by_family[row["family"]], alpha=[row["alpha"]], only="gentle")
        return r["lift"] if r["converged"] else math.nan

    def continued(row):
        below, here = couple(verify, by_family[row["family"]], alpha=[row["alpha"]-1, row["alpha"]], **{"continue": True})
        return here["lift"] if below["converged"] and here["converged"] and not here["gentle"] else math.nan

    def by_lift(row):
        r, = couple(verify, by_family[row["family"]], lift=[row["lift"]])
        return r["alpha"] if r["converged"] else math.nan

    easy = [r for r in rows if r["found"] == "standard"]
    lower = {(r["family"], r["alpha"]) for r in rows if r["found"] != "none"}
    hard = [r for r in rows if r["set"] == "second" and r["found"] == "gentle" and (r["family"], r["alpha"]-1) in lower]
    again = [r for r in rows if r["family"] in BY_LIFT and r["found"] != "none"]
    with ThreadPoolExecutor(workers(len(easy)+len(hard)+len(again))) as pool:
        jobs = [(pool.map(gentle, easy), easy, "gentle_lift"), (pool.map(continued, hard), hard, "continued_lift"),
                (pool.map(by_lift, again), again, "alpha_by_lift")]
        for values, target, key in jobs:
            for row, value in zip(target, values):
                row[key] = value
    return rows


def compare(rows):
    """Every check; the unmet limits are returned together, so that one does not hide the others."""
    failures = []

    def check(name, value, **limits):
        known = KNOWN_UNMET.get(name)
        try:
            checks.check(name, value, known_unmet=known is not None, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None and abs(value-known) > KNOWN_DRIFT:
            failures.append(f"{name}: {value:.6g}, and {known:.6g} in the first run")

    for name in ("development", "second"):
        mine = [r for r in rows if r["set"] == name]
        label = f"Coupled start, {name} set"
        # The standard start's answers, alone and with the gentle one behind it.
        moved = [r for r in mine if r["standard_converged"]
                 and not (r["found"] == "standard" and r["lift"] == r["standard_lift"] and r["updates"] == r["standard_updates"])]
        lost = [r for r in mine if r["found"] == "standard" and not r["standard_converged"]]
        check(f"{label}: cases of the standard start whose lift or updates change when the gentle start is allowed",
              float(len(moved)+len(lost)), below=.5)
        counts = {k: sum(r["found"] == k for r in mine) for k in ("standard", "gentle", "none")}
        check(f"{label}: cases found by the standard start, of {len(mine)}", float(counts["standard"]))
        check(f"{label}: cases found with both starts allowed, of {len(mine)}", float(counts["standard"]+counts["gentle"]),
              **(dict(above=FOUND-.5) if name == "development" else {}))
        for start in ("standard", "gentle"):
            shapes = [r["shape"] for r in mine if r["found"] == start]
            check(f"{label}: largest shape factor at the trailing edge that the {start} start finds", max(shapes, default=0.))
            check(f"{label}: most updates of a case found by the {start} start", float(max((r["updates"] for r in mine if r["found"] == start), default=0)))
        both = [r for r in mine if r["found"] == "standard" and not math.isnan(r["gentle_lift"])]
        check(f"{label}: cases that the standard start finds and the gentle start alone does not",
              float(sum(r["found"] == "standard" and math.isnan(r["gentle_lift"]) for r in mine)))
        check(f"{label}: cases compared between the gentle start alone and the standard start", float(len(both)), above=.5)
        check(f"{label}: lift with the gentle start alone less with the standard start, largest of {len(both)}",
              max((abs(r["gentle_lift"]-r["lift"]) for r in both), default=0.), below=LIFT)

    # What a case costs that neither start finds: a strip of a wing that fails pays it on every pass (issue #103).
    lost = [r["updates"] for r in rows if r["found"] == "none"]
    check(f"Coupled start, both sets: updates of the {len(lost)} cases that neither start finds, summed", float(sum(lost)), below=FAILED+.5)
    check("Coupled start, both sets: most updates of a case that neither start finds", float(max(lost, default=0)))

    second = [r for r in rows if r["set"] == "second"]
    for family in dict.fromkeys(r["family"] for r in second):
        mine = [r for r in second if r["family"] == family]
        found = [i for i, r in enumerate(mine) if r["found"] != "none"]
        holes = sum(r["found"] == "none" for r in mine[found[0]:found[-1]]) if found else 0
        check(f"Coupled start, {family}: incidences that fail between two that converge", float(holes), below=.5)
        check(f"Coupled start, {family}: incidences found by the standard start, of {len(mine)}",
              float(sum(r["found"] == "standard" for r in mine)))
        check(f"Coupled start, {family}: incidences found with both starts allowed, of {len(mine)}", float(len(found)))
        if any(r["found"] != "standard" for r in mine):
            check(f"Coupled start, {family}: largest shape factor at the trailing edge among the cases found",
                  max((r["shape"] for r in mine if r["found"] != "none"), default=0.), above=SHAPE)
    lower = {(r["family"], r["alpha"]) for r in second if r["found"] != "none"}
    hard = [r for r in second if r["found"] == "gentle" and (r["family"], r["alpha"]-1) in lower]
    continued = [r for r in second if not math.isnan(r["continued_lift"])]
    check("Coupled start, second set: cases only the gentle start finds that have a converged neighbour 1 degree lower", float(len(hard)))
    check(f"Coupled start, second set: of those, cases whose run continued from the neighbour converges, of {len(hard)}",
          float(len(continued)), above=.5)
    check(f"Coupled start, second set: lift from the gentle start less continued from 1 degree lower, largest of {len(continued)}",
          max((abs(r["continued_lift"]-r["lift"]) for r in continued), default=0.), below=LIFT)
    again = [r for r in second if r["family"] in BY_LIFT and r["found"] != "none"]
    solved = [r for r in again if not math.isnan(r["alpha_by_lift"])]
    check(f"Coupled start, second set: cases solved again for their lift that converge, of {len(again)}", float(len(solved)), above=.5)
    check(f"Coupled start, second set: incidence found for the lift less the incidence, degrees, largest of {len(solved)}",
          max((abs(r["alpha_by_lift"]-r["alpha"]) for r in solved), default=0.), below=ANGLE)
    return failures


def plot(rows, path):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.2), layout="constrained")
    marks = {"standard": dict(marker="o", ms=9, color=plotting.BLUE, label="Found by the standard start"),
             "gentle": dict(marker="s", ms=8, color=plotting.ORANGE, label="Found only by the gentle start"),
             "none": dict(marker="x", ms=6, color="0.55", mew=1.2, label="Not found")}
    development = [r for r in rows if r["set"] == "development"]
    for ax, camber in zip(axes.flat, (0., .02, .04)):
        for kind, style in marks.items():
            mine = [r for r in development if r["camber"] == camber and r["found"] == kind]
            ax.plot([r["alpha"] for r in mine], [100*r["thickness"] for r in mine], ls="", **style)
        ax.set(xlabel="Incidence (degrees)", ylabel="Thickness (% of chord)", xticks=range(-4, 9, 2), yticks=range(12, 25, 3),
               xlim=(-5, 9), ylim=(10, 26), title=f"{100*camber:g}% camber" if camber else "No camber")
        ax.grid(True)
    axes[0, 0].legend(frameon=False, fontsize=8, loc="upper center", ncols=3, columnspacing=1., handletextpad=.3)
    ax = axes[1, 1]
    for thickness in (.12, .15, .18, .21):
        mine = [r for r in development if r["camber"] == .04 and r["thickness"] == thickness and r["found"] != "none"]
        if not mine:
            continue
        ax.plot([r["alpha"] for r in mine], [r["shape"] for r in mine], "-", color="0.35", lw=1.2, zorder=1)
        for kind in ("standard", "gentle"):
            style = {k: v for k, v in marks[kind].items() if k != "label"}
            ax.plot([r["alpha"] for r in mine if r["found"] == kind], [r["shape"] for r in mine if r["found"] == kind], ls="", **style)
        ax.annotate(f"NACA 44{round(100*thickness)}", (mine[-1]["alpha"], mine[-1]["shape"]), xytext=(6, 4),
                    textcoords="offset points", fontsize=8)
    ax.axhline(BRANCH_END, color="0.35", lw=1., ls="--")
    ax.annotate("The attached branch of the closure ends", (-5, BRANCH_END), xytext=(4, -11), textcoords="offset points", fontsize=8)
    ax.set(xlabel="Incidence (degrees)", ylabel="Largest shape factor at the trailing edge", xticks=range(-4, 9, 2), xlim=(-5, 9),
           ylim=(1.6, 3.2), title="4% camber: how close the layer is to separating")
    ax.grid(True)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    rows = study(str(args.verify.resolve()), DEVELOPMENT+SECOND)
    for r in rows:
        print(f"{r['set']:12s} {r['family']:30s} {r['alpha']:+5.1f} {r['found']:9s} lift {r['lift']:+.5f} H {r['shape']:.3f} "
              f"updates {r['updates']:3d} gentle alone {r['gentle_lift']:+.5f} continued {r['continued_lift']:+.5f} by lift {r['alpha_by_lift']:+.4f}")
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            columns = [k for k in rows[0] if k not in ("standard_converged", "standard_lift")]
            out = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n", extrasaction="ignore", quoting=csv.QUOTE_NONNUMERIC)
            out.writeheader()
            out.writerows([{k: float(f"{v:.6g}") if isinstance(v, float) and not math.isnan(v) else "" if isinstance(v, float) else v
                            for k, v in r.items()} for r in rows])
    if args.plot:
        plot(rows, args.plot)
    failures = compare(rows)
    if failures:
        raise AssertionError("\n".join(failures))


if __name__ == "__main__":
    main()
