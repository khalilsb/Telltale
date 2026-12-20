"""Wing strips whose layers displace the flow: do they lose the lift they should? (#75)

The limits are in coupled-limits.md, committed before the first coupled run. Checks, in order:

- One section against the cut-cell solver coupled in two dimensions (verification/airfoil/coupled.csv):
  NACA 0012 from 0 to 5 degrees and NACA 2412 at 0, 2 and 4 degrees, the latter with its wake along the
  bisector of the trailing edge, as on the wing, and along the chord line. The direction alone changes the
  lift lost by up to 1.6 points, so both solvers must be given the same one.
- The same section with other panels and wakes.
- An elliptic wing of aspect ratio 20 against Prandtl's lifting line with the coupled section's lift curve.
- The same wing at Reynolds numbers from 3 to 24 million.

That no displacement gives the one-way wing is checked by tests/cpp/wing.cpp.

    python coupled_wing.py aero-wing aero-verify [--quick] [--csv table.csv] [--plot fig.png]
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
from aeroflow import plotting, wing
from aeroflow.checks import check
from aeroflow.parallel import workers

REFERENCE = Path(__file__).resolve().parents[1]/"airfoil/coupled.csv"
CELLS = 320
LAYER = dict(reynolds=6e6, trip=.05, transition_length=.01)
SECTIONS = {"NACA 0012": dict(thickness=.12), "NACA 2412": dict(thickness=.12, camber=.02, position=.4)}
# Groups of the table: section, wake, and the angle of that wake to the chord line if it is not the bisector.
GROUPS = {"incidence": ("NACA 0012", "bisector", {}), "camber bisector": ("NACA 2412", "bisector", {}),
          "camber": ("NACA 2412", "chord line", dict(wake_angle=0.))}
POINT, DRAG, LIFTING_LINE = .01, .05, .003          # coupled-limits.md
CHANGES = {"as above": {}, "tail panel 0.006": dict(tail=.006), "tail panel 0.002": dict(tail=.002),
           "nose panel 0.0005": dict(nose=.0005), "nose panel 0.002": dict(nose=.002), "768 panels": dict(panels=768),
           "20 wake intervals": dict(wake_intervals=20), "80 wake intervals": dict(wake_intervals=80),
           "wake 1 chord": dict(wake_length=1., wake_intervals=80)}
ASPECT, ALPHA, LATTICE = 20, 4., (40, 4)            # degrees; spanwise, chordwise
REYNOLDS = (3e6, 6e6, 12e6, 24e6)


def couple(verify, **item):
    """Coupled sections from aero-verify, one per incidence or lift."""
    done = subprocess.run([verify, "--coupled-section"], input=json.dumps(item), capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(done.stderr)
    return json.loads(done.stdout)


def lost(result):
    return 1-result["lift"]/result["lift_one_way"]


def reference():
    """{group: {incidence: (inviscid lift, coupled lift, drag)}}, means of two grid positions."""
    with REFERENCE.open(encoding="utf-8") as stream:
        rows = [r for r in csv.DictReader(stream) if int(r["cells"]) == CELLS and r["status"] == "criteria_met"]
    out = {}
    for group in GROUPS:
        mine = {}
        for r in rows:
            if r["group"] == group:
                mine.setdefault(float(r["name"].split()[0]), []).append([float(r[k]) for k in ("inviscid_lift", "lift", "drag")])
        assert mine and all(len(v) == 2 for v in mine.values()), group
        out[group] = {a: np.mean(v, axis=0) for a, v in sorted(mine.items()) if group == "incidence" or a != 3}
    return out                              # 3 degrees is only a step on the way to 4 for NACA 2412


def sections(verify, table):
    known = reference()
    with ThreadPoolExecutor(len(known)) as pool:
        runs = {group: pool.submit(couple, verify, **SECTIONS[GROUPS[group][0]], **LAYER, **GROUPS[group][2], alpha=list(rows))
                for group, rows in known.items()}
    for group, run in runs.items():
        section, wake, _ = GROUPS[group]
        for (alpha, (inviscid, lift, drag)), r in zip(known[group].items(), run.result()):
            name = f"{section} strip, wake along the {wake}, {alpha:g} degrees"
            check(f"{name}: converged", float(r["converged"]), above=.5)
            lifting = alpha or section != "NACA 0012"
            here, there = (lost(r), 1-lift/inviscid) if lifting else (0., 0.)
            if lifting:
                check(f"{name}: part of the lift lost", here, reference=there, below=POINT)
            check(f"{name}: drag / cut cells - 1", r["drag"]/drag-1, below=DRAG)
            table.append(dict(group=group, name=f"{section}, {wake}", value=alpha, lost=here, reference=there,
                              drag=r["drag"], reference_drag=drag))


def changes(verify, table):
    cases = [("NACA 0012", 2.), ("NACA 2412", 0.)]
    jobs = [(section, alpha, name) for section, alpha in cases for name in CHANGES]

    def one(job):
        section, alpha, name = job
        r, = couple(verify, **SECTIONS[section], **LAYER, **CHANGES[name], alpha=[alpha])
        return r
    with ThreadPoolExecutor(workers(len(jobs))) as pool:
        for (section, alpha, name), r in zip(jobs, pool.map(one, jobs)):
            check(f"{section} strip, {alpha:g} degrees, {name}: converged", float(r["converged"]), above=.5)
            check(f"{section} strip, {alpha:g} degrees, {name}: part of the lift lost", lost(r))
            table.append(dict(group=f"{section} changes", name=name, value=alpha, lost=lost(r), reference=math.nan,
                              drag=r["drag"], reference_drag=math.nan))


def elliptic(aspect, reynolds):
    return dict(wing.elliptic(aspect, *LATTICE, alpha=(ALPHA,)),
                boundary_layer=dict(section_thickness=.12, reynolds=reynolds, trip_x_over_c=LAYER["trip"],
                                    transition_length_over_c=LAYER["transition_length"], coupling="displacement"))


def lifting_line(verify, aspect, reynolds):
    """Part of the lift lost by Prandtl's lifting line, and the incidence its sections lose, in degrees against y.

    At each station the coupled section at that chord's Reynolds number says how much more
    incidence it needs for its lift than without layers; the line is solved again with that taken off."""
    span = 2.
    root = 4*span/(math.pi*aspect)
    mean = root*math.pi/4

    def chord(y):
        return root*np.sqrt(np.maximum(0., 1-(2*y/span)**2))
    y = span/2*np.sin(np.linspace(0, math.radians(75), 11))
    lifts = [.25, .3, .35, .4, .45]

    def curve(at):
        rows = couple(verify, **SECTIONS["NACA 0012"], **dict(LAYER, reynolds=reynolds*chord(at)/mean), lift=lifts)
        assert all(r["converged"] for r in rows), f"section at y = {at:.3f}"
        return [r["alpha"]-r["alpha_one_way"] for r in rows]
    with ThreadPoolExecutor(workers(len(y))) as pool:
        curves = np.array(list(pool.map(curve, y)))
    lowered = np.zeros(len(y))
    plain = wing.glauert(chord, span, math.radians(ALPHA))[0]
    for _ in range(50):
        cl, _, _, _, circulation = wing.glauert(chord, span, math.radians(ALPHA),
                                                twist=lambda at: -np.radians(np.interp(np.abs(at), y, lowered)))
        local = 2*circulation(y)/chord(y)
        new = np.array([np.interp(v, lifts, c) for v, c in zip(local, curves)])
        if np.abs(new-lowered).max() < 1e-9:
            return 1-cl/plain, y, new
        lowered = new
    raise RuntimeError("the lifting line did not settle")


def wings(aero_wing, verify, table, quick):
    numbers = REYNOLDS[1:2] if quick else REYNOLDS
    found, spans = [], {}
    for reynolds in numbers:
        point = wing.run(aero_wing, elliptic(ASPECT, reynolds))["points"][0]
        coupling = point["boundary_layer"]["coupling"]
        line, y, lowered = lifting_line(verify, ASPECT, reynolds)
        mine = 1-point["far_field"]["lift"]/coupling["one_way"]["far_field"]["lift"]
        name = f"Elliptic wing, aspect ratio {ASPECT}, {ALPHA:g} degrees, Reynolds number {reynolds/1e6:g} million"
        check(f"{name}: area whose layers are coupled", coupling["coupled_area_fraction"], above=.99)
        check(f"{name}: part of the lift lost", mine, reference=line, **(dict(below=LIFTING_LINE) if reynolds == 6e6 else {}))
        check(f"{name}: passes", coupling["passes"])
        found.append(mine)
        spans[reynolds] = point["boundary_layer"]["strips"], y, lowered
        table.append(dict(group="elliptic", name=f"{reynolds:g}", value=ALPHA, lost=mine, reference=line,
                          drag=point["boundary_layer"]["marched"]["profile_drag"], reference_drag=math.nan))
    for a, b, low, high in zip(found, found[1:], numbers, numbers[1:]):
        check(f"Elliptic wing: part of the lift lost at {low/1e6:g} less at {high/1e6:g} million", a-b, above=0.)
    return spans


def plot(table, spans, path):
    plt = plotting.pyplot()
    fig, ((left, change), (span, trend)) = plt.subplots(2, 2, figsize=(11, 8.2), layout="constrained")
    for group, color, dash in (("incidence", plotting.BLUE, "-"), ("camber bisector", plotting.ORANGE, "-"),
                               ("camber", plotting.ORANGE, "--")):
        rows = [r for r in table if r["group"] == group and (r["value"] or group != "incidence")]
        alpha, name = [r["value"] for r in rows], rows[0]["name"].replace("NACA 0012, bisector", "NACA 0012")
        left.plot(alpha, [100*r["reference"] for r in rows], dash, color=color, lw=1.4, label=f"{name}: cut cells")
        left.plot(alpha, [100*r["lost"] for r in rows], "o", color=color, ms=6,
                  mfc=color if dash == "-" else "white", label=f"{name}: strip")
    left.set(xlabel="Incidence (degrees)", ylabel="Part of the inviscid lift lost (%)", ylim=(0, 15),
             title="One section, Reynolds number 6 million")
    left.legend(frameon=False, fontsize=8, loc="lower left")
    names = list(CHANGES)
    for section, color in (("NACA 0012", plotting.BLUE), ("NACA 2412", plotting.ORANGE)):
        rows = {r["name"]: r for r in table if r["group"] == f"{section} changes"}
        change.plot([100*rows[n]["lost"] for n in names], range(len(names)), "o", color=color, ms=6,
                    label=f"{section}, {rows[names[0]]['value']:g}°")
    change.set(yticks=range(len(names)), yticklabels=names, xlim=(0, 15), xlabel="Part of the inviscid lift lost (%)",
               title="The strip: one change at a time")
    change.invert_yaxis()
    change.legend(frameon=False, fontsize=8, loc="lower left")
    strips, y, lowered = spans[6e6]
    good = [s for s in strips if s["y"] > 0 and s["failure"] is None]
    span.plot([s["y"] for s in good], [s["incidence_lowered"] for s in good], "o", ms=4, color=plotting.BLUE, label="Lattice strips")
    span.plot(y, lowered, "-", lw=1.4, color=plotting.ORANGE, label="Lifting line")
    span.set(xlabel="Distance from the root / semispan", ylabel="Incidence lost to the layers (degrees)", ylim=(0, None),
             title=f"Elliptic wing, aspect ratio {ASPECT}, {ALPHA:g}°, 6 million")
    span.legend(frameon=False, fontsize=8, loc="lower right")
    rows = [r for r in table if r["group"] == "elliptic"]
    millions = [float(r["name"])/1e6 for r in rows]
    trend.semilogx(millions, [100*r["lost"] for r in rows], "o", ms=6, color=plotting.BLUE, label="Lattice strips")
    trend.semilogx(millions, [100*r["reference"] for r in rows], "-", lw=1.4, color=plotting.ORANGE, label="Lifting line")
    trend.set(xlabel="Reynolds number on the mean chord (millions)", ylabel="Part of the one-way lift lost (%)", ylim=(0, 8),
              xticks=millions, xticklabels=[f"{m:g}" for m in millions], title="The same wing at other Reynolds numbers")
    trend.minorticks_off()
    trend.legend(frameon=False, fontsize=8, loc="lower left")
    for ax in (left, change, span, trend):
        ax.grid(True)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("wing", type=Path, help="aero-wing")
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("--quick", action="store_true", help="one Reynolds number, for CTest")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path, help="needs the full study")
    args = parser.parse_args()
    table = []
    sections(args.verify.resolve(), table)
    changes(args.verify.resolve(), table)
    spans = wings(args.wing.resolve(), args.verify.resolve(), table, args.quick)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in table])
    if args.plot:
        plot(table, spans, args.plot)


if __name__ == "__main__":
    main()
