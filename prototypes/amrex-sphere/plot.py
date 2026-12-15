"""Draw the AMReX trial's figure and write its table from results.json."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"python"))
from aeroflow.plotting import BLUE, MUTED, ORANGE, TEAL, pyplot, save  # noqa: E402

GRIDS = (32, 64, 128)


def pick(rows, **want):
    """The rows for the three grids, in order."""
    def matches(row):
        return all(row.get(k, row["settings"].get(k, 0)) == v for k, v in want.items())
    return [next(r for r in rows if r["n"] == n and matches(r)) for n in GRIDS]


def draw(data, path):
    plt = pyplot()
    fig, (speed, wake, work) = plt.subplots(1, 3, figsize=(12.6, 4.1), layout="constrained")

    for placement, color, marker in (("centered", BLUE, "o"), ("shifted", ORANGE, "s")):
        rows = pick(data["accuracy"], placement=placement, levels=2)
        speed.loglog([r["finest_h_over_R"] for r in rows], [100*r["speed_error_rms"] for r in rows],
                     marker=marker, color=color, label=f"{placement.capitalize()} grid")
    h = [r["finest_h_over_R"] for r in rows]
    speed.loglog(h, [.42*(x/h[0])**2 for x in h], color=MUTED, lw=1, ls="--", label="Second order")
    speed.set(title="Sphere: surface speed", ylabel="RMS error (% of stream speed)")

    series = (("One grid level", BLUE, "o", dict(levels=1, fade=0)),
              ("Wake crosses refined boundary", ORANGE, "s", dict(levels=2, fade=0)),
              ("Jump faded out first", TEAL, "^", dict(levels=2, fade=1)))
    for label, color, marker, want in series:
        rows = pick(data["circulation"], **want)
        wake.loglog([8/r["n"] for r in rows], [100*r["phi_error_max"] for r in rows],
                    marker=marker, color=color, label=label)
    wake.set(title="Wake jump: potential", ylabel="Largest error (% of circulation)", ylim=(7e-4, 300))

    for axis in (speed, wake):
        ticks = [.25, .125, .0625] if axis is wake else h
        axis.set_xticks(ticks, [f"1/{round(1/x)}" for x in ticks])
        axis.minorticks_off()
        axis.set_xlabel(f"{'Coarse' if axis is wake else 'Finest'} cell / body radius")

    own = data["telltale"]
    work.loglog([r["n"] for r in own], [r["iterations"] for r in own], marker="o", color=BLUE,
                label="Telltale today, 2D cylinder")
    rows = pick(data["accuracy"], placement="centered", levels=1)
    work.loglog([r["n"] for r in rows], [r["iterations"] for r in rows], marker="s", color=ORANGE,
                label="AMReX multigrid, 3D sphere")
    work.set(title="Solver iterations", xlabel="Cells per side", ylabel="Iterations", ylim=(3, 5000))
    work.set_xticks([32, 64, 128, 256, 512, 1024], ["32", "64", "128", "256", "512", "1024"])
    work.minorticks_off()
    for axis in (speed, wake, work):
        axis.grid(True, which="major")
        axis.legend(loc="upper left", frameon=False)
    speed.set_ylim(.02, 4)
    save(fig, path)


def table(data, path):
    rows = [("case", "levels", "cells_per_side", "finest_cell_over_radius", "iterations",
             "speed_rms_error", "speed_max_error", "potential_max_error", "largest_cell_imbalance", "outer_net_flux")]

    def add(name, r, speed=True):
        rows.append((name, r["levels"], r["n"], f"{r['finest_h_over_R']:g}", r["iterations"],
                     f"{r['speed_error_rms']:.3e}" if speed else "", f"{r['speed_error_max']:.3e}" if speed else "",
                     f"{r['phi_error_max']:.3e}", f"{r['cell_imbalance_max']:.1e}" if r["levels"] > 1 else "",
                     f"{r['outer_net_flux']:.1e}"))
    for r in data["accuracy"]:
        add("sphere "+r["placement"], r)
    for r in data["circulation"]:
        add("wake jump faded" if r["settings"].get("fade") else "wake jump", r, speed=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        csv.writer(stream, lineterminator="\n").writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    data = json.loads(args.results.read_text(encoding="utf-8"))
    for placement in ("centered", "shifted"):
        for levels in (1, 2):
            e = [r["speed_error_rms"] for r in pick(data["accuracy"], placement=placement, levels=levels)]
            print(placement, levels, "level(s): orders", *(f"{math.log2(a/b):.2f}" for a, b in zip(e, e[1:])))
    if args.csv:
        table(data, args.csv)
    if args.plot:
        draw(data, args.plot)


if __name__ == "__main__":
    main()
