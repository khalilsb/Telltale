"""Audit one-way mass-defect transfer on actual wall pieces inside Cartesian cells."""
import argparse
import csv
from itertools import groupby
import json
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow.wall_transfer import transfer


def plot(rows, case, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(10, 5.8), layout="constrained", sharex="col")
    fig.suptitle("Attached laminar wall-flux input · shifted 320² grid, 1,024 panels, 5°")
    chord, speed, rho = case["reference"]["length"], case["freestream"]["speed"], case["freestream"]["density"]
    for col, side in enumerate(("upper","lower")):
        for _, group in groupby((r for r in rows if r["branch"]==side), lambda r: r["patch"]):
            patch = list(group)
            s = np.array([r["s0"] for r in patch]+[patch[-1]["s1"]])/chord
            mass = np.array([r["defect0"] for r in patch]+[patch[-1]["defect1"]])
            axes[0,col].plot(s, mass/(rho*speed*chord), color="#007782")
            axes[1,col].stairs([r["body_normal_speed"]/speed for r in patch], s, baseline=None, color="#245886")
        axes[0,col].set_title(f"{side.capitalize()} branch")
        axes[1,col].set_xlabel("Arc from stagnation  $s/c$")
    axes[0,0].set_ylabel(r"Mass defect  $m/(\rho_\infty U_\infty c)$")
    axes[1,0].set_ylabel(r"Wall-normal speed  $u_n/U_\infty$")
    for ax in axes.flat:
        ax.grid(alpha=0.2)
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path, help="retained native wall-fit case directory")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    report = {}
    for cfg in sorted(args.cases.glob("*.json")):
        source = args.cases/cfg.stem
        if not (source/"boundary_layer.csv").is_file():
            continue
        case = json.loads(cfg.read_text())
        rows, report[cfg.stem] = transfer(case, source)
        if rows:
            with (args.out/f"{cfg.stem}.csv").open("w", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=rows[0])
                writer.writeheader()
                writer.writerows(rows)
        if args.plots and cfg.stem == "shifted-g320-p1024":
            plot(rows, case, args.out/"attached-wall-flux.png")
    if not report:
        parser.error("no native boundary-layer cases found")
    (args.out/"balance.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
