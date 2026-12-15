"""Plot pressure, skin friction and shape factor from one aero-solve output directory."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

try:
    from aeroflow import plotting
except ModuleNotFoundError:  # run from a clone without installing the package
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"python"))
    from aeroflow import plotting

CASE = Path(__file__).with_name("airfoil.json")


def rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def plot(folder, path, case):
    plt = plotting.pyplot()
    chord = case["reference"]["length"]
    surface, layer = rows(folder/"surface.csv"), rows(folder/"boundary_layer.csv")
    nose = min(float(r["x"]) for r in surface)
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.9), layout="constrained")
    for side, color in (("upper", plotting.BLUE), ("lower", plotting.ORANGE)):
        wall = [r for r in surface if r["side"] == side]
        x = [(float(r["x"])-nose)/chord for r in wall]
        axes[0].plot(x, [float(r["cp"]) for r in wall], color=color, label=side.capitalize())
        axes[0].plot(x, [float(r["analytic_cp"]) for r in wall], color=plotting.INK, lw=1, ls=":",
                     label="Exact" if side == "lower" else None)
        march = [r for r in layer if r["branch"] == side and float(r["s"]) > .01*chord]
        s = [float(r["s"])/chord for r in march]
        axes[1].plot(s, [1e3*float(r["cf"]) for r in march], color=color)
        axes[2].plot(s, [float(r["shape_factor"]) for r in march], color=color)
    axes[0].invert_yaxis()
    axes[0].set(xlabel="Distance from nose, x/c", ylabel="Pressure coefficient", title="Surface pressure")
    axes[1].set(xlabel="Surface distance from stagnation, s/c", ylabel="Skin friction, 1000 $C_f$",
                title="Skin friction")
    axes[2].set(xlabel="Surface distance from stagnation, s/c", ylabel="Shape factor, H", title="Shape factor")
    for ax in axes:
        ax.grid(True)
    axes[0].legend(frameon=False)
    trip = case["boundary_layer"]["trip_s_over_c"]
    axes[2].annotate("trip", (trip, 2.0), (trip+.12, 2.2), arrowprops=dict(arrowstyle="->", color=plotting.MUTED))
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="output directory of aero-solve")
    parser.add_argument("--plot", type=Path, help="image to write (default: FOLDER/airfoil.png)")
    parser.add_argument("--solve", type=Path, help="run examples/airfoil.json with this executable first")
    parser.add_argument("--case", type=Path, default=CASE)
    args = parser.parse_args()
    if args.solve:
        subprocess.run([args.solve.resolve(), "--case", args.case, "--out", args.folder], check=True)
    plot(args.folder, args.plot or args.folder/"airfoil.png", json.loads(args.case.read_text(encoding="utf-8")))
