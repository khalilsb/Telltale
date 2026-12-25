"""Draw why the speed at the nose is wrong, from the stored scores and profiles of nose.py, and copy the table."""
import argparse
import csv
from pathlib import Path
import shutil
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"python"))
from aeroflow.plotting import INK, MUTED, pyplot, save  # noqa: E402

PROGRAM, ROOT, WALL = "#c8432b", "#2a78d6", "#1f8a5b"


def read(name):
    with (HERE/name).open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def half_thickness(x, t):
    return 5*t*(.2969*np.sqrt(x)+x*(-.126+x*(-.3516+x*(.2843-.1036*x))))


def draw(path):
    plt = pyplot()
    scores = {r["quantity"]: float(r["value"]) for r in read("nose-results.csv")}
    fig, (near, speed, error) = plt.subplots(1, 3, figsize=(13.2, 4.4), layout="constrained", width_ratios=(1, 1.15, 1.15))

    # The nose in cells of the grid, with the singularity.
    h, t = 1/64, .12
    x = np.linspace(0, 1, 400)**2*.12
    near.fill(np.r_[x, x[::-1]]/h, np.r_[half_thickness(x, t), -half_thickness(x, t)[::-1]]/h, color="#dfe5e8", lw=0)
    near.plot(np.r_[x[::-1], x]/h, np.r_[half_thickness(x, t)[::-1], -half_thickness(x, t)]/h, color=INK, lw=1.6)
    for k in range(-6, 8):
        near.axvline(k-.2, color="#c9d1d5", lw=.6, zorder=0)
        near.axhline(k, color="#c9d1d5", lw=.6, zorder=0)
    focus = 1.1019*t*t/2/h
    near.plot([focus], [0], "o", color=PROGRAM, ms=7)
    near.annotate("singularity of\nthe flow", (focus, 0), (3.1, -.35), color=PROGRAM, va="center", arrowprops=dict(arrowstyle="-", color=PROGRAM, lw=1))
    circle = np.linspace(0, 2*np.pi, 200)
    near.plot(2.5*np.cos(circle), 2.5*np.sin(circle), color=MUTED, lw=1.2, ls="--")
    near.annotate("reach of the fit\nat the nose", (-1.77, 1.77), (-2.75, 3.3), color=MUTED, va="center", ha="left", arrowprops=dict(arrowstyle="-", color=MUTED, lw=1))
    near.set(xlim=(-3, 6), ylim=(-4, 4), aspect="equal", xlabel="cells", ylabel="cells", title="NACA 0012 nose, 64 cells per chord")

    both = [r for r in read("nose-profile.csv") if (r["section"], r["stream"]) == ("12", "along x") and float(r["z"]) > 0]
    both.sort(key=lambda r: float(r["x"]))
    rows = [r for r in both if r["cells"] == "64"]
    at = 100*np.array([float(r["x"]) for r in rows])
    speed.plot([100*float(r["x"]) for r in both], [float(r["exact"]) for r in both], color=INK, lw=2, label="exact")
    for key, colour, mark, name in (("program", PROGRAM, "o", "the program's fit"), ("root_wall", WALL, "D", "square-root coordinates,\nat the real wall")):
        speed.plot(at, [float(r[key]) for r in rows], mark, color=colour, ms=5, label=name)
    speed.set(xlabel="distance from the nose, % of the chord", ylabel="speed on the wall / flight speed", title="Stream along the chord, 64 cells")
    speed.set_ylim(bottom=0)
    speed.legend(frameon=False, loc="lower right")

    # Error against the distance of the singularity in cells.
    for stream, face in (("along x", None), ("along z", "white")):
        for key, colour, mark in (("the program's fit (A)", PROGRAM, "o"), ("square-root coordinates (C)", ROOT, "s"), ("square-root coordinates at the real wall (E)", WALL, "D")):
            points = []
            for section in ("NACA 0012", "NACA 0018"):
                for cells in (64, 128):
                    name = f"{section}, {cells} cells"
                    points.append((scores[f"{name}: distance from the nose to the singularity, in cells"], 100*scores[f"{name}, stream {stream}: error of the speed, {key}"]))
            points = np.array(sorted(points))
            error.plot(*points.T, mark, ls="-" if face is None else "--", color=colour, mfc=colour if face is None else face, ms=6, lw=1.3,
                       label=key.split(" (")[0].replace(" at the", ",\nat the") if face is None else None)
    error.set(xscale="log", yscale="log", xlabel="distance of the singularity from the wall, cells", ylabel="error of the speed, first 10% of the chord, %", title="Full: stream along x. Dashed: along z")
    error.set_xticks([.5, 1, 2], ["0.5", "1", "2"])
    error.set_yticks([.3, 1, 3, 10], ["0.3", "1", "3", "10"])
    error.minorticks_off()
    error.set_ylim(.06, 30)
    error.legend(frameon=False, loc="lower left")
    save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--plot", type=Path, required=True)
    args = parser.parse_args()
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(HERE/"nose-results.csv", args.csv)
    draw(args.plot)
    print(args.plot)


if __name__ == "__main__":
    main()
