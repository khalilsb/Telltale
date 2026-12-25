"""Draw what the new fit of the wall speed at the nose changes, from the stored scores and profiles of fit.py, and copy the table."""
import argparse
from pathlib import Path
import shutil

import numpy as np

from plot_nose import HERE, PROGRAM, WALL, half_thickness, read
from aeroflow.panel import Panels
from aeroflow.plotting import INK, MUTED, pyplot, save

FITS = (("old", PROGRAM, "o", "old fit"), ("new", WALL, "D", "new fit"))
CASES = (("section, 4 degrees", "Section, 4°"), ("straight, 0 degrees", "Straight, 0°"), ("straight, 4 degrees", "Straight, 4°"),
         ("all three, 4 degrees", "Sweep, twist,\ndihedral, 4°"), ("turboprop, 4 degrees", "Turboprop, 4°"))
BANDS = ("0% to 1%", "1% to 2%", "2% to 5%", "5% to 10%", "10% to 50%")


def draw(path):
    plt = pyplot()
    scores = {r["quantity"]: float(r["value"]) for r in read("fit-results.csv")}
    fig, (speed, drag, change) = plt.subplots(1, 3, figsize=(13.2, 4.4), layout="constrained", width_ratios=(1.1, 1.25, 1))

    rows = [r for r in read("fit-profile.csv") if r["cells"] == "64"]
    side = lambda r: np.sign(float(r["z"]))*float(r["x"])*100       # noqa: E731
    rows.sort(key=side)
    at = [side(r) for r in rows]
    x = .5*(1+np.cos(np.linspace(0, np.pi, 401)))
    z = half_thickness(x, .12)
    z[0] = 0
    nodes = np.vstack([np.column_stack([x, z]), np.column_stack([x[::-1], -z[::-1]])[1:-1]])
    exact = np.abs(Panels(nodes).solve(4)[0][:-1])
    near = nodes[:, 0] < .1
    speed.plot(100*np.sign(nodes[near, 1])*nodes[near, 0], exact[near], color=INK, lw=2, label="2D panel method")
    for key, colour, mark, name in FITS:
        speed.plot(at, [float(r[key]) for r in rows], mark, color=colour, ms=5, label=name)
    speed.set_xticks([-10, -5, 0, 5, 10], ["10", "5", "0", "5", "10"])
    speed.set(xlabel="lower side  |  distance from the nose, % of the chord  |  upper side", ylabel="speed on the wall / flight speed", title="NACA 0012 at 4°, 64 cells")
    speed.set_ylim(bottom=0)
    speed.legend(frameon=False, loc="upper left")

    # Error of the drag from the pressure, 64 cells hollow and 128 full.
    place = np.arange(len(CASES))[::-1]
    for key, colour, mark, name in FITS:
        for cells in (64, 128):
            off = []
            for case, _ in CASES:
                here = f"{case}, {cells} cells, {key} fit"
                off.append(1e4*(scores[f"{here}: drag coefficient from the pressure"]-scores.get(f"{here}: induced drag coefficient from the circulation", 0)))
            shift = {("old", 64): .24, ("new", 64): .08, ("old", 128): -.08, ("new", 128): -.24}[key, cells]
            drag.plot(off, place+shift, mark, color=colour, mfc=colour if cells == 128 else "white", ms=6, label=f"{name}, {cells} cells")
    drag.axvline(0, color=INK, lw=1)
    for y in place[:-1]-.5:
        drag.axhline(y, color="#dfe5e8", lw=.8, zorder=0)
    drag.set_yticks(place, [name for _, name in CASES])
    drag.set(xlabel=r"error of the drag coefficient, $10^{-4}$", title="Drag from the pressure")
    drag.set_ylim(-1.6, len(CASES)-.5)
    drag.legend(frameon=False, loc="lower left", ncols=2, fontsize=9)

    x = np.arange(len(BANDS))
    for key, colour, mark, name in FITS:
        change.plot(x, [scores[f"turboprop, {key} fit: change from 64 to 128 cells, {band} of the chord, root mean square"] for band in BANDS], mark+"-", color=colour, ms=6, lw=1.3, label=name)
    change.set(yscale="log", xlabel="part of the chord", ylabel="change of the pressure coefficient", title="Turboprop-like wing, 64 to 128 cells")
    change.set_xticks(x, [b.replace("% to ", "–") for b in BANDS])
    change.set_yticks([.003, .01, .03, .1, .3], ["0.003", "0.01", "0.03", "0.1", "0.3"])
    change.minorticks_off()
    change.legend(frameon=False)
    for axis in (speed, change):
        axis.tick_params(colors=MUTED)
    save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--plot", type=Path, required=True)
    args = parser.parse_args()
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(HERE/"fit-results.csv", args.csv)
    draw(args.plot)
    print(args.plot)


if __name__ == "__main__":
    main()
