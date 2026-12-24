"""Draw the figure of the swept and twisted wings from their stored results and copy the table."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"python"))
from aeroflow.plotting import BLUE, INK, MUTED, ORANGE, TEAL, pyplot, save  # noqa: E402

HALF = 3.                                                    # semispan in chords
WINGS = (("swept", "Swept 20°", BLUE, "o"), ("twisted", "Twisted −4°", TEAL, "^"), ("all three", "Both, and dihedral 5°", ORANGE, "s"))
CELLS = (32, 64, 128)


def draw(path):
    plt = pyplot()
    found = json.loads((HERE/"sweep-results.json").read_text(encoding="utf-8"))
    with (HERE/"sweep-reference.csv").open(encoding="utf-8") as stream:
        reference = [r for r in csv.DictReader(stream)]
    with (HERE/"sweep-results.csv").open(encoding="utf-8") as stream:
        rows = {r["quantity"]: abs(100*float(r["value"])) for r in csv.DictReader(stream)}
    fig, (grid, load, error) = plt.subplots(1, 3, figsize=(13.2, 4.2), layout="constrained")

    wing = found["all three 128"]
    y = np.array([0, HALF])
    step = .125
    for k in range(-2, 5):
        grid.plot(y, k*step+wing["rise"]*y, color=MUTED, lw=.8, label="Grid planes, every 16th" if k == -2 else None)
    for x in np.arange(0, HALF+.01, .25):
        grid.plot([x, x], [-2*step+wing["rise"]*x, 4*step+wing["rise"]*x], color=MUTED, lw=.4)
    grid.plot(y, wing["rise"]*y, color=ORANGE, lw=2.4, label="Trailing edge")
    grid.set(title="The slanted grid from behind, both angles and dihedral", xlabel="Distance from the root / chord", ylabel="Height / chord",
             xlim=(0, HALF), ylim=(-.27, 1.15))
    grid.legend(loc="upper left", frameon=False)

    for name, label, color, marker in WINGS:
        r = found[f"{name}, short pieces at the root 128"]["runs"][0]        # the second setting; the lifts of the first are the same
        load.plot(np.array(r["y"])/HALF, 2*np.array(r["circulation"]), color=color, label=label)
        at = [(float(q["quantity"]), float(q["limit"])) for q in reference if q["wing"] == name and q["quantity"] != "lift"]
        load.plot(*zip(*at), marker, ms=6, mfc="white", mec=color, mew=1.5, ls="none")
        error.loglog(CELLS, [rows[f"{name}, {n} cells: lift / reference - 1"] for n in CELLS], marker=marker, color=color, label=label)
    load.plot([], [], "o", ms=6, mfc="white", mec=INK, mew=1.5, ls="none", label="3D panel method")
    load.set(title="Load along the span, 128 cells per chord", xlabel="Distance from the root / semispan", ylabel="2Γ / (U c)", xlim=(0, 1), ylim=(0, .42))
    load.legend(loc="lower left", frameon=False)
    error.axhline(.5, color=MUTED, lw=1, ls=":")
    error.text(128, .53, "limit at 128", color=INK, fontsize=8, ha="right")
    error.set(title="Lift against the 3D panel method", xlabel="Cells per chord", ylabel="Size of the error (%)", ylim=(.03, 3))
    error.set_xticks(CELLS, [str(n) for n in CELLS])
    error.minorticks_off()
    error.set_yticks([.03, .1, .3, 1, 3], ["0.03", "0.1", "0.3", "1", "3"])
    error.legend(loc="upper right", frameon=False)
    for axis in (load, error):
        axis.grid(True, which="major")
    save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        args.csv.write_bytes((HERE/"sweep-results.csv").read_bytes())
    if args.plot:
        draw(args.plot)


if __name__ == "__main__":
    main()
