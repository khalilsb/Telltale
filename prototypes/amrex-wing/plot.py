"""Draw the figure of the wing trial from its stored results and copy its table."""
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


def draw(folder, path):
    from matplotlib.colors import LinearSegmentedColormap
    plt = pyplot()
    found = json.loads((folder/"results.json").read_text(encoding="utf-8"))
    with (folder/"reference.csv").open(encoding="utf-8") as stream:
        reference = [(float(r["quantity"]), float(r["extrapolated"])) for r in csv.DictReader(stream)
                     if r["wake"].startswith("in") and r["quantity"] != "lift"]
    with (folder/"results.csv").open(encoding="utf-8") as stream:
        rows = {r["quantity"]: abs(100*float(r["value"])) for r in csv.DictReader(stream)}
    fig, (load, error, surface) = plt.subplots(1, 3, figsize=(13.2, 4.2), layout="constrained")

    r = found["wing 128"]["runs"][0]
    load.plot(np.array(r["y"])/HALF, 2*np.array(r["circulation"]), color=BLUE, label="Cut cells, 128 per chord")
    load.plot(*zip(*reference), "o", ms=6, mfc="white", mec=ORANGE, mew=1.6, ls="none", label="3D panel method")
    load.set(title="Load along the span, 4°", xlabel="Distance from the root / semispan", ylabel="2Γ / (U c)", xlim=(0, 1), ylim=(0, .42))
    load.legend(loc="lower left", frameon=False)

    cells = (32, 64, 128)
    lines = (("Section: lift", "section, {} cells: lift from the circulation / 2D panel method - 1", TEAL, "^", "-"),
             ("Wing: lift", "graded pieces, {} cells: lift / reference - 1", BLUE, "o", "-"),
             ("Wing: lift, first settings", "first settings, {} cells: lift / reference - 1", ORANGE, "s", "--"))
    for label, key, color, marker, style in lines:
        error.loglog(cells, [rows[key.format(n)] for n in cells], marker=marker, color=color, ls=style, label=label)
    error.axhline(.5, color=MUTED, lw=1, ls=":")
    error.text(128, .53, "limit for the wing", color=INK, fontsize=8, ha="right")
    error.set(title="Error against the panel methods", xlabel="Cells per chord", ylabel="Size of the error (%)", ylim=(.02, 6))
    error.set_xticks(cells, [str(n) for n in cells])
    error.minorticks_off()
    error.set_yticks([.03, .1, .3, 1, 3], ["0.03", "0.1", "0.3", "1", "3"])
    error.legend(loc="upper left", frameon=False)

    with (folder/"surface-pressure.csv").open(encoding="utf-8") as stream:
        lines = list(csv.reader(stream))
    nx, ny = len(lines[0])-1, len(lines)-1
    cp = np.array([[float(v) if v else np.nan for v in line[1:]] for line in lines[1:]])
    one_hue = LinearSegmentedColormap.from_list("suction", ["#e8eff5", BLUE])
    shown = surface.pcolormesh(np.linspace(0, HALF, ny+1)/HALF, (np.arange(nx+1)/nx)**2, -cp.T, cmap=one_hue, vmin=0, vmax=1.2, rasterized=True)
    fig.colorbar(shown, ax=surface, label="Suction on the upper side, $-C_p$", extend="both")
    surface.set(title="Pressure on the cut cells", xlabel="Distance from the root / semispan", ylabel="Distance from the leading edge / chord")
    surface.invert_yaxis()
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
        args.csv.write_bytes((HERE/"results.csv").read_bytes())
    if args.plot:
        draw(HERE, args.plot)


if __name__ == "__main__":
    main()
