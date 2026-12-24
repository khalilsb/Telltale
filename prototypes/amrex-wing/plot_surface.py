"""Draw the figure of the wings from surface meshes from their stored results and copy the table."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"python"))
from aeroflow.plotting import BLUE, INK, MUTED, ORANGE, TEAL, pyplot, save  # noqa: E402
from aeroflow.surface_mesh import trailing_edge, wing_mesh  # noqa: E402

PANELS = (24, 48, 96)


def draw(path):
    plt = pyplot()
    from matplotlib.collections import PolyCollection
    found = json.loads((HERE/"mesh-results.json").read_text(encoding="utf-8"))["runs"]
    with (HERE/"mesh-reference.csv").open(encoding="utf-8") as stream:
        reference = [r for r in csv.DictReader(stream) if r["wing"] == "turboprop"]
    with (HERE/"mesh-results.csv").open(encoding="utf-8") as stream:
        rows = {r["quantity"]: abs(100*float(r["value"])) for r in csv.DictReader(stream)}
    fig, (shape, load, change) = plt.subplots(1, 3, figsize=(13.2, 4.2), layout="constrained", width_ratios=(1.15, 1, 1))

    # The turboprop-like wing from behind and above, with fewer triangles than the one that was solved.
    mesh = wing_mesh(11., .18, 14, 16, sweep=3., twist=-3., dihedral=3., taper=.5, thinning=.13/.18)
    turn, lift = math.radians(28), math.radians(32)
    right = np.array([math.sin(turn), math.cos(turn), 0.])
    away = np.array([-math.cos(turn)*math.cos(lift), math.sin(turn)*math.cos(lift), -math.sin(lift)])
    up = np.cross(right, away)
    corners = mesh.corners
    normal = np.cross(corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    seen = np.flatnonzero(normal@away < 0)
    seen = seen[np.argsort(-(corners[seen].mean(axis=1)@away))]
    flat = np.stack([corners@right, corners@up], axis=-1)[seen]
    shape.add_collection(PolyCollection(flat, facecolors="#dfe6ec", edgecolors=MUTED, linewidths=.4))
    edge = trailing_edge(mesh)
    shape.plot(edge@right, edge@up, color=ORANGE, lw=2.4, label="Trailing edge, found as the sharp edge")
    shape.set(title="A wing as triangles, seen from behind", aspect="equal")
    shape.autoscale_view()
    shape.margins(.03)
    shape.set_axis_off()
    shape.legend(loc="lower center", bbox_to_anchor=(.5, -.12), frameon=False)

    for name, half, label, color in (("all three 128", 3., "Swept and twisted, from its mesh", BLUE), ("turboprop 128", 4.125, "Turboprop-like, from its mesh", ORANGE)):
        r = found[name]["runs"][0]
        load.plot(np.array(r["y"])/half, 2*np.array(r["circulation"]), color=color, label=label)
    r = found["all three 128, formula"]["runs"][0]
    load.plot(np.array(r["y"])[::5]/3., 2*np.array(r["circulation"])[::5], "s", ms=5, mfc="white", mec=BLUE, mew=1.3, ls="none", label="The same wing from formulas")
    at = [(float(q["quantity"]), float(q["limit"])) for q in reference if q["quantity"] != "lift"]
    load.plot(*zip(*at), "o", ms=6, mfc="white", mec=ORANGE, mew=1.5, ls="none", label="3D panel method")
    load.set(title="Load along the span, 128 cells per chord", xlabel="Distance from the root / semispan", ylabel="2Γ / (U c)", xlim=(0, 1), ylim=(0, .42))
    load.legend(loc="lower left", frameon=False)

    names = ["all three 64, 24 panels", "all three 64, 48 panels", "all three 64"]
    for quantity, label, color, marker in (("lift, mesh / formula - 1", "Lift", BLUE, "o"), ("load inboard of 90%, mesh - formula, over the peak, largest", "Load inboard of 90%", TEAL, "^")):
        change.loglog(PANELS, [rows[f"{n}: {quantity}"] for n in names], marker=marker, color=color, label=label)
    change.axhline(.1, color=MUTED, lw=1, ls=":")
    change.text(96, .107, "limit at 96", color=INK, fontsize=8, ha="right")
    change.set(title="Mesh against formula, swept and twisted wing", xlabel="Panels along each side of the chord", ylabel="Size of the difference (%)")
    change.set_xticks(PANELS, [str(n) for n in PANELS])
    change.set_ylim(.0015, .15)
    change.set_yticks([.003, .01, .03, .1], ["0.003", "0.01", "0.03", "0.1"])
    change.minorticks_off()
    change.legend(loc="lower left", frameon=False)
    for axis in (load, change):
        axis.grid(True, which="major")
    save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        args.csv.write_bytes((HERE/"mesh-results.csv").read_bytes())
    if args.plot:
        draw(args.plot)


if __name__ == "__main__":
    main()
