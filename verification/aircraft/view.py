"""Pictures of a case with several surfaces: the load on every strip, and what each surface does to the others.

    python view.py aero-aircraft [--case aircraft.json] [--plot fig.png]
"""
import argparse
import json
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import aircraft, plotting

ROOT = Path(__file__).resolve().parents[2]
ALPHA, BETA = 4., 5.


def solve(exe, case, **changes):
    return aircraft.run(exe, dict(case, **changes))["points"][0]


def lift_coefficients(surface):
    return np.array([2*s["circulation"]/s["chord"] for s in surface["strips"]])


def draw(ax, case, point, limit, title):
    import matplotlib as mpl
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    colors, norm = mpl.colormaps["RdBu_r"], mpl.colors.Normalize(-limit, limit)
    for placed, result in zip(aircraft.place_all(case["surfaces"]), point["surfaces"]):
        nodes = placed.lat.nodes
        front, back = nodes[0], nodes[-1]
        corners = [[front[k], front[k+1], back[k+1], back[k]] for k in range(len(front)-1)]
        ax.add_collection3d(Poly3DCollection(corners, facecolors=colors(norm(lift_coefficients(result))), edgecolors=plotting.INK, linewidths=.25,
                                              clip_on=False))
    ax.set(xlim=(-1, 17), ylim=(-12.5, 12.5), zlim=(-2, 6), title=title)
    ax.set_box_aspect((18, 25, 8), zoom=1.55)
    ax.view_init(elev=24, azim=-142)
    ax.set_axis_off()
    return mpl.cm.ScalarMappable(norm, colors)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("aircraft", type=Path, help="aero-aircraft")
    parser.add_argument("--case", type=Path, default=ROOT/"examples/aircraft.json")
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    exe, case = args.aircraft.resolve(), json.loads(args.case.read_text(encoding="utf-8"))
    straight, slipping = solve(exe, case, alpha=ALPHA), solve(exe, case, alpha=ALPHA, beta=BETA)
    tail = next(s for s in case["surfaces"] if s["name"] == "tailplane")
    size = aircraft.run(exe, case)["reference"]
    alone = solve(exe, dict(case, surfaces=[tail], reference={k: size[k] for k in ("area", "chord", "span")}), alpha=ALPHA)
    for s in straight["surfaces"]+alone["surfaces"]:
        print(s["name"], {k: round(v, 5) for k, v in s["near_field"].items()}, np.round(s["moment"], 5))
    if not args.plot:
        return
    plt = plotting.pyplot()
    fig = plt.figure(figsize=(13, 8), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=(1.2, 1))
    views = [fig.add_subplot(grid[0, k], projection="3d") for k in (0, 1)]
    limit = max(np.abs(lift_coefficients(s)).max() for p in (straight, slipping) for s in p["surfaces"])
    draw(views[0], case, straight, limit, f"Incidence {ALPHA:g}\u00b0")
    scale = draw(views[1], case, slipping, limit, f"Incidence {ALPHA:g}\u00b0, sideslip {BETA:g}\u00b0: wind from the right")
    fig.colorbar(scale, ax=views, shrink=.7, label="Lift coefficient of each strip")

    def along(ax, surface, axis, label, color, style="-"):
        at = [s["at"][axis] for s in surface["strips"]]
        ax.plot(at, lift_coefficients(surface), style, color=color, lw=1.6, label=label)

    ax = fig.add_subplot(grid[1, 0])
    along(ax, alone["surfaces"][0], 1, "Tailplane alone", plotting.INK, "--")
    along(ax, next(s for s in straight["surfaces"] if s["name"] == "tailplane"), 1, "Behind the wing", plotting.BLUE)
    along(ax, next(s for s in slipping["surfaces"] if s["name"] == "tailplane"), 1, "Behind the wing, in sideslip", plotting.ORANGE)
    ax.set(xlabel="Span position on the tailplane (m)", ylabel="Lift coefficient of the strip", title="Tailplane", ylim=(-.06, .42))
    ax.legend(frameon=False, fontsize=8, loc="upper center", ncols=3)
    ax.grid(True)
    ax = fig.add_subplot(grid[1, 1])
    along(ax, next(s for s in straight["surfaces"] if s["name"] == "wing"), 1, "Straight flow", plotting.BLUE)
    along(ax, next(s for s in slipping["surfaces"] if s["name"] == "wing"), 1, f"Sideslip {BETA:g}\u00b0", plotting.ORANGE)
    ax.set(xlabel="Span position on the wing (m)", ylabel="Lift coefficient of the strip", title="Wing")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(True)
    plotting.save(fig, args.plot)


if __name__ == "__main__":
    main()
