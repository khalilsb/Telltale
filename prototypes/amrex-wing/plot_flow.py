"""Draw the flow around the turboprop-like wing from its stored planes and streamlines, and copy the table."""
import argparse
import csv
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"python"))
from aeroflow.plotting import INK, MUTED, pyplot, save  # noqa: E402
from aeroflow.surface_mesh import section, wing_mesh  # noqa: E402

ALPHA = math.radians(4)


def planes():
    rows = {}
    with (HERE/"flow-planes.csv").open(encoding="utf-8") as stream:
        for r in csv.DictReader(stream):
            rows.setdefault(r["plane"], []).append([float(r[k]) if r[k] else math.nan for k in ("x", "y", "z", "u", "v", "w")])
    return {name: np.array(r) for name, r in rows.items()}


def grid(rows, a, b):
    """Columns a and b as axes, and the three speeds as arrays over them."""
    x, y = np.unique(rows[:, a]), np.unique(rows[:, b])
    return x, y, *(rows[:, c].reshape(len(x), len(y)).T for c in (3, 4, 5))


def draw(path):
    plt = pyplot()
    from matplotlib.collections import LineCollection
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    from scipy.ndimage import distance_transform_edt
    colours = LinearSegmentedColormap.from_list("both", ["#0e3d7e", "#257de0", "#84b9f3", "#efefef", "#f4a09e", "#ec4647", "#8a1c1e"])
    fig, (cut, behind, above) = plt.subplots(1, 3, figsize=(13.2, 4.3), layout="constrained", width_ratios=(1.25, 1, 1.1))
    mesh = wing_mesh(11., .18, 48, 40, sweep=3., twist=-3., dihedral=3., taper=.5, thinning=.13/.18)
    found = planes()

    name = next(n for n in found if n.startswith("span"))
    y = found[name][0, 1]
    x, z, u, _, w = grid(found[name], 0, 2)
    pressure = 1-u**2-found[name][:, 4].reshape(len(x), len(z)).T**2-w**2
    pressure = pressure[tuple(distance_transform_edt(np.isnan(pressure), return_distances=False, return_indices=True))]      # up to the section, drawn over it
    norm = TwoSlopeNorm(0, -1.2, 1)
    image = cut.contourf(x, z, np.clip(pressure, -1.2, 1), levels=np.linspace(-1.2, 1, 45), cmap=colours, norm=norm)
    even = np.linspace(x[0], x[-1], len(x)), np.linspace(z[0], z[-1], len(z))
    cut.streamplot(*even, np.ma.masked_invalid(u), np.ma.masked_invalid(w), color=INK, linewidth=.7, arrowsize=.7, broken_streamlines=False,
                   start_points=np.column_stack([np.full(17, x[0]+.01), np.linspace(z[0]+.03, z[-1]-.03, 17)]))
    cut.fill(*section(mesh, y).T, facecolor="white", edgecolor=INK, lw=1.2, zorder=3)
    cut.set(title=f"Slice at {100*float(name.split()[1]):g}% of the semispan", xlabel="x / root chord", ylabel="z / root chord", aspect="equal", xlim=(x[0], x[-1]), ylim=(z[0], z[-1]))
    fig.colorbar(image, ax=cut, orientation="horizontal", shrink=.8, ticks=(-1.2, -.8, -.4, 0, .5, 1), label="Pressure coefficient")

    y, z, u, v, w = grid(next(found[n] for n in found if n.startswith("behind")), 1, 2)
    up = 100*(w*math.cos(ALPHA)-u*math.sin(ALPHA))
    most = float(np.ceil(np.nanmax(np.abs(up))))
    image = behind.contourf(y, z, up, levels=np.linspace(-most, most, 41), cmap=colours)
    k = slice(1, None, 4)
    behind.quiver(y[k], z[k], v[k, k], (up/100)[k, k], color=INK, width=.004, scale=1.2)
    behind.axvline(4.125, color=MUTED, lw=1, ls=":")
    behind.text(4.18, z[-1]-.12, "tip", color=MUTED, va="top")
    behind.set(title="One chord behind the wing", xlabel="y / root chord", ylabel="z / root chord", xlim=(y[0], y[-1]), ylim=(z[0], z[-1]))
    fig.colorbar(image, ax=behind, orientation="horizontal", shrink=.8, ticks=np.linspace(-most, most, 5), label="Air moving up (+) or down (−), % of the flight speed")

    with (HERE/"flow-lines.csv").open(encoding="utf-8") as stream:
        lines = {}
        for r in csv.DictReader(stream):
            lines.setdefault(int(r["line"]), []).append([float(r[c]) for c in ("x", "y", "z", "speed")])
    edge = mesh.points
    for part in np.linspace(0, .999, 60):
        curve = section(mesh, max(part, 1e-6)*edge[:, 1].max())
        above.plot([curve[:, 0].min(), curve[:, 0].max()], [part*edge[:, 1].max()]*2, color="#dfe6ec", lw=5, solid_capstyle="butt", zorder=0)
    for number, line in lines.items():
        if number % 10 not in (3, 7):                       # one that passes below the wing and one above
            continue
        p = np.array(line)
        pieces = LineCollection(np.stack([p[:-1, :2], p[1:, :2]], 1), cmap=colours, norm=norm, lw=1.3, ls="-" if number % 10 == 7 else (0, (3, 1.2)))
        pieces.set_array(1-p[:-1, 3]**2)
        above.add_collection(pieces)
        above.plot(p[:, 0], p[:, 1], color=INK, lw=.35, alpha=.6, zorder=3)
    above.set(title="Streamlines over (full) and under it (dashed)", xlabel="x / root chord", ylabel="y / root chord", xlim=(-.4, 3.2), ylim=(0, 4.7))
    save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", type=Path, required=True)
    parser.add_argument("--csv", type=Path, required=True)
    args = parser.parse_args()
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    args.csv.write_bytes((HERE/"flow-results.csv").read_bytes())
    draw(args.plot)
