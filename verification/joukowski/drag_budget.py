"""Compare surface drag with wake drag in the converged coupled solutions.

Pressure and skin friction act on the body. The wake carries the momentum
deficit they leave behind. Both routes share one boundary-layer solution, so
agreement tests the surface pressure and the coupling, not the turbulence model.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import polygon, records
from transition_feedback import check_convergence

CAMPAIGNS = dict(quadratic=("Quadratic", "wake-surface320"),
                 combined=("Constrained cubic", "wake-constrained320-extended"),
                 focal=("Square-root coordinate", "wake-focal320"))


def friction_drag(case, step):
    """Integrate wall shear along the freestream direction on both branches."""
    vertices = np.array(polygon(case))
    length = abs(np.diff(vertices))
    arc = np.r_[0, length.cumsum()]
    tangent = np.diff(vertices)/length*np.exp(-1j*np.radians(case["freestream"]["angle_of_attack_deg"]))
    rows, total = records(step/"boundary_layer.csv"), 0.
    for side, sign in (("upper", -1), ("lower", 1)):
        branch = [r for r in rows if r["branch"] == side]
        s, contour, speed = (np.array([float(r[k]) for r in branch]) for k in ("s", "contour_arc", "edge_speed"))
        cf = np.array([float(r["cf"] or 0.) for r in branch])   # shear vanishes with speed at stagnation
        along = np.interp(contour, (arc[1:]+arc[:-1])/2, sign*tangent.real)
        total += np.trapezoid(cf*speed**2*along, s)
    return total/(case["reference"]["area"]*case["freestream"]["speed"]**2)


def analyze(build):
    rows, histories = [], {}
    for fit, (_, campaign) in CAMPAIGNS.items():
        for side in ("centered", "shifted"):
            path = build/campaign/f"{side}-320-w0"
            history = json.loads((path/"history.json").read_text())
            check_convergence(history)
            last = history["history"][-1]
            step = path/f"step-{last['step']:02d}"
            case = json.loads(step.with_suffix(".json").read_text())
            loads = json.loads((step/"result.json").read_text())["coefficients"]
            start = json.loads((path/"step-00/result.json").read_text())["coefficients"]
            friction = friction_drag(case, step)
            surface = loads["drag_pressure"]+friction
            rows.append(dict(fit=fit, placement=side, updates=last["step"], lift=loads["lift"],
                             inviscid_pressure_drag=start["drag_pressure"], pressure_drag=loads["drag_pressure"],
                             friction_drag=friction, surface_drag=surface, wake_drag=last["wake_exit_drag"],
                             relative_gap=surface/last["wake_exit_drag"]-1))
            histories[fit, side] = [r["raw_peak"] for r in history["history"]]
    return rows, histories


def plot(rows, histories, path):
    plt = plotting.pyplot()
    fig, (ax, res) = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
    fig.suptitle("Coupled airfoil, 1°, Re = 4 million, 320 × 320")
    for i, row in enumerate(rows):
        x = i+.35*(i//2)
        ax.bar(x, 1e3*row["friction_drag"], color=plotting.TEAL, width=.8, label="Skin friction" if not i else None)
        ax.bar(x, 1e3*row["pressure_drag"], bottom=1e3*row["friction_drag"], color=plotting.ORANGE, width=.8,
               label="Pressure" if not i else None)
        ax.plot([x-.45, x+.45], [1e3*row["wake_drag"]]*2, color=plotting.INK, lw=2.5,
                label="Wake momentum" if not i else None)
        ax.text(x, 1e3*max(row["surface_drag"], row["wake_drag"])+.25, f"{100*row['relative_gap']:+.1f}%", ha="center", fontsize=9)
    ax.set_xticks([.5+2.35*k for k in range(3)], [v[0] for v in CAMPAIGNS.values()])
    ax.set(title="Surface drag against wake drag (centered, shifted)", ylabel="Drag coefficient × 10³", ylim=(0, 15.5))
    ax.legend(loc="upper right")
    for fit, color in zip(CAMPAIGNS, (plotting.ORANGE, plotting.GOLD, plotting.BLUE)):
        for side, dash in (("centered", "-"), ("shifted", "--")):
            res.semilogy(histories[fit, side], dash, color=color, label=f"{CAMPAIGNS[fit][0]}, {side}")
    res.axhline(1e-4, color=plotting.MUTED, ls=":", label="Tolerance")
    res.set(title="Largest wall residual", xlabel="Feedback update", ylabel="Residual / U∞")
    res.legend(fontsize=8)
    for a in (ax, res):
        a.grid(axis="y", alpha=.6)
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="directory with the three saved campaigns")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    rows, histories = analyze(args.build)
    for r in rows:
        print(f"{r['fit']:10} {r['placement']:9} surface {r['surface_drag']:.6f}  wake {r['wake_drag']:.6f}  {100*r['relative_gap']:+.1f}%")
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        with args.csv.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
    if args.plot:
        plot(rows, histories, args.plot)
