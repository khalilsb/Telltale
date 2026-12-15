"""Plot surface pressures and grid convergence from a retained verification sweep."""
import argparse
from collections import defaultdict
from dataclasses import dataclass
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


@dataclass
class Run:
    directory: Path
    case: dict
    result: dict
    diagnostics: dict

    @property
    def n(self):
        nx, ny = self.case["grid"]["cells"]
        if nx != ny:
            raise ValueError(f"{self.directory}: expected a square refinement grid")
        return nx

    def surface(self):
        return np.genfromtxt(self.directory / "surface.csv", delimiter=",", names=True,
                             dtype=None, encoding="utf-8")


def load_runs(root, kind):
    paths = sorted(root.glob("grid-*.json" if kind == "joukowski" else "cylinder-*.json"))
    runs = []
    for path in paths:
        case = json.loads(path.read_text(encoding="utf-8"))
        directory = path.with_suffix("")
        result = json.loads((directory / "result.json").read_text(encoding="utf-8"))
        if result["case_id"] != case["case_id"]:
            raise ValueError(f"{path}: case and result IDs differ")
        if result["status"] != "converged":
            print(f"Skipping {path.stem} ({result['status']})")
            continue
        diag = json.loads((directory / "diagnostics.json").read_text(encoding="utf-8"))
        if kind == "cylinder" and diag["injection_speed"] != 0:
            continue
        runs.append(Run(directory, case, result, diag))
    if len({r.n for r in runs}) < 2:
        raise ValueError(f"{root}: need at least two converged {kind} refinement levels")
    return sorted(runs, key=lambda r: r.n)


BLUE, ORANGE, TEAL, INK = "#266498", "#af451d", "#247b65", "#202e39"


def figure(title, subtitle):
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.6), layout="constrained")
    fig.suptitle(f"{title}\n{subtitle}", x=0.065, ha="left", fontsize=14, fontweight="medium")
    for ax in axes:
        ax.grid(axis="y", color="#dce2e6", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=3)
    return fig, axes


def grid_axis(ax, ns):
    ax.set_xscale("log", base=2)
    ax.set_xticks(ns, labels=[str(n) for n in ns])
    ax.set_xlabel("Cartesian cells per axis")


def save(fig, out, name):
    path = out / f"{name}.png"
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)
    print(path)


def chord_positions(run, surface):
    geom = run.case["geometry"]
    # The extrema belong to the mapped contour; CSV coordinates are panel midpoints.
    scale, offset = geom["map_scale"], geom["circle_offset"]
    zeta_le = -(1 + 2*offset)
    le = scale * (zeta_le + 1/zeta_le)
    return (surface["x"] - run.diagnostics["center"][0] - le) / (2*scale-le)


def joukowski(runs, out):
    fine = runs[-1]
    ns = [r.n for r in runs]
    alpha = fine.case["freestream"]["angle_of_attack_deg"]
    caption = f"Symmetric Joukowski section   /   {alpha:g}° incidence"
    fig, (cp, error) = figure("Surface pressure along the chord", caption)
    surface = fine.surface()
    x = chord_positions(fine, surface)
    for side, color in [("upper", BLUE), ("lower", ORANGE)]:
        mask = surface["side"] == side
        cp.plot(x[mask], surface["cp"][mask], color=color, label=f"{side.title()} surface")
        cp.plot(x[mask], surface["analytic_cp"][mask], "--", color=INK, lw=1.4,
                label="Analytic" if side == "upper" else None)
    cp.set(xlim=(0, 1), xlabel="Chord position  x/c", ylabel="Pressure coefficient  $C_p$",
           title=f"Whole section · {fine.n} × {fine.n}")
    cp.invert_yaxis()
    cp.legend()
    error.axhline(0, color=INK, lw=1)
    for i, run in enumerate(runs):
        surface = run.surface()
        x = chord_positions(run, surface)
        mask = (surface["side"] == "upper") & (x <= 0.05)
        error.plot(x[mask], (surface["cp"]-surface["analytic_cp"])[mask],
                   color=plt.cm.viridis(0.15 + 0.56*i/(len(runs)-1)), label=f"{run.n} × {run.n}")
    error.set(xlim=(0, 0.05), xlabel="Chord position  x/c", ylabel="Computed $C_p$ − analytic $C_p$",
              title="Upper surface · first 5% of chord")
    error.legend()
    save(fig, out, "joukowski-pressure")

    fig, (lift, drag) = figure("Integrated loads under grid refinement", caption)
    exact_cl = 2*fine.diagnostics["analytic_circulation"] / (
        fine.case["freestream"]["speed"] * fine.case["reference"]["area"])
    lift.axhline(exact_cl, color=INK, ls="--", lw=1.4, label=f"Analytic  {exact_cl:.4f}")
    lift.plot(ns, [r.diagnostics["cl_from_circulation"] for r in runs], "s-", ms=5,
              color=TEAL, label="From circulation")
    lift.plot(ns, [r.result["coefficients"]["lift"] for r in runs], "o-", color=BLUE,
              label="From surface pressure")
    lift.set(title="Lift coefficient", ylabel="$C_L$")
    lift.legend(loc="lower right")
    drag.axhline(0, color=INK, ls="--", lw=1.4, label="Analytic  0")
    drag.plot(ns, [r.result["coefficients"]["drag_pressure"] for r in runs], "o-",
              color=ORANGE, label="From surface pressure")
    drag.set(title="Inviscid pressure drag", ylabel="$C_D$")
    drag.legend()
    for ax in (lift, drag):
        grid_axis(ax, ns)
    save(fig, out, "joukowski-loads")


def cylinder(runs, out):
    positions = defaultdict(list)
    for r in runs:
        positions[tuple(r.case["grid"]["translation_fraction"])].append(r)
    fig, (cp, rms) = figure("Cylinder surface pressure and grid placement",
                            "Impermeable wall   /   incompressible potential flow")
    theta = np.linspace(0, 360, 721)
    alpha = runs[-1].case["freestream"]["angle_of_attack_deg"]
    cp.plot(theta, 1-4*np.sin(np.deg2rad(theta-alpha))**2, "--", color=INK, label="Analytic")
    for i, (shift, family) in enumerate(sorted(positions.items())):
        fine = family[-1]
        surface = fine.surface()
        color = (BLUE, ORANGE, TEAL)[i % 3]
        marker = ("o", "s", "^")[i % 3]
        label = "Centered" if shift == (0, 0) else f"Shift ({shift[0]:g}, {shift[1]:g}) cells"
        cp.plot(np.rad2deg(surface["theta_rad"]), surface["cp"], ls="none", marker=marker,
                mfc="none", color=color, ms=4, label=f"{label} · {fine.n}²")
        rms.plot([r.n for r in family], [r.diagnostics["cp_rms"] for r in family],
                 marker=marker, color=color, label=label)
    cp.set(xlim=(0, 360), xticks=[0, 90, 180, 270, 360], xlabel="Surface angle (degrees)",
           ylabel="Pressure coefficient  $C_p$", title="Surface distribution")
    cp.invert_yaxis()
    cp.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), frameon=False)
    rms.set(title="Pressure error under refinement", ylabel="Arc-weighted RMS error in $C_p$")
    grid_axis(rms, sorted({r.n for r in runs}))
    rms.legend()
    save(fig, out, "cylinder-pressure")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=["cylinder", "joukowski"])
    parser.add_argument("sweep_dir", type=Path)
    parser.add_argument("--out", type=Path, help="figure directory (default: SWEEP_DIR/plots)")
    args = parser.parse_args()
    data = load_runs(args.sweep_dir, args.kind)
    destination = args.out or args.sweep_dir / "plots"
    destination.mkdir(parents=True, exist_ok=True)
    with plt.rc_context({"font.size": 10, "legend.fontsize": 8.5, "legend.framealpha": 0.93,
                         "axes.titlesize": 11, "axes.titlelocation": "left", "axes.titlepad": 10,
                         "lines.linewidth": 2, "text.color": INK, "axes.labelcolor": INK}):
        (cylinder if args.kind == "cylinder" else joukowski)(data, destination)
