"""Compare wall-fit weights and replay the two nose panels on a shifted grid."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from gradient_refinement import CONFIGURATIONS, PLACEMENTS, analyze, run_cases
from laminar import analytic_branch
import _aeroflow  # noqa: F401
from aeroflow.airfoil import mapped
from aeroflow.airfoil import records


FITS = {"original": "Original", "tapered": "Tapered", "tapered_shared_nose": "Tapered, shared nose"}
COLORS = ("#69737d", "#b95721", "#007782")
NOSE_CASE = "shifted-g320-p1024"


def nose_trace(case, out):
    rows = records(out / "nose_stencil.csv")
    surface = records(out / "surface.csv")
    replay = records(out / "reconstruction.csv")
    grid = case["grid"]
    h = max((hi-lo)/n for lo, hi, n in zip(case["domain"]["lower"], case["domain"]["upper"], grid["cells"]))
    speed = case["freestream"]["speed"]
    chord = case["reference"]["length"]
    half = len(surface)//2
    ds = abs(mapped(math.pi, case["geometry"])-mapped(math.pi+math.tau/len(surface), case["geometry"]))
    cells, panels = [], []
    for name, index in (("lower", half), ("upper", half-1)):
        stencil = [r for r in rows if r["side"] == name]
        cells.append({int(r["cell"]) for r in stencil})
        t, n, w, phi, exact = np.array([[float(r[k]) for k in ("t","n","weight","phi","exact_phi")]
                                        for r in stencil]).T
        basis = np.column_stack((np.ones_like(t), t, t*t-n*n, t*n))
        weighted = np.sqrt(w)[:, None]*basis
        # Row one extracts the tangential coefficient. Reverse its sign for
        # downstream speed around the nose from lower to upper panel.
        influence = -np.linalg.pinv(weighted)[1]*np.sqrt(w)/h
        solved, fitted = float(influence@phi), float(influence@exact)
        analytic = speed*math.sqrt(1-float(surface[index]["analytic_cp"]))
        assert math.isclose(solved, -float(surface[index]["tangential_speed"]), abs_tol=1e-10)
        assert math.isclose(1-(fitted/speed)**2, float(replay[index]["exact_field_cp"]), abs_tol=1e-10)
        panels.append(dict(side=name, cells=len(stencil), solved=solved, exact_field_fit=fitted,
                           analytic=analytic, potential_error_contribution=float(influence@(phi-exact))))
    gradients = {key: (panels[1][key]-panels[0][key])*chord/(ds*speed)
                 for key in ("solved", "exact_field_fit", "analytic", "potential_error_contribution")}
    return dict(panels=panels, shared_cells=len(cells[0]&cells[1]), gradients=gradients)


def summarize(root, plots):
    base = json.loads(Path(__file__).with_name("case.json").read_text())
    reference = analytic_branch(base, 0)
    report = {"analytic_upper_s_over_c": reference[-1][0], "runs": [], "nose": {}}
    for cells, panels in CONFIGURATIONS:
        for placement in PLACEMENTS:
            name = f"{placement}-g{cells}-p{panels}"
            controls = None
            for fit in FITS:
                directory = root / fit
                case = json.loads((directory / f"{name}.json").read_text())
                out = directory / name
                measurements, _ = analyze(case, out, reference)
                res = json.loads((out / "result.json").read_text())
                diag = json.loads((out / "diagnostics.json").read_text())
                assert diag["wall_velocity_fit"] == fit
                control = (res["convergence"], diag["circulation"])
                if controls is None:
                    controls = control
                assert control == controls, f"outer solve differs between wall fits for {name}"
                ref_cl = 2*diag["analytic_circulation"]/(case["freestream"]["speed"]*case["reference"]["area"])
                report["runs"].append(dict(case=name, cells=cells, panels=panels, placement=placement, fit=fit,
                                           cp_rms=diag["cp_rms"], lift_error=res["coefficients"]["lift"]-ref_cl,
                                           **res["coefficients"], **measurements))
                if name == NOSE_CASE:
                    report["nose"][fit] = nose_trace(case, out)
    (root / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    if plots:
        plot(report, root / "wall-fit-comparison.png")


def plot(report, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), layout="constrained")
    fig.suptitle("Wall-velocity reconstruction on the 5° Joukowski airfoil")
    for ax, placement in zip(axes[:2], PLACEMENTS):
        for (fit, label), color, offset in zip(FITS.items(), COLORS, (-0.17, 0, 0.17)):
            series = [r for r in report["runs"] if r["fit"] == fit and r["placement"] == placement]
            ax.scatter(np.arange(len(series))+offset, [r["upper_s_over_c"] for r in series],
                       label=label, color=color, s=30)
        ax.axhline(report["analytic_upper_s_over_c"], color="#333333", ls="--", lw=1, label="Analytic edge speed")
        ax.set(title=placement.capitalize(), xlabel="Cells per axis / surface panels", ylabel="First upper criterion  $s/c$")
        ax.set_xticks(range(len(CONFIGURATIONS)), [f"{n}/\n{p}" for n,p in CONFIGURATIONS], fontsize=8)
        ax.set_ylim(bottom=0)
    upper_limit = 1.08*max(r["upper_s_over_c"] for r in report["runs"])
    for ax in axes[:2]:
        ax.set_ylim(0, upper_limit)
    axes[0].legend(fontsize=8, loc="center right")
    ax = axes[2]
    for (fit, label), color in zip(FITS.items(), COLORS):
        panels = report["nose"][fit]["panels"]
        ax.plot([0, 1], [p["solved"] for p in panels], "o-", color=color, label=label)
    ax.plot([0, 1], [p["analytic"] for p in panels], "k--", label="Analytic edge speed")
    ax.set(title="Shifted nose · 320² / 1,024", ylabel="Downstream edge speed  $U_e/U_∞$",
           xticks=[0, 1], xticklabels=["Lower panel", "Upper panel"], xlim=(-0.12, 1.12))
    for ax in axes:
        ax.grid(axis="y", alpha=0.2)
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--reuse", action="store_true", help="analyze retained native cases")
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()
    if not args.reuse:
        args.out.mkdir(parents=True)
        for fit in FITS:
            directory = args.out / fit
            directory.mkdir()
            run_cases(args.executable.resolve(), directory, CONFIGURATIONS, fit)
    summarize(args.out, args.plots)
