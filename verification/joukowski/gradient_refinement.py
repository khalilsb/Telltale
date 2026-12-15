"""Independently refine the outer grid and wall panels for the upper laminar branch."""
import argparse
from bisect import bisect_right
import csv
import json
import math
from pathlib import Path
import subprocess

from laminar import analytic_branch, thickness
import _aeroflow  # noqa: F401
from aeroflow.airfoil import mapped
from aeroflow.airfoil import records


CONFIGURATIONS = ((160, 512), (320, 512), (640, 512), (320, 256), (320, 1024), (640, 1024))
PLACEMENTS = {"centered": [0., 0.], "shifted": [0.37, -0.23]}


def analyze(case, out, analytic_curve):
    result = json.loads((out / "result.json").read_text())
    if result["status"] != "converged":
        raise ValueError(f"{out}: {result.get('failure')}")
    surface = records(out / "surface.csv")
    fit = records(out / "reconstruction.csv")
    upper = [r for r in records(out / "boundary_layer.csv") if r["branch"] == "upper"]
    layer = json.loads((out / "boundary_layer.json").read_text())
    assert layer["upper"]["termination"] == "separation_criterion"
    geometry = case["geometry"]
    panels = geometry["panels"]
    chord = case["reference"]["length"]
    u_inf = case["freestream"]["speed"]
    scale = chord/u_inf
    assert len(surface) == len(fit) == panels
    vertices = [mapped(math.tau*k/panels, geometry) for k in range(panels+1)]
    le = vertices[panels//2].real
    stag_angle = math.pi+2*math.radians(case["freestream"]["angle_of_attack_deg"])
    stag_panel = int(panels*stag_angle/math.tau)
    analytic_stag_arc = (sum(abs(vertices[i+1]-vertices[i]) for i in range(stag_panel))
                         + abs(mapped(stag_angle, geometry)-vertices[stag_panel]))
    arc = 0.
    boundaries = [arc]
    samples = []
    for i, (row, replay) in enumerate(zip(surface, fit, strict=True)):
        assert row["theta_rad"] == replay["theta_rad"]
        length = abs(vertices[i+1]-vertices[i])
        if arc+length/2 < min(analytic_stag_arc, layer["stagnation_contour_arc"]):
            x = ((vertices[i]+vertices[i+1]).real/2-le)/chord
            samples.append((arc+length/2, x, -float(row["tangential_speed"]),
                            u_inf*math.sqrt(1-float(replay["exact_field_cp"])),
                            u_inf*math.sqrt(1-float(row["analytic_cp"]))))
        arc += length
        boundaries.append(arc)
    terminal = upper[-1]
    criterion_arc = float(terminal["contour_arc"])
    theta = float(terminal["momentum_thickness"])
    q = theta**2/layer["kinematic_viscosity"]
    measured = float(terminal["lambda"])/q
    gradients, candidates = [], []
    for i in range(len(samples)-1, 0, -1):
        a, b = samples[i], samples[i-1]
        ds = a[0]-b[0]
        g, replay, exact = [(b[j]-a[j])/ds for j in (2, 3, 4)]
        x = (a[1]+b[1])/2
        gradients.append(dict(x_over_c=x, x_start=a[1], x_end=b[1], geometric_upper=i < panels//2, ds=ds, solved=g*scale,
                              exact_field_fit=replay*scale, analytic=exact*scale))
        # At a station, either adjacent slope can be active. Recover the one
        # actually used from the native terminal lambda and momentum thickness.
        if b[0]-1e-10*chord <= criterion_arc <= a[0]+1e-10*chord:
            candidates.append((abs(g-measured), g, replay, exact))
    error, g, replay, exact = min(candidates)
    assert error < 1e-7*max(1., abs(measured))
    index = bisect_right(boundaries, criterion_arc)-1
    t = (criterion_arc-boundaries[index])/(boundaries[index+1]-boundaries[index])
    x_event = ((vertices[index]+t*(vertices[index+1]-vertices[index])).real-le)/chord
    ref_distance = (analytic_stag_arc-criterion_arc)/chord
    ref_lambda = None
    if 0 <= ref_distance <= analytic_curve[-1][0]:
        ref_theta = chord*thickness(analytic_curve, ref_distance)
        ref_lambda = ref_theta**2*exact/layer["kinematic_viscosity"]
    band = [r for r in gradients if r["geometric_upper"] and 0.005 <= r["x_over_c"] <= 0.05]
    def rms(key):
        return math.sqrt(sum(r["ds"]*(r[key]-r["analytic"])**2 for r in band) /
                         sum(r["ds"] for r in band))
    summary = dict(upper_s_over_c=float(terminal["s"])/chord, event_x_over_c=x_event,
                   event_lambda=float(terminal["lambda"]), event_gradient=g*scale,
                   event_exact_field_gradient=replay*scale, event_analytic_gradient=exact*scale,
                   event_analytic_lambda=ref_lambda,
                   solved_gradient_rms_error=rms("solved"), exact_field_gradient_rms_error=rms("exact_field_fit"))
    return summary, gradients


def run_cases(exe, root, configurations, wall_fit=None):
    case = json.loads(Path(__file__).with_name("case.json").read_text())
    case["boundary_layer"] = {"method": "one_way_thwaites", "station_stride": 1}
    case["solver"]["max_iterations"] = 3600
    if wall_fit is not None:
        case["solver"]["wall_velocity_fit"] = wall_fit
    for cells, panels in configurations:
        for placement, shift in PLACEMENTS.items():
            name = f"{placement}-g{cells}-p{panels}"
            case.update(case_id=name, grid={"cells": [cells, cells], "translation_fraction": shift})
            case["geometry"]["panels"] = panels
            cfg, out = root / f"{name}.json", root / name
            cfg.write_text(json.dumps(case, indent=2), encoding="utf-8")
            subprocess.run([exe, "--case", cfg, "--out", out, "--check-reconstruction"], check=True)
            print(name, flush=True)


def summarize(root, plots):
    base = json.loads(Path(__file__).with_name("case.json").read_text())
    analytic_curve = analytic_branch(base, 0)
    report = {"analytic_upper_s_over_c": analytic_curve[-1][0], "runs": []}
    baseline = {}
    for cells, panels in CONFIGURATIONS:
        for placement in PLACEMENTS:
            name = f"{placement}-g{cells}-p{panels}"
            case = json.loads((root / f"{name}.json").read_text())
            out = root / name
            summary, gradients = analyze(case, out, analytic_curve)
            with (out / "upper_gradient.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=gradients[0].keys())
                writer.writeheader()
                writer.writerows(gradients)
            report["runs"].append(dict(cells=cells, panels=panels, placement=placement, **summary))
            if (cells, panels) == (320, 512):
                baseline[placement] = (gradients, summary)
    (root / "comparison.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    if plots:
        plot(report, baseline, root / "upper-gradient-refinement.png")


def plot(report, baseline, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.2), layout="constrained")
    fig.suptitle("Upper-surface velocity gradient and first laminar separation criterion")
    for ax, (placement, (gradients, event)) in zip(axes[0], baseline.items()):
        band = [r for r in gradients if r["geometric_upper"] and 0.004 <= r["x_over_c"] <= 0.056]
        edges = [r["x_start"] for r in band]+[band[-1]["x_end"]]
        for key, label, color, line in (("solved", "Solved field", "#17698b", "-"),
                                        ("exact_field_fit", "Fit to exact field", "#b55431", "--"),
                                        ("analytic", "Analytic gradient", "#202020", "-")):
            ax.stairs([r[key] for r in band], edges, baseline=None, linestyle=line, color=color, label=label, lw=1.5)
        ax.plot(event["event_x_over_c"], event["event_gradient"], "o", color="#17698b",
                label="First criterion")
        ax.set(title=f"{placement.capitalize()} · 320 × 320, 512 panels",
               xlabel="Chord position  $x/c$", ylabel="Gradient  $(c/U_∞)\u2009dU_e/ds$")
        ax.legend(fontsize=8)
    for ax, changing, fixed, count, xlabel in (
        (axes[1, 0], "cells", "panels", 512, "Cartesian cells per axis"),
        (axes[1, 1], "panels", "cells", 320, "Surface panels")):
        for placement, color, mark in (("centered", "#17698b", "o"), ("shifted", "#b55431", "s")):
            series = sorted((r for r in report["runs"] if r[fixed] == count and r["placement"] == placement),
                            key=lambda r: r[changing])
            x = [r[changing] for r in series]
            ax.plot(x, [r["upper_s_over_c"] for r in series], marker=mark, color=color,
                    label=placement.capitalize() if changing == "cells" else f"{placement.capitalize()}, 320²")
            if changing == "panels":
                fine = sorted((r for r in report["runs"] if r["cells"] == 640 and r["placement"] == placement),
                              key=lambda r: r["panels"])
                ax.plot([r["panels"] for r in fine], [r["upper_s_over_c"] for r in fine],
                        marker=mark, markerfacecolor="white", ls=":", color=color, label=f"{placement.capitalize()}, 640²")
        ax.axhline(report["analytic_upper_s_over_c"], color="#202020", ls="--", label="Analytic edge speed")
        ax.set(title="Grid refinement at 512 panels" if changing == "cells" else "Panel refinement on two Cartesian grids",
               xlabel=xlabel, ylabel="First criterion  $s/c$", xticks=x, ylim=(0, 0.2))
        ax.legend(fontsize=8)
    for ax in axes.flat:
        ax.grid(alpha=0.2)
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="new directory for the refinement campaign")
    parser.add_argument("--plots", action="store_true")
    parser.add_argument("--reuse", action="store_true", help="analyze existing runs in --out")
    args = parser.parse_args()
    if not args.reuse:
        args.out.mkdir(parents=True)
        run_cases(args.executable.resolve(), args.out, CONFIGURATIONS)
    summarize(args.out, args.plots)
