"""Compare archived native solves at the same lower-surface polygon station."""
import argparse
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from endpoint_probe import lower_branch
import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon
from aeroflow.airfoil import records


def read(path):
    return json.loads(path.read_text())


def profile(source, centers, gap, chord, speed):
    rows = lower_branch(source)
    nu = read(source/"boundary_layer.json")["kinematic_viscosity"]
    surface = records(source/"surface.csv")
    velocity = np.array([float(r["tangential_speed"]) for r in surface])
    edge_gradient = np.diff(velocity)/np.diff(centers)
    local = np.flatnonzero(abs(centers-gap) < 0.022*chord)
    data = {i: dict(x=(centers[i]-gap)/chord, gradient=edge_gradient[i-1]*chord/speed,
                    lam=None, displacement_gradient=None, theta2_over_nu=None) for i in local}
    for k, (prev, row) in enumerate(zip(rows, rows[1:]), 1):
        arc = float(row["contour_arc"])
        if abs(arc-gap) >= 0.022*chord:
            continue
        i = int(np.argmin(abs(centers-arc)))
        if abs(centers[i]-arc) > 1e-10*chord:
            assert k == len(rows)-1  # separation inside a segment
            continue
        q = float(row["momentum_thickness"])**2/nu
        lam = float(row["lambda"])
        if k < len(rows)-1:
            assert math.isclose(lam, q*edge_gradient[i-1], rel_tol=1e-8, abs_tol=1e-10)
        data[i].update(lam=lam, theta2_over_nu=q)
        if row["displacement_thickness"] and prev["displacement_thickness"]:
            ds = float(row["s"])-float(prev["s"])
            data[i]["displacement_gradient"] = (float(row["displacement_thickness"]) -
                                                 float(prev["displacement_thickness"]))/ds
    index = int(np.argmin(abs(centers-gap)))
    assert abs(centers[index]-gap) < 1e-10*chord
    # A terminal lambda can use the outgoing slope on a separation event.
    end_offset = (float(rows[-1]["contour_arc"])-gap)/chord
    location = "interior" if end_offset > 1e-10 else "terminal" if abs(end_offset)<=1e-10 else "ended_before"
    return list(data.values()), dict(**data[index], location=location, lower_end_offset_over_c=end_offset)


def compare(study, downstream, upstream, figure):
    narrow = read(upstream/"1h"/"comparison.json")
    wide = {(r["placement"], r["weight"]): r for r in read(upstream/"2h"/"comparison.json")}
    if not narrow:
        raise ValueError("no upstream gap replays found")
    fig, axes = plt.subplots(3, len(narrow), figsize=(11, 7.6), squeeze=False,
                             sharex=True, sharey="row", layout="constrained")
    fig.suptitle("Lower-surface response at the first displacement gap")
    styles = {"Previous": ("0.50", ":"), "Raw update": ("#ad321b", "-"),
              "Downstream 2h": ("#b57718", "--"), "Upstream 1h": ("#006d77", "-"),
              "Upstream 2h": ("#55449b", "--")}
    report = []
    for col, r in enumerate(narrow):
        placement, weight, k = r["placement"], r["weight"], r["update"]
        case = read(study/placement/"unforced.json")
        chord, speed = case["reference"]["length"], case["freestream"]["speed"]
        lengths = np.abs(np.diff(polygon(case)))
        centers = lengths.cumsum()-lengths/2
        tag = f"weight-{round(100*weight):02d}"
        prefix = f"w{round(100*weight):02d}-i"
        name = f"{placement}-{tag}"
        other = wide[placement, weight]
        gap = r["gap_contour_arc"]
        assert other["update"] == k and other["gap_contour_arc"] == gap
        paths = {"Previous": study/placement/(f"{prefix}{k-1:02d}" if k>1 else "unforced"),
                 "Raw update": study/placement/f"{prefix}{k:02d}", "Downstream 2h": downstream/name,
                 "Upstream 1h": upstream/"1h"/name, "Upstream 2h": upstream/"2h"/name}
        for width, record in (("1h", r), ("2h", other)):
            if "next_update" in record:
                paths[f"Next {width}"] = upstream/width/(name+"-next")
        matched = {}
        for label, path in paths.items():
            values, matched[label] = profile(path, centers, gap, chord, speed)
            if label not in styles:
                continue
            color, style = styles[label]
            for ax, field in zip(axes[:, col], ("gradient", "lam", "displacement_gradient")):
                ax.plot([v["x"] for v in values], [v[field] for v in values], style,
                        color=color, marker=".", ms=4, lw=1.5, label=label)
        before, raw = matched["Previous"], matched["Raw update"]
        assert raw["location"] == "interior" and raw["lam"] > 0.1
        contributions = None
        if before["location"] == "interior":
            gradient_term = raw["theta2_over_nu"]*(raw["gradient"]-before["gradient"])*speed/chord
            thickness_term = (raw["theta2_over_nu"]-before["theta2_over_nu"])*before["gradient"]*speed/chord
            assert math.isclose(gradient_term+thickness_term, raw["lam"]-before["lam"], abs_tol=1e-9)
            contributions = dict(edge_gradient=gradient_term, momentum_thickness=thickness_term)
        report.append(dict(placement=placement, weight=weight, update=k, gap_contour_arc=gap,
                           matched=matched, contributions_to_delta_lambda=contributions))
        axes[0,col].set_title(f"{placement.capitalize()} · {weight:.0%} · update {k}", fontsize=11)
        axes[1,col].axhline(0.1, color="0.4", lw=1, ls=":")
        for ax in axes[:,col]:
            ax.axvline(0, color="0.6", lw=0.8, zorder=0)
            ax.grid(alpha=0.16)
        axes[-1,col].set_xlabel("Contour distance from gap / chord")
    for ax, label in zip(axes[:,0], ("Edge-speed gradient\n$(c/U_\\infty)\\, dU_e/ds$",
                                     "Thwaites parameter $\\lambda$",
                                     "Displacement gradient\n$d\\delta^*/ds$")):
        ax.set_ylabel(label)
    fig.legend(*axes[0,0].get_legend_handles_labels(), loc="outside lower center", ncol=5, frameon=False)
    figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure, dpi=175)
    plt.close(fig)
    (upstream/"matched-stations.json").write_text(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("study", "downstream", "upstream", "figure"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    compare(args.study, args.downstream, args.upstream, args.figure)
