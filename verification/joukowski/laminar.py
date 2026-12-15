"""Check the one-way Thwaites march on solved and analytic Joukowski velocities."""
import argparse
import cmath
import csv
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import mapped
from aeroflow.checks import check


def analytic_branch(case, end_angle, steps=16384):
    """Independent dense quadrature of U^5 using the exact Kutta edge velocity."""
    geometry, flow = case["geometry"], case["freestream"]
    alpha = math.radians(flow["angle_of_attack_deg"])
    start = math.pi + 2*alpha
    nu = flow["dynamic_viscosity"]/flow["density"]
    chord = case["reference"]["length"]
    offset = geometry["circle_offset"]
    def speed(angle):
        zeta = (1 + offset)*cmath.exp(1j*angle) - offset
        return abs(2*flow["speed"]*(math.sin(angle-alpha) + math.sin(alpha))/abs(1-1/zeta**2))
    da = (end_angle-start)/steps
    arc, integral, u0 = 0., 0., 0.
    pos = mapped(start, geometry)
    curve = []
    for k in range(1, steps):  # exclude the cusped TE
        angle = start + k*da
        next_pos = mapped(angle, geometry)
        ds = abs(next_pos-pos)
        u1 = speed(angle)
        gradient = (u1-u0)/ds
        if k == 1:
            curve.append((0., math.sqrt(0.075*nu/gradient)/chord))
        # Three-point Gauss rule in angle includes the analytic arc Jacobian.
        for node, weight in ((-math.sqrt(0.6), 5/9), (0., 8/9), (math.sqrt(0.6), 5/9)):
            a = angle - da/2 + node*da/2
            w = (1 + offset)*cmath.exp(1j*a)
            jacobian = geometry["map_scale"]*abs(w*(1 - 1/(w-offset)**2))
            integral += weight*abs(da)*jacobian*speed(a)**5/2
        arc += ds
        q = 0.45*integral/u1**6
        curve.append((arc/chord, math.sqrt(nu*q)/chord))
        if q*gradient <= -0.09:
            return curve
        pos, u0 = next_pos, u1
    raise ValueError("analytic branch did not reach the separation criterion")


def read_branch(rows, side, meta, chord):
    branch = [r for r in rows if r["branch"] == side]
    assert len(branch) == meta["stations"] and float(branch[0]["edge_speed"]) == 0
    assert meta["termination"] == "separation_criterion"
    assert float(branch[-1]["lambda"]) <= -0.09 + 1e-12
    curve = [(float(r["s"])/chord, float(r["momentum_thickness"])/chord) for r in branch]
    assert curve[0][0] == 0 and all(math.isfinite(y) and y > 0 for _, y in curve)
    assert all(b[0] > a[0] for a, b in zip(curve, curve[1:]))
    return curve


def thickness(curve, distance):
    for (sa, a), (sb, b) in zip(curve, curve[1:]):
        if sa <= distance <= sb:
            return a + (b-a)*(distance-sa)/(sb-sa)
    raise ValueError(f"station {distance} outside attached interval")


def check_shared_nose(exe, root):
    """The shifted mesh used to reverse the sign of acceleration across the nose."""
    case = json.loads(Path(__file__).with_name("case.json").read_text())
    case.update(case_id="shared-nose", grid={"cells": [320, 320], "translation_fraction": [0.37, -0.23]},
                boundary_layer={"method": "one_way_thwaites"})
    case["geometry"]["panels"] = 1024
    case["solver"]["wall_velocity_fit"] = "tapered_shared_nose"
    cfg, out = root/"shared-nose.json", root/"shared-nose"
    cfg.write_text(json.dumps(case, indent=2), encoding="utf-8")
    subprocess.run([exe, "--case", cfg, "--out", out, "--check-reconstruction"], check=True)
    with (out/"surface.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    half = len(rows)//2
    upper, lower = rows[half-1:half+1]
    change = float(lower["tangential_speed"])-float(upper["tangential_speed"])
    exact = math.sqrt(1-float(upper["analytic_cp"]))-math.sqrt(1-float(lower["analytic_cp"]))
    check("Shared nose: speed step over exact step", change/exact, reference=1, below=.5)
    layer = json.loads((out/"boundary_layer.json").read_text())
    assert layer["upper"]["termination"] == "separation_criterion"
    assert abs(layer["upper"]["end_s"]/case["reference"]["length"]-analytic_branch(case,0)[-1][0]) < 0.012
    # Mirror incidence and body translation together, swapping suction sides.
    case["case_id"] = "shared-nose-reflected"
    case["freestream"]["angle_of_attack_deg"] *= -1
    case["grid"]["translation_fraction"][1] *= -1
    reflected_cfg, reflected = root/"shared-nose-reflected.json", root/"shared-nose-reflected"
    reflected_cfg.write_text(json.dumps(case, indent=2), encoding="utf-8")
    subprocess.run([exe, "--case", reflected_cfg, "--out", reflected], check=True)
    mirrored = json.loads((reflected/"boundary_layer.json").read_text())
    for a, b in (("upper", "lower"), ("lower", "upper")):
        assert layer[a]["termination"] == mirrored[b]["termination"]
        assert abs(layer[a]["end_s"]-mirrored[b]["end_s"])/case["reference"]["length"] < 1e-6
    loads = json.loads((out/"result.json").read_text())["coefficients"]
    mirrored_loads = json.loads((reflected/"result.json").read_text())["coefficients"]
    assert abs(loads["lift"] + mirrored_loads["lift"]) < 1e-6
    assert abs(loads["drag_pressure"] - mirrored_loads["drag_pressure"]) < 1e-6


def experiment(exe, root, plots):
    case = json.loads(Path(__file__).with_name("case.json").read_text())
    geometry = case["geometry"]
    chord = case["reference"]["length"]
    leading_edge = mapped(math.pi, geometry).real
    alpha = math.radians(case["freestream"]["angle_of_attack_deg"])
    exact_stag = (mapped(math.pi + 2*alpha, geometry)-leading_edge)/chord
    curves = {"analytic": {side: analytic_branch(case, angle)
                            for side, angle in (("upper", 0), ("lower", math.tau))}}
    for side, angle in (("upper", 0), ("lower", math.tau)):
        coarse = analytic_branch(case, angle, 8192)
        assert abs(curves["analytic"][side][-1][0]-coarse[-1][0]) < 0.0004
    stagnation = {"analytic": [exact_stag.real, exact_stag.imag]}
    for placement, shift in (("centered", [0, 0]), ("shifted", [0.37, -0.23])):
        previous = None
        for stride in (1, 2):
            name = f"{placement}-{stride}"
            case.update(case_id=name, grid={"cells": [320, 320], "translation_fraction": shift},
                        boundary_layer={"method": "one_way_thwaites", "station_stride": stride})
            cfg, out = root / f"{name}.json", root / name
            cfg.write_text(json.dumps(case, indent=2), encoding="utf-8")
            subprocess.run([exe, "--case", cfg, "--out", out], check=True)
            result = json.loads((out / "result.json").read_text())
            assert result["status"] == "converged"
            assert "one_way_laminar_diagnostic" in result["validity_flags"]
            if previous is not None:
                assert result["coefficients"] == previous
            previous = result["coefficients"]
            layer = json.loads((out / "boundary_layer.json").read_text())
            center = json.loads((out / "diagnostics.json").read_text())["center"]
            stag = (complex(*layer["stagnation"])-complex(*center)-leading_edge)/chord
            check(f"{name}: stagnation point / chord", abs(stag-exact_stag), below=0.003)
            stagnation[name] = [stag.real, stag.imag]
            with (out / "boundary_layer.csv").open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            curves[name] = {side: read_branch(rows, side, layer[side], chord)
                            for side in ("upper", "lower")}
    report = {}
    for name, sides in curves.items():
        report[name] = {"stagnation_xy_over_c": stagnation[name]}
        for side, curve in sides.items():
            station = 0.02 if side == "upper" else 0.1
            report[name][side] = {"criterion_s_over_c": curve[-1][0], "sample_s_over_c": station,
                                  "theta_over_c": thickness(curve, station)}
            reference = thickness(curves["analytic"][side], station)
            tolerance = 0.12 if side == "upper" else 0.01
            if name != "analytic":
                check(f"{name}, {side}: laminar theta, relative", thickness(curve, station)/reference-1, below=tolerance)
    (root / "comparison.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    if plots:
        plot(curves, root / "joukowski-laminar.png")


def plot(curves, path):
    plt = plotting.pyplot()
    styles = {"analytic": ("Analytic edge speed", "#252525", "-"),
              "centered-1": ("Centered, every station", plotting.BLUE, "-"),
              "centered-2": ("Centered, every second", plotting.BLUE, "--"),
              "shifted-1": ("Shifted, every station", plotting.ORANGE, "-"),
              "shifted-2": ("Shifted, every second", plotting.ORANGE, "--")}
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), layout="constrained")
    fig.suptitle("Laminar momentum thickness to the first separation criterion")
    for ax, side in zip(axes, ("upper", "lower")):
        for name, (label, color, style) in styles.items():
            x, y = zip(*curves[name][side])
            ax.plot(x, [v*1000 for v in y], style, color=color, label=label, linewidth=1.6)
            ax.plot(x[-1], y[-1]*1000, "o", color=color, ms=4)
        ax.set(title=f"{side.capitalize()} branch", xlabel="Arc from stagnation  $s/c$",
               ylabel=r"Momentum thickness  $10^3\theta/c$", xlim=(0, None))
        ax.grid(alpha=0.2)
    axes[1].legend(fontsize=8)
    plotting.save(fig,path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--out", type=Path, help="new directory for cases, fields and report")
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True)
        experiment(args.executable.resolve(), args.out, args.plots)
    elif args.plots:
        parser.error("--plots requires --out")
    else:
        with TemporaryDirectory() as tmp:
            experiment(args.executable.resolve(), Path(tmp), False)
            check_shared_nose(args.executable.resolve(), Path(tmp))
