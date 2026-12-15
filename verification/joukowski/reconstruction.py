"""Controlled wall-fit replay at fixed outer solution and at two grid placements."""
import argparse
import cmath
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import records
from aeroflow.checks import check


def experiment(exe, root, plots):
    reports, curves = {}, {}
    for name, shift in (("centered", [0, 0]), ("shifted", [0.37, -0.23])):
        case = json.loads(Path(__file__).with_name("case.json").read_text())
        case.update(case_id=name, grid={"cells": [320, 320], "translation_fraction": shift})
        cfg = root / f"{name}.json"
        cfg.write_text(json.dumps(case, indent=2), encoding="utf-8")
        out = root / name
        subprocess.run([exe, "--case", cfg, "--out", out, "--check-reconstruction"], check=True)
        result = json.loads((out / "result.json").read_text())
        diagnostics = json.loads((out / "diagnostics.json").read_text())
        assert result["status"] == "converged"
        surface, audit = records(out / "surface.csv"), records(out / "reconstruction.csv")
        geom = case["geometry"]
        d, b = geom["circle_offset"], geom["map_scale"]
        n = geom["panels"]
        assert len(surface) == len(audit) == n
        def vertex(theta):
            zeta = (1+d)*cmath.exp(1j*theta)-d
            return b*(zeta+1/zeta)
        vertices = [vertex(2*math.pi*k/n) for k in range(n+1)]
        le = vertices[n//2].real
        chord = vertices[0].real-le
        errors = {key: [] for key in ("flat_solved", "curved_solved", "flat_exact", "curved_exact")}
        x, arc, fx, fy = [], [], 0., 0.
        for i, (s, a) in enumerate(zip(surface, audit, strict=True)):
            assert float(s["theta_rad"]) == float(a["theta_rad"])
            edge = vertices[i+1]-vertices[i]
            old_cp = float(a["flat_cp"])
            fx -= old_cp*edge.imag/case["reference"]["area"]
            fy += old_cp*edge.real/case["reference"]["area"]
            xc = (float(s["x"])-diagnostics["center"][0]-le)/chord
            if s["side"] == "upper" and xc <= 0.05:
                x.append(xc)
                arc.append(abs(edge))
                ref = float(s["analytic_cp"])
                for key, cp in zip(errors, (old_cp, float(s["cp"]), float(a["flat_exact_field_cp"]),
                                            float(a["exact_field_cp"])), strict=True):
                    errors[key].append(cp-ref)
        assert len(x) >= 2, "upper leading-edge interval has insufficient stations"
        rms = {key: math.sqrt(sum(w*e**2 for w,e in zip(arc,values))/sum(arc))
               for key,values in errors.items()}
        alpha = math.radians(case["freestream"]["angle_of_attack_deg"])
        cl = fy*math.cos(alpha)-fx*math.sin(alpha)
        cd = fx*math.cos(alpha)+fy*math.sin(alpha)
        cl_exact = 2*diagnostics["analytic_circulation"]/(case["freestream"]["speed"]*case["reference"]["area"])
        coeff = result["coefficients"]
        reports[name] = dict(nose_cp_rms=rms, flat_cl=cl, curved_cl=coeff["lift"], analytic_cl=cl_exact,
                             flat_cd=cd, curved_cd=coeff["drag_pressure"], convergence=result["convergence"])
        print(name, json.dumps(reports[name]), flush=True)
        curves[name] = (x, errors)
    (root / "comparison.json").write_text(json.dumps(reports, indent=2), encoding="utf-8")
    if plots:
        plot(curves, root / "leading-edge-reconstruction.png")
    for report in reports.values():
        rms = report["nose_cp_rms"]
        for source in ("exact", "solved"):
            assert rms[f"curved_{source}"] < 0.75*rms[f"flat_{source}"]
        assert abs(report["curved_cl"]-report["analytic_cl"]) < abs(report["flat_cl"]-report["analytic_cl"])
        assert abs(report["curved_cd"]) < abs(report["flat_cd"])
        assert report["convergence"]["global_mass_imbalance"] <= 5e-9
    check_cubic_nose(exe,root)


def check_cubic_nose(exe,root):
    """Compare fits on the same inviscid field, including the translated grid."""
    case = json.loads(Path(__file__).with_name("fixed-trip.json").read_text())
    case["boundary_layer"]["transition_length_over_c"] = .01
    for side,shift in (("centered",[0,0]),("shifted",[.37,-.23])):
        case["grid"]["translation_fraction"] = shift
        runs = []
        for fit in ("tapered_shared_nose","cubic_nose","constrained_cubic_nose"):
            case["solver"]["wall_velocity_fit"] = fit
            case["case_id"] = side+"-"+fit
            out = root/case["case_id"]
            cfg = out.with_suffix(".json")
            cfg.write_text(json.dumps(case))
            subprocess.run([exe,"--case",cfg,"--out",out,"--check-reconstruction"],check=True)
            result = json.loads((out/"result.json").read_text())
            diag = json.loads((out/"diagnostics.json").read_text())
            assert result["status"]=="converged" and diag["wall_velocity_fit"]==fit
            runs.append((diag,result["coefficients"],records(out/"surface.csv")))
        base,old,surface = runs[0]
        le = 2*case["geometry"]["map_scale"]-case["reference"]["length"]
        for trial,new,changed in runs[1:]:
            assert trial["circulation"]==base["circulation"]
            assert trial["cp_rms"] < .6*base["cp_rms"]
            assert abs(new["drag_pressure"]) < .45*abs(old["drag_pressure"])
            assert abs(new["lift"]-2*trial["analytic_circulation"]/
                       (case["freestream"]["speed"]*case["reference"]["area"])) < .0004
            for a,b in zip(surface,changed,strict=True):
                if (float(a["x"])-trial["center"][0]-le)/case["reference"]["length"]>=.1:
                    assert a["cp"]==b["cp"]
        for (diag,loads,_),fit in zip(runs,("tapered","cubic","constrained cubic")):
            check(f"1° {side}, {fit} nose fit: inviscid pressure drag, exact 0", loads["drag_pressure"])
        assert runs[2][0]["cp_rms"] < runs[1][0]["cp_rms"]
        assert abs(runs[2][1]["drag_pressure"]) < abs(runs[1][1]["drag_pressure"])


def plot(curves, path):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True, layout="constrained")
    fig.suptitle("Upper-surface pressure error near the leading edge · 320 × 320, 5°")
    for ax, (placement, (x, errors)) in zip(axes, curves.items()):
        ax.axhline(0, lw=0.8, color="#555555")
        for fit, color in (("flat", plotting.ORANGE), ("curved", plotting.BLUE)):
            for source, ls in (("solved", "-"), ("exact", "--")):
                ax.plot(x, errors[f"{fit}_{source}"], ls, color=color,
                        label=f"{fit.capitalize()} fit · {source} potential")
        ax.set(title=f"{placement.capitalize()} grid", xlabel="Chord position  x/c", xlim=(0, 0.05))
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("Computed $C_p$ − analytic $C_p$")
    axes[1].legend(fontsize=8)
    plotting.save(fig,path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--out", type=Path, help="new directory for fields and comparison")
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()
    if args.plots and not args.out:
        parser.error("--plots requires --out")
    if args.out:
        args.out.mkdir(parents=True)
        experiment(args.executable.resolve(), args.out, args.plots)
    else:
        with TemporaryDirectory() as tmp:
            experiment(args.executable.resolve(), Path(tmp), False)
