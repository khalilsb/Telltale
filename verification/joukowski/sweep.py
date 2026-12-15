"""Independent conformal-map checks of native lifting solutions."""
import argparse
import cmath
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import _aeroflow  # noqa: F401
from aeroflow.checks import check, order


def sweep(exe, root):
    def run(name, n, alpha=5, shift=(0, 0), wake=0, extent=5, farfield="analytic", panels=512):
        case = json.loads(Path(__file__).with_name("case.json").read_text())
        case.update(case_id=name, grid=dict(cells=[n, n], translation_fraction=shift),
                    domain=dict(lower=[-extent]*2, upper=[extent]*2, farfield=farfield))
        case["freestream"]["angle_of_attack_deg"] = alpha
        case["wake"]["angle_deg"] = wake
        case["geometry"]["panels"] = panels
        config = root / (name + ".json")
        config.write_text(json.dumps(case))
        dest = root / name
        subprocess.run([exe, "--case", config, "--out", dest], check=True)
        result = json.loads((dest / "result.json").read_text())
        diag = json.loads((dest / "diagnostics.json").read_text())
        coeff = result["coefficients"]
        flow = result["convergence"]
        assert result["status"] == "converged"
        assert flow["outer_residual"] <= case["solver"]["nonlinear_tolerance"]
        assert flow["global_mass_imbalance"] <= case["solver"]["mass_balance_tolerance"]
        assert flow["kutta_residual"] < 1e-10
        assert flow["wake_jump_residual"] < 1e-10
        incidence = math.radians(alpha)
        radius = 1.1
        exact_gamma = 4*math.pi*radius*math.sin(incidence)
        exact_cl = 2*exact_gamma/case["reference"]["length"]
        assert abs(diag["analytic_circulation"]-exact_gamma) < 1e-12
        # Independent cylinder-plane tangential velocity divided by map stretch.
        with (dest / "surface.csv").open() as stream:
            stations = list(csv.DictReader(stream))
        assert len(stations) == panels
        for row in stations:
            theta = float(row["theta_rad"])
            zeta = radius*cmath.exp(1j*theta)-0.1
            speed = (-2*math.sin(theta-incidence)-2*math.sin(incidence))/abs(1-1/zeta**2)
            assert abs(1-speed**2-float(row["analytic_cp"])) < 1e-10
            assert row["side"] == ("upper" if theta < math.pi else "lower")
        print(f"{name:17} {diag['circulation']:+.6f} {coeff['lift']:+.6f} "
              f"{coeff['drag_pressure']:+.6f} {diag['cp_rms']:.6f}", flush=True)
        return (diag["cp_rms"], abs(coeff["lift"]-exact_cl), coeff["drag_pressure"],
                coeff["lift"], diag["circulation"])

    coarse, mid, fine = (run(f"grid-{n}", n) for n in (80, 160, 320))
    assert fine[0] < mid[0] < coarse[0] and fine[1] < coarse[1] and abs(fine[2]) < abs(coarse[2])
    exact = 4*math.pi*1.1*math.sin(math.radians(5))
    check("5°: surface Cp RMS error at 320²", fine[0], below=0.12)
    check("5°: lift from pressure at 320²", fine[3], reference=2*exact/(4+1/30), below=0.025)
    check("5°: circulation at 320²", fine[4], reference=exact, below=0.003)
    check("5°: inviscid pressure drag at 320², exact 0", fine[2])
    sizes, runs = (80, 160, 320), (coarse, mid, fine)
    order("5°: surface Cp RMS error", sizes, [r[0] for r in runs])
    order("5°: pressure drag error", sizes, [r[2] for r in runs])
    assert abs(fine[3]-2*fine[4]/(4+1/30)) < 0.025
    symmetric = run("zero-incidence", 160, alpha=0)
    negative = run("negative", 160, alpha=-5)
    check("0°: lift plus circulation", abs(symmetric[3])+abs(symmetric[4]), below=1e-7)
    check("±5°: mirror error in loads", abs(negative[3]+mid[3])+abs(negative[4]+mid[4])+abs(negative[2]-mid[2]),
          below=1e-7)
    shifted = run("shifted", 160, shift=(0.37, -0.23))
    check("5°: lift change from moving the grid, 160²", shifted[3]-mid[3], below=0.05)
    for angle in (-20, 20):
        rotated = run(f"cut-{angle}", 160, shift=(0.37,-0.23), wake=angle)
        check(f"5°: load change with the cut at {angle}°", max(abs(a-b) for a,b in zip(shifted, rotated)), below=1e-6)
    finer_surface = run("tessellation", 160, panels=1024)
    check("5°: lift change from 1,024 panels, 160²", finer_surface[3]-mid[3], below=0.01)
    small = run("truncated-box", 160, farfield="uniform_plus_circulation")
    large = run("larger-box", 240, extent=7.5, farfield="uniform_plus_circulation")
    assert abs(large[4]-mid[4]) < abs(small[4]-mid[4])
    check("5°: relative circulation loss, half-width 5, simple farfield", small[4]/exact-1)
    check("5°: relative circulation loss, half-width 7.5, simple farfield", large[4]/exact-1)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("executable", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--plots", action="store_true", help="save verification figures under --out/plots")
    args = p.parse_args()
    if args.plots and not args.out:
        p.error("--plots requires --out to retain the figures")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        sweep(args.executable.resolve(), args.out)
        if args.plots:
            subprocess.run([sys.executable, Path(__file__).resolve().parents[1] / "plot_sweep.py",
                            "joukowski", args.out], check=True)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            sweep(args.executable.resolve(), Path(tmp))
