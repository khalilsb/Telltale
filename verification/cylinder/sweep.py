"""Run the native cylinder case on centered and translated Cartesian grids."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import _aeroflow  # noqa: F401
from aeroflow.checks import check, order


def sweep(exe, root):
    base = json.loads(Path(__file__).with_name("case.json").read_text())

    def run(n, shift, injection=0, limit=1500, expect_success=True):
        case = dict(base)
        case["grid"] = {"cells": [n, n], "translation_fraction": shift}
        case["solver"] = dict(base["solver"], max_iterations=limit)
        cid = f"cylinder-{n}-{shift[0]}-{shift[1]}-{injection}-{limit}"
        case["case_id"] = cid
        config = root / (cid + ".json")
        config.write_text(json.dumps(case), encoding="utf-8")
        out = root / cid
        proc = subprocess.run([exe, "--case", config, "--out", out,
                               "--injection-speed", str(injection)], capture_output=True, text=True)
        if proc.returncode != (0 if expect_success else 1):
            raise RuntimeError(f"{cid}: {proc.stdout} {proc.stderr}")
        result = json.loads((out / "result.json").read_text())
        diag = json.loads((out / "diagnostics.json").read_text())
        if not expect_success:
            assert result["status"] == "not_converged" and result["failure"]["code"] == "iteration_limit"
            return
        assert result["status"] == "converged" and result["case_id"] == cid
        assert result["convergence"]["outer_residual"] <= case["solver"]["nonlinear_tolerance"]
        assert result["convergence"]["global_mass_imbalance"] <= case["solver"]["mass_balance_tolerance"]
        expected = 2 * math.pi * case["geometry"]["radius"] * case["freestream"]["density"] * injection
        check(f"{cid}: wall mass flux", diag["wall_flux"], reference=-expected, below=1e-12)
        assert abs(diag["farfield_flux"] - expected) < 1.1e-12
        drag = result["coefficients"]["drag_pressure"]
        print(f"{n:3} {str(shift):15} {injection:5.2f} {diag['cp_rms']:.6f} "
              f"{diag['tangential_speed_rms']:.6f} {drag:+.6e} {diag['farfield_flux']:+.6e}",
              flush=True)
        return diag["cp_rms"], diag["tangential_speed_rms"], abs(drag)

    print("  N shift           Vwall Cp_RMS   Ut_RMS   CD_pressure   farfield_flux")
    for shift in ([0, 0], [0.37, -0.23]):
        coarse, medium, fine = [run(n, shift) for n in (64, 128, 256)]
        for metric in (0, 1):
            assert fine[metric] < medium[metric] < coarse[metric]
        place = "shifted" if shift[0] else "centered"
        check(f"{place}: surface Cp RMS error at 256²", fine[0], below=0.15)
        check(f"{place}: pressure drag at 256², exact 0", fine[2], below=0.03)
        order(f"{place}: surface Cp RMS error", (64, 128, 256), (coarse[0], medium[0], fine[0]))
        if shift[0]:
            assert fine[2] < coarse[2]
    run(128, [0.37, -0.23], injection=0.03)
    run(64, [0, 0], limit=1, expect_success=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("executable", type=Path)
    parser.add_argument("--out", type=Path, help="new directory for cases and results")
    parser.add_argument("--plots", action="store_true", help="save verification figures under --out/plots")
    args = parser.parse_args()
    if args.plots and not args.out:
        parser.error("--plots requires --out to retain the figures")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        sweep(args.executable.resolve(), args.out)
        if args.plots:
            subprocess.run([sys.executable, Path(__file__).resolve().parents[1] / "plot_sweep.py",
                            "cylinder", args.out], check=True)
    else:
        with TemporaryDirectory() as tmp:
            sweep(args.executable.resolve(), Path(tmp))
