"""Run every case of the AMReX trial and store the raw output.

python measure.py SERIAL_EXE MPI_EXE AERO_SOLVE --out results.json

Not part of `aero verify`: it needs the AMReX builds described in README.md.
"""
import argparse
import json
from pathlib import Path
import platform
import subprocess
from tempfile import TemporaryDirectory
import time

ROOT = Path(__file__).resolve().parents[2]
GRIDS = (32, 64, 128)
PLACEMENTS = {"centered": (0., 0., 0.), "shifted": (.3, .4, .2)}
MPIEXEC = Path("C:/Program Files/Microsoft MPI/Bin/mpiexec.exe")


def run(exe, ranks=1, timeout=900, **settings):
    words = [f"{k}={' '.join(map(str, v)) if isinstance(v, tuple) else v}" for k, v in settings.items()]
    argv = []
    for word in words:  # AMReX reads an array as separate words after the name
        argv += word.split(" ")
    command = ([str(MPIEXEC), "-n", str(ranks)] if ranks > 1 else [])+[str(exe), *argv]
    try:
        proc = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {"settings": settings, "ranks": ranks, "error": f"no result after {timeout} s"}
    lines = [line for line in proc.stdout.splitlines() if line.startswith("{")]
    if not lines:
        return {"settings": settings, "ranks": ranks, "error": (proc.stdout+proc.stderr).strip()[-600:],
                "exit_code": proc.returncode}
    return {"settings": settings, **json.loads(lines[0])}


def telltale(solver, n):
    """Telltale's own solver on a 2D cylinder, for the growth of its iterations."""
    case = json.loads((ROOT/"verification/cylinder/case.json").read_text(encoding="utf-8"))
    case["grid"]["cells"] = [n, n]
    case["solver"]["max_iterations"] = 10000
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"case.json"
        path.write_text(json.dumps(case), encoding="utf-8")
        start = time.perf_counter()
        subprocess.run([str(solver), "--case", str(path), "--out", str(Path(tmp)/"out")], check=True, capture_output=True)
        seconds = time.perf_counter()-start
        result = json.loads((Path(tmp)/"out/result.json").read_text(encoding="utf-8"))
    return {"n": n, "cells": n*n, "iterations": result["convergence"]["iterations"], "run_seconds": seconds}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=Path)
    parser.add_argument("mpi", type=Path)
    parser.add_argument("telltale", type=Path, help="Telltale's aero-solve")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--only", choices=("cases", "times"), help="run one half, and keep the other half of --out")
    args = parser.parse_args()
    result = {"amrex": "26.12", "compiler": "MSVC 2022, Release", "processor": platform.processor(),
              "accuracy": [], "fit": [], "circulation": [], "crossing": [], "thin": [], "telltale": [], "parallel": []}
    if args.only and args.out.exists():
        kept = json.loads(args.out.read_text(encoding="utf-8"))
        for group in (("telltale", "parallel") if args.only == "cases" else ("accuracy", "fit", "circulation", "crossing", "thin")):
            result[group] = kept[group]

    def record(group, row, **labels):
        result[group].append({**labels, **row})
        print(group, labels, {k: row.get(k) for k in ("iterations", "solve_seconds", "speed_error_rms", "phi_error_max",
                                                     "cell_imbalance_max", "outer_net_flux", "error")}, flush=True)

    if args.only != "times":
        for placement, shift in PLACEMENTS.items():
            for levels in (1, 2):
                for n in GRIDS:
                    record("accuracy", run(args.serial, n=n, levels=levels, shift=shift), placement=placement)
        for placement, shift in PLACEMENTS.items():  # the wall-speed fit's own error
            for n in GRIDS:
                record("fit", run(args.serial, n=n, levels=2, shift=shift, fit_only=1), placement=placement)
        for levels in (1, 2):
            for n in GRIDS:
                record("circulation", run(args.serial, geometry="cylinder", n=n, levels=levels))
        # The jump faded out before the refined boundary. On one level there is no such
        # boundary, so those runs show the fade's own error.
        for levels in (1, 2):
            for n in GRIDS:
                record("circulation", run(args.serial, geometry="cylinder", n=n, levels=levels, fade=1))
        for radius in (.59, .6, .61):  # a body that crosses the refined boundary
            for n in GRIDS:
                for coarsen in (1, 0):
                    row = run(args.serial, n=n, levels=2, radius=radius, coarsen=coarsen, shift=PLACEMENTS["shifted"])
                    # The wall-speed fit would read cells beyond the refined boundary, and the
                    # cell balance ignores open areas, so neither means anything here.
                    record("crossing", {k: v for k, v in row.items() if not k.startswith(("speed", "cell_imb"))})
        for geometry, sizes in (("wedge", (.6, .2, .1)), ("plate", (.9, .2))):
            for thickness in sizes:
                for offset in (0., .3, .5):  # distance of the mid-plane from a grid plane, in coarse cells
                    for levels, coarsen in ((1, 1), (2, 1), (2, 0)):
                        record("thin", run(args.serial, geometry=geometry, thickness=thickness, n=32, levels=levels,
                                           coarsen=coarsen, shift=(0., 0., offset)))
    if args.only != "cases":
        for n in (64, 128, 256, 512, 1024):
            record("telltale", telltale(args.telltale, n))
        for n in (64, 128):
            for ranks in (1, 2, 4, 8):
                for repeat in range(args.repeats):
                    record("parallel", run(args.mpi, ranks=ranks, n=n, levels=2), repeat=repeat)
    args.out.write_text(json.dumps(result, indent=1)+"\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
