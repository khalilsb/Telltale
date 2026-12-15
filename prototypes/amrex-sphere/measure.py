"""Run every case of the AMReX trial and store the raw output.

python measure.py SERIAL_EXE MPI_EXE --out results.json

Not part of `aero verify`: it needs the AMReX builds described in README.md.
"""
import argparse
import json
from pathlib import Path
import platform
import subprocess

GRIDS = (32, 64, 128)
PLACEMENTS = {"centred": (0., 0., 0.), "shifted": (.3, .4, .2)}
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=Path)
    parser.add_argument("mpi", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    result = {"amrex": "26.12", "compiler": "MSVC 2022, Release", "processor": platform.processor(),
              "accuracy": [], "circulation": [], "thin": [], "parallel": []}

    def record(group, row, **labels):
        result[group].append({**labels, **row})
        print(group, labels, {k: row.get(k) for k in ("iterations", "solve_seconds", "speed_error_rms", "phi_error_max",
                                                     "fine_net_flux", "error")}, flush=True)

    for placement, shift in PLACEMENTS.items():
        for levels in (1, 2):
            for n in GRIDS:
                record("accuracy", run(args.serial, n=n, levels=levels, shift=shift), placement=placement)
    for levels in (1, 2):
        for n in GRIDS:
            record("circulation", run(args.serial, geometry="cylinder", n=n, levels=levels))
    for n in GRIDS[:2]:  # the body itself crosses the refined boundary
        record("circulation", run(args.serial, geometry="cylinder", n=n, levels=2, span=0))
    for geometry, sizes in (("wedge", (.6, .2, .1)), ("plate", (.9, .2))):
        for thickness in sizes:
            for offset in (0., .3, .5):  # distance of the mid-plane from a grid plane, in coarse cells
                for levels, coarsen in ((1, 1), (2, 1), (2, 0)):
                    record("thin", run(args.serial, geometry=geometry, thickness=thickness, n=32, levels=levels,
                                       coarsen=coarsen, shift=(0., 0., offset)))
    for n in (64, 128):
        for ranks in (1, 2, 4, 8):
            for repeat in range(args.repeats):
                record("parallel", run(args.mpi, ranks=ranks, n=n, levels=2), repeat=repeat)
    args.out.write_text(json.dumps(result, indent=1)+"\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
