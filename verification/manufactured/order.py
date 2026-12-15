"""Observed order of the manufactured potential solve at Mach 0 and 0.4."""
import argparse
from pathlib import Path
import subprocess

import _aeroflow  # noqa: F401
from aeroflow.checks import check, order


def campaign(exe):
    proc = subprocess.run([exe], capture_output=True, text=True, check=True)
    print(proc.stdout, end="")
    header, *rows = [line.split() for line in proc.stdout.splitlines()]
    assert header == ["Mach", "N", "sweeps", "residual_inf", "mass_imbalance", "phi_error_inf"]
    for mach in sorted({row[0] for row in rows}, key=float):
        runs = [row for row in rows if row[0] == mach]
        assert len(runs) == 3
        order(f"Mach {mach}: peak potential error", [int(r[1]) for r in runs], [float(r[5]) for r in runs], above=1.95)
        check(f"Mach {mach}: largest mass imbalance", max(float(r[4]) for r in runs), below=1e-8)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verify", type=Path)
    campaign(parser.parse_args().verify)
