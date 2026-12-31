"""Write the tables of XFOIL's lift and layers that section_xfoil.py compares the model with.

    python xfoil_reference.py xfoil.exe [--check]

XFOIL is not in the repository, and the tests do not run it. xfoil-slope-limits.md gives the settings and says which file was
used; another one is refused. XFOIL gets 241 points of the NACA section, closed at the trailing edge, and puts panels of its own on it. N
is their number and T XFOIL's ratio of the panel density at the trailing edge to that at the nose. Some runs open the trailing edge by
a small gap: from 0.0001 chords on XFOIL calls it blunt, and asks for a streamline at the last node in place of its equation for a sharp edge.
--check compares with the committed tables in place of writing them.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow.coordinates import naca4
from aeroflow.parallel import workers

DATA = Path(__file__).resolve().parent/"experiment"
SHA256 = "c17342f84ae260c2b11a74cd0e2fb8189a5f8954c6bb7a8467a0f27055c7faea"
CODES = ("0012", "4412", "4415", "4418")
SCORED = (200, .15)
GRIDS = ((120, .15), SCORED, (280, .15), (200, .4), (240, 1.), (280, 2.), (280, 8.))
BLUNT = 1e-4                                           # chords: the gap from which XFOIL calls the edge blunt
# (gap, panels): just below and just above that, the latter on three ways to panel the section, and two wider ones.
OPENED = ((9e-5, SCORED), (1.1e-4, (120, .15)), (1.1e-4, SCORED), (1.1e-4, (280, 2.)), (3e-4, SCORED), (1e-3, SCORED))
LAYERS_AT = {"0012": 2., "4412": -2., "4415": -2., "4418": -2.}
SLOPE_COLUMNS = ("section", "gap", "n", "t", "critical_n", "last_panel", "alpha", "lift")     # critical_n 0: without layers
FREE, FREE_AT = ("0012", "2412", "4415"), (-2., 0., 2.)      # with predicted transition, for one_answer.py
FREE_COLUMNS = ("section", "alpha", "lift", "drag", "upper", "lower")
LAYER_COLUMNS = ("section", "alpha", "s", "x", "speed", "delta_star", "shape")


def incidences(code):
    """In the order in which XFOIL goes through them."""
    return (-4., -2., 0., 2., 4.) if code == "0012" else (0., -1., -2., -3., -4.)


def run(exe, code, gap, grid, critical, alphas, dump=False, free=False):
    """(last panel, {incidence: lift}, rows of the dump). Incidences at which XFOIL does not converge are left out.

    With `free` there is no trip, and the rows are those of the polar: incidence, lift, drag and both places of transition."""
    points = naca4(code, 120)
    points[:121, 1] += gap/2*points[:121, 0]           # the upper side up and the lower down, in proportion to x
    points[121:, 1] -= gap/2*points[121:, 0]
    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        (folder/"s.dat").write_text("section\n"+"".join(f" {x:.10f} {y:.10f}\n" for x, y in points), encoding="ascii")
        lines = ["PLOP", "G F", "", "LOAD s.dat", "PPAR", f"N {grid[0]}", f"T {grid[1]}", "", "", "PSAV panels.txt", "OPER", "ITER 300"]
        if critical:
            lines += ["VISC 6000000", "VPAR", "XTR 1 1" if free else "XTR 0.08 0.08", f"N {critical}", ""]
        lines += ["PACC", "polar.txt", "", *(f"ALFA {a}" for a in alphas), *(["DUMP layers.txt"] if dump else []), "PACC", "", "QUIT", ""]
        done = subprocess.run([exe], input="\n".join(lines), cwd=folder, capture_output=True, text=True, errors="replace", timeout=100)
        kind = "Blunt" if gap >= BLUNT else "Sharp"
        if f"{kind} trailing edge" not in done.stdout:
            raise RuntimeError(f"NACA {code}, gap {gap:g}: XFOIL does not report a {kind.lower()} trailing edge")
        nodes = np.array([[float(v) for v in row.split()] for row in (folder/"panels.txt").read_text().splitlines() if len(row.split()) == 2])
        polar = (folder/"polar.txt").read_text().split("---\n")[-1]
        lift = {float(r.split()[0]): float(r.split()[1]) for r in polar.splitlines() if len(r.split()) >= 7}
        rows = []
        if free:
            rows = [[r.split()[k] for k in (0, 1, 2, 5, 6)] for r in polar.splitlines() if len(r.split()) >= 7]
        if dump:
            for row in (folder/"layers.txt").read_text().splitlines():
                values = row.split()
                if not row.startswith("#") and len(values) >= 8:
                    rows.append([values[k] for k in (0, 1, 3, 4, 7)])
        return float(np.hypot(*(nodes[1]-nodes[0]))), lift, rows


def tables(exe):
    wanted = [(c, gap, g, n) for c in CODES for gap, g in (*((0., g) for g in GRIDS), *OPENED) for n in (25, 0)]
    wanted += [(c, 0., SCORED, 9) for c in CODES]
    with ThreadPoolExecutor(workers(len(wanted))) as pool:
        slopes = list(pool.map(lambda w: run(exe, *w, incidences(w[0])), wanted))
        layers = list(pool.map(lambda c: run(exe, c, 0., SCORED, 25, (LAYERS_AT[c],), dump=True)[2], CODES))
        free = list(pool.map(lambda c: run(exe, c, 0., SCORED, 9, FREE_AT, free=True)[2], FREE))
    return {"xfoil_lift.csv": ("Lift of XFOIL 6.99, Reynolds number 6 million, trip at 0.08c. gap: of the opened trailing edge, in chords. critical_n 0: without layers.", SLOPE_COLUMNS,
                               [(c, gap, g[0], g[1], n, f"{last:.5f}", a, lift[a]) for (c, gap, g, n), (last, lift, _) in zip(wanted, slopes) for a in sorted(lift)]),
            "xfoil_layers.csv": ("Layers of XFOIL 6.99 with 200 panels, from the upper side of the edge around the nose to the lower, then the wake.",
                                 LAYER_COLUMNS, [(c, LAYERS_AT[c], *row) for c, rows in zip(CODES, layers) for row in rows]),
            "xfoil_transition.csv": ("XFOIL 6.99 with predicted transition, critical amplification 9, Reynolds number 6 million, 200 panels. upper, lower: x/c of transition.",
                                     FREE_COLUMNS, [(c, *row) for c, rows in zip(FREE, free) for row in rows])}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("xfoil", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if hashlib.sha256(args.xfoil.read_bytes()).hexdigest() != SHA256:
        sys.exit("this is not the XFOIL that the tables were made with")
    for name, (note, columns, rows) in tables(str(args.xfoil.resolve())).items():
        text = io.StringIO()
        text.write(f"# {note} Written by ../xfoil_reference.py.\n")
        out = csv.writer(text, lineterminator="\n")
        out.writerow(columns)
        out.writerows(rows)
        if not args.check:
            (DATA/name).write_text(text.getvalue(), encoding="utf-8", newline="\n")
        elif (DATA/name).read_text(encoding="utf-8") != text.getvalue():
            sys.exit(f"{name} differs from the committed table")


if __name__ == "__main__":
    main()
