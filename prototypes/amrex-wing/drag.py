"""Look for the cause of the error in the drag from the pressure: one angle of the wing at a time, and the section at eight places in the grid.

python drag.py EXE [--jobs 18] [--out FOLDER] [--missing] [--outside]

EXE is the MPI build of README.md. `--missing` runs only what FOLDER does not have. `--outside` is the rule that was not kept
(`inside=0`), and needs a FOLDER of its own. The limits are in verification/wing/drag-cause-limits.md.
Not part of `aero verify`.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path

import numpy as np

from fit import induced_drag
from measure import HERE, ROOT, Processors, solve
from thickness import ALPHA

CELLS = (64, 128)
ANGLES = {"sweep": 20., "twist": -4., "dihedral": 5.}
PLACES = 8                                                      # of the nose in its finest cell
LARGEST = .5                                                    # cells of the coarsest grid, in chords


def errors(found, exact):
    """Errors of the forces from the pressure along and across the chord line of the root, along which the wake lies."""
    run = found["runs"][0]
    lift, a = run["cl_circulation"], math.radians(ALPHA)
    along = run["cd_pressure"]*math.cos(a)-run["cl_pressure"]*math.sin(a)
    across = run["cl_pressure"]*math.cos(a)+run["cd_pressure"]*math.sin(a)
    return along-(exact-lift*math.sin(a)), across-lift*math.cos(a)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("exe", type=Path)
    parser.add_argument("--jobs", type=int, default=18, help="processes at once")
    parser.add_argument("--out", type=Path, default=ROOT/"build/drag")
    parser.add_argument("--missing", action="store_true")
    parser.add_argument("--outside", action="store_true", help="leave the cells inside the wing out of the fit at the nose; writes drag-results-outside.csv")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    jobs = {(name, n): (8, dict(cells=n, first=.0625, **({name: angle} if angle else {}))) for n in reversed(CELLS) for name, angle in ANGLES.items()}
    jobs |= {(f"section {k}", n): (6, dict(cells=n, section=1, slab=8, offset=.3+k/(PLACES*LARGEST*n))) for n in reversed(CELLS) for k in range(PLACES)}
    if args.outside:
        for _, settings in jobs.values():
            settings["inside"] = 0
    pool = Processors(args.jobs)

    def run(key):
        processes, settings = jobs[key]
        prefix = out/f"{key[0].replace(' ', '-')}-{key[1]}"
        stored = prefix.with_suffix(".json")
        if args.missing and stored.exists():
            return key, json.loads(stored.read_text(encoding="utf-8"))
        for old in out.glob(prefix.name+"-wall-*.csv"):
            old.unlink()
        found = pool.run(processes, lambda: solve(args.exe.resolve(), processes, settings, prefix))
        stored.write_text(json.dumps(found), encoding="utf-8", newline="\n")
        print(*key, f"{found['geometry_seconds']+found['sheet_seconds']+found['solve_seconds']:.0f} s", flush=True)
        return key, found
    with ThreadPoolExecutor(len(jobs)) as threads:
        found = dict(threads.map(run, jobs))
    table = []

    def add(name, value):
        table.append((name, f"{value:.6g}"))
        print(*table[-1], sep=" | ")
    for n in CELLS:
        for name in ANGLES:
            r = found[name, n]
            exact = induced_drag(r["runs"][0], r["aspect"]/2, r["area"])
            along, across = errors(r, exact)
            add(f"{name} only, {n} cells: drag from the pressure over the induced drag - 1", r["runs"][0]["cd_pressure"]/exact-1)
            add(f"{name} only, {n} cells: error of the force along the chord", along)
            add(f"{name} only, {n} cells: error of the force across the chord", across)
        both = np.array([errors(found[f"section {k}", n], 0.) for k in range(PLACES)])
        for k, (along, across) in enumerate(both):
            add(f"section, {n} cells, place {k}/{PLACES} of a cell: error of the force along the chord", along)
            add(f"section, {n} cells, place {k}/{PLACES} of a cell: error of the force across the chord", across)
        add(f"section, {n} cells, all places: mean error of the force along the chord", both[:, 0].mean())
        add(f"section, {n} cells, all places: largest minus smallest error of the force along the chord", np.ptp(both[:, 0]))
        add(f"section, {n} cells, all places: mean error of the force across the chord", both[:, 1].mean())
    with (HERE/("drag-results-outside.csv" if args.outside else "drag-results.csv")).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("quantity", "value"))
        writer.writerows(table)


if __name__ == "__main__":
    main()
