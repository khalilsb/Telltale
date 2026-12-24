"""Run every case of the wing trial, score it against the limits, and store the results.

python measure.py EXE [--out FOLDER] [--jobs 20] [--reference]

EXE is the MPI build of README.md. `--reference` also solves the panel method again (5 to 10 minutes) and writes
reference.csv. The limits are in verification/wing/cut-cell-wing-limits.md. Not part of `aero verify`.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import threading

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT/"python"), str(ROOT/"verification/wing"), str(ROOT/"verification")]
from aeroflow.panel import Panels  # noqa: E402
from thickness import ALPHA, ASPECT, GRIDS, STATIONS, THICKNESS, at_stations, extrapolated, points  # noqa: E402

MPIEXEC = Path("C:/Program Files/Microsoft MPI/Bin/mpiexec.exe")
AREA = 10*THICKNESS*(.2969*2/3-.126/2-.3516/3+.2843/4-.1036/5)      # of the section
CELLS = (32, 64, 128)
# name: processes, settings
CASES = {
    "wing 128": (8, dict(cells=128, alpha=(4, 0))),
    "first 128": (8, dict(cells=128, alpha=(4,), spanwise=12)),
    "section 128": (6, dict(cells=128, section=1)),
    "128, last piece half as long": (8, dict(cells=128, last=.5)),
    "128, last piece twice as long": (8, dict(cells=128, last=2)),
    "section 128, box half as large": (6, dict(cells=128, section=1, half=16)),
    "wing 64": (5, dict(cells=64, alpha=(4, 0))),
    "first 64": (5, dict(cells=64, spanwise=12)),
    "section 64": (5, dict(cells=64, section=1)),
    "64, box half as large": (5, dict(cells=64, half=16)),
    "64, 1.5 times the pieces along the chord": (5, dict(cells=64, chordwise=24)),
    "64, 1.5 times the pieces along the span": (5, dict(cells=64, ratio=1.35, most=.33)),
    "64, last piece half as long": (5, dict(cells=64, last=.5)),
    "64, leading edge elsewhere in its cell": (5, dict(cells=64, offset=.3141)),
    "64, leading edge at a third place": (5, dict(cells=64, offset=.2)),
    "64, last piece 4 cells": (5, dict(cells=64, last=4)),
    "64, last piece 2 cells": (5, dict(cells=64, last=2)),
    "64, last piece 0.35 cells": (5, dict(cells=64, last=.35, any_last=1)),
    "64, last piece 0.25 cells": (5, dict(cells=64, last=.25, any_last=1)),
    "64, last piece 0.125 cells": (5, dict(cells=64, last=.125, any_last=1)),
    "wing 32": (3, dict(cells=32, alpha=(4, 0))),
    "32, leading edge elsewhere in its cell": (3, dict(cells=32, offset=.4)),
    "first 32": (3, dict(cells=32, spanwise=12)),
    "section 32": (3, dict(cells=32, section=1)),
}


def solve(exe, processes, settings, out=None, timeout=3600):
    words = [f"{k}={v}" for k, v in settings.items() if k != "alpha"]
    words += ["alpha="+str(settings.get("alpha", (ALPHA,))[0]), *map(str, settings.get("alpha", (ALPHA,))[1:])]
    if out:
        words.append(f"out={out.as_posix()}")
    done = subprocess.run([str(MPIEXEC), "-n", str(processes), str(exe), "threads=1", *words],
                          capture_output=True, text=True, timeout=timeout)
    lines = [line for line in done.stdout.splitlines() if line.startswith("{")]
    if not lines or "error" in (found := json.loads(lines[0])):
        raise RuntimeError(f"{words}: {(done.stdout+done.stderr)[-500:]}")
    return found


class Processors:
    """Run jobs side by side while their processes fit into `total`."""
    def __init__(self, total):
        self.total, self.free, self.change = total, total, threading.Condition()

    def run(self, need, job):
        need = min(need, self.total)
        with self.change:
            self.change.wait_for(lambda: self.free >= need)
            self.free -= need
        try:
            return job()
        finally:
            with self.change:
                self.free += need
                self.change.notify_all()


def write_reference():
    from aeroflow.thick_panel import lift_coefficient, rectangular_wing
    rows = []
    for wake, angle in (("in the plane of the wing", 0.), ("along the stream", None)):
        found = []
        for c, s in GRIDS:
            y, edge, g = rectangular_wing(ASPECT, THICKNESS, ALPHA, c, s, wake_angle=angle)
            found.append(np.r_[lift_coefficient(edge, g), at_stations(y, g, ASPECT/2)])
        for name, *values in zip(["lift", *(f"{s:g}" for s in STATIONS)], *found):
            rows.append([wake, name, *(f"{v:.8f}" for v in [*values, extrapolated(*values)])])
    with (HERE/"reference.csv").open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["wake", "quantity", *(f"{c}x{s}" for c, s in GRIDS), "extrapolated"])
        out.writerows(rows)


def read_reference(wake="in the plane of the wing"):
    with (HERE/"reference.csv").open(encoding="utf-8") as stream:
        values = {r["quantity"]: float(r["extrapolated"]) for r in csv.DictReader(stream) if r["wake"] == wake}
    return values["lift"], np.array([values[f"{s:g}"] for s in STATIONS])


def induced_drag(y, circulation):
    """From the sine series of the circulation, as in lifting-line theory; the speed and the chord are 1."""
    span = float(ASPECT)
    t = np.arccos(np.asarray(y)/(span/2))
    n = np.arange(1, 40, 2)
    a = np.linalg.lstsq(np.sin(np.outer(t, n)), np.asarray(circulation)/(2*span), rcond=None)[0]
    return math.pi*ASPECT*float(np.sum(n*a*a))


def surface_map(prefix, path, nx=48, ny=90):
    """Mean pressure coefficient on the upper side in small boxes, closer together at the nose."""
    data = np.concatenate([np.loadtxt(f, delimiter=",", skiprows=1, ndmin=2) for f in sorted(prefix.parent.glob(prefix.name+"-wall-*.csv"))
                           if f.stat().st_size > 60])
    data = data[(data[:, 2] > 0) & (data[:, 1] < ASPECT/2-1e-6)]
    cp, area = 1-np.sum(data[:, 6:9]**2, axis=1), np.linalg.norm(data[:, 3:6], axis=1)
    i = np.clip((nx*np.sqrt(np.clip(data[:, 0], 0, 1))).astype(int), 0, nx-1)
    j = np.clip((ny*data[:, 1]/(ASPECT/2)).astype(int), 0, ny-1)
    total, weight = np.zeros((ny, nx)), np.zeros((ny, nx))
    np.add.at(total, (j, i), cp*area)
    np.add.at(weight, (j, i), area)
    with path.open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["y", *(f"{((k+.5)/nx)**2:.5f}" for k in range(nx))])
        for k in range(ny):
            out.writerow([f"{ASPECT/2*(k+.5)/ny:.5f}", *(f"{a/w:.4f}" if w else "" for a, w in zip(total[k], weight[k]))])


def score(found):
    """Rows of (quantity, value, limit or None)."""
    lift, load = read_reference()
    section = 2*Panels(points(half=400)).solve(ALPHA)[1]
    at = np.array(STATIONS)
    inboard, rows = at <= .9, []

    def add(name, value, limit=None):
        rows.append((name, value, limit))

    def errors(case):
        r = found[case]["runs"][0]
        return r["cl_circulation"]/lift-1, at_stations(r["y"], r["circulation"], ASPECT/2)/load-1
    for n, limit in zip(CELLS, (None, .005, .003)):
        r = found[f"section {n}"]["runs"][0]
        add(f"section, {n} cells: lift from the circulation / 2D panel method - 1", r["cl_circulation"]/section-1, limit)
        add(f"section, {n} cells: lift from the pressure / 2D panel method - 1", r["cl_pressure"]/section-1)
    r = found["section 128, box half as large"]["runs"][0]
    add("section, 128 cells, box half as large: lift from the circulation / 2D panel method - 1", r["cl_circulation"]/section-1, .003)
    for label, name in (("first settings", "first"), ("graded pieces", "wing")):
        for n in CELLS:
            total, local = errors(f"{name} {n}")
            top = n == CELLS[-1]
            add(f"{label}, {n} cells: lift / reference - 1", total, .005 if top else None)
            add(f"{label}, {n} cells: section load / reference - 1 inboard of 90%, largest", local[inboard][np.abs(local[inboard]).argmax()], .01 if top else None)
            add(f"{label}, {n} cells: section load / reference - 1 at 95% and 98%, largest", local[~inboard][np.abs(local[~inboard]).argmax()])
            add(f"{label}, {n} cells: flow around the edge left after the Kutta condition", found[f"{name} {n}"]["runs"][0]["edge_left"])
        fine, coarse = (found[f"{name} {n}"]["runs"][0]["cl_circulation"] for n in (128, 64))
        add(f"{label}: change of lift from 64 to 128 cells", fine/coarse-1, .005)
    r, level = found["wing 128"]["runs"]
    add("128 cells: lift from the pressure / from the circulation - 1", r["cl_pressure"]/r["cl_circulation"]-1, .02)
    add("128 cells, 0 degrees: lift coefficient", level["cl_circulation"], 1e-6)
    add("128 cells: drag coefficient from the pressure", r["cd_pressure"])
    add("128 cells, 0 degrees: drag coefficient from the pressure, exactly 0", level["cd_pressure"])
    for n in (64, 32):
        for run, angle in zip(found[f"wing {n}"]["runs"], ("4", "0")):
            add(f"{n} cells, {angle} degrees: drag coefficient from the pressure", run["cd_pressure"])
    add("128 cells: induced drag coefficient from the circulation", induced_drag(r["y"], r["circulation"]))
    add("largest mass imbalance of a cell, all runs", max(f["imbalance"] for f in found.values()), 1e-10)
    add("largest residual of a solve over its largest source, all runs", max(f["residual"] for f in found.values()))
    add("pieces of wall without a fit of the speed, all runs", sum(f["failed_fits"] for f in found.values()))
    add("128 cells: volume of the wing / exact - 1", found["wing 128"]["solid"]/(AREA*ASPECT/2)-1, .005)
    base = found["wing 64"]["runs"][0]["cl_circulation"]
    add("32 cells, leading edge elsewhere in its cell: lift / reference - 1", errors("32, leading edge elsewhere in its cell")[0])
    for name in CASES:
        if name.startswith("64, ") and "last piece" not in name:
            add(f"{name}: change of lift", found[name]["runs"][0]["cl_circulation"]/base-1, .002)
    for name in ("64, last piece 4 cells", "64, last piece 2 cells", "wing 64", "64, last piece half as long", "64, last piece 0.35 cells", "64, last piece 0.25 cells", "64, last piece 0.125 cells"):
        total, local = errors(name)
        name = "64, last piece 1 cell" if name == "wing 64" else name
        add(f"{name}: lift / reference - 1", total)
        add(f"{name}: section load / reference - 1 inboard of 90%, largest", local[inboard][np.abs(local[inboard]).argmax()])
        add(f"{name}: section load / reference - 1 at 98%", local[-1])
    for name in ("128, last piece twice as long", "128, last piece half as long"):
        total, local = errors(name)
        add(f"{name}: lift / reference - 1", total)
        add(f"{name}: section load / reference - 1 inboard of 90%, largest", local[inboard][np.abs(local[inboard]).argmax()])
    along = read_reference("along the stream")[0]
    with (HERE/"reference.csv").open(encoding="utf-8") as stream:
        finest = float(next(csv.DictReader(stream))[f"{GRIDS[-1][0]}x{GRIDS[-1][1]}"])
    add("reference: lift extrapolated / on its finest grid - 1", lift/finest-1)
    add("reference: lift with its wake in the plane of the wing / along the stream - 1", lift/along-1)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--jobs", type=int, default=20)
    parser.add_argument("--reference", action="store_true")
    args = parser.parse_args()
    exe = args.exe.resolve()
    if args.reference:
        write_reference()
    args.out.mkdir(parents=True, exist_ok=True)
    room = Processors(args.jobs)
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(len(CASES)) as pool:
        prefix = Path(folder)/"wing"

        def job(name):
            processes, settings = CASES[name]
            found = room.run(processes, lambda: solve(exe, processes, settings, prefix if name == "wing 128" else None))
            print(f"{name}: lift {found['runs'][0]['cl_circulation']:.5f}, {found['solve_seconds']:.0f} s", flush=True)
            return name, found
        found = dict(pool.map(job, CASES))
        surface_map(prefix, args.out/"surface-pressure.csv")
    (args.out/"results.json").write_text(json.dumps(found, separators=(",", ":"))+"\n", encoding="utf-8", newline="\n")
    write_scores(found, args.out)


def write_scores(found, folder):
    rows = score(found)
    with (folder/"results.csv").open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["quantity", "value", "limit", "result"])
        for name, value, limit in rows:
            result = "" if limit is None else "met" if abs(value) <= limit else "not met"
            out.writerow([name, f"{value:.6g}", "" if limit is None else f"{limit:g}", result])
            print(f"{result:8s} {value:+.3e}  {name}")


if __name__ == "__main__":
    main()
