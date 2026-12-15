"""Audit one-way mass-defect transfer on actual wall pieces inside Cartesian cells."""
import argparse
import csv
from itertools import groupby
import json
import math
from pathlib import Path
import sys

import numpy as np

from laminar import mapped
from reconstruction import records

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from aeroflow.coupling import displacement_mass_flow, wall_flux_from_mass_defect


def wall_pieces(case, center):
    """Split the polygon at Cartesian faces in body coordinates, including the wake seam."""
    geom = case["geometry"]
    n = geom["panels"]
    vertices = [mapped(math.tau*k/n, geom) for k in range(n+1)]
    vertices[-1] = vertices[0]
    vertices[n//2] = complex(vertices[n//2].real, 0.)
    grid = [np.linspace(lo-c, hi-c, count+1) for lo, hi, c, count in
            zip(case["domain"]["lower"], case["domain"]["upper"], center, case["grid"]["cells"])]
    # Mirror the native airfoil grid's insertion or snapping of the y=0 line.
    y = grid[1]
    closest = np.argmin(abs(y))
    if abs(y[closest]) < 1e-9*max(axis[1]-axis[0] for axis in grid):
        y[closest] = 0.
    else:
        grid[1] = np.sort(np.append(y, 0.))
    ends, owners, arc = [0.], [], 0.
    for panel, (a,b) in enumerate(zip(vertices,vertices[1:])):
        delta = b-a
        cuts = [0., 1.]
        for faces, start, stop in zip(grid, (a.real,a.imag), (b.real,b.imag)):
            if start == stop:
                continue
            lo, hi = sorted((start,stop))
            interior = faces[faces.searchsorted(lo,"right"):faces.searchsorted(hi,"left")]
            cuts.extend((interior-start)/(stop-start))
        for t in sorted(cuts)[1:]:
            end = arc+t*abs(delta)
            if end <= ends[-1]:
                continue
            mid = a+delta*((ends[-1]+end-2*arc)/(2*abs(delta)))
            owners.append((panel, int(grid[0].searchsorted(mid.real,"right")-1),
                           int(grid[1].searchsorted(mid.imag,"right")-1)))
            ends.append(end)
        arc += abs(delta)
    return np.array(ends), owners


def transfer(case, source):
    diagnostics = json.loads((source/"diagnostics.json").read_text())
    layer = json.loads((source/"boundary_layer.json").read_text())
    assert json.loads((source/"result.json").read_text())["status"] == "converged"
    ends, owners = wall_pieces(case, diagnostics["center"])
    stagnation = layer["stagnation_contour_arc"]
    history = records(source/"boundary_layer.csv")
    rho = case["freestream"]["density"]
    rows, summary = [], {}
    for side, sign in (("upper",-1), ("lower",1)):
        physical_edges = np.sort(sign*(ends-stagnation))
        stations = [r for r in history if r["branch"] == side]
        if layer[side].get("termination")=="trailing_edge":
            # The solver sums translated midpoint half-lengths. The geometry
            # audit sums full panel lengths in body axes. Align the same cusp
            # endpoint to avoid creating a roundoff-sized extra wall piece.
            end_s = float(stations[-1]["s"])
            if abs(physical_edges[-1]-end_s)>128*np.finfo(float).eps*ends[-1]:
                raise ValueError(f"{source} {side}: incompatible trailing-edge arcs")
            physical_edges[-1] = end_s
        residuals, covered = [], 0.
        for valid, group in groupby(stations, lambda r: bool(r["displacement_thickness"])):
            points = list(group)
            if not valid or len(points) < 2:
                continue
            s = np.array([float(p["s"]) for p in points])
            mass = displacement_mass_flow(rho, [float(p["edge_speed"]) for p in points],
                                          [float(p["displacement_thickness"]) for p in points])
            interior = physical_edges[(physical_edges>s[0]) & (physical_edges<s[-1])]
            edges = np.r_[s[0], interior, s[-1]]
            defect = np.interp(edges, s, mass)
            flux = wall_flux_from_mass_defect(edges, defect)
            # Separately integrate the BL station slopes over geometric overlaps.
            station_slopes = np.diff(mass)/np.diff(s)
            for i, (a,b) in enumerate(zip(edges, edges[1:])):
                overlap = np.maximum(0., np.minimum(s[1:], b)-np.maximum(s[:-1], a))
                expected = -float(overlap@station_slopes)
                cv = float(flux.control_volume_integrated_flux[i])
                if not math.isclose(cv, expected, rel_tol=1e-10, abs_tol=1e-15):
                    raise ValueError(f"{source} {side}: inconsistent wall flux")
                contour = stagnation+sign*(a+b)/2
                panel, col, row = owners[ends.searchsorted(contour,"right")-1]
                rows.append(dict(branch=side, patch=len(residuals), panel=panel, cell_i=col, cell_j=row,
                                 s0=a, s1=b, defect0=defect[i], defect1=defect[i+1],
                                 cv_flux=cv, body_normal_speed=flux.outer_normal_mass_flux[i]/rho))
            residuals.append(abs(math.fsum(flux.control_volume_integrated_flux)-(mass[0]-mass[-1])))
            covered += s[-1]-s[0]
        end = float(stations[-1]["s"])
        summary[side] = dict(patches=len(residuals), covered_fraction=covered/end,
                             missing_stations=sum(not p["displacement_thickness"] for p in stations),
                             max_patch_balance_error=max(residuals, default=None),
                             cv_flux=math.fsum(r["cv_flux"] for r in rows if r["branch"]==side))
    return rows, summary


def panel_normal_speeds(case, source, lengths):
    """Conservative panel means on the fixed outer mesh, per unit span."""
    pieces, coverage = transfer(case, source)
    integrated = np.zeros(len(lengths))
    for piece in pieces:
        integrated[piece["panel"]] += piece["cv_flux"]
    density = case["freestream"]["density"]
    speeds = -integrated/(density*lengths)
    assert math.isclose(-density*float(lengths@speeds), sum(b["cv_flux"] for b in coverage.values()), abs_tol=1e-12)
    return speeds, coverage


def plot(rows, case, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(10, 5.8), layout="constrained", sharex="col")
    fig.suptitle("Attached laminar wall-flux input · shifted 320² grid, 1,024 panels, 5°")
    chord, speed, rho = case["reference"]["length"], case["freestream"]["speed"], case["freestream"]["density"]
    for col, side in enumerate(("upper","lower")):
        for _, group in groupby((r for r in rows if r["branch"]==side), lambda r: r["patch"]):
            patch = list(group)
            s = np.array([r["s0"] for r in patch]+[patch[-1]["s1"]])/chord
            mass = np.array([r["defect0"] for r in patch]+[patch[-1]["defect1"]])
            axes[0,col].plot(s, mass/(rho*speed*chord), color="#007782")
            axes[1,col].stairs([r["body_normal_speed"]/speed for r in patch], s, baseline=None, color="#245886")
        axes[0,col].set_title(f"{side.capitalize()} branch")
        axes[1,col].set_xlabel("Arc from stagnation  $s/c$")
    axes[0,0].set_ylabel(r"Mass defect  $m/(\rho_\infty U_\infty c)$")
    axes[1,0].set_ylabel(r"Wall-normal speed  $u_n/U_\infty$")
    for ax in axes.flat:
        ax.grid(alpha=0.2)
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path, help="retained native wall-fit case directory")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    report = {}
    for cfg in sorted(args.cases.glob("*.json")):
        source = args.cases/cfg.stem
        if not (source/"boundary_layer.csv").is_file():
            continue
        case = json.loads(cfg.read_text())
        rows, report[cfg.stem] = transfer(case, source)
        if rows:
            with (args.out/f"{cfg.stem}.csv").open("w", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=rows[0])
                writer.writeheader()
                writer.writerows(rows)
        if args.plots and cfg.stem == "shifted-g320-p1024":
            plot(rows, case, args.out/"attached-wall-flux.png")
    if not report:
        parser.error("no native boundary-layer cases found")
    (args.out/"balance.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
