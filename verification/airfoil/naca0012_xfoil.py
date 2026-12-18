"""Predicted transition and drag on NACA 0012 beside a published XFOIL polar (#38).

XFOIL couples the layers to the outer flow, and this code does not: the edge speeds here
are inviscid. So the transition points are compared twice, at the same incidence and at the
same lift. Only points where N reaches N_crit well before laminar separation are included,
by at least MARGIN in N, because elsewhere the onset is the separation point of two
different laminar methods. This is a comparison of two codes, not a validation, and it has
no limits. `--shape` picks the shape factor fed to the rate, for the onsets and the strips
alike; the frozen run used the default, and a rerun with another shape is labelled with it.

    python naca0012_xfoil.py aero-verify aero-wing [--shape NAME] [--csv table.csv] [--plot fig.png]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow import checks
from aeroflow.coordinates import naca4
from aeroflow.panel import Panels
from aeroflow.parallel import workers
from nlf0416 import SHAPES, Section

POLAR = Path(__file__).resolve().parent/"experiment"/"naca0012_xfoil_1M.csv"
REYNOLDS, N_CRITICAL = 1e6, 9.
PANELS = 800
MARGIN = .3       # N at laminar separation less N_crit
SHAPE = "falkner_skan_wedge"


class Naca0012(Section):
    def __init__(self):
        self.points = naca4("0012", PANELS//2)[:-1]
        self.panels = Panels(self.points)
        self.basis = [self.panels.solve(a) for a in (0., 90.)]
        z = self.panels.z
        self.arc = np.r_[0., np.cumsum(abs(np.diff(z)))]
        self.x = z.real


def polar():
    with open(POLAR, newline="", encoding="utf-8") as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(line for line in f if not line.startswith("#"))]


def onset(verify, branch, shape=SHAPE):
    """x/c of transition, its cause and the margin in N to laminar separation."""
    s, u, x = branch
    end = int(np.argmin(x))+int(np.argmax(x[int(np.argmin(x)):] > .98))      # as the strips of a wing
    s, u, x = s[:end], u[:end], x[:end]
    keep = np.r_[True, np.diff(s) > 1e-9]
    payload = dict(stations=s[keep].tolist(), speed=u[keep].tolist(), kinematic_viscosity=1/REYNOLDS,
                   n_critical=N_CRITICAL, at_laminar_separation="transition", amplification_shape=shape)
    done = subprocess.run([str(verify), "--transition"], input=json.dumps(payload), capture_output=True, text=True, check=True)
    on = json.loads(done.stdout)["onset"]
    n_end = on["n_at_separation"]
    return float(np.interp(on["s"], s, x)), on["cause"], math.inf if n_end is None else n_end-N_CRITICAL


def drags(exe, lifts, shape=SHAPE):
    """Section drag at each lift: one strip of a unit-chord wing per lift (chapter 12)."""
    n = len(lifts)
    case = {"sections": [{"y": k, "chord": 1} for k in range(n+1)], "alpha": 0,
            "lattice": {"chordwise": 1, "spacing": "sections"},
            "circulation": [.5*c for c in list(lifts)[::-1]+list(lifts)],
            "boundary_layer": {"section_thickness": .12, "reynolds": REYNOLDS}}
    if shape != SHAPE:
        case["boundary_layer"]["transition"] = {"amplification_shape": shape}
    return [s["profile_drag"] for s in wing.run(exe, case)["points"][0]["boundary_layer"]["strips"][n:]]


def compare(verify, exe, shape=SHAPE):
    section, table = Naca0012(), polar()
    rows = []
    # aero-wing marches its strips on threads of its own; it starts first, and the onsets,
    # each a short aero-verify run, fill the pool beside it. Rows keep the table's order.
    with ThreadPoolExecutor(workers(4*len(table))) as pool:
        strip_drags = pool.submit(drags, exe, [r["Cl"] for r in table], shape)
        onsets = [{(basis, side): pool.submit(onset, verify, branch, shape)
                   for basis, alpha in (("alpha", r["Alpha"]), ("lift", section.alpha_for(r["Cl"])))
                   for side, branch in section.branches(alpha).items()} for r in table]
        for r, drag, found in zip(table, strip_drags.result(), onsets):
            row = dict(alpha=r["Alpha"], lift=r["Cl"], inviscid_lift=section.lift(r["Alpha"]), xfoil_drag=r["Cd"], drag=drag)
            for (basis, side), future in found.items():
                x, cause, margin = future.result()
                row |= {f"{side}_{basis}_x": x, f"{side}_{basis}_cause": cause, f"{side}_{basis}_margin": margin}
            row |= dict(upper_xfoil=r["Top_Xtr"], lower_xfoil=r["Bot_Xtr"])
            rows.append(row)
    return rows


def included(row, side, basis):
    return row[f"{side}_{basis}_cause"] == "amplification" and row[f"{side}_{basis}_margin"] >= MARGIN


def record(rows, shape=SHAPE):
    # Names of a rerun with another shape say so; the frozen run's names are unchanged.
    tag = "" if shape == SHAPE else f", {shape}"

    def check(name, value):
        checks.check(name.replace("NACA 0012 at 1 million", f"NACA 0012 at 1 million{tag}", 1), value)

    for basis, name in (("alpha", "incidence"), ("lift", "lift")):
        d = [r[f"{side}_{basis}_x"]-r[f"{side}_xfoil"] for r in rows for side in ("upper", "lower") if included(r, side, basis)]
        label = f"NACA 0012 at 1 million, transition less XFOIL's at the same {name}"
        check(f"{label}: points included, of {2*len(rows)}", len(d))
        check(f"{label}: median", np.median(d))
        check(f"{label}: lowest", min(d))
        check(f"{label}: highest", max(d))
    slope = [np.polyfit([r["alpha"] for r in rows if abs(r["alpha"]) <= 3], [r[k] for r in rows if abs(r["alpha"]) <= 3], 1)[0]
             for k in ("inviscid_lift", "lift")]
    check("NACA 0012 at 1 million: inviscid lift slope / XFOIL's within 3 degrees - 1", slope[0]/slope[1]-1)
    error = [r["drag"]/r["xfoil_drag"]-1 for r in rows if r["drag"] is not None]
    for name, inside in (("within", True), ("beyond", False)):
        part = [r["drag"]/r["xfoil_drag"]-1 for r in rows if r["drag"] is not None and (abs(r["alpha"]) <= 3) == inside]
        check(f"NACA 0012 at 1 million, section drag / XFOIL's at the same lift - 1: median {name} 3 degrees", np.median(part))
    failed = sum(r["drag"] is None for r in rows)
    if shape == SHAPE:
        check("NACA 0012 at 1 million: points where a layer failed", failed)
    else:   # a rerun has no limits but this one
        checks.check(f"NACA 0012 at 1 million{tag}: points where a layer failed", failed, below=.5)
    for name, value in (("median", np.median(error)), ("lowest", min(error)), ("highest", max(error))):
        check(f"NACA 0012 at 1 million, section drag / XFOIL's at the same lift - 1: {name}", value)


def plot(rows, path, shape=SHAPE):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4))
    for ax, basis, title in ((axes[0], "alpha", "Transition at the same incidence"), (axes[1], "lift", "Transition at the same lift")):
        key = "alpha" if basis == "alpha" else "lift"
        for side, color in (("upper", plotting.BLUE), ("lower", plotting.ORANGE)):
            ax.plot([r[key] for r in rows], [r[f"{side}_xfoil"] for r in rows], color=color, lw=1.2, label=f"XFOIL, {side}")
            for yes, face in ((True, color), (False, "white")):
                mine = [r for r in rows if included(r, side, basis) == yes]
                ax.plot([r[key] for r in mine], [r[f"{side}_{basis}_x"] for r in mine], "o", ms=4.5, color=color, mfc=face,
                        label=f"One-way, {side}" if yes else None)
        ax.set(xlabel="Incidence, degrees" if basis == "alpha" else "Lift coefficient", ylabel="Transition, x/c", ylim=(0, 1.02), title=title)
        ax.grid(True)
    axes[0].legend(frameon=False, fontsize=8, loc="center left")
    axes[1].text(.5, .03, "Hollow: laminar\nseparation first, or\nwithin 0.3 in N", ha="center", va="bottom",
                 transform=axes[1].transAxes, fontsize=8, color=plotting.MUTED)
    ax = axes[2]
    ax.plot([r["lift"] for r in rows], [r["xfoil_drag"] for r in rows], color=plotting.INK, lw=1.2, label="XFOIL")
    ax.plot([r["lift"] for r in rows], [np.nan if r["drag"] is None else r["drag"] for r in rows], "o", ms=4.5,
            color=plotting.TEAL, label="One-way, at the same lift")
    ax.set(xlabel="Lift coefficient", ylabel="Drag coefficient", ylim=(0, None), title="Profile drag, free transition")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(True)
    fig.suptitle("NACA 0012 at a Reynolds number of 1 million, N_crit = 9"+("" if shape == SHAPE else f", shape {shape}"))
    fig.tight_layout()
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("wing", type=Path, help="aero-wing")
    parser.add_argument("--shape", default=SHAPE, choices=SHAPES, help="amplification shape for the onsets and the strips")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    rows = compare(args.verify.resolve(), args.wing.resolve(), args.shape)
    for r in rows:
        print(f"{r['alpha']:+5.2f}: upper {r['upper_alpha_x']:.3f} / {r['upper_lift_x']:.3f} / XFOIL {r['upper_xfoil']:.3f} "
              f"({r['upper_lift_cause']}, margin {r['upper_lift_margin']:.2f}), lower {r['lower_alpha_x']:.3f} / {r['lower_lift_x']:.3f} / {r['lower_xfoil']:.3f}"
              f" ({r['lower_lift_cause']}), drag {r['drag'] or math.nan:.5f} / {r['xfoil_drag']:.5f}")
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(rows[0])
            for r in rows:
                out.writerow([f"{v:.5f}" if isinstance(v, float) else v for v in r.values()])
    if args.plot:
        plot(rows, args.plot, args.shape)
    record(rows, args.shape)


if __name__ == "__main__":
    main()
