"""Coupled runs from 0° to 5° with a forward trip, on two grid placements.

Every run uses the published coupling settings (focal nose fit, transported
surface and wake shear, 32 wake intervals) and lets the wake follow the local
flow, because at 5° a straight wake would sit 0.04 chords off the real one.
Each run either meets the raw stopping criteria or stops with a message that
names the reason and, for a boundary-layer failure, the side and the place.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import baseline
from aeroflow.checks import check
from attached_feedback import chain
from transition_feedback import check_convergence

ANGLES = (0, 1, 2, 3, 4, 5)
PLACEMENTS = ("centered", "shifted")
SETTINGS = dict(width_cells=0., steps=45, transition_length=.01, depth=16, wake_intervals=32,
                wake_length=.5, wake_decay=None, surface_transport=True, wall_fit="focal_nose",
                align_wake=True)


def exact_lift(alpha):
    """Joukowski lift with the Kutta condition: Γ = 4πaU sin α on a circle of radius a."""
    case = baseline()
    geometry, chord = case["geometry"], case["reference"]["length"]
    radius = geometry["map_scale"]*(1+geometry["circle_offset"])
    return 8*math.pi*radius*math.sin(math.radians(alpha))/chord


def sweep(solve, verify, root, grid, trip, jobs, angles=ANGLES):
    root.mkdir(parents=True)

    def one(alpha, placement):
        folder = root/f"alpha{alpha:g}"
        folder.mkdir(exist_ok=True)
        return alpha, chain(solve, verify, folder, grid, placement, alpha=alpha, trip=trip, **SETTINGS)

    with ThreadPoolExecutor(jobs) as pool:
        runs = list(pool.map(lambda job: one(*job), [(a, p) for a in angles for p in PLACEMENTS]))
    for alpha, report in runs:
        print(f"{alpha:g} deg {report['placement']:9} {report['message']}", flush=True)
    return runs


def table(root):
    rows = []
    for folder in sorted(root.glob("alpha*"), key=lambda p: float(p.name[5:])):
        for path in sorted(folder.glob("*-w0/history.json")):
            data = json.loads(path.read_text(encoding="utf-8"))
            history = data["history"]
            # A run that stops in the one-way solve has no history rows.
            first, last = (history[0], history[-1]) if history else ({}, {})
            rows.append(dict(alpha=data["alpha_deg"], placement=data["placement"],
                             trip=data["trip_s_over_c"], status=data["status"],
                             updates=max(len(history)-1, 0), message=data["message"],
                             exact_lift=exact_lift(data["alpha_deg"]), inviscid_lift=first.get("lift", math.nan),
                             lift=last.get("lift", math.nan), drag=last.get("drag", math.nan),
                             exit_drag=last.get("wake_exit_drag", math.nan),
                             raw_peak=last.get("raw_peak", math.nan), wake_peak=last.get("wake_peak", math.nan),
                             path=str(path.parent)))
    return rows


def checks(rows):
    for r in rows:
        name = f"Coupled Joukowski airfoil, {r['alpha']:g}°, {r['placement']}"
        if r["status"] != "criteria_met":
            raise AssertionError(f"{name}: {r['message']}")
        check_convergence(json.loads((Path(r["path"])/"history.json").read_text(encoding="utf-8")))
        check(f"{name}: updates to converge", r["updates"])
        check(f"{name}: inviscid lift against the exact flow", r["inviscid_lift"],
              reference=r["exact_lift"], below=2e-3)
        check(f"{name}: coupled lift / inviscid lift", r["lift"]/r["inviscid_lift"] if r["alpha"] else 1.)
        check(f"{name}: wake drag", r["drag"])
    for placement in PLACEMENTS:
        side = sorted((r for r in rows if r["placement"] == placement), key=lambda r: r["alpha"])
        drag = np.array([r["drag"] for r in side])
        check(f"Coupled Joukowski airfoil, {placement}: drag rises from 0° to 5°", drag[-1]-drag[0], above=0.)
    for alpha in ANGLES:
        pair = [r for r in rows if r["alpha"] == alpha]
        lift = [r["lift"] for r in pair]
        drag = [r["drag"] for r in pair]
        check(f"Coupled Joukowski airfoil, {alpha:g}°: lift change between placements",
              abs(lift[0]-lift[1]), below=2e-3)
        check(f"Coupled Joukowski airfoil, {alpha:g}°: relative drag change between placements",
              abs(drag[0]-drag[1])/np.mean(drag), below=.02)


def plot(rows, path, also=()):
    plt = plotting.pyplot()
    fig, (lift, drag, steps) = plt.subplots(1, 3, figsize=(12.5, 4.2), layout="constrained")
    trip = rows[0]["trip"]
    fig.suptitle(f"Coupled symmetric Joukowski airfoil from 0° to 5° · trip at {trip:.0%} chord, Re = 4 million")
    marks = dict(centered=dict(marker="o"), shifted=dict(marker="D", mfc="white"))
    colors = dict(centered=plotting.BLUE, shifted=plotting.ORANGE)
    for placement in PLACEMENTS:
        side = sorted((r for r in rows if r["placement"] == placement), key=lambda r: r["alpha"])
        ok = [r for r in side if r["status"] == "criteria_met"]
        failed = [r for r in side if r["status"] != "criteria_met"]
        a = [r["alpha"] for r in ok]
        style = dict(color=colors[placement], ms=6, lw=1.4, **marks[placement])
        loss = [100*(1-r["lift"]/r["inviscid_lift"]) for r in ok if r["alpha"]]
        lift.plot([x for x in a if x], loss, label=f"{placement.capitalize()}", **style)
        drag.plot(a, [1e4*r["drag"] for r in ok], label=f"{placement.capitalize()}, trip {trip:.0%}", **style)
        steps.plot(a, [r["updates"] for r in ok], label=f"{placement.capitalize()}", **style)
        for r in failed:
            steps.plot(r["alpha"], r["updates"], "x", color=colors[placement], ms=9, mew=2)
    # The other trip position, drawn faintly; a cross marks where it stopped.
    for r in [r for r in also if r["placement"] == "centered"]:
        if r["status"] != "criteria_met":
            drag.annotate(f"trip {r['trip']:.0%}: stops at {r['alpha']:g}°,\nlaminar separation\nin transition",
                          (r["alpha"], 1e4*min(x["drag"] for x in also if x["status"] == "criteria_met")),
                          ha="right", va="bottom", fontsize=8, color=plotting.MUTED)
    done = sorted((r for r in also if r["placement"] == "centered" and r["status"] == "criteria_met"),
                  key=lambda r: r["alpha"])
    if done:
        drag.plot([r["alpha"] for r in done], [1e4*r["drag"] for r in done], color=plotting.MUTED, ls="--",
                  marker="o", ms=4, lw=1.2, label=f"Centered, trip {done[0]['trip']:.0%}")
    lift.set(xlabel="Incidence (degrees)", ylabel="Lift lost to the boundary layer (%)",
             title="Coupled lift below inviscid lift", ylim=(0, None))
    drag.set(xlabel="Incidence (degrees)", ylabel="Wake drag coefficient × 10⁴", title="Wake drag at 0.25c")
    steps.set(xlabel="Incidence (degrees)", ylabel="Coupling updates", title="Updates to converge",
              ylim=(0, None))
    for ax in (lift, drag, steps):
        ax.grid(alpha=.3)
        ax.legend(frameon=False)
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="campaign directory, e.g. build/incidence320")
    parser.add_argument("--solve", type=Path, help="aero-solve; run the sweep into root first")
    parser.add_argument("--verify", type=Path, help="aero-verify, needed with --solve")
    parser.add_argument("--grid", type=int, default=320)
    parser.add_argument("--trip", type=float, default=.05, help="trip distance from stagnation / chord")
    parser.add_argument("--angles", type=float, nargs="+", default=ANGLES)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--also", type=Path, help="a campaign with another trip, drawn faintly on the drag plot")
    args = parser.parse_args()
    if args.solve:
        if not args.verify:
            parser.error("--solve needs --verify")
        sweep(args.solve.resolve(), args.verify.resolve(), args.root, args.grid, args.trip, args.jobs, args.angles)
    rows = table(args.root)
    for r in rows:
        print(f"{r['alpha']:g} deg {r['placement']:9} {r['message']}")
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=[k for k in rows[0] if k != "path"], extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
    if args.plot:
        plot(rows, args.plot, table(args.also) if args.also else ())
    checks(rows)
