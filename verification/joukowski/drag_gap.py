"""Split the difference between surface drag and wake drag into its parts.

Thin-shear-layer momentum balance links the two. Along each side of the body,
d(U²θ)/ds = cf U²/2 − δ* U dU/ds, so the momentum deficit leaving the trailing
edge is friction plus the form drag the boundary layer feels. Along the wake
the same equation holds without friction. Squire and Young then carry the
deficit from the end of the wake to infinity. Each link can be measured on a
converged coupled run, so each part of the gap gets a size.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import polygon, records
from aeroflow.checks import check
from drag_budget import friction_drag
from transition_feedback import check_convergence


def side(rows, name):
    branch = [r for r in rows if r["branch"] == name]
    get = lambda k: np.array([float(r[k] or 0.) for r in branch])
    return get("s"), get("edge_speed"), get("momentum_thickness"), get("displacement_thickness"), get("cf")


def form(s, u, dstar):
    """−∫ δ* U dU/ds ds, by the trapezoidal rule on the stations."""
    du = np.diff(u)
    return float(-np.sum((dstar[1:]*u[1:]+dstar[:-1]*u[:-1])/2*du))


def budget(path):
    history = json.loads((path/"history.json").read_text())
    check_convergence(history)
    last = history["history"][-1]
    step = path/f"step-{last['step']:02d}"
    case = json.loads(step.with_suffix(".json").read_text())
    scale = 2/(case["reference"]["area"]*case["freestream"]["speed"]**2)  # ρ = 1
    loads = json.loads((step/"result.json").read_text())["coefficients"]
    inviscid = json.loads((path/"step-00/result.json").read_text())["coefficients"]["drag_pressure"]
    layer = json.loads((step/"boundary_layer.json").read_text())
    wake = json.loads((step/"viscous_wake.json").read_text())
    rows = records(step/"boundary_layer.csv")
    friction_s = form_body = 0.
    for name in ("upper", "lower"):
        s, u, theta, dstar, cf = side(rows, name)
        friction_s += float(np.trapezoid(cf*u**2/2, s))
        form_body += form(s, u, dstar)
    j_te = sum(layer[k]["momentum_defect"] for k in ("upper", "lower"))
    stations = wake["downstream"]["stations"]
    inlet = wake["inlet"]
    u = np.array([inlet["edge_speed"]]+[st["edge_speed"] for st in stations])
    dstar = np.array([inlet["displacement_thickness"]]+[st["displacement_thickness"] for st in stations])
    j = np.array([inlet["momentum_defect"]]+[st["momentum_defect"] for st in stations])
    form_wake = form(None, u, dstar)
    exit_drag = stations[-1]["drag_extrapolated"]
    parts = dict(
        pressure=loads["drag_pressure"], friction=friction_drag(case, step), wake=exit_drag,
        inviscid_pressure=inviscid,
        friction_along_wall=scale*friction_s, form_body=scale*form_body, form_wake=scale*form_wake,
        momentum_te=scale*j_te, momentum_te_wake_inlet=scale*inlet["momentum_defect"], momentum_exit=scale*j[-1],
    )
    p = parts
    p["surface"] = p["pressure"]+p["friction"]
    p["gap"] = p["surface"]-p["wake"]
    # The links, each the difference between two routes to the same quantity.
    p["projection"] = p["friction"]-p["friction_along_wall"]           # cos β against 1
    p["layer_residual"] = p["momentum_te"]-p["friction_along_wall"]-p["form_body"]
    p["te_join"] = p["momentum_te_wake_inlet"]-p["momentum_te"]
    p["wake_residual"] = p["momentum_exit"]-p["momentum_te_wake_inlet"]-p["form_wake"]
    p["squire_young"] = p["wake"]-p["momentum_exit"]
    p["pressure_mismatch"] = p["pressure"]-p["form_body"]-p["form_wake"]-p["squire_young"]
    total = p["pressure_mismatch"]+p["projection"]-p["layer_residual"]-p["te_join"]-p["wake_residual"]
    assert abs(total-p["gap"]) < 1e-12, (total, p["gap"])
    return p


GRIDS = (240, 320, 400)


def projection_profile(path):
    """Where friction along the wall exceeds its part along the stream, by chord position."""
    history = json.loads((path/"history.json").read_text())
    step = path/f"step-{history['history'][-1]['step']:02d}"
    case = json.loads(step.with_suffix(".json").read_text())
    vertices = np.array(polygon(case))
    length = abs(np.diff(vertices))
    arc = np.r_[0, length.cumsum()]
    tangent = np.diff(vertices)/length*np.exp(-1j*np.radians(case["freestream"]["angle_of_attack_deg"]))
    middle = (vertices[1:]+vertices[:-1])/2
    chord = case["reference"]["length"]
    xs, losses = [], []
    for name, sign in (("upper", -1), ("lower", 1)):
        branch = [r for r in records(step/"boundary_layer.csv") if r["branch"] == name]
        s, contour, speed = (np.array([float(r[k]) for r in branch]) for k in ("s", "contour_arc", "edge_speed"))
        cf = np.array([float(r["cf"] or 0.) for r in branch])
        mids = (arc[1:]+arc[:-1])/2
        along = np.interp(contour, mids, sign*tangent.real)
        x = (np.interp(contour, mids, middle.real)-vertices.real.min())/chord
        xs.append(x)
        losses.append(cf*speed**2*(1-along)/(case["reference"]["area"]*case["freestream"]["speed"]**2))
        losses[-1] = (s, losses[-1])
    return xs, losses


def analyze(build):
    rows = []
    for n in GRIDS:
        for placement in ("centered", "shifted"):
            p = budget(build/f"wake-focal{n}"/f"{placement}-{n}-w0")
            rows.append(dict(grid=n, placement=placement, **p))
    return rows


def checks(rows):
    for r in rows:
        name = f"Coupled Joukowski airfoil, 1°, {r['grid']}², {r['placement']}"
        check(f"{name}: surface minus wake drag", r["gap"])
        check(f"{name}: false inviscid pressure drag", r["inviscid_pressure"])
        check(f"{name}: friction along the wall minus along the stream", -r["projection"], reference=1.56e-4, below=1e-5)
        check(f"{name}: outer pressure drag minus boundary-layer form drag, without the false drag",
              r["pressure_mismatch"]-r["inviscid_pressure"], reference=-1.95e-4, below=2e-5)
        check(f"{name}: boundary-layer momentum residual", r["layer_residual"], below=1e-5)
        check(f"{name}: wake momentum residual", r["wake_residual"], below=1e-6)


def plot(rows, build, path):
    plt = plotting.pyplot()
    fig, (bars, along) = plt.subplots(1, 2, figsize=(12.5, 4.6), layout="constrained", width_ratios=(1.35, 1))
    fig.suptitle("Where the surface and wake drag differ · coupled airfoil, 1°, Re = 4 million")
    parts = (("inviscid_pressure", "False inviscid pressure drag", plotting.ORANGE, 1),
             ("projection", "Friction along the wall, not the stream", plotting.TEAL, 1),
             ("remainder", "Outer pressure below the layer's form drag", plotting.PURPLE, 1),
             ("residuals", "Boundary-layer and wake residuals", plotting.GOLD, 1))
    for i, r in enumerate(rows):
        r = dict(r, remainder=r["pressure_mismatch"]-r["inviscid_pressure"],
                 residuals=-r["layer_residual"]-r["wake_residual"])
        x = i+.4*(i//2)
        up = down = 0.
        for key, label, color, _ in parts:
            v = 1e4*r[key]
            base = up if v > 0 else down
            bars.bar(x, v, bottom=base, color=color, width=.75, label=label if i == 0 else None)
            up, down = (up+v, down) if v > 0 else (up, down+v)
        bars.plot([x-.42, x+.42], [1e4*r["gap"]]*2, color=plotting.INK, lw=2.5, label="Total difference" if i == 0 else None)
        bars.text(x, min(down, 1e4*r["gap"])-.45, f"{r['gap']/r['wake']:+.1%}", ha="center", fontsize=8.5)
    bars.axhline(0, color=plotting.MUTED, lw=.8)
    bars.set_xticks([.5+2.4*k for k in range(len(GRIDS))], [f"{n}²  (centered, shifted)" for n in GRIDS])
    bars.set(ylabel="Drag coefficient × 10⁴", title="Surface drag minus wake drag, in parts", ylim=(-7.8, 4.6))
    bars.legend(frameon=False, fontsize=8, loc="lower left", ncol=2)
    bars.grid(axis="y")
    xs, losses = projection_profile(build/"wake-focal320"/"centered-320-w0")
    for (s, loss), name, color in zip(losses, ("Upper", "Lower"), (plotting.BLUE, plotting.ORANGE)):
        total = np.r_[0, np.cumsum((loss[1:]+loss[:-1])/2*np.diff(s))]
        along.plot(xs[("Upper", "Lower").index(name)], 1e4*total, color=color, label=f"{name} side")
    along.set(xscale="log", xlim=(1e-4, 1), xlabel="x/c from the nose (log scale)",
              ylabel="Accumulated difference × 10⁴", title="Friction not along the stream, 320² centered")
    along.legend(frameon=False)
    along.grid()
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="directory with wake-focal240, wake-focal320 and wake-focal400")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    rows = analyze(args.build)
    checks(rows)
    for r in rows:
        print(f"{r['grid']}² {r['placement']:9} gap {r['gap']:+.2e}: false {r['inviscid_pressure']:+.2e}, "
              f"projection {r['projection']:+.2e}, remainder {r['pressure_mismatch']-r['inviscid_pressure']:+.2e}")
    if args.csv:
        with args.csv.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
    if args.plot:
        plot(rows, args.build, args.plot)
