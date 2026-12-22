"""The edge of a round slipstream in aero-wing, against exact flows and Lan (1974). (#81, piece 1)

The limits are in slipstream-limits.md, committed before the code. Checks, in order:

- Equal speeds inside and outside: no sources, and the lift of the wing without a tube.
- A wing deep inside a tube 16 spans wide: the lift times (U_j / U)^2.
- A small wing in the middle of a round jet: the classic corrections of the incidence of an open jet and a closed tunnel.
- A wing through a tube, D/c = 2, and Lan's case, D/c = 0.6: the lift the slipstream adds, with each count of panels and the
  tube's length doubled in turn.
- Lan's case against his points of fig. 5.3, lan1974-fig5-3.csv.
- Without a limit, added after the trials: the slender-body limit, a wing of aspect ratio 0.2 through a jet, against the exact
  solution in the plane across the stream. It is the one check of the cut against an independent solution, and it found the
  sign error of the trials (see the limits). Also Lan's case at 4 degrees and with an elliptic planform.

That cases without a slipstream give the same bytes as before was checked by hand, because it needs the program from before
the change: ten cases with camber, thickness, Mach, sideslip, boundary layers, coupling, sections spacing and every panel.
Equal speeds against the same lattice through solve_wing, symmetry, the strips at the cuts and the refused layouts are in
tests/cpp/slipstream.cpp.

    python slipstream.py aero-wing [--csv table.csv] [--plot fig.png]
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting, wing
from aeroflow.checks import check

EQUAL, WIDE, CLASSIC, SPREAD, SPREAD_LAN, LAN = 1e-12, 1e-3, .03, .01, .02, .015   # slipstream-limits.md
# The limits not met, with the values of the code that lays the wing flat (daa513a). The first run, of 3a2157a, had
# .0200533, .0235679 and .0183262: its 1 degree carried about 1% of a fault the review found, which hid part of the spread
# (slipstream-limits.md, "Review of piece 1"). Lan's spread is now set by 8 rows against 160 strips: his lift added is
# 4.058%, 3.975%, 3.918% and 3.912% with 40, 80, 160 and 320 strips. At his two points inside the jet the rectangular wing
# lies above his points and an elliptic one as far below.
KNOWN_UNMET = {
    "Lan's case, D/c = 0.6: spread of the lift added, (largest - smallest) / mean": .0250712,
    "Lan's case at y/R_j = 0.15: dl/dl_st - Lan's 0.1360": .0229717,
    "Lan's case at y/R_j = 0.50: dl/dl_st - Lan's 0.1267": .0177065,
}
ALPHA = 1.
LAN_RATIO = 1/.735**2                       # (U_j / U)^2 from mu = V0 / Vs = 0.735
LAN_CASE = dict(semispan=2.625, chord=1., radius=.3, ahead=30., behind=10.)
LAN_BASE = dict(spanwise=80, rows=4, around=24, along=32)
WIDE_BASE = dict(spanwise=36, rows=2, around=24, along=24)
JUDGED = (0, 1, 5, 6, 7)                    # rows of lan1974-fig5-3.csv with a limit: y/R_j 0.15, 0.50, 1.97, 2.67, 3.50


def case(sections, *, alpha=ALPHA, spanwise, rows, tube=None):
    out = {"sections": sections, "alpha": alpha, "lattice": {"chordwise": rows, "spanwise": spanwise}}
    if tube:
        out["slipstreams"] = [tube]
    return out


def rectangle(semispan, chord):
    return [{"y": 0, "chord": chord}, {"y": semispan, "chord": chord}]


def tube(radius, speed, ahead, behind, around=24, along=32, y=0.):
    return {"y": y, "radius": radius, "speed": speed, "ahead": ahead, "behind": behind,
            "panels": {"around": around, "along": along}}


def point(exe, c):
    return wing.run(exe, c)["points"][0]


def through(exe, ratio, sections, radius, ahead, behind, spanwise, rows, around, along, alpha=ALPHA):
    """The wing with the tube at the speed of `ratio` and at the free stream's: lift added, and the load per span g of
    each strip, both ways."""
    def one(speed):
        return point(exe, case(sections, alpha=alpha, spanwise=spanwise, rows=rows,
                               tube=tube(radius, speed, ahead, behind, around, along)))
    alone, jet = one(1.), one(math.sqrt(ratio))
    y = np.array([s["y"] for s in jet["strips"]])
    load = lambda p: np.array([s["circulation"]*s["speed"] for s in p["strips"]])
    return jet["near_field"]["lift"]/alone["near_field"]["lift"]-1, y, load(alone), load(jet), alone


def cross_plane(ratio, semispan, radius, alpha, strips=(60, 60), around=160, onset=None):
    """Exact slender-body load of a flat wing through a round jet, in the plane across the stream: a slit of constant doublet
    panels and a circle of constant source panels, with the conditions of the edge. Returns the middles of the panels and the
    load per span g, the jump of psi. With `onset`, a function of the middles that gives psi_n on the slit, the load is that of
    this normal velocity, with its sign (piece 2); `alpha` is then not used."""
    lam = (ratio-1)/(ratio+1)
    cosine = lambda a, b, n: a+(b-a)*.5*(1-np.cos(np.pi*np.arange(n+1)/n))
    inside, outside = strips
    edges = np.concatenate([cosine(-semispan, -radius, outside), cosine(-radius, radius, inside)[1:],
                            cosine(radius, semispan, outside)[1:]])
    middle = .5*(edges[1:]+edges[:-1])
    quarter = around//4
    q = .5*np.pi*(1-np.cos(.5*np.pi*np.arange(quarter+1)/quarter))
    theta = np.concatenate([q[:-1], np.pi-q[:0:-1], np.pi+q[:-1], 2*np.pi-q[:0:-1], [2*np.pi]])
    corner = radius*np.column_stack([np.cos(theta), np.sin(theta)])
    centre = .5*(theta[1:]+theta[:-1])
    normal = np.column_stack([np.cos(centre), np.sin(centre)])
    on_circle = radius*normal

    def doublets(p):   # a panel of unit doublet is a unit vortex at its left edge and a negative one at its right
        dy, dz = p[:, :1]-edges[None], p[:, 1:]-0*edges[None]
        r2 = dy*dy+dz*dz
        vy, vz = -dz/(2*np.pi*r2), dy/(2*np.pi*r2)
        return vy[:, :-1]-vy[:, 1:], vz[:, :-1]-vz[:, 1:]

    def sources(p, own=False):
        a, b = corner[:-1], corner[1:]
        t = b-a
        length = np.linalg.norm(t, axis=1)
        t = t/length[:, None]
        n = np.column_stack([t[:, 1], -t[:, 0]])
        r = p[:, None, :]-a[None]
        xi, eta = (r*t[None]).sum(-1), (r*n[None]).sum(-1)
        along = np.log(np.hypot(xi, eta)/np.maximum(np.hypot(xi-length[None], eta), 1e-300))/(2*np.pi)
        across = (np.arctan2(eta, xi-length[None])-np.arctan2(eta, xi))/(2*np.pi)
        if own:
            np.fill_diagonal(across, 0.)   # a panel's own normal velocity at its middle: the mean of both sides
        return along*t[None, :, 0]+across*n[None, :, 0], along*t[None, :, 1]+across*n[None, :, 1]
    slit = np.column_stack([middle, 0*middle])
    a = doublets(slit)[1]
    b = sources(slit)[1]
    cy, cz = doublets(on_circle)
    sy, sz = sources(on_circle, own=True)
    c = cy*normal[:, :1]+cz*normal[:, 1:]
    d = sy*normal[:, :1]+sz*normal[:, 1:]
    m = np.block([[a, b], [2*lam*c, np.eye(len(on_circle))+2*lam*d]])
    if onset is not None:
        rhs = np.concatenate([onset(middle), np.zeros(len(on_circle))])
        return middle, np.linalg.solve(m, rhs)[:len(middle)]
    rhs = np.concatenate([-alpha*np.where(np.abs(middle) < radius, ratio, 1.), np.zeros(len(on_circle))])
    return middle, np.abs(np.linalg.solve(m, rhs)[:len(middle)])


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("wing", type=Path, help="aero-wing")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    exe = args.wing.resolve()
    failures = []

    def record(name, value, **limits):
        known = KNOWN_UNMET.get(name)
        try:
            check(name, value, known_unmet=known is not None, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None and abs(value) < limits["below"]:
            failures.append(f"{name}: now met ({value:.6g}); take it out of KNOWN_UNMET")
        elif known is not None and abs(value-known) > 1e-4:
            failures.append(f"{name}: {value:.6g} moved from the recorded {known:.6g}")

    # Equal speeds. With the wing inside the tube the lattice is that of the wing alone, so the two lifts compare directly.
    small = rectangle(.5, .25)
    alone = point(exe, case(small, spanwise=40, rows=4))["near_field"]["lift"]
    same = point(exe, case(small, spanwise=40, rows=4, tube=tube(16., 1., 96., 224.)))
    record("Equal speeds, a wing inside a tube 16 spans wide: lift / that without the tube - 1",
           same["near_field"]["lift"]/alone-1, below=EQUAL)
    record("Equal speeds, a wing inside a tube 16 spans wide: largest source", same["slipstreams"][0]["largest_source"], below=EQUAL)
    crossing = point(exe, case(rectangle(3, 1), spanwise=36, rows=2, tube=tube(1., 1., 5.5, 13.5)))
    record("Equal speeds, a wing through a tube, D/c = 2: largest source", crossing["slipstreams"][0]["largest_source"], below=EQUAL)

    # Deep inside a wide tube the wing meets the tube's speed alone.
    for spans in (4, 8, 16):
        r = float(spans)
        inside = point(exe, case(small, spanwise=40, rows=4, tube=tube(r, math.sqrt(1.6), 6*r, 14*r)))["near_field"]["lift"]
        record(f"A wing inside a tube {spans} spans wide, (U_j/U)^2 = 1.6: lift / (1.6 times that without) - 1",
               inside/(1.6*alone)-1, **({"below": WIDE} if spans == 16 else {}))

    # A small wing in the middle of a round jet. Its lift in the jet against that in a jet without an edge gives the correction
    # of the incidence, delta = d(alpha) / ((S/C) C_L), C_L on the jet's dynamic pressure. lambda = +-(1 - 1e-6) through the
    # speed.
    centre = rectangle(.15, .03)
    free = wing.run(exe, case(centre, spanwise=16, rows=1))
    area, lift_free = free["geometry"]["area"], free["points"][0]["near_field"]["lift"]
    classic = []
    for name, lam, exact in (("open jet", 1-1e-6, -.125), ("closed tunnel", -(1-1e-6), .125)):
        ratio = (1+lam)/(1-lam)
        for around, along in ((16, 24), (24, 36), (32, 48), (48, 72)):
            jet = point(exe, case(centre, spanwise=16, rows=1, tube=tube(1., math.sqrt(ratio), 8., 8., around, along)))
            lift = jet["near_field"]["lift"]
            delta = (lift/(ratio*lift_free)-1)*math.radians(ALPHA)/(area/math.pi*lift/ratio)
            classic.append(dict(kind=name, around=around, along=along, delta=delta))
            record(f"A small wing in the middle of a round {name}, {around} x {along} tube panels: correction of the incidence "
                   f"/ {exact:+g} - 1", delta/exact-1, **({"below": CLASSIC} if around == 48 else {}))

    # The lift the slipstream adds, as each count of panels and the tube's length are doubled.
    def spread(label, sections, radius, ratio, ahead, behind, base, limit):
        runs = {}
        for change in ({}, dict(spanwise=2*base["spanwise"]), dict(around=2*base["around"]), dict(along=2*base["along"]),
                       dict(rows=2*base["rows"]), dict(ahead=2*ahead, behind=2*behind)):
            o = {**base, "ahead": ahead, "behind": behind, **change}
            runs[", ".join(f"{k} {v:g}" for k, v in change.items()) or "base"] = through(
                exe, ratio, sections, radius, o["ahead"], o["behind"], o["spanwise"], o["rows"], o["around"], o["along"])[0]
        for k, v in runs.items():
            record(f"{label}: lift added by the slipstream, {k}", v)
        values = np.array(list(runs.values()))
        record(f"{label}: spread of the lift added, (largest - smallest) / mean", np.ptp(values)/abs(values.mean()), below=limit)
        return runs
    spread("A wing through a tube, D/c = 2, (U_j/U)^2 = 1.6", rectangle(3, 1), 1., 1.6, 5.5, 13.5, WIDE_BASE, SPREAD)
    lan = LAN_CASE
    sections = rectangle(lan["semispan"], lan["chord"])
    spread("Lan's case, D/c = 0.6", sections, lan["radius"], LAN_RATIO, lan["ahead"], lan["behind"], LAN_BASE, SPREAD_LAN)

    # Lan's case against fig. 5.3, with every count of panels doubled.
    reference = np.loadtxt(Path(__file__).with_name("lan1974-fig5-3.csv"), delimiter=",", skiprows=3)
    strip_theory = math.pi*math.radians(ALPHA)*lan["chord"]*(LAN_RATIO-1)

    def ratio_of(settings, alpha=ALPHA, planform=sections):
        added, y, g0, g, _ = through(exe, LAN_RATIO, planform, lan["radius"], lan["ahead"], lan["behind"], alpha=alpha, **settings)
        right = y > 0
        return added, y[right]/lan["radius"], ((g-g0)/(strip_theory*alpha/ALPHA))[right]
    fine = {k: 2*v for k, v in LAN_BASE.items()}
    added, y, computed = ratio_of(fine)
    at = np.interp(reference[:, 0], y, computed)
    record("Lan's case, every count of panels doubled: lift added by the slipstream", added)
    for k, (where, lan_value) in enumerate(reference):
        record(f"Lan's case at y/R_j = {where:.2f}: dl/dl_st - Lan's {lan_value:.4f}", at[k]-lan_value,
               **({"below": LAN} if k in JUDGED else {}))
    base_at = np.interp(reference[:, 0], *ratio_of(LAN_BASE)[1:])
    record("Lan's case, base panels: largest change of dl/dl_st at Lan's points from the doubled panels", np.abs(base_at-at).max())
    steep = np.interp(reference[:, 0], *ratio_of(LAN_BASE, alpha=4.)[1:])
    record("Lan's case at 4 degrees, base panels: largest change of dl/dl_st at Lan's points from 1 degree",
           np.abs(steep-base_at).max())
    # An elliptic wing of the same aspect ratio and semispan, its quarter-chord line straight. Lan's planform is not stated.
    root = 8*lan["semispan"]/(math.pi*5.25)
    eta = np.sin(.5*np.pi*np.arange(41)/40)
    ellipse = [{"y": lan["semispan"]*e, "chord": root*math.sqrt(max(1-e*e, 0.)), "x_leading": .25*root*(1-math.sqrt(max(1-e*e, 0.)))}
               for e in eta]
    _, ye, ce = ratio_of(LAN_BASE, planform=ellipse)
    local = np.sqrt(np.maximum(1-(ye*lan["radius"]/lan["semispan"])**2, 0.))*root/lan["chord"]
    elliptic = np.interp(reference[:, 0], ye, ce/local)
    for k, (where, lan_value) in enumerate(reference):
        record(f"Lan's case with an elliptic planform, base panels, at y/R_j = {where:.2f}: dl/dl_st - Lan's {lan_value:.4f}",
               elliptic[k]-lan_value)

    # The slender-body limit: aspect ratio 0.2, against the exact load in the plane across the stream.
    slender_y, slender_alone = cross_plane(1., 3., 1., 1.)
    _, slender_jet = cross_plane(LAN_RATIO, 3., 1., 1.)
    _, y3, g0, g1, _ = through(exe, LAN_RATIO, rectangle(3., 30.), 1., 20., 20., 36, 16, 24, 96, alpha=.01)
    scale = math.radians(.01)
    exact_added = slender_jet-slender_alone
    added3 = (g1-g0)/scale
    at_middle = float(np.interp(0., y3, added3))
    record("Slender limit, aspect ratio 0.2, (U_j/U)^2 = 1.851: load added at the middle / the exact one in the cross plane - 1",
           at_middle/np.interp(0., slender_y, exact_added)-1)
    record("Slender limit: largest difference of the load added, over the exact one at the middle",
           np.abs(np.interp(y3, slender_y, exact_added)-added3).max()/np.interp(0., slender_y, exact_added))
    record("Slender limit: wing alone at the middle / the exact 2 alpha s - 1", np.interp(0., y3, g0/scale)/(2*3.)-1)

    # Added after the review (slipstream-limits.md, "Review of piece 1"): the model must stay linear in the incidence.
    # Reported, with no limit, because the review's numbers were seen first.
    _, y3, g0, g1, _ = through(exe, LAN_RATIO, rectangle(3., 30.), 1., 20., 20., 36, 16, 24, 96, alpha=1.)
    record("Slender limit at 1 degree: load added at the middle / the exact one in the cross plane - 1",
           float(np.interp(0., y3, (g1-g0)/math.radians(1.)))/np.interp(0., slender_y, exact_added)-1)
    at_one = through(exe, LAN_RATIO, sections, lan["radius"], lan["ahead"], lan["behind"], **LAN_BASE)[0]
    for steep_alpha in (4., 8.):
        record(f"Lan's case, base panels: lift added at {steep_alpha:g} degrees / that at 1 degree - 1",
               through(exe, LAN_RATIO, sections, lan["radius"], lan["ahead"], lan["behind"], alpha=steep_alpha, **LAN_BASE)[0]/at_one-1)
    narrow_alpha = [float(a) for a in range(1, 13)]
    runs = [wing.run(exe, case(rectangle(3., 1.), alpha=narrow_alpha, spanwise=40, rows=4, tube=tube(.15, speed, 10., 10., 16, 16, y=1.5)))
            for speed in (1., 1.3)]
    narrow = np.array([j["near_field"]["lift"]/a["near_field"]["lift"]-1 for a, j in zip(runs[0]["points"], runs[1]["points"])])
    sources = np.array([p["slipstreams"][0]["largest_source"] for p in runs[1]["points"]])/np.array(narrow_alpha)
    record("A narrow jet, chord 1, radius 0.15, (U_j/U)^2 = 1.69, 1 to 12 degrees: lift added, largest / smallest - 1",
           narrow.max()/narrow.min()-1)
    record("The same: largest source over the incidence, largest / smallest - 1", sources.max()/sources.min()-1)

    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.writer(stream, lineterminator="\n")
            out.writerow(["y_over_radius", "lan", "computed", "computed_base_panels", "elliptic"])
            for k, (where, lan_value) in enumerate(reference):
                out.writerow([f"{where:.4f}", f"{lan_value:.4f}", f"{at[k]:.5f}", f"{base_at[k]:.5f}", f"{elliptic[k]:.5f}"])
    if args.plot:
        plot(args.plot, y, computed, reference, (slender_y, exact_added, y3, added3), classic)
    if failures:
        raise AssertionError("\n".join(failures))


def plot(path, y, computed, reference, slender, classic):
    plt = plotting.pyplot()
    fig, (left, middle, right) = plt.subplots(1, 3, figsize=(15.5, 4.4), layout="constrained")
    keep = y < 4.2
    left.plot(y[keep], computed[keep], color=plotting.BLUE, lw=1.6, label="aero-wing, rectangular wing")
    left.plot(reference[:, 0], reference[:, 1], "o", mfc="none", ms=7, color=plotting.INK, label="Lan (1974), fig. 5.3")
    left.axvline(1, color=plotting.INK, lw=.6, ls=":")
    left.set(xlabel="y / R_j", ylabel="Δl / Δl_st", xlim=(0, 4.2), title="Lan's case: A = 5.25, D/c = 0.6, μ = 0.735")
    sy, exact, y3, added3 = slender
    middle.plot(sy, exact, color=plotting.INK, lw=1.5, label="Exact, in the cross plane")
    middle.plot(y3, added3, "--", color=plotting.BLUE, lw=1.5, label="aero-wing")
    middle.axvline(1, color=plotting.INK, lw=.6, ls=":")
    middle.set(xlabel="y / R_j", ylabel="Load added / (U α)", xlim=(0, 3),
               title="Slender limit: aspect ratio 0.2, (U_j/U)² = 1.85")
    for kind, color, mark in (("open jet", plotting.BLUE, "o-"), ("closed tunnel", plotting.ORANGE, "s--")):
        rows = [c for c in classic if c["kind"] == kind]
        right.plot([c["around"]*c["along"] for c in rows], [100*abs(c["delta"]/(-.125 if kind == "open jet" else .125)-1) for c in rows],
                   mark, ms=5, lw=1.2, color=color, label=kind.capitalize())
    right.set(xscale="log", yscale="log", xlabel="Panels on the tube", ylabel="Error of the correction (%)",
              title="A small wing in a round jet")
    for ax in (left, middle, right):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


if __name__ == "__main__":
    main()
