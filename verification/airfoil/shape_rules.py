"""The shape factor fed to the growth rate, against a finite-difference laminar layer (#38, #45).

Thwaites' method gives one number, lambda, and a rule turns it into the shape factor H that
the envelope rate needs. Every rule assumes that the layer is in local equilibrium with its
pressure gradient. Here the same inviscid edge speed goes to the code, with each rule, and
to the solver in `attached/laminar_reference.py`, whose H and theta feed the same rate. The
difference in N is the error of Thwaites' method and the rule together.

This was done after the NACA 0012 and NLF(1)-0416 comparisons, to explain them. The rules
have no limits. Two layers with history were added for #45: the native finite-difference
layer (`finite_difference`), which must give N within 5% of the reference wherever the
reference reaches 3, 6 or 9, and a two-equation march with exact Falkner–Skan closures
(`attached/two_equation_reference.py`, Python only), recorded without a limit. `--closures`
plots the closures of the reference layer against the Falkner–Skan ones, which a
two-equation method has to assume.

    python shape_rules.py aero-verify [--csv table.csv] [--plot fig.png] [--closures fig.png]
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.interpolate import CubicSpline

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.checks import check
from aeroflow.parallel import workers
from naca0012_xfoil import Naca0012
from nlf0416 import Section

sys.path.append(str(Path(__file__).resolve().parents[1]/"attached"))
import laminar_reference  # noqa: E402
from envelope_reference import dampl, shape  # noqa: E402
import two_equation_reference  # noqa: E402

RULES = ("falkner_skan_wedge", "falkner_skan_lambda", "thwaites_fit")
LAYERS = ("finite_difference", "two_equation")
METHODS = RULES+LAYERS
LIMIT = .05                   # finite_difference: largest |N/N_reference - 1| at the levels
LEVELS = (3., 6., 9.)
LAST = .95                    # x/c where the layers stop
STATIONS = 400
# The upper side of both sections: (section, Reynolds number, angle or lift coefficient).
CASES = [("NACA 0012", 1e6, float(a)) for a in (0, 1, 2, 3)]
CASES += [("NLF(1)-0416", r, cl) for r in (1e6, 2e6, 3e6, 4e6) for cl in (-.3, .2, .7, 1.2)]


def edge(section, value, bodies=None):
    """The upper side's arc length, edge speed and x/c, to LAST. bodies, when given, holds the
    sections already built, by name."""
    body = bodies[section] if bodies else Naca0012() if section == "NACA 0012" else Section()
    s, u, x = body.branches(value if section == "NACA 0012" else body.alpha_for(value))["upper"]
    nose = int(np.argmin(x))
    end = nose+int(np.argmax(x[nose:] > LAST))
    keep = np.r_[True, np.diff(s[:end]) > 1e-7]
    return s[:end][keep], u[:end][keep], x[:end][keep]


def exact(s, u, x, reynolds, stations=STATIONS):
    """x, N, H, theta, wall shear, the reason for the end of the finite-difference layer,
    and its H*, Cf Re_theta and 2 C_D Re_theta."""
    return scaled(exact_march(s, u, stations), s, x, reynolds)


def exact_march(s, u, stations=STATIONS):
    """The finite-difference layer on the edge: its stations, the edge speed there, and the
    march in theta/sqrt(nu), which does not depend on the Reynolds number."""
    fine = np.r_[0, np.geomspace(.2*s[1], s[-1], stations)]
    speed = CubicSpline(s, u)(fine)
    speed[0] = 0
    return fine, speed, laminar_reference.march(fine, speed, closures=True)


def scaled(marched, s, x, reynolds):
    """exact's result at one Reynolds number from exact_march's."""
    fine, speed, (at, theta, h, shear, energy, friction, dissipation, reason) = marched
    theta = theta/math.sqrt(reynolds)
    rate = dampl(h, theta, np.interp(at, fine, speed)*theta*reynolds)
    n = np.r_[0, np.cumsum(.5*np.diff(at)*(rate[1:]+rate[:-1]))]
    return np.interp(at, s, x), n, h, theta, shear, reason, energy, friction, dissipation


def with_rate(x, at, s, u, h, theta, reynolds):
    """x, N, H and theta of a layer: N by the trapezoidal rule over its stations."""
    rate = dampl(h, theta, np.interp(at, s, u)*theta*reynolds)
    n = np.r_[0, np.cumsum(.5*np.diff(at)*(rate[1:]+rate[:-1]))]
    return np.interp(at, s, x), n, h, theta


def ruled(verify, s, u, x, reynolds, rule):
    payload = dict(stations=s.tolist(), speed=u.tolist(), kinematic_viscosity=1/reynolds, n_critical=9.,
                   amplification_shape=rule)
    done = subprocess.run([verify, "--envelope"], input=json.dumps(payload), capture_output=True, text=True, check=True)
    out = json.loads(done.stdout)
    if rule == "finite_difference":       # the layer's own stations and N
        layer = out["difference"]
        at, n, h, theta = (np.array([p[k] for p in layer]) for k in ("s", "n", "shape", "theta"))
        return np.interp(at, s, x), n, h, theta
    states = out["states"]
    at, n, lam, theta = (np.array([p[k] for p in states]) for k in ("s", "n", "lambda", "theta"))
    return np.interp(at, s, x), n, shape(lam, rule), theta


def two_equation(s, u, x, reynolds, marched=None):
    """With marched, two_equation_march's result on this edge."""
    if marched is None:
        marched = two_equation_reference.march_q(s, u)
    at, theta, h, _, _ = two_equation_reference.with_viscosity(marched, 1/reynolds)
    return with_rate(x, at, s, u, h, theta, reynolds)


def two_equation_march(s, u, table):
    """two_equation_reference.march_q with a closure table built elsewhere: a pool task."""
    two_equation_reference.install_closures(table)
    return two_equation_reference.march_q(s, u)


def solve_all(verify, pool):
    """The curves of every case, in the order of CASES, and the resolution study's marches.

    Neither Python march depends on the Reynolds number, so each runs once per edge speed (8 of
    them for 20 cases), and the closure table of the two-equation march is built once, as two
    chains at once. The rules
    and the native layer, which do, run per case."""
    table = [pool.submit(two_equation_reference.chain, step) for step in (-1, 1)]
    bodies = {"NACA 0012": Naca0012(), "NLF(1)-0416": Section()}
    edges = list(dict.fromkeys((section, value) for section, _, value in CASES))
    lines = {key: edge(*key, bodies) for key in edges}
    # Longest first: the finest resolution march, then the NLF(1)-0416 edges, which have more panels.
    finer = {n: pool.submit(exact_march, *lines["NACA 0012", 0.][:2], n) for n in (4*STATIONS, 2*STATIONS, STATIONS//2)}
    order = sorted(edges, key=lambda key: key[0] == "NACA 0012")
    marched = {key: pool.submit(exact_march, *lines[key][:2]) for key in order}
    rules = {(case, rule): pool.submit(ruled, verify, *lines[case[0], case[2]], case[1], rule)
             for case in CASES for rule in RULES+("finite_difference",)}
    table = two_equation_reference.assemble(*(half.result() for half in table))
    two_equation_reference.install_closures(table)
    two = {key: pool.submit(two_equation_march, *lines[key][:2], table) for key in order}
    results = []
    for case in CASES:
        section, reynolds, value = case
        line = lines[section, value]
        out = {"exact": scaled(marched[section, value].result(), line[0], line[2], reynolds)}
        for rule in RULES+("finite_difference",):
            out[rule] = rules[case, rule].result()
        out["two_equation"] = two_equation(*line, reynolds, two[section, value].result())
        results.append(out)
    return results, (lines["NACA 0012", 0.], {n: future.result() for n, future in finer.items()})


def position(curve, level):
    """x/c where N reaches a level, or nan."""
    x, n = curve[:2]
    return float(np.interp(level, n, x)) if n[-1] >= level else math.nan


def table(results):
    rows = []
    for (section, reynolds, value), curves in zip(CASES, results):
        x, n = curves["exact"][:2]
        row = dict(section=section, reynolds=reynolds, angle_or_lift=value, end=x[-1], n_end=n[-1],
                   shear_end=curves["exact"][4][-1], reason=curves["exact"][5])
        for level in LEVELS:
            at = position(curves["exact"], level)
            row[f"x_exact_{level:g}"] = at
            for rule in METHODS:
                row[f"x_{rule}_{level:g}"] = position(curves[rule], level)
                row[f"n_{rule}_{level:g}"] = math.nan if math.isnan(at) else float(np.interp(at, *curves[rule][:2], right=math.nan))
        rows.append(row)
    return rows


def record(rows):
    check("Shape rules against a finite-difference layer: cases compared", len(rows))
    check("Shape rules against a finite-difference layer: different edge speeds among them",
          len({(r["section"], r["angle_or_lift"]) for r in rows}))
    for level in LEVELS:
        reached = [r for r in rows if not math.isnan(r[f"x_exact_{level:g}"])]
        check(f"Shape rules: cases where the finite-difference layer reaches N = {level:g}", len(reached))
        for rule in METHODS:
            n = np.array([r[f"n_{rule}_{level:g}"] for r in reached])
            for label, v in (("median", np.nanmedian(n)), ("lowest", np.nanmin(n)), ("highest", np.nanmax(n))):
                check(f"Shape rules, {rule}: N where the finite-difference layer has {level:g}, {label}", v)
            if rule == "finite_difference":
                check(f"Shape rules, {rule}: cases where it stops before N = {level:g}", int(np.isnan(n).sum()), below=.5)
                check(f"Shape rules, {rule}: largest |N/{level:g} - 1| where the reference has {level:g}",
                      float(np.max(abs(n/level-1))), below=LIMIT)
            d = np.array([r[f"x_{rule}_{level:g}"]-r[f"x_exact_{level:g}"] for r in reached])
            for label, v in (("median", np.nanmedian(d)), ("most upstream", np.nanmin(d)), ("most downstream", np.nanmax(d))):
                check(f"Shape rules, {rule}: shift of N = {level:g} in x/c, {label}", v)
            check(f"Shape rules, {rule}: cases where only the rule reaches N = {level:g}",
                  sum(math.isnan(r[f"x_exact_{level:g}"]) and not math.isnan(r[f"x_{rule}_{level:g}"]) for r in rows))


def resolution(results, finer):
    """One edge speed again with fewer and more stations: the first case, NACA 0012 at 0 degrees
    and 1 million. finer holds its edge and exact_march on it, by station count."""
    assert CASES[0] == ("NACA 0012", 1e6, 0.)
    line, finer = finer
    base = results[0]["exact"]
    for stations in (STATIONS//2, 2*STATIONS, 4*STATIONS):
        other = scaled(finer[stations], line[0], line[2], 1e6)
        check(f"Shape rules, NACA 0012 at 0 degrees: N at 0.55c with {stations} stations less that with {STATIONS}",
              np.interp(.55, *other[:2])-np.interp(.55, *base[:2]), below=.05)
    # The last station lies just ahead of separation, and needs the finest march.
    check(f"Shape rules, NACA 0012 at 0 degrees: last station of the layer, x/c, {stations} stations", other[0][-1])
    check(f"Shape rules, NACA 0012 at 0 degrees: N there, {stations} stations", other[1][-1])
    check(f"Shape rules, NACA 0012 at 0 degrees: wall shear f''(0) there, {stations} stations", other[4][-1])


def plot(results, path):
    plt = plotting.pyplot()
    names = {"exact": "Finite differences, reference", "falkner_skan_wedge": "falkner_skan_wedge (default)",
             "falkner_skan_lambda": "falkner_skan_lambda", "thwaites_fit": "thwaites_fit",
             "two_equation": "Two equations, Falkner–Skan closures", "finite_difference": "finite_difference (native)"}
    colors = dict(zip(names, (plotting.INK, plotting.BLUE, plotting.ORANGE, plotting.TEAL, plotting.GOLD, plotting.PURPLE)))
    dashes = {"finite_difference": (0, (4, 3))}
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.8))
    first = results[0]
    for key, name in names.items():
        x, n, h = first[key][:3]
        forward = np.maximum.accumulate(x) == x
        style = dict(color=colors[key], label=name, ls=dashes.get(key, "-"), lw=1.6 if key in dashes else 2)
        axes[0].plot(x[forward], h[forward], **style)
        axes[1].plot(x[forward], n[forward], **style)
    axes[0].set(xlim=(0, .65), ylim=(2.2, 4.2), xlabel="x/c", ylabel="Shape factor H", title="NACA 0012 at 0°, 1 million: shape factor")
    axes[0].legend(frameon=False, fontsize=7.5, loc="upper left")
    axes[1].axhline(9, color=plotting.MUTED, lw=.8, ls=":")
    axes[1].set(xlim=(0, .65), ylim=(0, 13), xlabel="x/c", ylabel="Amplification N", title="The same flow: amplification")
    for rule in ("falkner_skan_wedge", "two_equation", "finite_difference"):
        for k, curves in enumerate(results):
            x, n = curves["exact"][:2]
            on = n > .05
            native = rule == "finite_difference"   # on the diagonal: drawn on top of it
            axes[2].plot(n[on], np.interp(x[on], *curves[rule][:2], right=math.nan), color=colors[rule],
                         lw=1.8 if native else 1, alpha=1 if native else .7, zorder=3 if native else 2,
                         label=names[rule] if k == 0 else None)
    axes[2].plot([0, 12], [0, 12], color=plotting.MUTED, lw=1, ls=":", zorder=1, label="Equal")
    axes[2].set(xlim=(0, 12), ylim=(0, 14), xlabel="N, finite differences (reference)", ylabel="N, other method",
                title=f"Both sections, {len(results)} cases")
    axes[2].legend(frameon=False, fontsize=7.5, loc="lower right")
    for ax in axes:
        ax.grid(True)
    fig.tight_layout()
    plotting.save(fig, path)


def closure_errors(results):
    """Relative error of the Falkner–Skan H and Cf Re_theta at the reference layer's own H*,
    at the first station where the reference reaches each level of N: where a two-equation
    method would set the onset."""
    h_err, f_err = [], []
    for curves in results:
        _, n, h, _, _, _, energy, friction, _ = curves["exact"]
        for level in LEVELS:
            if n[-1] < level:
                continue
            k = int(np.argmax(n >= level))
            h_err.append(two_equation_reference.at(energy[k], 2)/h[k]-1)
            f_err.append(two_equation_reference.at(energy[k], 4)/friction[k]-1)
    for name, err in (("H", np.array(h_err)), ("Cf Re_theta", np.array(f_err))):
        label = f"Shape rules, reference layer at N = 3, 6 and 9: Falkner–Skan {name} at its H*, relative error"
        check(f"{label}, median", float(np.median(err)))
        check(f"{label}, lowest", float(err.min()))
        check(f"{label}, highest", float(err.max()))
    return h_err, f_err


def plot_closures(results, path):
    """What a two-equation method assumes: H and Cf Re_theta as functions of H* alone."""
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    table = two_equation_reference.closures()
    for ax, column, label in ((axes[0], 2, "Shape factor H"), (axes[1], 4, "Cf Re_θ")):
        for k, curves in enumerate(results):
            _, n, h, _, _, _, energy, friction, _ = curves["exact"]
            value = h if column == 2 else friction
            ax.plot(energy, value, ".", ms=1.5, color=plotting.BLUE, alpha=.35,
                    label="Finite-difference layer, 20 airfoil cases" if k == 0 else None, rasterized=True)
        ax.plot(table[:, 3], table[:, column], color=plotting.INK, lw=1.6, label="Falkner–Skan profiles")
        ax.set(xlim=(1.51, 1.63), xlabel="Energy shape factor H* = θ*/θ", ylabel=label)
        ax.grid(True)
    axes[0].set(ylim=(2.1, 4.1), title="One H* gives one H only on Falkner–Skan profiles")
    axes[1].set(ylim=(0, .8), title="Wall friction at the same H*")
    axes[0].legend(frameon=False, fontsize=8, loc="upper right", markerscale=6)
    fig.tight_layout()
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--closures", type=Path, help="plot of the reference layer's closures")
    args = parser.parse_args()
    with ProcessPoolExecutor(workers(len(CASES)*len(METHODS))) as pool:
        results, finer = solve_all(str(args.verify.resolve()), pool)
    rows = table(results)
    for r in rows:
        print(f"{r['section']:12} Re {r['reynolds']:.0e} {r['angle_or_lift']:+.1f}: ends at {r['end']:.3f}c with N {r['n_end']:.2f}; N = 6 at "
              + ", ".join(f"{r[f'x_{k}_6']:.3f}" for k in ("exact", *METHODS)))
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as f:
            out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.5g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows])
    if args.plot:
        plot(results, args.plot)
    if args.closures:
        plot_closures(results, args.closures)
    closure_errors(results)
    resolution(results, finer)
    record(rows)


if __name__ == "__main__":
    main()
