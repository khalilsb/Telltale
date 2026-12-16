"""The shape factor fed to the growth rate, against a finite-difference laminar layer (#38).

Thwaites' method gives one number, lambda, and a rule turns it into the shape factor H that
the envelope rate needs. Every rule assumes that the layer is in local equilibrium with its
pressure gradient. Here the same inviscid edge speed goes to the code, with each rule, and
to the solver in `attached/laminar_reference.py`, whose H and theta feed the same rate. The
difference in N is the error of Thwaites' method and the rule together.

This was done after the NACA 0012 and NLF(1)-0416 comparisons, to explain them. It has no
limits, and no setting was changed because of it.

    python shape_rules.py aero-verify [--csv table.csv] [--plot fig.png]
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
from naca0012_xfoil import Naca0012
from nlf0416 import Section

sys.path.append(str(Path(__file__).resolve().parents[1]/"attached"))
import laminar_reference  # noqa: E402
from envelope_reference import dampl, shape  # noqa: E402

RULES = ("falkner_skan_wedge", "falkner_skan_lambda", "thwaites_fit")
LEVELS = (3., 6., 9.)
LAST = .95                    # x/c where the layers stop
STATIONS = 400
# The upper side of both sections: (section, Reynolds number, angle or lift coefficient).
CASES = [("NACA 0012", 1e6, float(a)) for a in (0, 1, 2, 3)]
CASES += [("NLF(1)-0416", r, cl) for r in (1e6, 2e6, 3e6, 4e6) for cl in (-.3, .2, .7, 1.2)]


def edge(section, value):
    body = Naca0012() if section == "NACA 0012" else Section()
    s, u, x = body.branches(value if section == "NACA 0012" else body.alpha_for(value))["upper"]
    nose = int(np.argmin(x))
    end = nose+int(np.argmax(x[nose:] > LAST))
    keep = np.r_[True, np.diff(s[:end]) > 1e-7]
    return s[:end][keep], u[:end][keep], x[:end][keep]


def exact(s, u, x, reynolds, stations=STATIONS):
    """x, N, H, theta, wall shear and the reason for the end of the finite-difference layer."""
    fine = np.r_[0, np.geomspace(.2*s[1], s[-1], stations)]
    speed = CubicSpline(s, u)(fine)
    speed[0] = 0
    at, theta, h, shear, reason = laminar_reference.march(fine, speed)
    theta = theta/math.sqrt(reynolds)
    rate = dampl(h, theta, np.interp(at, fine, speed)*theta*reynolds)
    n = np.r_[0, np.cumsum(.5*np.diff(at)*(rate[1:]+rate[:-1]))]
    return np.interp(at, s, x), n, h, theta, shear, reason


def ruled(verify, s, u, x, reynolds, rule):
    payload = dict(stations=s.tolist(), speed=u.tolist(), kinematic_viscosity=1/reynolds, n_critical=9.,
                   amplification_shape=rule)
    done = subprocess.run([verify, "--envelope"], input=json.dumps(payload), capture_output=True, text=True, check=True)
    states = json.loads(done.stdout)["states"]
    at, n, lam, theta = (np.array([p[k] for p in states]) for k in ("s", "n", "lambda", "theta"))
    return np.interp(at, s, x), n, shape(lam, rule), theta


def solve(job):
    verify, (section, reynolds, value) = job
    line = edge(section, value)
    out = {"exact": exact(*line, reynolds)}
    for rule in RULES:
        out[rule] = ruled(verify, *line, reynolds, rule)
    return out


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
            for rule in RULES:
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
        for rule in RULES:
            n = np.array([r[f"n_{rule}_{level:g}"] for r in reached])
            for label, v in (("median", np.nanmedian(n)), ("lowest", np.nanmin(n)), ("highest", np.nanmax(n))):
                check(f"Shape rules, {rule}: N where the finite-difference layer has {level:g}, {label}", v)
            d = np.array([r[f"x_{rule}_{level:g}"]-r[f"x_exact_{level:g}"] for r in reached])
            for label, v in (("median", np.nanmedian(d)), ("most upstream", np.nanmin(d)), ("most downstream", np.nanmax(d))):
                check(f"Shape rules, {rule}: shift of N = {level:g} in x/c, {label}", v)
            check(f"Shape rules, {rule}: cases where only the rule reaches N = {level:g}",
                  sum(math.isnan(r[f"x_exact_{level:g}"]) and not math.isnan(r[f"x_{rule}_{level:g}"]) for r in rows))


def resolution():
    """One edge speed again with fewer and more stations."""
    line = edge("NACA 0012", 0.)
    base = exact(*line, 1e6)
    for stations in (STATIONS//2, 2*STATIONS, 4*STATIONS):
        other = exact(*line, 1e6, stations)
        check(f"Shape rules, NACA 0012 at 0 degrees: N at 0.55c with {stations} stations less that with {STATIONS}",
              np.interp(.55, *other[:2])-np.interp(.55, *base[:2]), below=.05)
    # The last station lies just ahead of separation, and needs the finest march.
    check(f"Shape rules, NACA 0012 at 0 degrees: last station of the layer, x/c, {stations} stations", other[0][-1])
    check(f"Shape rules, NACA 0012 at 0 degrees: N there, {stations} stations", other[1][-1])
    check(f"Shape rules, NACA 0012 at 0 degrees: wall shear f''(0) there, {stations} stations", other[4][-1])


def plot(results, path):
    plt = plotting.pyplot()
    names = {"exact": "Finite differences", "falkner_skan_wedge": "falkner_skan_wedge (default)",
             "falkner_skan_lambda": "falkner_skan_lambda", "thwaites_fit": "thwaites_fit"}
    colors = dict(zip(names, (plotting.INK, plotting.BLUE, plotting.ORANGE, plotting.TEAL)))
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
    first = results[0]
    for key, name in names.items():
        x, n, h = first[key][:3]
        forward = np.maximum.accumulate(x) == x
        axes[0].plot(x[forward], h[forward], color=colors[key], label=name)
        axes[1].plot(x[forward], n[forward], color=colors[key], label=name)
    axes[0].set(xlim=(0, .65), ylim=(2.2, 4.2), xlabel="x/c", ylabel="Shape factor H", title="NACA 0012 at 0°, 1 million: shape factor")
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    axes[1].axhline(9, color=plotting.MUTED, lw=.8, ls=":")
    axes[1].set(xlim=(0, .65), ylim=(0, 13), xlabel="x/c", ylabel="Amplification N", title="The same flow: amplification")
    for rule in RULES[::2]:       # the default and the march's own fit; the third rule lies above both
        for k, curves in enumerate(results):
            x, n = curves["exact"][:2]
            on = n > .05
            axes[2].plot(n[on], np.interp(x[on], *curves[rule][:2], right=math.nan), color=colors[rule], lw=1, alpha=.7,
                         label=names[rule] if k == 0 else None)
    axes[2].plot([0, 12], [0, 12], color=plotting.INK, lw=1.2, label="Equal")
    axes[2].set(xlim=(0, 12), ylim=(0, 14), xlabel="N, finite differences", ylabel="N, Thwaites and the rule",
                title=f"Both sections, {len(results)} cases")
    axes[2].legend(frameon=False, fontsize=8, loc="lower right")
    for ax in axes:
        ax.grid(True)
    fig.tight_layout()
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    with ProcessPoolExecutor(4) as pool:
        results = list(pool.map(solve, [(str(args.verify.resolve()), c) for c in CASES]))
    rows = table(results)
    for r in rows:
        print(f"{r['section']:12} Re {r['reynolds']:.0e} {r['angle_or_lift']:+.1f}: ends at {r['end']:.3f}c with N {r['n_end']:.2f}; N = 6 at "
              + ", ".join(f"{r[f'x_{k}_6']:.3f}" for k in ("exact", *RULES)))
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as f:
            out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.5g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows])
    if args.plot:
        plot(results, args.plot)
    resolution()
    record(rows)


if __name__ == "__main__":
    main()
