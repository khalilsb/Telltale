"""Predicted transition on NLF(1)-0416 against the brackets of NASA TP-1861 (#16).

One-way: the edge speed of the inviscid panel method at the measured lift, the
laminar layer and the envelope method through `aero-verify --transition`. There is
no displacement feedback and no model of a laminar bubble. The data, the split and
every setting used here are in experiment/README.md, committed before any prediction
was compared with a bracket. The development set may be run as often as needed; the
held-back set is run once, with --held-back.

`--shape finite_difference` reruns either set with the finite-difference layer feeding the
rate (#45). Every bracket had been seen by then, so that rerun is development quality, has
no limits and is labelled with the shape.

    python nlf0416.py aero-verify [--held-back] [--shape NAME] [--csv table.csv] [--plot fig.png]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.checks import check
from aeroflow.coordinates import Spline, read
from aeroflow.panel import Panels
from aeroflow.parallel import workers

DATA = Path(__file__).resolve().parent/"experiment"
PANELS = 1600
N_CRITICAL = 9.
N_BAND = (7.2, 11.)
SHAPE = "falkner_skan_wedge"
SHAPES = ("falkner_skan_wedge", "falkner_skan_lambda", "thwaites_fit", "finite_difference")
OTHER_SHAPES = ("falkner_skan_lambda", "thwaites_fit")
CLAMP_DRIVEN = N_CRITICAL/2       # n_clamped_at_onset above this: set by the clamp
JUMP_X = .3                       # x/c that marks the lower-surface jump
JUMP_MARGIN = .1                  # cl either side of a bracketed jump left out of d
JUMP_SEARCH = (-1., 1.6)          # cl range searched, in steps of 0.05, for the predicted jump
MEDIAN_LIMIT, MAX_LIMIT = .025, .10   # approved by the owner before the held-back run
MIN_SCORED = 5
# Limits the one held-back run did not meet, with their values; a change of more than
# KNOWN_DRIFT, or a change in which limits are unmet, fails the test.
KNOWN_UNMET = {
    "NLF(1)-0416 held back, upper: median |d| over scored brackets": 0.0353148,   # run of 78a909b
}
KNOWN_DRIFT = .002
DEVELOPMENT = (2e6, 4e6)


def brackets(held_back):
    with open(DATA/"nlf0416_transition.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    want = "held_back" if held_back else "development"
    out = []
    for r in rows:
        if r["set"] != want:
            continue
        out.append(dict(reynolds=float(r["reynolds"]), figure=r["figure"], surface=r["surface"], cl=float(r["cl"]),
                        x_last_laminar=float(r["x_last_laminar"]), x_first_turbulent=float(r["x_first_turbulent"]),
                        reading=r["reading"]))
    return out


class Section:
    """NLF(1)-0416 from Table I, splined and paneled, with the panel method's flow."""

    def __init__(self, count=PANELS):
        pts = read(DATA/"nlf0416.dat")
        if np.allclose(pts[0], pts[-1]):
            pts = pts[:-1]
        spline = Spline(np.vstack((pts, pts[:1])))
        end = spline.s[-1]
        probe = np.linspace(0., end, 200001)
        nose = probe[np.argmin(spline(probe)[:, 0])]
        half = count//2
        step = (1-np.cos(np.linspace(0, math.pi, half+1)))/2
        self.points = spline(np.r_[step*nose, nose+step[1:-1]*(end-nose)])
        self.panels = Panels(self.points)
        # The panel equations are linear in (cos α, sin α), so two solves give every angle.
        self.basis = [self.panels.solve(a) for a in (0., 90.)]
        z = self.panels.z
        self.arc = np.r_[0., np.cumsum(abs(np.diff(z)))]
        self.x = z.real

    def solve(self, alpha):
        """Node speeds and circulation at alpha degrees, as Panels.solve gives them."""
        c, s = math.cos(math.radians(alpha)), math.sin(math.radians(alpha))
        (g0, k0), (g90, k90) = self.basis
        return c*g0+s*g90, c*k0+s*k90

    def lift(self, alpha):
        return 2*self.solve(alpha)[1]

    def alpha_for(self, cl):
        """Angle of attack in degrees where the inviscid lift is cl (secant)."""
        a0, a1 = 0., 4.
        c0, c1 = self.lift(a0), self.lift(a1)
        for _ in range(40):
            a0, c0, a1 = a1, c1, a1+(cl-c1)*(a1-a0)/(c1-c0)
            c1 = self.lift(a1)
            if abs(c1-cl) < 1e-9:
                return a1
        raise RuntimeError(f"no angle found for cl = {cl}")

    def branches(self, alpha):
        """Arc length from the stagnation point, edge speed and x/c on each side, at the nodes."""
        speed = -self.solve(alpha)[0]   # positive along the point order: TE, upper side, nose, lower side
        k = np.flatnonzero((speed[:-1] < 0) & (speed[1:] >= 0))
        if len(k) != 1:
            raise RuntimeError(f"{len(k)} stagnation points at alpha = {alpha:.3f}")
        k = int(k[0])
        f = -speed[k]/(speed[k+1]-speed[k])
        s0 = self.arc[k]+f*(self.arc[k+1]-self.arc[k])
        x0 = self.x[k]+f*(self.x[k+1]-self.x[k])
        upper = (np.r_[0., s0-self.arc[:k+1][::-1]], np.r_[0., -speed[:k+1][::-1]], np.r_[x0, self.x[:k+1][::-1]])
        lower = (np.r_[0., self.arc[k+1:]-s0], np.r_[0., speed[k+1:]], np.r_[x0, self.x[k+1:]])
        return {"upper": upper, "lower": lower}


def onset(verify, branch, reynolds, n_critical=N_CRITICAL, shape=SHAPE):
    s, u, x = branch
    payload = dict(stations=s.tolist(), speed=u.tolist(), kinematic_viscosity=1/reynolds, n_critical=n_critical,
                   amplification_shape=shape, at_laminar_separation="transition", trip=None)
    proc = subprocess.run([str(verify), "--transition"], input=json.dumps(payload), capture_output=True, text=True)
    if proc.returncode:
        return dict(x=math.nan, cause="failed", failure=proc.stderr.strip().splitlines()[-1] if proc.stderr else "")
    on = json.loads(proc.stdout)["onset"]
    sep = on["separation"]
    return dict(x=float(np.interp(on["s"], s, x)), cause=on["cause"], n_clamped=on["n_clamped_at_onset"],
                n_at_separation=on["n_at_separation"],
                x_separation=None if sep is None else float(np.interp(sep, s, x)))


def signed_distance(x, lo, hi):
    """0 inside the bracket, positive downstream of it."""
    return x-hi if x > hi else x-lo if x < lo else 0.


def predict(verify, section, rows, shape=SHAPE):
    """Onsets at each bracket's lift, on its surface: the chosen shape, its N band and the other rules."""
    angles = {cl: section.alpha_for(cl) for cl in sorted({r["cl"] for r in rows})}
    flows = {cl: section.branches(a) for cl, a in angles.items()}
    variants = [("", N_CRITICAL, shape), ("n_low", N_BAND[0], shape), ("n_high", N_BAND[1], shape)]
    variants += [(name, N_CRITICAL, name) for name in OTHER_SHAPES]
    jobs = [(r, key, n, shape) for r in rows for key, n, shape in variants]
    with ThreadPoolExecutor(workers(len(jobs), 8)) as pool:
        results = list(pool.map(lambda j: onset(verify, flows[j[0]["cl"]][j[0]["surface"]], j[0]["reynolds"],
                                                j[2], j[3]), jobs))
    out = {id(r): dict(r, alpha=angles[r["cl"]]) for r in rows}
    for (r, key, _, _), res in zip(jobs, results):
        o = out[id(r)]
        if key == "":
            o.update(x_tr=res["x"], cause=res["cause"], n_clamped=res.get("n_clamped"),
                     n_at_separation=res.get("n_at_separation"), x_separation=res.get("x_separation"),
                     failure=res.get("failure", ""))
        else:
            o[f"x_tr_{key}"], o[f"cause_{key}"] = res["x"], res["cause"]
    return [out[id(r)] for r in rows]


def lower_jump(rows):
    """(cl_low, cl_high) of the measured lower-surface jump; None where the figure does not show that side."""
    firm = [r for r in rows if r["surface"] == "lower" and r["reading"] == "firm"]
    below = [r["cl"] for r in firm if r["x_first_turbulent"] <= JUMP_X]
    above = [r["cl"] for r in firm if r["x_last_laminar"] >= JUMP_X]
    return (max(below) if below else None, min(above) if above else None)


def predicted_jump(verify, section, reynolds, lo, hi, shape=SHAPE, pool=None):
    """Lowest lift at which the predicted lower-surface onset crosses JUMP_X going aft, to 0.001; None if none.

    The scan's onsets run in pool, when given; the bisection after it is serial."""
    def x_at(cl):
        return onset(verify, section.branches(section.alpha_for(cl))["lower"], reynolds, shape=shape)["x"]
    grid = np.arange(lo, hi+1e-9, .05)
    xs = list(pool.map(x_at, grid)) if pool else [x_at(cl) for cl in grid]
    for k in range(len(grid)-1):
        if xs[k] < JUMP_X <= xs[k+1]:       # False where either onset failed (NaN)
            a, b = grid[k], grid[k+1]
            for _ in range(12):
                m = (a+b)/2
                x = x_at(m)
                if not math.isfinite(x):
                    return None
                a, b = (m, b) if x < JUMP_X else (a, m)
            return (a+b)/2
    return None


def score(verify, section, rows, shape=SHAPE):
    """d, the scoring decision for each row, and the jump in cl at each Reynolds number."""
    jumps = {}
    numbers = sorted({r["reynolds"] for r in rows})
    scan = len(np.arange(JUMP_SEARCH[0], JUMP_SEARCH[1]+1e-9, .05))
    # Each Reynolds number's search in its own thread; their scans share one pool of onsets.
    with ThreadPoolExecutor(workers(scan*len(numbers), 8)) as pool, ThreadPoolExecutor(max(1, len(numbers))) as each:
        found = {reynolds: each.submit(predicted_jump, verify, section, reynolds, *JUMP_SEARCH, shape=shape, pool=pool)
                 for reynolds in numbers}
        found = {reynolds: future.result() for reynolds, future in found.items()}
    for reynolds in numbers:
        mine = [r for r in rows if r["reynolds"] == reynolds]
        lo, hi = lower_jump(mine)
        cl = found[reynolds]
        error = None
        if cl is not None and (lo is not None or hi is not None):
            error = (cl-hi if hi is not None and cl > hi else cl-lo if lo is not None and cl < lo else 0.)
        jumps[reynolds] = dict(cl_low=lo, cl_high=hi, predicted=cl, error=error)
    for r in rows:
        r["d"] = signed_distance(r["x_tr"], r["x_last_laminar"], r["x_first_turbulent"]) \
            if math.isfinite(r["x_tr"]) else math.nan
        j = jumps[r["reynolds"]]
        in_jump = (r["surface"] == "lower" and j["cl_low"] is not None and j["cl_high"] is not None
                   and j["cl_low"]-JUMP_MARGIN <= r["cl"] <= j["cl_high"]+JUMP_MARGIN)
        clamp = r["cause"] == "amplification" and r["n_clamped"] > CLAMP_DRIVEN
        r["clamp_driven"] = clamp
        r["scored"] = ("uncertain reading" if r["reading"] != "firm" else "failed run" if r["cause"] == "failed"
                       else "lower-surface jump" if in_jump else "clamp-driven" if clamp
                       else "yes" if r["cause"] == "amplification" else r["cause"])
    return jumps


def summary(rows, jumps, held_back, shape=SHAPE):
    """Record every check entry, then fail once if any limit was not met.

    Held-back amplification scores carry the approved limits. Limits listed in
    KNOWN_UNMET were not met by the one held-back run; they are recorded as such.
    A rerun with another shape is development quality: its only limit is that no run fails.
    """
    label = "held back" if held_back else "development"
    if shape != SHAPE:
        label = f"{label} brackets, rerun with {shape}"
    failures = []

    def record(name, value, keep=False, **limits):
        if shape != SHAPE and not keep:
            limits = {}
        known = held_back and shape == SHAPE and name in KNOWN_UNMET
        try:
            check(name, value, known_unmet=known, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known and limits:
            if value < limits.get("below", math.inf):
                failures.append(f"{name}: now met ({value:.6g}); take it out of KNOWN_UNMET")
            elif abs(value-KNOWN_UNMET[name]) > KNOWN_DRIFT:
                failures.append(f"{name}: {value:.6g} moved from the held-back run's {KNOWN_UNMET[name]:.6g}")

    for surface in ("upper", "lower"):
        mine = [r for r in rows if r["surface"] == surface]
        record(f"NLF(1)-0416 {label}, {surface}: brackets", len(mine))
        for cause in ("amplification", "laminar_separation", "trailing_edge", "failed"):
            count = sum(r["cause"] == cause for r in mine)
            if count:
                record(f"NLF(1)-0416 {label}, {surface}: onsets by {cause}", count)
        if shape != SHAPE:
            record(f"NLF(1)-0416 {label}, {surface}: runs that failed", sum(r["cause"] == "failed" for r in mine),
                   keep=True, below=.5)
        for reason in ("yes", "laminar_separation", "trailing_edge", "clamp-driven", "lower-surface jump",
                       "uncertain reading", "failed run"):
            count = sum(r["scored"] == reason for r in mine)
            if count:
                name = {"yes": "scored", "laminar_separation": "separation-triggered, scored as a zero-length bubble",
                        "trailing_edge": "laminar to the trailing edge"}.get(reason, f"set aside, {reason}")
                record(f"NLF(1)-0416 {label}, {surface}: {name}", count)
        clamped = sum(r["clamp_driven"] for r in mine)
        if clamped:
            record(f"NLF(1)-0416 {label}, {surface}: clamp-driven onsets", clamped)
        scored = [abs(r["d"]) for r in mine if r["scored"] == "yes"]
        if len(scored) >= MIN_SCORED:
            record(f"NLF(1)-0416 {label}, {surface}: median |d| over scored brackets", float(np.median(scored)),
                   **(dict(below=MEDIAN_LIMIT) if held_back else {}))
            record(f"NLF(1)-0416 {label}, {surface}: max |d| over scored brackets", max(scored),
                   **(dict(below=MAX_LIMIT) if held_back else {}))
        elif held_back:
            record(f"NLF(1)-0416 {label}, {surface}: scored brackets, fewer than {MIN_SCORED}: not judged",
                   len(scored))
        separated = [r["d"] for r in mine if r["scored"] == "laminar_separation"]
        if separated:
            record(f"NLF(1)-0416 {label}, {surface}: median d at laminar separation (zero-length bubble)",
                   float(np.median(separated)))
    for reynolds, j in jumps.items():
        record(f"NLF(1)-0416 {label}, R = {reynolds/1e6:.0f} million: lower-surface jump error in cl",
               math.nan if j["error"] is None else j["error"])
    if failures:
        raise AssertionError("; ".join(failures))


FIELDS = ("reynolds", "figure", "surface", "cl", "reading", "alpha", "x_last_laminar", "x_first_turbulent", "x_tr",
          "cause", "d", "scored", "clamp_driven", "n_clamped", "n_at_separation", "x_separation", "x_tr_n_low", "x_tr_n_high",
          "x_tr_falkner_skan_lambda", "x_tr_thwaites_fit", "cause_n_low", "cause_n_high",
          "cause_falkner_skan_lambda", "cause_thwaites_fit", "failure")


def write_csv(rows, path):
    def fmt(v):
        if isinstance(v, float):
            return "" if not math.isfinite(v) else f"{v:.6g}"
        return "" if v is None else str(v)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(FIELDS)
        for r in rows:
            w.writerow([fmt(r.get(k)) for k in FIELDS])


MARKERS = {"amplification": "o", "laminar_separation": "x", "trailing_edge": ">", "failed": "*"}


def plot(rows, jumps, path, shape=SHAPE):
    plt = plotting.pyplot()
    figures = sorted({r["figure"] for r in rows})
    fig, axes = plt.subplots(1, len(figures), figsize=(5.2*len(figures), 6.4), sharey=True, squeeze=False)
    for ax, figure in zip(axes[0], figures):
        mine = [r for r in rows if r["figure"] == figure]
        for r in mine:
            colour = plotting.BLUE if r["surface"] == "upper" else plotting.ORANGE
            style = "-" if r["reading"] == "firm" else ":"
            ax.plot([r["x_last_laminar"], r["x_first_turbulent"]], [r["cl"], r["cl"]], style, color=colour, lw=5,
                    alpha=.35, solid_capstyle="butt")
            band = [r.get("x_tr_n_low"), r.get("x_tr_n_high")]
            if all(v is not None and math.isfinite(v) for v in band):
                ax.plot(band, [r["cl"], r["cl"]], color=colour, lw=1)
            if math.isfinite(r["x_tr"]):
                filled = r["scored"] == "yes"
                ax.plot(r["x_tr"], r["cl"], MARKERS.get(r["cause"], "s"), color=colour, ms=6,
                        mfc=colour if filled else "white")
        j = jumps.get(mine[0]["reynolds"])
        if j and j["predicted"] is not None:
            ax.axhline(j["predicted"], color=plotting.ORANGE, lw=.8, ls="--")
        held = "development" if mine[0]["reynolds"] in DEVELOPMENT else "held back"
        if shape != SHAPE:
            held += f", rerun with {shape}"
        ax.set_title(f"R = {mine[0]['reynolds']/1e6:.0f} million ({held})")
        ax.set_xlim(0, 1)
        ax.set_xlabel("x/c")
        ax.grid(alpha=.3)
    axes[0][0].set_ylabel("cl")
    handles = [plt.Line2D([], [], color=plotting.BLUE, lw=5, alpha=.35, label="upper bracket (TP-1861)"),
               plt.Line2D([], [], color=plotting.ORANGE, lw=5, alpha=.35, label="lower bracket"),
               plt.Line2D([], [], color=plotting.MUTED, marker="o", ls="", label="N reached 9 (filled: scored)"),
               plt.Line2D([], [], color=plotting.MUTED, marker="x", ls="", label="laminar separation first"),
               plt.Line2D([], [], color=plotting.MUTED, lw=1, label="N_crit 7.2 to 11"),
               plt.Line2D([], [], color=plotting.ORANGE, lw=.8, ls="--", label="predicted lower jump")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, .1, 1, 1))
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify", type=Path)
    parser.add_argument("--held-back", action="store_true", help="run the held-back set (once, when frozen)")
    parser.add_argument("--shape", default=SHAPE, choices=SHAPES, help="amplification shape; another than the frozen one is a development rerun")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    section = Section()
    rows = predict(args.verify.resolve(), section, brackets(args.held_back), args.shape)
    jumps = score(args.verify.resolve(), section, rows, args.shape)
    for r in rows:
        print(f"R {r['reynolds']/1e6:.0f}M {r['surface']:5s} cl {r['cl']:+.3f} a {r['alpha']:+7.3f}  "
              f"[{r['x_last_laminar']:.3f}, {r['x_first_turbulent']:.3f}]  x_tr {r['x_tr']:.4f} {r['cause']:18s} "
              f"d {r['d']:+.4f}  {r['scored']}")
    for reynolds, j in jumps.items():
        print(f"R {reynolds/1e6:.0f}M lower jump: measured {j['cl_low']} to {j['cl_high']}, "
              f"predicted {j['predicted']}, error {j['error']}")
    if args.csv:
        write_csv(rows, args.csv)
    if args.plot:
        plot(rows, jumps, args.plot, args.shape)
    summary(rows, jumps, args.held_back, args.shape)


if __name__ == "__main__":
    main()
