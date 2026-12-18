"""Compare NACA 0012 with an independent panel method at two incidences.

Both solvers get the same imported section. The panel method uses a vortex
sheet on the wall and no grid, so its errors are unrelated to those of the
cut cells. Its own convergence is checked on exact flows in the tests.
"""
import argparse
from concurrent.futures import Future, ThreadPoolExecutor
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import coordinates, plotting
from aeroflow.checks import check
from aeroflow.panel import Panels
from aeroflow.parallel import workers
from karman_trefftz import SHIFTS, solve

ANGLES = (4., 8.)


def arc(pts):
    """Distance along each side from the trailing edge, 0 to 1 on the upper side and 1 to 2 on the lower."""
    pts = np.vstack((pts, pts[:1]))
    step = np.hypot(*np.diff(pts, axis=0).T)
    s = np.r_[0, np.cumsum(step)]
    nose = int(np.argmin(np.hypot(*pts.T)))
    return np.where(np.arange(len(s)) <= nose, s/s[nose], 1+(s-s[nose])/(s[-1]-s[nose]))


class Reference:
    def __init__(self, foil, panels=2048):
        self.pts = foil.panels(panels)
        self.panels = Panels(self.pts)
        self.s = arc(self.pts)
        self.solved = {}

    def __call__(self, alpha):
        """Pressure and lift at alpha; each angle is solved once."""
        if alpha not in self.solved:
            gamma, circulation = self.panels.solve(alpha)
            self.solved[alpha] = 1-gamma**2, 2*circulation
        return self.solved[alpha]


RUNS = {}


def telltale(exe, root, foil, alpha, cells, placement):
    """One cut-cell run, solved once per process, or waited for if start() began it."""
    name = f"naca0012-{alpha:g}-{cells}-{placement}"
    if name not in RUNS:
        RUNS[name] = _telltale(exe, root, foil, alpha, cells, placement, name)
    run = RUNS[name]
    return run.result() if isinstance(run, Future) else run


def start(pool, exe, root, foil, alpha, cells, placement):
    """Begin a cut-cell run in pool."""
    name = f"naca0012-{alpha:g}-{cells}-{placement}"
    if name not in RUNS:
        RUNS[name] = pool.submit(_telltale, exe, root, foil, alpha, cells, placement, name)


def _telltale(exe, root, foil, alpha, cells, placement, name):
    case = coordinates.case(foil, name, alpha=alpha, cells=cells)
    case["grid"]["translation_fraction"] = SHIFTS[placement]
    result, diag, surface = solve(exe, root, name, case)
    pts = np.array(case["geometry"]["points"])
    s = arc(pts)
    mid = (s[:-1]+s[1:])/2
    return dict(lift=result["coefficients"]["lift"], drag=result["coefficients"]["drag_pressure"],
                s=mid, cp=np.array([float(r["cp"]) for r in surface]), x=(pts+np.roll(pts, -1, axis=0))[:, 0]/2)


def errors(run, ref, alpha):
    cp, lift = ref(alpha)
    exact = np.interp(run["s"], ref.s, cp)
    body = (run["x"] > .02) & (run["x"] < .95)
    return dict(lift=run["lift"]/lift-1, rms=float(np.sqrt(np.mean((run["cp"]-exact)[body]**2))),
                peak=run["cp"].min()/cp.min()-1, drag=run["drag"], exact=exact, reference_lift=lift)


def experiment(exe, root):
    foil = coordinates.load("naca0012")
    jobs = [(alpha, placement) for alpha in ANGLES for placement in ("centered", "shifted")]
    with ThreadPoolExecutor(workers(len(jobs))) as pool:
        # The cut-cell runs go on while the panel methods are built and solved here.
        for alpha, placement in jobs:
            start(pool, exe, root, foil, alpha, 320, placement)
        compare(exe, root, foil)


def compare(exe, root, foil):
    fine, finer = Reference(foil, 2048), Reference(foil, 4096)
    for alpha in ANGLES:
        (cp2, l2), (cp4, l4) = fine(alpha), finer(alpha)
        check(f"Panel method, NACA 0012, {alpha:g}°: lift change from 2048 to 4096 panels, relative", l2/l4-1, below=1e-4)
        check(f"Panel method, NACA 0012, {alpha:g}°: lift coefficient", l4)
        for placement in ("centered", "shifted"):
            e = errors(telltale(exe, root, foil, alpha, 320, placement), finer, alpha)
            name = f"NACA 0012, {alpha:g}°, 320², {placement}, against the panel method"
            check(f"{name}: lift, relative", e["lift"], below=2e-3)
            check(f"{name}: Cp RMS from 2% to 95% chord", e["rms"], below=3e-3)
            # The suction peak sits within a nose radius of the leading edge,
            # two cells at 320², and converges at about first order.
            check(f"{name}: lowest Cp, relative", e["peak"], below=.01 if alpha < 6 else .035)
            check(f"{name}: pressure drag, exact 0", e["drag"], below=2e-3)


def plot(exe, root, path):
    plt = plotting.pyplot()
    foil = coordinates.load("naca0012")
    ref = Reference(foil, 4096)
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.3), layout="constrained")
    fig.suptitle("NACA 0012: cut cells against an independent panel method (4096 panels)")
    ax = axes[0]
    for alpha, color in zip(ANGLES, (plotting.BLUE, plotting.ORANGE)):
        run = telltale(exe, root, foil, alpha, 320, "shifted")
        cp, lift = ref(alpha)
        x = np.r_[ref.pts[:, 0], 1.]
        ax.plot(x, cp, color=plotting.INK, lw=1, ls="--", label="Panel method" if alpha == ANGLES[0] else None)
        ax.plot(run["x"], run["cp"], color=color, lw=1.8, label=f"Cut cells, {alpha:g}°")
    ax.invert_yaxis()
    ax.set(xlabel="x/c", ylabel="Pressure coefficient", title="Surface pressure, 320², shifted grid")
    ax.legend(frameon=False)
    ax.grid()
    ax = axes[1]
    for alpha, color in zip(ANGLES, (plotting.BLUE, plotting.ORANGE)):
        run = telltale(exe, root, foil, alpha, 320, "shifted-2")
        print(f"{alpha:g}°: lift {run['lift']:.5f}, panel method {ref(alpha)[1]:.5f}")
        e = errors(run, ref, alpha)
        upper = run["s"] < 1
        ax.plot(run["x"][upper], (run["cp"]-e["exact"])[upper], color=color, label=f"{alpha:g}°, upper")
        ax.plot(run["x"][~upper], (run["cp"]-e["exact"])[~upper], color=color, ls=":", label=f"{alpha:g}°, lower")
    ax.set(xscale="log", xlim=(1e-4, 1), ylim=(-.15, .15), xlabel="x/c (log scale)",
           ylabel="Cut cells minus panel method", title="Pressure difference, 320², another position")
    ax.legend(frameon=False, ncol=2, fontsize=8)
    ax.grid()
    ax = axes[2]
    grids = (160, 240, 320, 480, 640)
    for alpha, color in zip(ANGLES, (plotting.BLUE, plotting.ORANGE)):
        for placement, marker, style in (("centered", "o", "-"), ("shifted", "s", "--")):
            found = [errors(telltale(exe, root, foil, alpha, n, placement), ref, alpha) for n in grids]
            ax.loglog(grids, [abs(e["peak"]) for e in found], marker=marker, ls=style, color=color,
                      label=f"Lowest Cp, {alpha:g}°, {placement}")
            ax.loglog(grids, [e["rms"] for e in found], marker=marker, ls=style, color=color, alpha=.45,
                      label=f"Cp RMS, {alpha:g}°, {placement}")
    ax.loglog(grids, [.04*160/n for n in grids], color=plotting.MUTED, lw=1, ls=":", label="First order")
    ax.loglog(grids, [.006*(160/n)**2 for n in grids], color=plotting.MUTED, lw=1, ls="-.", label="Second order")
    ax.set_xticks(grids, [str(n) for n in grids])
    ax.minorticks_off()
    ax.set(xlabel="Cells per side", ylabel="Difference, relative for the peak", title="Pressure under refinement")
    ax.legend(frameon=False, fontsize=7.5, loc="center left", bbox_to_anchor=(1.02, .5))
    ax.grid(True, which="both")
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        (plot if args.plot else experiment)(args.executable.resolve(), Path(tmp), *([args.plot] if args.plot else []))
