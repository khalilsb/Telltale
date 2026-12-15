"""Draw the diagrams and closure plots used by docs/theory.

Curves come from the formulas in the chapters. Geometry and potentials come
from the exact Joukowski flow. No solver output is needed.
"""
import argparse
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import baseline
from aeroflow.potential import PerfectGasFlow
from focal_nose import Airfoil, smooth

plt = plotting.pyplot()
BLUE, ORANGE, TEAL, PURPLE, GOLD = plotting.SERIES
INK, MUTED, GRID = plotting.INK, plotting.MUTED, plotting.GRID


def arrow(ax, start, end, color=INK, text=None, offset=(0, 0), width=1.8, **kw):
    ax.annotate("", end, start, arrowprops=dict(arrowstyle="-|>", color=color, lw=width, shrinkA=0, shrinkB=0, **kw))
    if text:
        ax.text(*(np.add(start, end)/2+offset), text, color=color, ha="center", va="center")


def airfoil(alpha=None):
    case = baseline()
    if alpha is not None:
        case["freestream"]["angle_of_attack_deg"] = alpha
    return Airfoil(case)


def density():
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained")
    fig.suptitle("Isentropic potential flow, γ = 1.4")
    q = np.linspace(0, 1.9, 400)
    for mach, color in zip((.2, .4, .6, .8), plotting.SERIES):
        gas = PerfectGasFlow(1, 1/(1.4*mach**2), 1, 1/mach)
        velocity = np.column_stack((q, 0*q))
        rho, local = gas.density(velocity), q/np.sqrt(gas.sound_speed_squared(velocity))
        sub = local < 1
        a.plot(q, rho, color=color, label=f"M∞ = {mach}")
        b.plot(q[sub], (rho*q)[sub], color=color)
        b.plot(q[~sub], (rho*q)[~sub], ":", color=color)
        if (~sub).any():
            b.plot(q[~sub][0], (rho*q)[~sub][0], "o", color=color)
    a.plot(q, np.ones_like(q), color=MUTED, ls="--", label="Incompressible")
    a.set(title="Density", xlabel="Local speed / U∞", ylabel="ρ / ρ∞"); a.legend()
    b.set(title="Mass flux. Dots mark sonic speed", xlabel="Local speed / U∞", ylabel="ρq / ρ∞U∞")
    for ax in (a, b): ax.grid()
    return fig


def cut_cells():
    foil = airfoil()
    fig, (ax, cell) = plt.subplots(1, 2, figsize=(11, 4.9), layout="constrained", width_ratios=(1.25, 1))
    fig.suptitle("Cut cells: one equation per Cartesian cell, with the wall clipped out of its faces")
    h, v = .12, foil.vertices
    xs, ys = np.arange(-2.3, -.9, h), np.arange(-.54, .55, h)
    ax.fill(v.real, v.imag, color=GRID, zorder=1); ax.plot(v.real, v.imag, color=INK, zorder=3)
    fine = np.linspace(0, 1, 60)
    def openings(starts, step):
        for s in starts:
            p = s+step*fine
            inside = foil.inside(p)
            yield p, inside
    for starts, step in (((x+1j*y for x in xs for y in ys[:-1]), 1j*h), ((x+1j*y for x in xs[:-1] for y in ys), h)):
        for p, inside in openings(starts, step):
            q = np.where(inside, np.nan, p)
            partial = inside.any() and not inside.all()
            ax.plot(q.real, q.imag, color=ORANGE if partial else MUTED, lw=2.4 if partial else .6, zorder=2+partial)
    c = (xs[:-1, None]+h/2+1j*(ys[:-1]+h/2)).ravel()
    fluid = ~foil.inside(c)
    ax.plot(c[fluid].real, c[fluid].imag, ".", color=BLUE, ms=4, label="Cell center in fluid")
    ax.plot([], [], color=ORANGE, lw=2.4, label="Partly open face")
    ax.set(title="Nose region, coarse grid", aspect="equal", xlim=(-2.3, -1.), ylim=(-.5, .5), xlabel="x", ylabel="y")
    ax.legend(loc="lower right", framealpha=1)
    cell.set(aspect="equal", xlim=(-.75, 1.8), ylim=(-.75, 1.7), title="Mass balance of one cut cell"); cell.axis("off")
    cell.fill([0, 1, 1, .45, 0], [1, 1, .25, 0, 0], color="#e8f0f6")
    cell.fill([.45, 1, 1], [0, 0, .25], color=GRID)
    cell.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], color=MUTED, lw=.8)
    cell.plot([.25, 1.25], [-.091, .364], color=INK, lw=2.5)
    for p, q in (((0, 0), (0, 1)), ((0, 1), (1, 1)), ((1, .25), (1, 1)), ((0, 0), (.45, 0))):
        cell.plot(*zip(p, q), color=ORANGE, lw=3)
    arrow(cell, (0, .5), (-.4, .5), BLUE, "$F_W$", (-.32, 0)); arrow(cell, (1, .65), (1.4, .65), BLUE, "$F_E$", (.33, 0))
    arrow(cell, (.5, 1), (.5, 1.4), BLUE, "$F_N$", (.16, .12)); arrow(cell, (.22, 0), (.22, -.4), BLUE, "$F_S$", (-.14, -.12))
    arrow(cell, (.72, .12), (.58, .43), TEAL); cell.text(.52, .52, "$u_n$", color=TEAL, ha="center")
    cell.text(1.08, .9, "$a_E$ open\nlength", color=ORANGE, va="center", fontsize=9); cell.plot(.5, .7, "o", color=BLUE)
    cell.text(.45, .8, "$\\phi_P$", color=BLUE); cell.text(1.2, .22, "wall", color=INK)
    return fig


def circulation():
    foil = airfoil(5)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), layout="constrained")
    fig.suptitle("Lift: the Joukowski map, the potential jump and the Kutta condition (5°)")
    ax = axes[0]
    t = np.linspace(0, 2*np.pi, 400)
    zeta = foil.radius*np.exp(1j*t)-foil.offset
    ax.plot(zeta.real, zeta.imag, color=BLUE, label="Circle, ζ plane")
    ax.plot(foil.vertices.real, foil.vertices.imag, color=ORANGE, label="Airfoil, z = ζ + 1/ζ")
    ax.plot([-1, 1], [0, 0], "x", color=INK, label="Critical points ζ = ±1"); ax.plot(-foil.offset, 0, "+", color=BLUE)
    ax.set(title="Conformal map", aspect="equal", xlim=(-2.5, 2.5), ylim=(-1.9, 1.5)); ax.legend(fontsize=8, loc="lower center", ncol=2)
    ax = axes[1]
    X, Y = np.meshgrid(np.linspace(-3, 4, 351), np.linspace(-1.9, 1.5, 172))
    z = (X+1j*Y).ravel()
    phi = np.where(foil.inside(z), np.nan, foil.potential(z)).reshape(X.shape)
    upper, lower = Y > 0, Y < 0
    for part in (upper, lower):
        mask = part | (X < -2)
        ax.contour(X, Y, np.where(mask, phi, np.nan), levels=np.arange(-4, 6, .25), colors=BLUE, linewidths=.9, linestyles="-")
    ax.fill(foil.vertices.real, foil.vertices.imag, color=GRID, ec=INK)
    ax.plot([2, 4], [0, 0], color=ORANGE, lw=2.5, label="Cut: φ jumps by Γ")
    ax.set(title="Potential lines break across the cut", aspect="equal", xlim=(-3, 4), ylim=(-1.9, 1.5)); ax.legend(loc="lower right")
    ax = axes[2]
    s = np.geomspace(1e-3, .6, 200)
    for factor, color in ((.9, ORANGE), (1., BLUE), (1.1, TEAL)):
        w = foil.circle(2+s+0j); zp = w-foil.offset
        f = (np.exp(-1j*foil.alpha)-np.exp(1j*foil.alpha)*foil.radius**2/w**2+1j*factor*foil.circulation/(2*np.pi*w))/(1-1/zp**2)
        ax.plot(s, -f.imag*np.sqrt(s), color=color, label=f"Γ = {factor:g} Γ$_{{Kutta}}$")
    ax.set(title="√s · v just behind the trailing edge", xlabel="Distance behind the edge, s", ylabel="√s v / U∞"); ax.legend(); ax.grid()
    return fig


def wall_fit():
    foil = airfoil()
    h = 10/320
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), layout="constrained")
    fig.suptitle("Recovering wall speed from cell potentials")
    p = np.flatnonzero((foil.x > .2) & (foil.mid.imag > 0))[-1]
    mid, tangent = foil.mid[p], foil.tangent[p]
    i, j = np.meshgrid(np.arange(-6, 7), np.arange(-6, 7))
    c = (np.floor(mid.real/h)+.5+i+1j*(np.floor(mid.imag/h)+.5+j)).ravel()*h
    local = (c-mid)/h*np.conj(tangent)
    t, n, r = local.real, -local.imag, abs(local)
    use = (n > 0) & (r < 3.5) & ~foil.inside(c)
    weight = smooth(3.5-r)*smooth(2*n)/(1+r**2)
    ax, v = axes[0], foil.vertices
    ax.fill(((v-mid)/h).real, ((v-mid)/h).imag, color=GRID); ax.plot(((v-mid)/h).real, ((v-mid)/h).imag, color=INK)
    ax.plot(((c-mid)/h).real[~use], ((c-mid)/h).imag[~use], ".", color=GRID, ms=5, zorder=0)
    dots = ax.scatter(((c-mid)/h).real[use], ((c-mid)/h).imag[use], c=weight[use], s=45, cmap="viridis")
    ax.add_patch(plt.Circle((0, 0), 3.5, fill=False, ls="--", color=MUTED))
    arrow(ax, (0, 0), (-1.5*tangent.real, -1.5*tangent.imag), ORANGE); ax.text(1.75, .3, "−t", color=ORANGE, va="center")
    arrow(ax, (0, 0), tuple(1.5*np.array([(-1j*tangent).real, (-1j*tangent).imag])), TEAL); ax.text(-.5, 1.5, "n", color=TEAL)
    ax.set(title="Samples and weights near x/c = 0.2", aspect="equal", xlim=(-4.5, 4.5), ylim=(-2.5, 4.5), xlabel="(x − midpoint)/h", ylabel="(y − midpoint)/h")
    fig.colorbar(dots, ax=ax, label="Weight", shrink=.8)
    ax = axes[1]
    s = np.linspace(0, 3.6, 300)
    ax.plot(s, 1/(1+s**2), color=MUTED, ls="--", label="1/(1 + r²)")
    ax.plot(s, smooth(3.5-s)/(1+s**2), color=BLUE, label="with outer taper S(3.5 − r)")
    ax.plot(s, smooth(2*s), color=TEAL, label="wall taper S(2n)")
    ax.set(title="Weight factors", xlabel="r or n, in grid spacings", ylabel="Factor"); ax.legend(); ax.grid()
    ax = axes[2]
    kappa, line = .48, np.linspace(-3.5, 3.5, 200)
    for depth in (0, .7, 1.4, 2.1):
        w = depth+1j*line; zz = w+kappa/2*w**2
        ax.plot(zz.imag, zz.real, color=INK if not depth else BLUE, lw=2.2 if not depth else .9)
    for across in np.arange(-3, 3.1, 1):
        w = np.linspace(0, 2.1, 50)+1j*across; zz = w+kappa/2*w**2
        ax.plot(zz.imag, zz.real, color=BLUE, lw=.9)
    a = np.linspace(-np.pi/2, np.pi/2, 100)
    ax.plot(np.sin(a)/kappa, (np.cos(a)-1)/kappa, color=ORANGE, ls="--", label="Circle of curvature κ")
    ax.set(title="Parabolic map w + κh w²/2, κh = 0.48", xlabel="Along the wall / h", ylabel="Normal / h", aspect="equal", xlim=(-4, 4), ylim=(-3.2, 4)); ax.legend(fontsize=8)
    return fig


def closures():
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.4), layout="constrained")
    fig.suptitle("Boundary-layer closure relations")
    lam = np.linspace(-.09, .1, 300)
    H = np.where(lam < 0, 2.088+.0731/(lam+.14), 2.61-3.75*lam+5.24*lam**2)
    ax = axes[0, 0]
    ax.plot(lam, H, color=BLUE, label="H"); ax.plot(lam, 10*(.225+(H-1)*lam), color=TEAL, label="10 · Re$_θ$ C$_f$/2")
    ax.axvline(-.09, color=plotting.ALERT, ls="--", lw=1.3, label="Separation, λ = −0.09")
    ax.set(title="Laminar: Thwaites", xlabel="λ = (θ²/ν) dU/ds", xticks=(-.05, 0, .05, .1)); ax.legend()
    h1 = lambda h: 3.3+np.where(h <= 1.6, .8234*np.abs(h-1.1)**-1.287, 1.5501*np.abs(h-.6778)**-3.064)
    ax, h = axes[0, 1], np.linspace(1.2, 2.8, 400)
    ax.plot(h, h1(h), color=BLUE); ax.axhline(3.3, color=MUTED, ls=":", lw=1.2, label="Limit H₁ = 3.3")
    ax.set(title="Head: entrainment shape", xlabel="H", ylabel="H₁", ylim=(3, 12)); ax.legend()
    ax = axes[0, 2]
    for re, color in ((1e3, BLUE), (1e4, ORANGE)):
        lt = .246*10**(-.678*h)*re**-.268
        mf = .3*np.exp(-1.33*h)*np.log10(re)**(-1.74-.31*h)+.00011*(np.tanh(4-h/.875)-1)
        ax.plot(h, 1e3*lt, color=color, label=f"Ludwieg–Tillmann, Re$_θ$ = {re:,.0f}")
        ax.plot(h, 1e3*mf, "--", color=color, label=f"Energy model, Re$_θ$ = {re:,.0f}")
    ax.set(title="Turbulent skin friction", xlabel="H", ylabel="C$_f$ × 10³", ylim=(0, None)); ax.legend(fontsize=8)
    ax = axes[1, 0]
    for re, color in ((5e2, BLUE), (2e3, ORANGE), (1e4, TEAL)):
        limit, base = min(3+400/re, 4), 1.5+4/max(re, 200)
        g = np.linspace(1.02, limit, 300); r = (limit-g)/(limit-1)
        ax.plot(g, base+1.5*(2-base)*r*r/(g+.5), color=color, label=f"Re$_θ$ = {re:,.0f}")
    ax.set(title="Kinetic-energy shape, attached branch", xlabel="H", ylabel="H*"); ax.legend()
    ax, s = axes[1, 1], np.linspace(-1, 6, 400)
    ax.plot(s, np.where(s > 0, 1-np.exp(-.412*np.maximum(s, 0)**2), 0), color=BLUE)
    quarter, three = (np.sqrt(-np.log(1-g)/.412) for g in (.25, .75))
    ax.plot([quarter, three], [.25, .75], "o", color=ORANGE); arrow(ax, (quarter, .25), (three, .25), ORANGE, "L", (0, -.06))
    ax.set(title="Intermittency after the trip", xlabel="(s − trip) / L", ylabel="γ")
    ax, g = axes[1, 2], np.linspace(1.05, 3, 300)
    re, limit, base = 2e3, 3.2, 1.502
    r = (limit-g)/(limit-1); hs = base+1.5*(2-base)*r*r/(g+.5); k = (g-1)/g
    for wall, color in ((True, BLUE), (False, TEAL)):
        rc = np.maximum(k-18/(re*g), 0) if wall else k
        us = np.minimum(.98 if wall else .99995, .5*hs*(1-k/.75))
        ax.plot(g, 1e3*hs*k*rc**2/(2*6.7**2*.75*(1-us)), color=color, label="Wall layer" if wall else "Wake")
    ax.set(title="Equilibrium shear stress, Re$_θ$ = 2,000", xlabel="H", ylabel="Equilibrium c$_τ$ × 10³"); ax.legend()
    for ax in axes.flat: ax.grid()
    return fig


def displacement():
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.3), layout="constrained")
    fig.suptitle("Displacement as wall and wake mass flux")
    s = np.linspace(0, 10, 200)
    delta = .32*np.sqrt(s+.2)
    a.fill_between(s, -.6, 0, color=GRID); a.plot(s, 0*s, color=INK, lw=2.5)
    a.plot(s, delta, "--", color=ORANGE, label="Displacement thickness δ*(s)")
    edges = np.linspace(1, 9, 9)
    for left, right in zip(edges, edges[1:]):
        dm = .32*(np.sqrt(right+.2)-np.sqrt(left+.2))
        arrow(a, ((left+right)/2, 0), ((left+right)/2, 8*dm), TEAL)
    a.plot([], [], color=TEAL, label="Wall-normal speed $u_n$ (enlarged)")
    a.plot(edges, 0*edges, "|", color=INK, ms=12)
    for y in (1.7, 2.1): arrow(a, (.4, y), (3.2, y+.12), BLUE)
    a.text(1.7, 2.45, "outer flow", color=BLUE, ha="center")
    a.text(5, -.35, "$\\rho u_n\\,\\Delta s = m_{i+1} - m_i,\\quad m = \\rho U_e\\delta^*$", ha="center", va="center")
    a.set(title="Body: each panel carries the change in mass defect", xlim=(0, 10), ylim=(-.6, 2.8), yticks=[], xlabel="Surface distance s"); a.legend(loc="upper right")
    b.set(title="Wake: each source is split between two cell rows", xlim=(-.4, 6.2), ylim=(-1.9, 2.1)); b.axis("off")
    for x in range(6):
        for low, high, color in ((0, 1.3, "#eef4f9"), (-.8, 0, "#f6f0e8")):
            b.add_patch(plt.Rectangle((x, low), 1, high-low, fc=color, ec=MUTED, lw=.7))
        b.plot([x+.5, x+.5], [.65, -.4], ".", color=BLUE, ms=8)
    b.plot([-.3, 6], [0, 0], color=ORANGE, lw=3)
    for x in (1.5, 3.5):
        arrow(b, (x, 0), (x, .55), TEAL); arrow(b, (x, 0), (x, -.32), TEAL)
    b.annotate("", (4.75, .65), (4.75, 0), arrowprops=dict(arrowstyle="<->", color=INK)); b.text(4.85, .32, "$h_+$")
    b.annotate("", (4.75, 0), (4.75, -.4), arrowprops=dict(arrowstyle="<->", color=INK)); b.text(4.85, -.25, "$h_-$")
    b.text(3, 1.65, "share of upper row: $h_-/(h_+ + h_-)$", ha="center"); b.text(3, -1.2, "share of lower row: $h_+/(h_+ + h_-)$", ha="center")
    b.text(0, -1.65, "Orange: viscous wake on the grid line.  Blue dots: cell centers.", fontsize=8.5, color=MUTED)
    return fig


FIGURES = {f.__name__.replace("_", "-"): f for f in (density, cut_cells, circulation, wall_fit, closures, displacement)}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("names", nargs="*", help=", ".join(FIGURES))
    args = parser.parse_args()
    for name in args.names or FIGURES:
        plotting.save(FIGURES[name](), args.folder/f"{name}.png")
