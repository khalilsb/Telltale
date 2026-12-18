"""A two-equation laminar march with exact Falkner–Skan closures (#45).

The momentum and kinetic-energy integral equations,

    d(theta²/nu)/ds = (Cf Re_theta)/U − 2 (H + 2) (theta²/nu) U'/U,
    theta dH*/ds    = 2 C_D − H* Cf/2 + H* (H − 1) theta U'/U,

closed by H, Cf Re_theta and 2 C_D Re_theta as functions of the energy shape factor
H* = theta*/theta, taken from exact Falkner–Skan profiles. This is the structure of
XFOIL's laminar layer, without its fits. Every Falkner–Skan flow is an exact solution,
so the march is exact on wedges by construction. It is not in the solver: on airfoils
the profiles leave the Falkner–Skan family, and shape_rules.py measures what that costs.

    python two_equation_reference.py      checks against three known flows
"""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import simpson, solve_bvp, solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _aeroflow  # noqa: F401,E402
from aeroflow.checks import check  # noqa: E402
from falkner_skan_table import TAU_MAX, profile  # noqa: E402

ROWS = 240


def energy(tau, state, limit=16.):
    """theta*_eta and the integral of f''² of a solved profile."""
    def equation(_, y, p):
        f, u, shear = y
        return np.vstack((u, shear, -f*shear-p[0]*(1-u*u)))

    def boundary(left, right, p):
        return np.array([left[0], left[1], left[2]-tau, right[1]-1])

    solution = solve_bvp(equation, boundary, *state[:2], p=state[2], tol=1e-10, max_nodes=200000)
    fine = np.linspace(0, limit, 20001)
    _, u, shear = solution.sol(fine)
    return simpson(u*(1-u*u), x=fine), simpson(shear*shear, x=fine)


_installed = None


def install_closures(data):
    """Use a table that closures() built in another process, here: it takes some seconds to build."""
    global _installed
    _installed = data


def closures():
    """Columns tau, beta, H, H*, Cf Re_theta, 2 C_D Re_theta, from separation to beta = 1.96."""
    return _installed if _installed is not None else _built()


def chain(step):
    """Closure rows from the one nearest Blasius outward, towards lower (step -1) or higher
    (step +1) wall shear, each profile started from the one before it.

    Both chains start from the same row, solved without a guess, and only the first keeps it.
    Every row starts from the same profile as when the table was built in one pass outward
    from Blasius, so the two chains can run at once and give the same table bit for bit."""
    taus = TAU_MAX*(np.arange(ROWS)/(ROWS-1))**2
    first = int(np.argmin(abs(taus-.4696)))
    rows, state = {}, None
    for k in range(first, -1 if step < 0 else ROWS, step):
        beta, theta, delta, state = profile(taus[k], state)
        if k == first and step > 0:
            continue
        theta_star, dissipation = energy(taus[k], state)
        rows[k] = (taus[k], beta, delta/theta, theta_star/theta, 2*taus[k]*theta, 2*theta*dissipation)
    return rows


def assemble(lower, upper):
    """The table from the two chains."""
    rows = {**lower, **upper}
    data = np.array([rows[k] for k in range(ROWS)])
    if not np.all(np.diff(data[:, 3]) > 0):
        raise RuntimeError("H* is not monotone in the wall shear")
    return data


def build(pool=None):
    """The closure table, its two chains in the pool when one is given."""
    if pool is None:
        return assemble(chain(-1), chain(1))
    halves = [pool.submit(chain, step) for step in (-1, 1)]
    return assemble(*(half.result() for half in halves))


@lru_cache(maxsize=1)
def _built():
    return build()


def at(hs, column):
    """A closure column at a given H*, linear between profiles, held beyond the ends."""
    data = closures()
    return np.interp(hs, data[:, 3], data[:, column])


def wedge(m):
    """H* of the Falkner–Skan wedge U ~ s^m."""
    data = closures()
    return float(np.interp(2*m/(1+m), data[:, 1], data[:, 3]))


def march(s, u, nu, samples=8):
    """On the piecewise-linear edge through (s, u): arrays s, theta, H, H* and the reason for the end,
    "end" or "separation" (H* reaches its value at zero wall shear)."""
    return with_viscosity(march_q(s, u, samples), nu)


def with_viscosity(marched, nu):
    """march's result from march_q's, which does not depend on the viscosity."""
    x, q, h, hs, reason = marched
    return x, np.sqrt(np.maximum(q, 0)*nu), h, hs, reason


def march_q(s, u, samples=8):
    """As march, with q = theta²/nu in place of theta."""
    s, u = np.asarray(s, float), np.asarray(u, float)
    slope = np.diff(u)/np.diff(s)
    separation = closures()[0, 3]

    def rhs(x, y, k):
        q, hs = y
        speed, g = u[k]+slope[k]*(x-s[k]), slope[k]
        hs = max(hs, separation)
        h, f, d = at(hs, 2), at(hs, 4), at(hs, 5)
        return [f/speed-2*(h+2)*q*g/speed, (d-hs*f/2)/(speed*q)+hs*(h-1)*g/speed]

    def separated(x, y, k):
        return y[1]-separation
    separated.terminal, separated.direction = True, -1
    # Similar start: a stagnation point is exact on the first, linear, segment; a leading
    # edge starts as Blasius a short way downstream.
    if u[0] == 0:
        hs = wedge(1.)
        q = at(hs, 4)/(2*slope[0]*(at(hs, 2)+2))
        x, k0 = s[1], 1
        out = [(0., q, hs), (x, q, hs)]
    else:
        hs = wedge(0.)
        x = 1e-6*s[1]
        q = at(hs, 4)*x/u[0]
        out, k0 = [(x, q, hs)], 0
    reason = "end"
    y = [q, hs]
    for k in range(k0, len(s)-1):
        a, b = max(s[k], x), s[k+1]
        sol = solve_ivp(rhs, (a, b), y, args=(k,), method="Radau", rtol=1e-9, atol=[1e-14, 1e-11],
                        events=separated, dense_output=True)
        for xs in np.linspace(a, sol.t[-1], samples+1)[1:]:
            out.append((xs, *sol.sol(xs)))
        if sol.status == 1:
            reason = "separation"
            break
        if not sol.success:
            raise RuntimeError(sol.message)
        y, x = sol.y[:, -1], b
    x, q, hs = np.array(out).T
    return x, q, at(hs, 2), hs, reason


def main():
    with ProcessPoolExecutor(2) as pool:
        install_closures(build(pool))
    nu = 1e-6
    s = np.r_[0, np.geomspace(1e-4, 1, 60)]
    x, theta, h, _, _ = march(s, np.ones_like(s), nu)
    check("Two-equation march, flat plate: H - 2.5911", h[-1]-2.5911, below=2e-4)
    check("Two-equation march, flat plate: theta sqrt(U/(nu s)) - 0.66411", theta[-1]/math.sqrt(nu*x[-1])-.66411, below=2e-4)
    x, theta, h, _, _ = march(s, s, nu)
    check("Two-equation march, stagnation flow: H - 2.2162", h[-1]-2.2162, below=2e-4)
    check("Two-equation march, stagnation flow: theta sqrt(a/nu) - 0.29234", theta[-1]/math.sqrt(nu)-.29234, below=1e-4)
    s = np.r_[0, np.linspace(1e-3, .2, 400)]
    x, _, _, _, reason = march(s, 1-s, nu)
    check("Two-equation march, Howarth's flow: separates, 1 = yes", reason == "separation", above=.5)
    check("Two-equation march, Howarth's flow: separation point - 0.1199", x[-1]-.1199, below=1e-3)


if __name__ == "__main__":
    main()
