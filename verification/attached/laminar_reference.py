"""Prandtl's laminar boundary-layer equations by finite differences, for a given edge speed.

A reference for what Thwaites' method and its shape rules approximate. With
eta = y sqrt(U/(nu s)) and f' = u/U, the layer obeys

    f''' + (m+1)/2 f f'' + m (1 - f'^2) = s (f' df'/ds - f'' df/ds),    m = (s/U) dU/ds.

Each station is solved by Newton's method for f and f' together: central differences in
eta, and second-order backward differences in ln s. The march ends where the wall shear
reaches zero. Just ahead of that point the equations become singular, so it often ends there
because Newton's method finds no solution. It says which of the two happened.

    python laminar_reference.py      checks against three known flows
"""
import math

import numpy as np
from scipy.linalg import solve_banded

import _aeroflow  # noqa: F401
from aeroflow.checks import check


def march(s, speed, *, points=480, stretch=1.01, eta_max=10., closures=False):
    """Arrays s, theta/sqrt(nu), H and f''(0) from the second station on, and why they end:
    "end" of the stations, "zero shear" at the wall or "no solution" at the next station.
    With closures, also the energy shape factor H* = theta*/theta, Cf Re_theta and
    2 C_D Re_theta, which a two-equation method would have to model, before the reason.

    s[0] = 0 is the start. With speed[0] = 0 it is a stagnation point, otherwise a leading edge."""
    s, speed = np.asarray(s, float), np.asarray(speed, float)
    h = stretch**np.arange(points)
    eta = np.r_[0, np.cumsum(h)]*eta_max/h.sum()
    h = np.diff(eta)
    n = len(eta)
    before, after = h[:-1], h[1:]
    inner, upper = np.arange(1, n-1), np.arange(1, n)
    # Three-point first and second derivatives on the stretched grid.
    first = (-after/(before*(before+after)), (after-before)/(before*after), before/(after*(before+after)))
    second = (2/(before*(before+after)), -2/(before*after), 2/(after*(before+after)))
    gradient = np.gradient(np.log(speed[1:]), np.log(s[1:]))
    u = 1-np.exp(-1.2*eta)
    f = np.r_[0, np.cumsum(.5*h*(u[1:]+u[:-1]))]
    history, out, reason = [], [], "end"
    for i in range(1, len(s)):
        if i == 1:              # similar flow at the start
            m, c0, old_f, old_u = (1. if speed[0] == 0 else 0.), 0., 0*f, 0*u
        else:
            m = gradient[i-1]
            a = math.log(s[i]/s[i-1])
            if i == 2:
                k1, k2 = 1/a, 0.
            else:
                b = math.log(s[i]/s[i-2])
                k1, k2 = b/(a*(b-a)), -a/(b*(b-a))
            c0 = k1+k2
            last, older = history[-1], history[-2] if i > 2 else history[-1]
            old_f, old_u = k1*last[0]+k2*older[0], k1*last[1]+k2*older[1]
        for _ in range(30):
            # Unknowns in the order f0, u0, f1, u1, ...: three bands on each side.
            residual, bands = np.zeros(2*n), np.zeros((7, 2*n))

            def put(row, column, value):
                np.add.at(bands, (3+row-column, column), value)
            residual[0], residual[1], residual[-1] = f[0], u[0], u[-1]-1
            for k in (0, 1, 2*n-1):
                put(k, k, 1.)
            d1 = first[0]*u[:-2]+first[1]*u[1:-1]+first[2]*u[2:]
            d2 = second[0]*u[:-2]+second[1]*u[1:-1]+second[2]*u[2:]
            uj = u[1:-1]
            change = c0*uj-old_u[1:-1]
            factor = (m+1)/2*f[1:-1]+c0*f[1:-1]-old_f[1:-1]
            row = 2*inner+1
            residual[row] = d2+factor*d1+m*(1-uj**2)-uj*change
            put(row, row-2, second[0]+factor*first[0])
            put(row, row, second[1]+factor*first[1]-2*m*uj-change-uj*c0)
            put(row, row+2, second[2]+factor*first[2])
            put(row, row-1, ((m+1)/2+c0)*d1)
            row = 2*upper                 # f is the integral of u
            residual[row] = np.diff(f)-.5*h*(u[1:]+u[:-1])
            put(row, row, 1.)
            put(row, row-2, -1.)
            put(row, row+1, -.5*h)
            put(row, row-1, -.5*h)
            step = solve_banded((3, 3), bands, -residual)
            f, u = f+step[::2], u+step[1::2]
            if not np.isfinite(step).all() or abs(step).max() < 1e-10:
                break
        if not (np.isfinite(step).all() and abs(step).max() < 1e-10):
            reason = "no solution"
            break
        history = [*history[-1:], (f.copy(), u.copy())]
        total = lambda q: float(np.sum(.5*h*(q[1:]+q[:-1])))
        displacement, momentum = total(1-u), total(u*(1-u))
        # One-sided second-order wall slope; u(0) = 0.
        shear = (h[0]+h[1])/(h[0]*h[1])*u[1]-h[0]/(h[1]*(h[0]+h[1]))*u[2]
        row = (s[i], momentum*math.sqrt(s[i]/speed[i]), displacement/momentum, shear)
        if closures:
            slope = np.r_[shear, (u[2:]-u[:-2])/(h[1:]+h[:-1]), (u[-1]-u[-2])/h[-1]]
            row += (total(u*(1-u*u))/momentum, 2*shear*momentum, 2*momentum*total(slope*slope))
        out.append(row)
        if shear <= 0:
            reason = "zero shear"
            break
    return *np.array(out).T, reason


def main():
    s = np.r_[0, np.geomspace(1e-4, .2, 200)]
    _, theta, shape, shear, _ = march(s, s)
    check("Finite-difference laminar layer, stagnation flow: H - 2.2162", shape[-1]-2.2162, below=1e-3)
    check("Finite-difference laminar layer, stagnation flow: theta sqrt(a/nu) - 0.29234", theta[-1]-.29234, below=1e-4)
    check("Finite-difference laminar layer, stagnation flow: f''(0) - 1.23259", shear[-1]-1.23259, below=1e-3)
    _, theta, shape, shear, _ = march(s, np.ones_like(s))
    check("Finite-difference laminar layer, flat plate: H - 2.5911", shape[-1]-2.5911, below=1e-3)
    check("Finite-difference laminar layer, flat plate: theta sqrt(U/(nu s)) - 0.66411", theta[-1]/math.sqrt(s[-1])-.66411, below=2e-4)
    for n in (200, 400, 800):
        s = np.r_[0, np.geomspace(1e-5, 1e-3, 30)[:-1], np.linspace(1e-3, .1235, n)]
        found, _, _, shear, _ = march(s, 1-s)
        end = np.interp(0, -shear[-2:], found[-2:]) if shear[-1] <= 0 else found[-1]
        check(f"Finite-difference laminar layer, Howarth's flow, {n} stations: last station - 0.1199", end-.1199,
              **({"below": 1e-3} if n == 800 else {}))


if __name__ == "__main__":
    main()
