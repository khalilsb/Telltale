"""A propeller's slipstream at the wing, from profiles measured behind its disc (#81, chapter 14 of the guide).

The profiles are the total pressure rise and the tangential velocity against the radius, on each side of the axis, at a plane a
little behind the disc. They are taken to the wing with the actuator disc of uniform loading that has the same thrust:

- the thrust is the integral of the total pressure rise over the disc, each side as if it held all the way round, and the mean of
  the two sides;
- on the axis of that disc the speed is 1 + a (1 + x / sqrt(x^2 + R^2)) at x behind it, over the free stream's, and its slipstream's
  radius follows from continuity;
- the total pressure rise holds along each stream tube, and so does r v_t, the swirl's angular momentum;
- each point at the wing takes the speed the uniform disc would give it at that station, from its own total pressure rise.

The result is a tube for aero-wing's `slipstreams`, of the radius and the speed of the uniform disc at the wing, with a profile of
the speed and the upwash on each side. Inside the innermost measured point of each profile, and beyond the outermost, its value is
held (hub="held"), or the free stream is taken inside (hub="free"). The swirl's share of the total pressure is neglected.
"""
from dataclasses import dataclass
import math

import numpy as np

SIDES = ("inboard", "outboard")


@dataclass
class Slipstream:
    thrust_coefficient: float  # T / (rho V^2 D^2), from the total pressure rise
    induction: float           # a, of the uniformly loaded disc of the same thrust
    radius: float              # of the tube at the wing
    speed: float               # of the uniform disc on its axis at the wing, over the free stream's: the edge's condition
    tube: dict                 # one item of aero-wing's slipstreams


def ramp(x, radius):
    """1 + x / sqrt(x^2 + R^2): from 1 at the disc to 2 far behind; the speed added on the axis is a times this."""
    return 1+x/math.hypot(x, radius)


def contraction(a, x, radius):
    """Radius of the uniform disc's slipstream at x behind the disc, over the disc's."""
    return math.sqrt((1+a)/(1+a*ramp(x, radius)))


def _trapezoid(y, x):
    return float(np.sum(0.5*(y[1:]+y[:-1])*np.diff(x)))


def thrust(radius, x_measured, r_over_r, rise, q, iterations=200):
    """Thrust coefficient T / (rho V^2 D^2) and the induction a of the uniform disc of that thrust. `r_over_r` and `rise` (Pa) map
    each side to its points at the measured plane, r over the propeller's radius. The radii are taken to the disc by the uniform
    disc's contraction, which depends on a, so the two are found together."""
    a = 0.
    for _ in range(iterations):
        c = contraction(a, x_measured, radius)
        sides = []
        for side in SIDES:
            r = np.asarray(r_over_r[side])*radius/c
            sides.append(_trapezoid(np.asarray(rise[side])*2*math.pi*r, r))
        t = float(np.mean(sides))
        new = 0.5*(math.sqrt(1+t/(math.pi*radius**2*q))-1)
        if abs(new-a) <= 1e-15:
            break
        a = new
    return t/(8*q*radius**2), a


def slipstream(*, y, radius, x_measured, x_wing, q, density, pressure, swirl, up, ahead, behind, panels=None, hub="held"):
    """The tube at the wing. `pressure` and `swirl` map each side to (r over the propeller's radius, values) at the measured plane:
    the total pressure rise in Pa and the tangential velocity in m/s, positive in the sense of rotation. `up` is the side where the
    blades go up. `x_measured` and `x_wing` are the distances behind the disc of the measured plane and of the wing's quarter
    chord at the axis; `ahead` and `behind` place the tube's ends as aero-wing takes them."""
    if up not in SIDES or hub not in ("held", "free"):
        raise ValueError("up must be inboard or outboard, and hub held or free")
    speed_far = math.sqrt(2*q/density)
    tc, a = thrust(radius, x_measured, {s: pressure[s][0] for s in SIDES}, {s: pressure[s][1] for s in SIDES}, q)
    measured, wing = radius*contraction(a, x_measured, radius), radius*contraction(a, x_wing, radius)
    to_wing = wing/measured
    grow = 0.5*ramp(x_wing, radius)

    def points(side):
        """Radii at the wing, and the speed and the upwash there, as functions of those radii."""
        (rp, dpt), (rs, vt) = (np.asarray(v, float) for v in pressure[side]), (np.asarray(v, float) for v in swirl[side])
        rp, rs = rp*radius*to_wing, rs*radius*to_wing
        speed = 1+(np.sqrt(1+dpt/q)-1)*grow
        sign = 1. if side == up else -1.
        upwash = sign*vt/speed_far/to_wing   # r v_t held along the stream tube
        return (rp, speed, 1.), (rs, upwash, 0.)

    knots = set()
    curves = {}
    for side in SIDES:
        curves[side] = points(side)
        for r, _, _ in curves[side]:
            knots.update(r.tolist())
            if hub == "free":
                knots.update([0., r[0]*(1-1e-9)])
    r = np.array(sorted(knots))

    def value(curve):
        x, v, free = curve
        out = np.interp(r, x, v)
        if hub == "free":
            out = np.where(r < x[0], free, out)
        return out

    profile = {"r": r.tolist()}
    for side in SIDES:
        speed, upwash = (value(c) for c in curves[side])
        profile[side] = {"speed": speed.tolist(), "upwash": upwash.tolist()}
    tube = {"y": y, "radius": wing, "speed": 1+a*ramp(x_wing, radius), "ahead": ahead, "behind": behind, "profile": profile}
    if panels:
        tube["panels"] = panels
    return Slipstream(tc, a, wing, tube["speed"], tube)
