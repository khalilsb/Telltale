"""The slipstream of a propeller from measured profiles (aeroflow.propeller, #81)."""
import math

import numpy as np
import pytest

from aeroflow import propeller

R, Q, RHO = 0.118, 1500., 1.2


def uniform(rise, swirl=0., up="inboard", hub="held", x_wing=.26):
    # Out to the radius of momentum theory's slipstream at the measured plane, so the profile holds the whole of it.
    a = (math.sqrt(1+rise/Q)-1)/2
    r = np.linspace(0, propeller.contraction(a, .063, R), 41)
    sides = {s: (r, np.full_like(r, rise)) for s in propeller.SIDES}
    turn = {s: (r, np.full_like(r, swirl)) for s in propeller.SIDES}
    return propeller.slipstream(y=.3, radius=R, x_measured=.063, x_wing=x_wing, q=Q, density=RHO, pressure=sides, swirl=turn,
                                up=up, ahead=.2, behind=2.4, hub=hub)


def test_no_thrust_is_the_free_stream():
    s = uniform(0.)
    assert s.thrust_coefficient == 0 and s.induction == 0 and s.radius == R and s.speed == 1
    for side in propeller.SIDES:
        assert s.tube["profile"][side]["speed"] == [1.]*len(s.tube["profile"]["r"])
        assert s.tube["profile"][side]["upwash"] == [0.]*len(s.tube["profile"]["r"])


def test_uniform_loading_is_the_actuator_disc():
    rise = 1000.
    s = uniform(rise)
    # The thrust is the rise times the disc's area, and the far speed that of momentum theory.
    assert s.thrust_coefficient == pytest.approx(rise*math.pi*R**2/(8*Q*R**2), rel=1e-12)
    assert s.induction == pytest.approx((math.sqrt(1+rise/Q)-1)/2, rel=1e-12)
    # Every point's speed is the uniform disc's on its axis, the tube's speed.
    for side in propeller.SIDES:
        assert np.allclose(s.tube["profile"][side]["speed"], s.speed, rtol=0, atol=1e-14)
    # Far behind, the speed and the radius of momentum theory.
    far_away = uniform(rise, x_wing=1e6)
    assert far_away.speed == pytest.approx(1+2*far_away.induction, rel=1e-9)
    assert far_away.radius == pytest.approx(R*math.sqrt((1+far_away.induction)/(1+2*far_away.induction)), rel=1e-9)


def test_swirl_is_up_on_its_side_and_keeps_its_angular_momentum():
    s = uniform(1000., swirl=5., up="inboard")
    v = math.sqrt(2*Q/RHO)
    measured = R*propeller.contraction(s.induction, .063, R)
    profile = s.tube["profile"]
    assert np.allclose(profile["inboard"]["upwash"], 5/v*measured/s.radius)
    assert np.allclose(profile["outboard"]["upwash"], -5/v*measured/s.radius)
    flipped = uniform(1000., swirl=5., up="outboard")
    assert np.allclose(flipped.tube["profile"]["outboard"]["upwash"], profile["inboard"]["upwash"])


def test_the_hub_held_or_free():
    r = np.array([.45, .7, .95])
    sides = {s: (r, np.array([-50., 900., 300.])) for s in propeller.SIDES}
    turn = {s: (r, np.array([5., 6., 2.])) for s in propeller.SIDES}
    common = dict(y=.3, radius=R, x_measured=.063, x_wing=.26, q=Q, density=RHO, pressure=sides, swirl=turn, up="inboard",
                  ahead=.2, behind=2.4)
    held = propeller.slipstream(**common).tube["profile"]
    free = propeller.slipstream(**common, hub="free").tube["profile"]
    assert held["r"][0] > 0 and held["inboard"]["upwash"][0] > 0
    assert free["r"][0] == 0 and free["inboard"]["upwash"][0] == 0 and free["inboard"]["speed"][0] == 1
    inner = np.searchsorted(free["r"], held["r"][0])
    assert free["inboard"]["upwash"][inner] == held["inboard"]["upwash"][0]
    with pytest.raises(ValueError):
        propeller.slipstream(**{**common, "up": "left"})
