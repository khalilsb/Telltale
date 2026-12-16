"""Wall interference by images, against closed-tunnel theory."""
import numpy as np
import pytest

from aeroflow.tunnel import Tunnel, small_wing_factor, upwash


def test_small_wing_in_a_square_tunnel():
    # 0.137, the classical value for a small wing in a closed square tunnel.
    assert small_wing_factor(Tunnel(1., 1., semispan=False)) == pytest.approx(.1368, abs=1e-4)


@pytest.mark.parametrize("ratio", [.5, .8, 1., 1.3])
def test_factor_is_the_same_for_a_tunnel_and_its_conjugate(ratio):
    # With r the tunnel's extent along the span over that along the lift, a closed tunnel
    # has the same factor at r and at 2/r.
    wide = small_wing_factor(Tunnel(ratio, 1., semispan=False))
    tall = small_wing_factor(Tunnel(2/ratio, 1., semispan=False))
    assert wide == pytest.approx(tall, rel=2e-4)


def test_semispan_wing_is_a_full_wing_in_a_tunnel_of_twice_the_height():
    edges = np.linspace(-.4, .4, 9)
    load = np.sqrt(1-((edges[1:]+edges[:-1])/.8)**2)
    points = [(.75, 0.), (.75, .3)]
    half = upwash(Tunnel(1., 1.5), edges, load, points)
    full = upwash(Tunnel(2., 1.5, semispan=False), edges, load, points)
    assert np.allclose(half, full, rtol=1e-14)
    assert np.all(half > 0)                         # closed walls raise the incidence


def test_image_sum_has_converged():
    edges = np.linspace(-.4, .4, 9)
    load = np.ones(8)
    points = [(.75, 0.), (.75, .4)]
    tunnel = Tunnel(1., 1.5)
    assert np.allclose(upwash(tunnel, edges, load, points),
                       upwash(tunnel, edges, load, points, span_images=400, lift_images=40), rtol=1e-4)
