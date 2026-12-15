"""The panel method reproduces exact flows, so it can serve as a reference."""
import math
from pathlib import Path
import sys

import numpy as np
import pytest

from aeroflow.panel import Panels

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"verification/airfoil"))
from karman_trefftz import Section  # noqa: E402


def solve(section, panels, alpha):
    pts, _ = section.points(panels)
    t = np.r_[np.linspace(0, section.nose, panels//2+1), np.linspace(section.nose, 2*math.pi, panels//2+1)[1:-1]]
    gamma, circulation = Panels(pts).solve(alpha)
    z = (section.z(t)+2)/4
    body = (z.real > .02) & (z.real < .95)
    error = (1-gamma[:-1]**2)[body]-section.cp(t[body], math.radians(alpha))  # exact Cp is 0/0 at the edge
    return circulation/section.circulation(math.radians(alpha))-1, float(np.sqrt(np.mean(error**2)))


@pytest.mark.parametrize("camber", [0., .05])
def test_exact_flow_with_a_finite_trailing_edge_angle(camber):
    section = Section(16., camber=camber)
    coarse, fine = solve(section, 256, 5.), solve(section, 512, 5.)
    assert abs(fine[0]) < 1e-4 and fine[1] < 1e-4
    assert coarse[1]/fine[1] == pytest.approx(4, rel=.1)  # second order in pressure


def test_cusped_trailing_edge():
    gamma, rms = solve(Section(0.), 512, 5.)
    assert abs(gamma) < 2e-3 and rms < 2e-3


def test_symmetric_section_has_no_lift_at_zero_incidence():
    pts, _ = Section(16.).points(128)
    gamma, circulation = Panels(pts).solve(0.)
    assert abs(circulation) < 1e-10
    assert gamma[1:64] == pytest.approx(-gamma[-2:-65:-1], abs=1e-10)  # node k mirrors node n-k


def test_result_does_not_depend_on_position_or_size():
    pts = np.array(Section(16., camber=.05).points(128)[0])
    a = Panels(pts).solve(3.)
    b = Panels(pts*2.5+(7, 0)).solve(3.)
    assert b[0] == pytest.approx(a[0], abs=1e-9) and b[1] == pytest.approx(2.5*a[1], rel=1e-9)
