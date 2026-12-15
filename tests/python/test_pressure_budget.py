from pathlib import Path

import numpy as np


def test_pressure_projection_and_uniform_offset(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from pressure_budget import panel_forces

    # CCW unit square. Pressure on the bottom and left edges pushes up and right.
    vertices = np.array([0,1,1+1j,1j,0])
    cp = np.array([1.,0.,0.,2.])
    np.testing.assert_allclose(panel_forces(vertices,cp,0.,2.),[.5j,0.,0.,1.])
    np.testing.assert_allclose(sum(panel_forces(vertices,cp+4.,np.pi/2,2.)),.5-1j,atol=1.e-14)
