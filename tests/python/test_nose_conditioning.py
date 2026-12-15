from pathlib import Path

import numpy as np
import pytest


@pytest.mark.parametrize("blend",[0.,.4,1.])
def test_constrained_fit_reproduces_slip_polynomial(monkeypatch,blend):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from nose_conditioning import replay_panel

    t,n = (a.ravel() for a in np.meshgrid([-2.,-.8,.2,.9,1.8],[.3,1.2,2.]))
    fraction = np.where(t==.2,.23,1.)
    weights = (1+blend*(fraction-1))/(1+t*t+n*n)
    phi = 3.+.65*t-.12*(t*t-n*n)
    if blend==1:
        phi += .07*t*(t*t-3*n*n)
    samples = np.column_stack((np.zeros_like(t),np.arange(len(t)),t,n,weights,phi,2*phi-4,fraction))
    speed,condition,gain = replay_panel(samples,blend,"combined")
    np.testing.assert_allclose(speed,[.65,1.3],rtol=0,atol=1.e-13)
    assert condition>=1 and gain>0


def test_constrained_fit_rejects_collinear_samples(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from nose_conditioning import operator

    with pytest.raises(AssertionError):
        operator(np.ones((8,4)),np.ones(8),range(4))
