from pathlib import Path

import numpy as np


def test_bounded_weighted_fit(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from joint_correction import box_fit

    # The unconstrained optimum is (2, 0). Fixing the first component at
    # its bound requires refitting the second on a nonuniform wall mesh.
    response = np.array([[1., 1.], [0., 1.]])
    residual = np.array([-2., 0.])
    coeff = box_fit(residual, response, np.array([3., 1.]))
    np.testing.assert_allclose(coeff, [1., 0.75])
    np.testing.assert_allclose(box_fit(np.zeros(2), response, np.ones(2)), [0., 0.])
