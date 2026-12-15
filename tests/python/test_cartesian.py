import numpy as np
import pytest

from aeroflow.cartesian import boundary_flux_2d, integrated_residual_2d


def test_uniform_flow_has_zero_cell_residual() -> None:
    x_flux = np.full((4, 7), 3.25)
    y_flux = np.full((5, 6), -0.4)
    residual = integrated_residual_2d(x_flux, y_flux, dx=0.2, dy=0.35)
    np.testing.assert_array_equal(residual, np.zeros((4, 6)))


def test_global_residual_is_boundary_flux_for_arbitrary_faces() -> None:
    rng = np.random.default_rng(9173)
    x_flux = rng.normal(size=(5, 8))
    y_flux = rng.normal(size=(6, 7))
    residual = integrated_residual_2d(x_flux, y_flux, dx=0.17, dy=0.29)
    assert np.sum(residual) == pytest.approx(
        boundary_flux_2d(x_flux, y_flux, dx=0.17, dy=0.29), abs=2.0e-15
    )


def test_face_shape_mismatch_is_rejected() -> None:
    with pytest.raises(ValueError, match="expected x flux shape"):
        integrated_residual_2d(np.zeros((2, 4)), np.zeros((2, 3)), dx=1.0, dy=1.0)
