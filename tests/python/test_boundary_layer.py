import numpy as np
import pytest

from aeroflow.boundary_layer import blasius_flat_plate


def test_blasius_reference_at_reynolds_one_million() -> None:
    state = blasius_flat_plate(
        np.array([1.0]),
        speed_edge=10.0,
        density_edge=1.0,
        dynamic_viscosity=1.0e-5,
    )
    assert state.reynolds_x[0] == pytest.approx(1.0e6)
    assert state.momentum_thickness[0] == pytest.approx(0.000664)
    assert state.displacement_thickness[0] == pytest.approx(0.0017208)
    assert state.shape_factor[0] == pytest.approx(1.7208 / 0.664)
    assert state.skin_friction_coefficient[0] == pytest.approx(0.000664)


def test_blasius_rejects_leading_edge_singularity() -> None:
    with pytest.raises(ValueError, match="x > 0"):
        blasius_flat_plate(
            np.array([0.0]),
            speed_edge=1.0,
            density_edge=1.0,
            dynamic_viscosity=1.0e-5,
        )
