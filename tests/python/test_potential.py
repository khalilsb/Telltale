import numpy as np
import pytest

from aeroflow.potential import PerfectGasFlow


@pytest.fixture
def flow() -> PerfectGasFlow:
    return PerfectGasFlow(
        density_inf=1.225,
        pressure_inf=101325.0,
        speed_inf=70.0,
        sound_speed_inf=340.0,
    )


def test_freestream_recovers_reference_state(flow: PerfectGasFlow) -> None:
    velocity = np.array([flow.speed_inf, 0.0])
    assert flow.density(velocity) == pytest.approx(flow.density_inf)
    assert flow.pressure(velocity) == pytest.approx(flow.pressure_inf)
    assert flow.pressure_coefficient(velocity) == pytest.approx(0.0, abs=1.0e-14)


def test_mass_flux_jacobian_matches_finite_difference(flow: PerfectGasFlow) -> None:
    velocity = np.array([82.0, 13.0])
    analytic = flow.mass_flux_jacobian(velocity)
    step = 1.0e-5
    finite_difference = np.column_stack(
        [
            (
                flow.mass_flux(velocity + step * np.eye(2)[column])
                - flow.mass_flux(velocity - step * np.eye(2)[column])
            )
            / (2.0 * step)
            for column in range(2)
        ]
    )
    np.testing.assert_allclose(analytic, finite_difference, rtol=2.0e-9, atol=2.0e-9)


def test_inadmissible_trial_state_is_rejected(flow: PerfectGasFlow) -> None:
    with pytest.raises(ValueError, match="sound speed squared"):
        flow.density(np.array([1000.0, 0.0]))
