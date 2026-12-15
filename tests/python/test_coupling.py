import numpy as np
import pytest

from aeroflow.coupling import displacement_mass_flow, wall_flux_from_mass_defect


def test_displacement_mass_flow_includes_streamtube_width() -> None:
    defect = displacement_mass_flow(
        np.array([1.0, 0.9]),
        np.array([10.0, 12.0]),
        np.array([0.001, 0.002]),
        streamtube_width=np.array([2.0, 1.5]),
    )
    np.testing.assert_allclose(defect, np.array([0.02, 0.0324]))


def test_wall_flux_preserves_endpoint_defect_and_explicit_sign() -> None:
    distance = np.array([0.0, 0.1, 0.35, 1.0])
    defect = np.array([0.0, 0.01, 0.018, 0.024])
    profile = wall_flux_from_mass_defect(distance, defect)

    outer_integral = np.sum(profile.outer_normal_mass_flux * profile.interval_length)
    assert outer_integral == pytest.approx(defect[-1] - defect[0], abs=2.0e-17)
    assert profile.total_control_volume_flux == pytest.approx(
        -(defect[-1] - defect[0]), abs=2.0e-17
    )


def test_wall_flux_preserves_balance_for_varying_width() -> None:
    distance = np.array([0.0, 0.2, 0.7])
    width = np.array([2.0, 3.0])
    width_times_defect = np.array([0.01, 0.025, 0.04])
    profile = wall_flux_from_mass_defect(
        distance, width_times_defect, interval_width=width
    )
    outer_integral = np.sum(
        profile.outer_normal_mass_flux * profile.interval_length * width
    )
    assert outer_integral == pytest.approx(0.03)
