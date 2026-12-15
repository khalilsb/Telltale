"""Conservative boundary-layer to outer-flow wall-flux transfer."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray


FloatArray = NDArray[np.float64]


def displacement_mass_flow(
    density_edge: ArrayLike,
    speed_edge: ArrayLike,
    displacement_thickness: ArrayLike,
    *,
    streamtube_width: ArrayLike | float = 1.0,
) -> FloatArray:
    """Return ``b*rho_e*U_e*delta_star`` at boundary-layer stations."""

    density = np.asarray(density_edge, dtype=float)
    speed = np.asarray(speed_edge, dtype=float)
    thickness = np.asarray(displacement_thickness, dtype=float)
    width = np.asarray(streamtube_width, dtype=float)
    if np.any(density <= 0.0) or np.any(speed < 0.0) or np.any(thickness < 0.0):
        raise ValueError("edge density must be positive; speed and thickness nonnegative")
    if np.any(width <= 0.0):
        raise ValueError("streamtube width must be positive")
    return width * density * speed * thickness


@dataclass(frozen=True)
class WallFluxProfile:
    """Piecewise-constant conservative wall flux on station intervals.

    ``outer_normal_mass_flux`` uses the normal from the body into the fluid and
    equals ``(1/b) d(b*m)/ds`` for varying streamtube width.  The integrated
    ``control_volume_flux`` has the opposite sign because a fluid cell's wall
    normal points into the body.
    """

    interval_length: FloatArray
    outer_normal_mass_flux: FloatArray
    control_volume_integrated_flux: FloatArray

    @property
    def total_control_volume_flux(self) -> float:
        return float(np.sum(self.control_volume_integrated_flux))


def wall_flux_from_mass_defect(
    surface_distance: ArrayLike,
    width_times_mass_defect: ArrayLike,
    *,
    interval_width: ArrayLike | float = 1.0,
) -> WallFluxProfile:
    """Map station mass defect to interval wall flux without losing balance.

    Parameters
    ----------
    surface_distance:
        Strictly increasing station coordinates.
    width_times_mass_defect:
        ``b*rho_e*U_e*delta_star`` at the stations.
    interval_width:
        Streamtube width associated with each interval.  The default is the 2D
        unit-span case.  This function does not model general 3D crossflow.
    """

    distance = np.asarray(surface_distance, dtype=float)
    defect = np.asarray(width_times_mass_defect, dtype=float)
    if distance.ndim != 1 or defect.ndim != 1 or distance.shape != defect.shape:
        raise ValueError("distance and mass defect must be equal-length 1D arrays")
    if distance.size < 2:
        raise ValueError("at least two stations are required")
    interval_length = np.diff(distance)
    if np.any(interval_length <= 0.0):
        raise ValueError("surface distance must be strictly increasing")
    width = np.broadcast_to(np.asarray(interval_width, dtype=float), interval_length.shape)
    if np.any(width <= 0.0):
        raise ValueError("interval width must be positive")

    defect_change = np.diff(defect)
    outer_flux = defect_change / (interval_length * width)
    # Integrated flux uses interval area = ds*b and the fluid-CV wall normal.
    control_volume_flux = -outer_flux * interval_length * width
    return WallFluxProfile(interval_length, outer_flux, control_volume_flux)
