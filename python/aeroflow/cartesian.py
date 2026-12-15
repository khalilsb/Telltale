"""Conservative Cartesian finite-volume identities.

The arrays contain *normal mass flux per unit face area* in the positive global
coordinate direction.  ``integrated_residual_2d`` converts them to the signed,
integrated outward flux for each cell.  Consequently each interior face is
shared algebraically and cancels exactly in a global sum.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


FloatArray = NDArray[np.float64]


def integrated_residual_2d(
    x_mass_flux: ArrayLike,
    y_mass_flux: ArrayLike,
    *,
    dx: float,
    dy: float,
) -> FloatArray:
    """Return integrated mass residuals for a uniform 2D Cartesian grid.

    ``x_mass_flux`` has shape ``(ny, nx + 1)`` and ``y_mass_flux`` has shape
    ``(ny + 1, nx)``.  The result has shape ``(ny, nx)``.  Flux is per unit
    span for the two-dimensional reference implementation.
    """

    if dx <= 0.0 or dy <= 0.0:
        raise ValueError("cell dimensions must be positive")
    flux_x = np.asarray(x_mass_flux, dtype=float)
    flux_y = np.asarray(y_mass_flux, dtype=float)
    if flux_x.ndim != 2 or flux_y.ndim != 2:
        raise ValueError("face flux arrays must be two-dimensional")
    ny, nx_plus_one = flux_x.shape
    if nx_plus_one < 2 or flux_y.shape != (ny + 1, nx_plus_one - 1):
        raise ValueError(
            "expected x flux shape (ny, nx+1) and y flux shape (ny+1, nx)"
        )
    return dy * (flux_x[:, 1:] - flux_x[:, :-1]) + dx * (
        flux_y[1:, :] - flux_y[:-1, :]
    )


def boundary_flux_2d(
    x_mass_flux: ArrayLike,
    y_mass_flux: ArrayLike,
    *,
    dx: float,
    dy: float,
) -> float:
    """Return the integrated outward flux through the rectangular boundary."""

    flux_x = np.asarray(x_mass_flux, dtype=float)
    flux_y = np.asarray(y_mass_flux, dtype=float)
    # Shape validation remains centralized in the residual routine.
    integrated_residual_2d(flux_x, flux_y, dx=dx, dy=dy)
    return float(
        dy * np.sum(flux_x[:, -1] - flux_x[:, 0])
        + dx * np.sum(flux_y[-1, :] - flux_y[0, :])
    )
