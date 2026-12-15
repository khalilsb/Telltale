"""Analytic boundary-layer references used before a differential IBL exists."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray


FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class BlasiusState:
    reynolds_x: FloatArray
    momentum_thickness: FloatArray
    displacement_thickness: FloatArray
    shape_factor: FloatArray
    skin_friction_coefficient: FloatArray
    wall_shear: FloatArray


def blasius_flat_plate(
    x: ArrayLike,
    *,
    speed_edge: float,
    density_edge: float,
    dynamic_viscosity: float,
) -> BlasiusState:
    """Return standard zero-pressure-gradient laminar flat-plate quantities.

    Stations must be downstream of the mathematical leading-edge singularity.
    Coefficients use the local edge dynamic pressure.
    """

    distance = np.asarray(x, dtype=float)
    if np.any(distance <= 0.0):
        raise ValueError("Blasius stations must have x > 0")
    if speed_edge <= 0.0 or density_edge <= 0.0 or dynamic_viscosity <= 0.0:
        raise ValueError("edge speed, density, and dynamic viscosity must be positive")

    reynolds = density_edge * speed_edge * distance / dynamic_viscosity
    root_reynolds = np.sqrt(reynolds)
    momentum = 0.664 * distance / root_reynolds
    displacement = 1.7208 * distance / root_reynolds
    shape_factor = displacement / momentum
    skin_friction = 0.664 / root_reynolds
    wall_shear = 0.5 * density_edge * speed_edge**2 * skin_friction
    return BlasiusState(
        reynolds,
        momentum,
        displacement,
        shape_factor,
        skin_friction,
        wall_shear,
    )
