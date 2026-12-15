"""Perfect-gas closure and flux derivatives for full-potential flow."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray


FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class PerfectGasFlow:
    """Uniform reference state for the isentropic full-potential closure.

    ``speed_inf`` and ``sound_speed_inf`` use the same units.  The methods
    accept an arbitrary final velocity dimension, so the same implementation
    covers 2D and 3D reference calculations.
    """

    density_inf: float
    pressure_inf: float
    speed_inf: float
    sound_speed_inf: float
    gamma: float = 1.4

    def __post_init__(self) -> None:
        for name in ("density_inf", "pressure_inf", "speed_inf", "sound_speed_inf"):
            if getattr(self, name) <= 0.0:
                raise ValueError(f"{name} must be positive")
        if self.gamma <= 1.0:
            raise ValueError("gamma must be greater than one")

    @property
    def mach_inf(self) -> float:
        return self.speed_inf / self.sound_speed_inf

    def sound_speed_squared(self, velocity: ArrayLike) -> FloatArray:
        velocity_array = np.asarray(velocity, dtype=float)
        speed_squared = np.sum(velocity_array * velocity_array, axis=-1)
        return self.sound_speed_inf**2 + 0.5 * (self.gamma - 1.0) * (
            self.speed_inf**2 - speed_squared
        )

    def log_density_ratio(self, velocity: ArrayLike) -> FloatArray:
        """Return ``log(rho/rho_inf)`` with good low-Mach cancellation behavior."""

        sound_squared = self.sound_speed_squared(velocity)
        if np.any(sound_squared <= 0.0):
            raise ValueError("inadmissible potential-flow state: sound speed squared <= 0")
        relative_change = (sound_squared - self.sound_speed_inf**2) / self.sound_speed_inf**2
        return np.log1p(relative_change) / (self.gamma - 1.0)

    def density(self, velocity: ArrayLike) -> FloatArray:
        return self.density_inf * np.exp(self.log_density_ratio(velocity))

    def pressure(self, velocity: ArrayLike) -> FloatArray:
        return self.pressure_inf * np.exp(self.gamma * self.log_density_ratio(velocity))

    def pressure_coefficient(self, velocity: ArrayLike) -> FloatArray:
        """Compute Cp using ``expm1`` to avoid cancellation at low Mach."""

        pressure_ratio_minus_one = np.expm1(self.gamma * self.log_density_ratio(velocity))
        dynamic_pressure = 0.5 * self.density_inf * self.speed_inf**2
        return self.pressure_inf * pressure_ratio_minus_one / dynamic_pressure

    def mass_flux(self, velocity: ArrayLike) -> FloatArray:
        velocity_array = np.asarray(velocity, dtype=float)
        return self.density(velocity_array)[..., np.newaxis] * velocity_array

    def mass_flux_jacobian(self, velocity: ArrayLike) -> FloatArray:
        """Return d(rho*u)/du = rho*(I - u*u.T/a^2)."""

        velocity_array = np.asarray(velocity, dtype=float)
        if velocity_array.ndim == 0:
            raise ValueError("velocity must have a final vector dimension")
        sound_squared = self.sound_speed_squared(velocity_array)
        if np.any(sound_squared <= 0.0):
            raise ValueError("inadmissible potential-flow state: sound speed squared <= 0")
        dimension = velocity_array.shape[-1]
        identity = np.eye(dimension)
        outer = velocity_array[..., :, np.newaxis] * velocity_array[..., np.newaxis, :]
        return self.density(velocity_array)[..., np.newaxis, np.newaxis] * (
            identity - outer / sound_squared[..., np.newaxis, np.newaxis]
        )
