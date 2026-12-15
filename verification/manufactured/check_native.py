"""Recompute the C++ Mach 0.4 residual with the Python reference kernels."""

import subprocess
import sys
from pathlib import Path

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import checks
from aeroflow.cartesian import integrated_residual_2d
from aeroflow.potential import PerfectGasFlow


def check(executable: str) -> None:
    output = subprocess.check_output([str(Path(executable).resolve()), "--reference-field"], text=True)
    n = 32
    field = np.asarray(output.splitlines(), dtype=float).reshape(n + 1, n + 1)
    gas = PerfectGasFlow(1, 2.5**2 / 1.4, 1, 2.5)
    dy, dx = np.gradient(field, 1 / n)
    ux = n * np.diff(field[1:-1], axis=1)
    vx = 0.5 * (dy[1:-1, 1:] + dy[1:-1, :-1])
    uy = 0.5 * (dx[1:, 1:-1] + dx[:-1, 1:-1])
    vy = n * np.diff(field[:, 1:-1], axis=0)
    fx = gas.mass_flux(np.stack([ux, vx], axis=-1))[..., 0]
    fy = gas.mass_flux(np.stack([uy, vy], axis=-1))[..., 1]
    divergence = n**2 * integrated_residual_2d(fx, fy, dx=1/n, dy=1/n)

    x, y = np.meshgrid(np.arange(1, n) * np.pi / n, np.arange(1, n) * np.pi / n)
    a = 0.06
    velocity = np.stack([1 + a*np.pi*np.cos(x)*np.sin(y), a*np.pi*np.sin(x)*np.cos(y)], axis=-1)
    jac = gas.mass_flux_jacobian(velocity)
    diagonal = -a*np.pi**2*np.sin(x)*np.sin(y)
    cross = a*np.pi**2*np.cos(x)*np.cos(y)
    source = diagonal * (jac[..., 0, 0] + jac[..., 1, 1]) + 2*cross*jac[..., 0, 1]
    checks.check("Mach 0.4: native residual from the Python kernels", np.max(np.abs(divergence-source)), below=1.01e-9)
    print(f"Python reference residual (max) {np.max(np.abs(divergence-source)):.4e}")


if __name__ == "__main__":
    check(sys.argv[1])
