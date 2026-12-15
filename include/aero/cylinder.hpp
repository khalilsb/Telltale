#pragma once
#include "aero/embedded_case.hpp"
#include <vector>

namespace aero {
struct Cylinder {
    int nx, ny, max_iterations;
    Point lower, upper, center, origin;
    double radius, speed, density, alpha, area, length, residual_tol, balance_tol;
    bool analytic_farfield;
};
struct SurfacePoint { double angle, tangential_speed, cp, reference_cp; };
struct CylinderResult {
    int iterations{};
    bool converged{};
    double residual{}, imbalance{}, farfield_flux{}, wall_flux{};
    double lift{}, drag{}, moment{}, cp_rms{}, velocity_rms{};
    std::vector<SurfacePoint> surface;
};
// Verification option: a constant body-to-fluid normal speed on the circle.
CylinderResult solve_cylinder(const Cylinder&, double injection_speed = 0);
}
