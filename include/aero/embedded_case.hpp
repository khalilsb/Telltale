#pragma once
#include <array>

namespace aero {
using Point = std::array<double, 2>;
struct EmbeddedCase {
    int nx, ny, max_iterations;
    Point lower, upper, center, origin;
    double speed, density, alpha, area, length, residual_tol, balance_tol;
    bool analytic_farfield;
};
}
