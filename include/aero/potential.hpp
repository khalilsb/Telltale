#pragma once
#include <vector>

namespace aero {
// Normalized by freestream speed, density and a reference length.
// M_inf = 0 selects incompressible flow with finite reference speed.
struct Gas {
    double mach;
    double gamma = 1.4;
    double density(double u, double v) const;
};

struct Outcome {
    std::vector<double> potential;
    int sweeps;
    double residual_inf; // max |div(rho grad(phi)) - source|
    double mass_imbalance; // signed, integrated over interior dual cells
    bool converged;
};

// Unit square with n intervals per axis. Fields are row-major (n+1)^2.
// Boundary values in initial are Dirichlet data and remain fixed.
Outcome solve_square(int n, const Gas& gas, std::vector<double> initial,
                     const std::vector<double>& source, double tolerance = 1e-9,
                     int max_sweeps = 10000);
}
