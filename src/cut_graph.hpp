#pragma once
#include <vector>
namespace aero::detail {
struct Row { double diag{}, west{}, south{}, boundary{}, rhs{}; };
struct LinearBalance {
    int iterations{};
    bool converged{};
    double residual{}, imbalance{}, farfield_flux{}, wall_flux{};
};
LinearBalance solve_graph(std::vector<Row>& rows, int nx, std::vector<double>& phi,
    const std::vector<double>& bc_rhs, double density, double wall_flux,
    double residual_tol, double balance_tol, int max_iterations);
}
