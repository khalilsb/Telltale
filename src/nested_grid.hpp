#pragma once
#include "aero/embedded_case.hpp"
#include <functional>
#include <memory>
#include <vector>

// The outer flow on a coarse box with one refined region around the body.
// The only implementation uses AMReX (src/nested_grid_amrex.cpp).
namespace aero::detail {
struct NestedLayout {
    Point lower,upper;          // whole box, relative to the body's origin
    std::array<int,2> cells;    // coarse cells
    std::array<int,2> lo,hi;    // refined region, first and one past the last coarse cell
    std::vector<Point> body;    // closed wall polygon, counterclockwise
};
struct NestedSolve {
    bool converged{};
    int iterations{};
    double residual{};  // largest volume flux left in a cell
    double outflow{};   // net volume flux into the box, as farfield_flux
    double mismatch{};  // largest imbalance of a coarse cell outside the region, fine fluxes summed
};
class NestedGrid {
public:
    using Function=std::function<double(double,double)>;
    virtual ~NestedGrid()=default;
    // Solve Laplace's equation with `boundary` on the box. The wall flux is
    // minus that of the flow with stream function `stream` (empty: none), so
    // the sum of both flows has a solid wall. Writes the refined cells, x fastest.
    virtual NestedSolve solve(const Function& boundary,const Function& stream,
                              double residual_tol,int max_iterations,std::vector<double>& refined)=0;
};
std::unique_ptr<NestedGrid> make_nested_grid(const NestedLayout& layout);
}
