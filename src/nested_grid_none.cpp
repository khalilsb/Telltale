#include "nested_grid.hpp"
#include <stdexcept>
namespace aero::detail {
std::unique_ptr<NestedGrid> make_nested_grid(const NestedLayout&) {
    throw std::invalid_argument("grid.refined_region needs a build with AMReX (-DTELLTALE_AMREX=ON)");
}
}
