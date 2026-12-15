#pragma once
#include <span>
#include <vector>

namespace aero {
// Apply (I - width^2 d^2/ds^2)^-1 to a panel-normal speed increment on one
// patch with zero diffusive flux at each end. Preserves its length integral.
std::vector<double> smooth_wall_increment(std::span<const double> lengths,
    std::span<const double> increment, double width);

// One 2D unit-span patch, ordered in physical arc length from upstream to
// downstream. Both grids cover the same interval, including its endpoints.
// The histories are consecutive raw BL estimates of rho_e U_e delta_star on
// the same station grid. Output is integrated outward flux of the fluid CV.
std::vector<double> displacement_wall_flux(
    std::span<const double> stations, std::span<const double> previous_defect,
    std::span<const double> current_defect, std::span<const double> face_edges,
    double current_weight);

// Continue a sampled attached defect to a prescribed downstream plateau.
// The cubic matches the last attached secant at stations.back() and reaches
// plateau_defect with zero slope at plateau_start. Faces may cross either join.
std::vector<double> continued_displacement_wall_flux(
    std::span<const double> stations, std::span<const double> defect,
    std::span<const double> face_edges, double plateau_start, double plateau_defect);
}
