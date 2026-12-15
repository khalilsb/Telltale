#pragma once
#include "aero/embedded_case.hpp"
#include <vector>

namespace aero {
enum class WallFit { original, tapered, tapered_shared_nose, cubic_nose, constrained_cubic_nose, focal_nose };
struct Joukowski : EmbeddedCase {
    double scale, offset;
    int panels;
    double wake_angle;
    WallFit wall_fit{WallFit::focal_nose};
    std::vector<double> wall_normal_speed; // panel order, positive from body into fluid
    double viscous_wake_length{};
    std::vector<double> wake_normal_speed; // sum over both sides per uniform interval
    std::vector<double> wake_y; // optional endpoint heights relative to the cusp
};
struct AirfoilStation {
    Point position;
    double theta, ut, cp, exact_cp;
    Point panel_start;
};
struct WallFitCheck {
    double flat_cp, flat_exact_field_cp, exact_field_cp;
};
struct NoseSample {
    int cell;
    double t, n, weight, phi, exact_phi, row_fraction;
};
struct PanelWallFlux {
    int panel, cell_i, cell_j;
    double length, cv_mass_flux;
};
struct WakeDeposit {
    int interval, column, upper_row;
    double height, upper_weight, length, mass_flux;
};
struct WakeStation {
    double x, y, u, v, target_y;
};
struct FieldCell {
    double open_west, open_south; // fractions of the Cartesian face
    bool active, fluid_center, has_velocity;
    double potential, u, v, cp;
};
struct AirfoilField {
    std::vector<double> x_faces, y_faces;
    std::vector<FieldCell> cells; // x varies fastest
};
struct LiftingResult {
    bool converged{};
    int iterations{};
    double residual{}, imbalance{}, kutta_residual{}, circulation{}, exact_circulation{};
    double lift{}, drag{}, moment{}, cp_rms{};
    double contour_circulation{}, wake_jump_residual{};
    double wall_flux{}, farfield_flux{}, viscous_wake_flux{};
    std::vector<double> wake_edge_speed;
    std::vector<WakeStation> wake_stations;
    std::vector<WakeDeposit> wake_deposits;
    std::vector<PanelWallFlux> wall_pieces;
    std::vector<AirfoilStation> surface;
    std::vector<WallFitCheck> reconstruction;
    std::array<std::vector<NoseSample>,2> nose_samples; // upper, lower
    std::vector<std::vector<NoseSample>> leading_samples; // panel-indexed, diagnostic only
};
LiftingResult solve_joukowski(const Joukowski& c, bool check_reconstruction=false,
                              AirfoilField* field=nullptr);
}
