#pragma once
#include "aero/embedded_case.hpp"
#include <optional>
#include <vector>

namespace aero {
// `trailing_edge_bisector` solves with the section turned about its trailing edge
// until the bisector of the two walls there is horizontal, and turns the results back.
enum class AirfoilFrame { chord, trailing_edge_bisector };
enum class WallFit { original, tapered, tapered_shared_nose, cubic_nose, constrained_cubic_nose, focal_nose, focal_edges };
struct RefinedRegion { Point lower, upper; }; // same axes as the box
struct Airfoil : EmbeddedCase {
    double scale, offset; // symmetric Joukowski map, unused when `points` is given
    int panels;
    double wake_angle;
    WallFit wall_fit{WallFit::focal_nose};
    // Fits whose wall speeds are also wanted, from the same solve. The fit changes only how the
    // wall speed is read from the solved potential, so one solve serves several.
    std::vector<WallFit> extra_wall_fits;
    std::vector<double> wall_normal_speed; // panel order, positive from body into fluid
    double viscous_wake_length{};
    std::vector<double> wake_normal_speed; // sum over both sides per uniform interval
    std::vector<double> wake_y; // optional endpoint heights relative to the cusp
    // Optional wall vertices relative to `center`, from the trailing edge over
    // the upper side to the nose and back below. The trailing edge is not
    // repeated. Only it and the nose lie on y=0. No exact reference exists.
    std::vector<Point> points;
    // Index of the nose in `points`. When given, the sides are the points before and
    // after it, and neither side has to keep to one side of y=0. Only the trailing
    // edge must lie on y=0, with the wake cut leaving it along +x.
    int nose_index{-1};
    AirfoilFrame frame{AirfoilFrame::chord};
    bool free_air{}; // fit the far-field multipoles to the solution
    // Halve the cells in this region. It must hold the whole body. Needs AMReX.
    std::optional<RefinedRegion> refined;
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
// The grid of the solve and its cells. A section solved turned about its trailing edge keeps
// them in the turned frame, with the body: a point z there is pivot + (z - pivot) e^{-i angle}
// in the frame of the case, and a velocity w is w e^{-i angle}.
struct AirfoilField {
    std::vector<double> x_faces, y_faces;
    std::vector<FieldCell> cells; // x varies fastest
    std::vector<Point> body; // wall vertices in the frame of the grid
    double frame_angle{}; // radians, counterclockwise; zero in the chord frame
    Point frame_pivot{};
};
struct LiftingResult {
    bool converged{};
    int iterations{};
    double residual{}, imbalance{}, kutta_residual{}, circulation{}, exact_circulation{};
    double lift{}, drag{}, moment{}, cp_rms{};
    double contour_circulation{}, wake_jump_residual{};
    double wall_flux{}, farfield_flux{}, viscous_wake_flux{};
    int farfield_updates{};
    double farfield_change{}; // last change of the free-air boundary potential
    double trailing_angle{};
    double frame_angle{}; // radians the section was turned by for the solve, counterclockwise
    // The point it was turned about: the trailing edge, in the case's coordinates. Wake stations,
    // wake deposits and wall pieces stay in the solve frame, which this angle and point give.
    Point frame_pivot{};
    double interface_imbalance{}; // bound on the largest, over the coarse cells around a refined region: base plus |circulation| times unit
    int refined_cells{};
    // Corners of the refined region solved, widened to coarse lines, in the solve frame.
    std::array<Point,2> refined_box{};
    std::vector<double> wake_edge_speed;
    std::vector<WakeStation> wake_stations;
    std::vector<WakeDeposit> wake_deposits;
    std::vector<PanelWallFlux> wall_pieces;
    std::vector<AirfoilStation> surface;
    std::vector<std::vector<double>> extra_wall_speeds; // per extra_wall_fits, in panel order
    std::vector<WallFitCheck> reconstruction;
    std::array<std::vector<NoseSample>,2> nose_samples; // upper, lower
    std::vector<std::vector<NoseSample>> leading_samples; // panel-indexed, diagnostic only
};
LiftingResult solve_airfoil(const Airfoil& c, bool check_reconstruction=false,
                              AirfoilField* field=nullptr);
}
