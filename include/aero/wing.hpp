#pragma once
#include "aero/mean_line.hpp"
#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <utility>
#include <vector>

// A finite wing as a vortex lattice: a zero-thickness lifting surface of
// horseshoe vortices, with a straight wake along the free stream.
// Axes: x downstream, y to the right wing tip, z up. Free-stream speed 1,
// density 1, so the dynamic pressure is 1/2.
namespace aero {
using Vec3 = std::array<double, 3>;

// One spanwise section of the right half-wing. The left half is its mirror
// image in y = 0.
struct WingSection {
    double y{};          // span position, 0 at the root
    double x_leading{};  // leading edge
    double z{};          // leading-edge height; dihedral comes from z rising with y
    double chord{};      // zero is allowed only at the tip
    double twist{};      // degrees, nose up positive, about the leading edge
    std::optional<MeanLine> mean_line{};  // its own; without one, the wing's
    std::optional<double> thickness{};    // its own thickness / chord. The lattice does not use it
};
struct Wing {
    std::vector<WingSection> sections;  // y strictly increasing from 0
    double camber{};                    // NACA four-digit mean line: maximum camber / chord
    double camber_position{0.4};        // its chordwise position / chord
};
// Mean line and thickness at a span position, linear between the sections. No thickness if a section there has none.
MixedLine mean_line_at(const Wing& wing, double y);
std::optional<double> thickness_at(const Wing& wing, double y);

// What belongs to strip j of n, out of one for all strips, or one for each strip of the left half from the tip to the root.
template <class T> const T& of_strip(std::span<const T> all, int j, int n) {
    return all.size() == 1 ? all[0] : all[j < n-1-j ? j : n-1-j];
}
void check_strips(std::size_t given, int strips);   // throws unless `given` is 1 or half the strips

// cosine: panel edges at y = -(b/2) cos(pi k / n) across the whole span, with
// each control point at the cosine midpoint of its strip. sections: one strip
// between each pair of sections (and their mirror images), control points at
// strip midpoints; `spanwise` is ignored, so refine by adding sections.
enum class SpanSpacing { cosine, sections };
struct LatticeSettings {
    int chordwise{4};
    int spanwise{40};   // strips across the whole span, even; cosine spacing only
    SpanSpacing spacing{SpanSpacing::cosine};
    bool half{};        // the right half alone, without its mirror image; `spanwise` may then be odd, and `span` is the half's
    // Positive span positions, below the tip, that must be strip edges on both halves (the edges of slipstreams). With them
    // the span is cut there, each piece has cosine spacing of its own, and the `spanwise` strips are shared among the pieces
    // in proportion to their lengths, at least two in each and an even number in the middle one. Cosine spacing of the
    // whole span only.
    std::vector<double> cuts{};
};

struct Panel {
    int row{}, strip{};    // row 0 at the leading edge, strip 0 at the left tip
    Vec3 bound_start{}, bound_end{};  // quarter-chord line, towards +y
    Vec3 control{};        // three-quarter-chord line
    Vec3 normal{};         // unit, upward: of the panel, turned by the mean line's slope at the control point against the panel's own
    double area{};         // true area
};
struct Lattice {
    int rows{}, strips{};
    std::vector<Vec3> nodes;     // (rows + 1) x (strips + 1), node(i, k) = nodes[i*(strips+1)+k]
    std::vector<Panel> panels;   // panel(i, j) = panels[i*strips+j]
    std::vector<double> control_fraction;  // per strip: where its control points lie, 0 at its left edge
    double span{}, area{}, mean_chord{}, aspect_ratio{};  // area projected on z = 0
    const Vec3& node(int row, int edge) const { return nodes[row*(strips+1)+edge]; }
};
Lattice build_lattice(const Wing& wing, const LatticeSettings& settings);

// Velocity induced at p by a straight vortex segment a -> b of unit circulation.
// Zero on the segment's line.
Vec3 segment_velocity(const Vec3& a, const Vec3& b, const Vec3& p);
// The same for a semi-infinite segment from a along the unit vector t.
Vec3 semi_infinite_velocity(const Vec3& a, const Vec3& t, const Vec3& p);
// Unit vector of the free stream: alpha nose up, beta with the stream towards -y.
Vec3 freestream(double alpha_degrees, double beta_degrees);

// Forces and moments are coefficients: forces / (q S); the pitching moment
// / (q S c), rolling and yawing moments / (q S b), with c = S / b.
struct WingForces { double lift{}, drag{}, side{}; };
struct StripLoad {
    double y{}, chord{};
    double circulation{};   // sum of the strip's panel circulations
    double lift{};          // near-field lift of the strip / q (per strip, not per span); they sum to the wing's
};
struct WingSolution {
    double alpha{}, beta{};
    std::vector<double> circulation;   // per panel, panel order
    WingForces near_field;             // Kutta-Joukowski on every vortex segment on the wing
    WingForces far_field;              // Trefftz plane
    // About the reference point, around x, y, z by the right-hand rule: roll positive
    // with the right wing up, pitch nose up, yaw nose left (towards -y).
    Vec3 moment{};
    Vec3 moment_along{};               // the part of `moment` from forces along x, which a Mach number scales differently
    double root_bending{};             // right half, about the x axis through the root, / (q S b); tip up positive
    std::vector<StripLoad> strips;
    std::vector<double> pressure_jump; // lower minus upper Cp per panel
};
// Solves for the circulation, or uses `circulation` (one value per panel) if given.
WingSolution solve_wing(const Lattice& lattice, double alpha_degrees, double beta_degrees,
                        const Vec3& moment_reference = {},
                        std::optional<std::span<const double>> circulation = std::nullopt);

// The circulation when the flow meets each strip at a lower incidence than the wing's,
// as behind a boundary layer. Linear in the changes, so one factorization serves them all.
class StripResponse {
public:
    StripResponse(const Lattice& lattice, double alpha_degrees);
    // One value per panel. lowered: one angle per strip, in degrees, turning the free stream about
    // the strip's own span direction.
    std::vector<double> circulation(std::span<const double> lowered) const;
private:
    std::size_t strips_{};
    std::vector<double> columns_;   // per panel: no change, then each strip lowered by one radian
};

// Lift coefficient of a two-dimensional section at any incidence: zero*cos(alpha) + ninety*sin(alpha).
struct LiftCurve {
    double zero{}, ninety{};   // the lift at 0 and at 90 degrees
    // Incidence in degrees, within 90 of zero lift; none if the section cannot carry this lift.
    std::optional<double> alpha_for(double lift) const;
};
// The section that a strip of the lattice stands for: the mean line with `chordwise` vortices and
// control points, in two-dimensional flow.
LiftCurve lattice_section(const MixedLine& line, int chordwise);
LiftCurve lattice_section(const Wing& wing, int chordwise);   // with the wing's own mean line

// Thickness in the lift. At the same lift a thick section needs another incidence than the lattice's thin one;
// the lattice meets each strip at an incidence lowered by that difference.
struct Thickness {
    LiftCurve thick, thin;
    std::optional<double> lowered(double lift) const;   // degrees, usually negative at positive lift
};
struct ThickWing {
    static constexpr int max_passes = 40;
    static constexpr double lift_tolerance = 1e-5;   // change of a strip's lift between passes
    WingSolution thin, solution;                     // without and with thickness
    std::vector<double> lowered;                     // per strip, degrees
    bool converged{};
    int passes{};
};
// `response` and `thin` must come from `lattice`, at the same incidence and without sideslip.
ThickWing thicken_wing(const Lattice& lattice, const StripResponse& response, WingSolution thin,
                       const Vec3& moment_reference, std::span<const Thickness> thickness);   // as of_strip takes them
inline ThickWing thicken_wing(const Lattice& lattice, const StripResponse& response, WingSolution thin,
                              const Vec3& moment_reference, const Thickness& thickness) {
    return thicken_wing(lattice, response, std::move(thin), moment_reference, std::span<const Thickness>(&thickness, 1));
}

// Linear subsonic flow by Goethert's rule. With b = sqrt(1 - M^2), the flow about a wing at Mach M follows from the
// incompressible flow about the same wing with y, z, twist and camber multiplied by b, at b times the
// incidence: its pressures are those of that flow divided by b^2.
double stretching(double mach);                  // b; throws unless 0 <= M < 1
Wing stretched(const Wing& wing, double b);
// The real wing's loads from those of the stretched one.
// `flow` is the stretched lattice and `lattice` the real one, with the same panels. Coefficients are on the real
// wing's area, chord and span: twist turns the two areas by different angles.
WingSolution unstretched(WingSolution solution, const Lattice& flow, const Lattice& lattice, double alpha_degrees, double b);
// Pressure coefficient at which the flow reaches the speed of sound, in air. Minus infinity at Mach 0.
double critical_pressure(double mach);

// Far-field forces of a wake leaving the points `trace` along t, with
// circulation strip_circulation[j] between trace[j] and trace[j+1]. The
// normal wash of strip j is taken at fraction[j] of the way across it (the
// midpoint if fraction is empty), where the lattice has its control points.
// Not normalised: lift, drag and side force per unit density and speed.
WingForces trefftz(std::span<const Vec3> trace, std::span<const double> strip_circulation, const Vec3& t,
                   std::span<const double> fraction = {});
}  // namespace aero
