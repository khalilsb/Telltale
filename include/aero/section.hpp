#pragma once
#include "aero/laminar.hpp"
#include <optional>
#include <vector>

// Inviscid flow around one thick airfoil section of unit chord, by a panel
// method: a vortex sheet on the wall, linear along each panel, with the same
// stream function at every node. Free-stream speed 1.
namespace aero {
// A NACA four-digit section with a closed trailing edge, as a loop from the
// trailing edge over the upper side to the nose and back below. The trailing
// edge is not repeated. camber, position and thickness are fractions of chord;
// `panels` is even, with cosine spacing in x on each side.
std::vector<Point> naca_section(double camber, double camber_position, double thickness, int panels);

// One side of the section from the stagnation point to the cut, all per chord.
struct SectionSide {
    std::vector<EdgeSample> edge;  // s from stagnation, speed
    std::vector<double> x;         // x/c of each edge station
    // Arc length where the side, going downstream from its most forward point, reaches x.
    double arc_at(double x_over_c) const;
    double x_at(double s) const;
};
struct SectionSides { SectionSide upper, lower; };

class SectionFlow {
public:
    explicit SectionFlow(std::vector<Point> points);
    double lift(double alpha_degrees) const;
    // The angle of attack between -90 and 90 degrees about zero lift that gives
    // this lift; none if the section cannot reach it.
    std::optional<double> alpha_for(double lift) const;
    // Wall speed at each node, positive from the nose to the trailing edge over
    // the upper side. The trailing edge is the first and the last node.
    std::vector<double> speed(double alpha_degrees) const;
    // Both sides from stagnation to x/c = x_end. Throws std::domain_error if
    // the wall speed does not change sign exactly once.
    SectionSides sides(double alpha_degrees, double x_end) const;
    const std::vector<Point>& nodes() const { return nodes_; }
private:
    std::vector<Point> nodes_;             // the first repeated at the end
    std::vector<double> arc_;
    std::vector<double> at_zero_, at_ninety_;  // wall speed at 0 and 90 degrees
    double lift_zero_{}, lift_ninety_{};
};
}  // namespace aero
