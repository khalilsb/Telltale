#pragma once
#include "aero/laminar.hpp"
#include "aero/mean_line.hpp"
#include <optional>
#include <span>
#include <vector>

// Inviscid flow around one thick airfoil section of unit chord, by a panel
// method: a vortex sheet on the wall, linear along each panel, with the same
// stream function at every node. Free-stream speed 1.
namespace aero {
// A NACA four-digit section with a closed trailing edge, as a loop from the
// trailing edge over the upper side to the nose and back below. The trailing
// edge is not repeated. camber, position and thickness are fractions of chord;
// `panels` is even, with cosine spacing in x on each side. With `shortest`
// the spacing is cosine in arc length instead, and even near the trailing edge and the
// nose, where it would fall below the given parts of a side. There are then fewer panels.
struct ShortestPanels { double tail, nose; };
std::vector<Point> naca_section(double camber, double camber_position, double thickness, int panels,
                                std::optional<ShortestPanels> shortest = std::nullopt);
// The same thickness laid on any mix of two four-digit mean lines.
std::vector<Point> naca_section(const MixedLine& line, double thickness, int panels,
                                std::optional<ShortestPanels> shortest = std::nullopt);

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

// The same flow with the displacement of a boundary layer: each wall panel blows
// at its own speed, and a straight wake from the trailing edge carries sources in equal
// intervals. It leaves along the bisector of the two walls, or at `wake_angle` degrees to the x axis. Everything is linear in
// the speeds, so one factorization at construction serves every solve.
// `edge_feels_wake`: whether the wake's sources count in the condition of no flow just inside the edge. They must (theory
// chapter 12). Only checks leave them out, as XFOIL does.
class DisplacedSection {
public:
    DisplacedSection(std::vector<Point> points, double wake_length, int wake_intervals,
                     std::optional<double> wake_angle = std::nullopt, bool edge_feels_wake = true);
    struct Flow {
        std::vector<double> wall;  // speed at each node, as SectionFlow::speed
        std::vector<double> wake;  // speed along the wake in the middle of each interval
        double lift{};             // from the circulation
    };
    // wall: speed out of each panel. wake: source strength per length of each interval.
    Flow solve(double alpha_degrees, std::span<const double> wall, std::span<const double> wake) const;
    // The angle of attack between -90 and 90 degrees about zero lift that gives this
    // lift with these sources; none if the section cannot reach it.
    std::optional<double> alpha_for(double lift, std::span<const double> wall, std::span<const double> wake) const;
    std::size_t panels() const { return length_.size(); }
    double wake_length() const { return wake_length_; }
    std::size_t intervals() const { return intervals_; }
    const std::vector<Point>& nodes() const { return nodes_; }  // the first repeated at the end
    const std::vector<double>& arc() const { return arc_; }
private:
    std::vector<Point> nodes_;
    std::vector<double> length_, arc_;
    std::size_t intervals_{};
    double wake_length_{};
    // Columns: the stream at 0 and at 90 degrees, then each panel and each interval at unit strength.
    std::vector<double> wall_, wake_;
};
}  // namespace aero
