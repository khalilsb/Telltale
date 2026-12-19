#pragma once
#include "aero/wing_layer.hpp"
#include <optional>
#include <span>
#include <string>
#include <vector>

// A thick section whose outer flow and boundary layers agree: the layers displace
// the flow by blowing through the wall and along a straight wake (theory chapter 8),
// and the flow drives the layers. Everything is per chord and free-stream speed.
namespace aero {
// What the flow is solved for: a given incidence in degrees, or a given lift.
struct SectionTarget {
    enum class Kind { alpha, lift } kind;
    double value;
};
// Speed out of each wall panel, and source strength per length of each wake interval.
struct Displacement { std::vector<double> wall, wake; };
struct CoupledSection {
    bool converged{};
    int updates{};
    double alpha{}, lift{};
    double alpha_one_way{}, lift_one_way{};   // without displacement, at the same target
    StripSide upper, lower;                   // of the last pass, to the trailing edge
    std::optional<double> drag;               // profile drag / (q c)
    Displacement displacement;                // of the last pass
    std::vector<double> wake_speed;           // in the middle of each interval
    double wall_residual{}, wake_residual{};  // largest, over the free-stream speed
    std::optional<StripFailure> failure;      // why the last pass, or the iteration, stopped
};
struct CouplingSettings {
    static constexpr int panels = 512;             // before the shortest ones are lengthened
    // Shortest panels / length of a side. Panels as short as the layer is thick make the
    // blowing zigzag: a thin-layer model does not hold at that length.
    static constexpr ShortestPanels shortest{0.004, 0.001};
    static constexpr double wake_length = 0.5;
    static constexpr int wake_intervals = 40;
    static constexpr double tolerance = 1e-4;      // largest residual speed
    static constexpr double lift_tolerance = 1e-5; // change of lift between passes
    static constexpr int max_updates = 80;
    // Multiplies the displacement the flow feels. Only checks use another value than 1.
    double strength = 1;
};
// `layer.reynolds` is ignored: `reynolds` is on this section's chord. `start` is the
// displacement of a nearby converged solution; without one, the first passes use a
// wall speed that falls more gently towards the trailing edge.
CoupledSection couple_section(const DisplacedSection& section, SectionTarget target, double reynolds,
                              const StripLayerSettings& layer, const CouplingSettings& settings = {},
                              const Displacement* start = nullptr);
}  // namespace aero
