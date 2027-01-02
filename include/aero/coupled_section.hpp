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
    bool gentle_start{};                      // the answer, or the failure, is the gentle start's
    int updates{};                            // of every start that was tried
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
    static constexpr int max_updates = 80;         // with the standard start; 400 with the gentle one
    // Multiplies the displacement the flow feels. Only checks use another value than 1.
    double strength = 1;
    // How a run without a starting displacement begins: with the standard start, and with the gentle
    // one if that fails (theory chapter 12). Only checks choose one of the two.
    enum class Start { standard_then_gentle, standard, gentle } start = Start::standard_then_gentle;
    // Where the layer turns turbulent its displacement drops, and the flow feels suction. Predicted on that wall speed,
    // transition stays wherever it happens to be (theory chapter 10), so it is predicted on the speed without the
    // suction. Only checks use the old way, true. It is also used with finite_difference, and with a trip as long as
    // both layers turn turbulent at the trip. If one does so ahead of it, or the old way fails there, the new way decides.
    bool onset_feels_switch = false;
};
// `layer.reynolds` is ignored: `reynolds` is on this section's chord. `start` is the
// displacement of a nearby converged solution; without one, the first passes use a
// wall speed that falls more gently towards the trailing edge, and if that start fails,
// a second one that is gentler on the wall and in the wake.
CoupledSection couple_section(const DisplacedSection& section, SectionTarget target, double reynolds,
                              const StripLayerSettings& layer, const CouplingSettings& settings = {},
                              const Displacement* start = nullptr);

// The wing whose strips feel their layers. Each strip's section needs a higher incidence
// for its lift than it would without layers; the lattice meets the strip at an incidence lowered by
// that difference, and the two are repeated until the lift of every strip stands still.
struct CoupledWing {
    static constexpr int max_passes = 40;
    WingSolution one_way, solution;       // without and with the layers' displacement; both with thickness if asked for
    std::optional<ThickWing> thick;       // with thickness: the wing without layers, which is one_way, and the thin one
    WingLayers layers;
    bool converged{};                     // the lifts stand still and every strip's layers are coupled
    int passes{};
    double coupled_area{};                // part of the strips' area whose layers are coupled
    std::vector<int> updates;             // of each strip's section, summed over the passes and over the starts tried
    std::vector<char> gentle_start;       // whether each strip was last begun afresh with the gentle start, or failed with it
};
// A strip whose layers cannot be coupled is lowered as its nearest coupled neighbours are, by a
// straight line across the span, and is reported as failed. `layer.drag_station` is not used: the
// layers run to the trailing edge. With `thickness`, whose thick section must be `section`, each strip is also
// lowered by its own thickness part.
CoupledWing couple_wing(const Wing& wing, const Lattice& lattice, double alpha_degrees, const Vec3& moment_reference,
                        std::span<const DisplacedSection> sections, const StripLayerSettings& layer,   // as of_strip takes them
                        const CouplingSettings& settings, std::span<const Thickness> thickness);
inline CoupledWing couple_wing(const Wing& wing, const Lattice& lattice, double alpha, const Vec3& moment_reference,
                               const DisplacedSection& section, const StripLayerSettings& layer,
                               const CouplingSettings& settings = {}, const Thickness* thickness = nullptr) {
    return couple_wing(wing, lattice, alpha, moment_reference, std::span<const DisplacedSection>(&section, 1), layer, settings,
                       thickness ? std::span<const Thickness>(thickness, 1) : std::span<const Thickness>());
}
}  // namespace aero
