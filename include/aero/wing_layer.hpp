#pragma once
#include "aero/section.hpp"
#include "aero/transition.hpp"
#include "aero/wing.hpp"
#include <optional>
#include <span>
#include <string>
#include <vector>

// Boundary-layer strips on a finite wing: each strip of the lattice is given the
// flow around a thick two-dimensional section at the strip's lift, and both of
// its layers are marched as in two dimensions. The layers do not change the lift.
namespace aero {
// What makes a strip doubtful. The limits are judgements, and chapter 12 gives the reasons.
struct StripLimits {
    static constexpr double tip = 0.1;          // distance of the strip's outer edge from the tip / mean chord
    static constexpr double kink = 0.5;         // distance from a kink / local chord
    static constexpr double kink_angle = 5;     // degrees the quarter-chord line turns at a wing section
    static constexpr double sweep = 20;         // degrees, quarter-chord line
    static constexpr double spanwise = 0.1;     // spanwise wall speed from the shed vorticity / free stream
    static constexpr double reynolds = 1e5;     // local chord: below it the turbulent closures have no data here
};
struct StripLayerSettings {
    double thickness{};             // section thickness / chord
    int section_panels{400};
    double reynolds{};              // free stream and mean chord
    EnvelopeSettings envelope;
    AtLaminarSeparation at_separation{AtLaminarSeparation::transition};
    std::optional<double> trip;     // x/c, both sides
    double transition_length{};     // per chord
    TurbulentModel model{TurbulentModel::head};
    double drag_station{0.98};      // x/c where the layers end and the drag is taken
};
// side and x are empty if the section flow itself failed.
struct StripFailure { std::string side, reason; std::optional<double> x; };
struct StripSide {
    SectionSide flow;
    std::optional<SideOnset> onset;
    double onset_x{};
    std::vector<AttachedState> rows;  // lengths per strip chord; empty if the march failed
};
struct StripLayer {
    int strip{};
    double y{}, chord{};
    double area{};                // true area of the strip / reference area
    double reynolds{};            // local chord
    double lift{};                // section lift coefficient, 2 G / (U c)
    double sweep{};               // quarter-chord line, degrees
    double spanwise_speed{};      // half the shed vorticity beside the strip
    std::optional<double> section_alpha;  // degrees, two-dimensional flow with this lift
    double lowered{};             // coupled wing only: degrees taken off the strip's incidence in the lattice
    double lowered_by_thickness{};  // the part of that due to the section's thickness, if it acts on the lift
    StripSide upper, lower;
    std::optional<double> drag;   // profile drag / (q c), per unit width
    std::vector<std::string> flags;
    std::optional<StripFailure> failure;
};
struct WingLayers {
    std::vector<StripLayer> strips;
    // Profile drag / (q S). Empty if any strip failed; the marched strips alone are in `marched_drag`.
    std::optional<double> drag;
    double marched_drag{}, marched_area{};  // area as a fraction of the strips' total
    double doubtful_area{};                 // strips flagged tip, root, kink, sweep, spanwise_flow or low_reynolds
};
// Transition and the layer along side.flow, whose lengths are per chord. Throws
// LayerFailure or std::domain_error; what was found before that stays in `side`.
// With `quick`, amplification is integrated to 1e-8 instead of 1e-12 and no further than the trip.
// With `ahead`, transition is predicted on these speeds, at the stations of side.flow, and so are the laminar states. The
// laminar layer then runs on past separation, which is no cause of transition but still a failure if the settings say so.
void march_side(StripSide& side, double nu, const StripLayerSettings& settings, bool quick = false,
                std::span<const EdgeSample> ahead = {});

// The strips of a solved wing without their layers, with the flags that follow from
// shape, loading and Reynolds number; and the sums over strips whose layers are known.
WingLayers list_strips(const Wing& wing, const Lattice& lattice, const WingSolution& solution, double reynolds);
void sum_strips(WingLayers& layers);

// `lattice` and `solution` must come from `wing`.
// `sections` as of_strip takes them. settings.thickness and section_panels describe how they were made and are not used.
WingLayers march_strips(const Wing& wing, const Lattice& lattice, const WingSolution& solution,
                        std::span<const SectionFlow> sections, const StripLayerSettings& settings);
inline WingLayers march_strips(const Wing& wing, const Lattice& lattice, const WingSolution& solution,
                               const SectionFlow& section, const StripLayerSettings& settings) {
    return march_strips(wing, lattice, solution, std::span<const SectionFlow>(&section, 1), settings);
}
}  // namespace aero
