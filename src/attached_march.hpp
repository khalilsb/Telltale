#pragma once
#include "aero/fixed_trip.hpp"
#include <limits>
#include <optional>
#include <span>
#include <vector>

namespace aero::detail {
// How a laminar branch is continued past its trip. The default reproduces
// march_fixed_trip exactly.
struct TripOptions {
    // Where the laminar continuation inside the blend reaches lambda = -0.09,
    // end the blend (intermittency 1) instead of failing.
    bool cut_blend_at_laminar_separation = false;
    // Where a laminar state accelerates beyond the displacement fit (lambda > 0.1),
    // keep the fit's last shape factor instead of failing.
    bool hold_shape_above_fit = false;
    // Speeds for the laminar part of the blend, at the stations of `edge`; empty: those of `edge`.
    std::span<const EdgeSample> laminar_edge = {};
    // The laminar part of the blend runs on past its separation, as march_thwaites does. Not with the cut.
    bool hold_past_separation = false;
    // Start the turbulent layer with the laminar energy thickness instead of the laminar shape factor (energy_shear_lag only).
    bool keep_energy = false;
};
struct TripBranch {
    std::vector<AttachedState> rows;
    std::optional<double> blend_cut; // arc length where the blend was ended
    std::optional<double> shape_held_from; // first laminar state with a held shape factor
};
// Continue a laminar branch whose last state is the trip. laminar holds the
// Thwaites states from s = 0 to the trip; every one needs a displacement.
// edge is the whole branch. The trip may be its last station, which gives an
// abrupt switch with nothing after it. Unlike march_fixed_trip this does not
// require six transition lengths before the end. Failures downstream of the
// trip are LayerFailure with an empty side; a turbulent start the closures
// reject is a plain std::domain_error.
TripBranch continue_after_trip(std::span<const EdgeSample> edge, double nu,
                               const std::vector<LaminarState>& laminar, double length,
                               TurbulentModel model, TripOptions options = {});
}
