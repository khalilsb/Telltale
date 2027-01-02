#pragma once
#include "aero/difference_layer.hpp"
#include "aero/fixed_trip.hpp"
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace aero {
// Which shape factor H feeds the amplification rate. The rate correlations
// were fitted to Falkner–Skan profiles; the march only knows Thwaites' lambda.
// The first three are local rules: H follows the pressure gradient at once.
enum class AmplificationShape {
    // Exact Falkner–Skan H of the wedge U ~ s^m whose Thwaites lambda,
    // 0.45 m/(1 + 5m), equals the local lambda (default).
    falkner_skan_wedge,
    // Exact Falkner–Skan H at the same value of lambda.
    falkner_skan_lambda,
    // The Thwaites shape fit that the march uses for delta*.
    thwaites_fit,
    // H and theta of march_difference, Prandtl's equations by finite
    // differences, which carry the history of the gradient (issue #45). The
    // Thwaites states still feed the layer downstream of the onset. The branch
    // ends where either layer separates first.
    finite_difference,
};
struct EnvelopeSettings {
    double n_critical = 9;
    AmplificationShape shape = AmplificationShape::falkner_skan_wedge;
    double tolerance = 1e-12;   // absolute, on N over one interval between stations
    // The laminar layer runs on behind lambda = -0.09 (march_thwaites), so that N alone decides and separation is no
    // cause. The branch then ends at the first station behind the crossing. Not with finite_difference.
    bool past_separation = false;
};
// clamp: -1 where lambda lies below the table's separation end, +1 above
// its favourable end, 0 inside. Not defined for finite_difference.
struct ShapeSample { double shape; int clamp; };
ShapeSample amplification_shape(double lambda, AmplificationShape shape);
const char* amplification_shape_name(AmplificationShape shape);
// Throws std::invalid_argument naming the choices.
AmplificationShape amplification_shape_from(const std::string& name);
// XFOIL 6.99 DAMPL: envelope spatial amplification rate dN/ds. Zero where
// re_theta is below the critical ramp or not positive.
double envelope_rate(double shape, double momentum, double re_theta);

// Amplification along one laminar branch, from s = 0 to the end of the
// Thwaites march (the separation point when it separates). With
// finite_difference the branch ends where the finite-difference layer
// separates, if that comes first: laminar then ends with the Thwaites state
// there, and is marked separated.
struct EnvelopeBranch {
    LaminarBranch laminar;
    std::vector<double> n;          // N at each laminar.states entry
    std::vector<double> n_clamped;  // part of n gained while the shape was clamped
    std::optional<double> s_critical; // first s where N = n_critical
    double n_end{};
    // N at any s from 0 to laminar.states.back().s.
    double amplification(double s) const;
    double amplification_clamped(double s) const;

    // H fed to the rate at any s from 0 to laminar.states.back().s.
    double rate_shape(double s) const;

    std::vector<EdgeSample> edge;
    double nu{};
    EnvelopeSettings settings;

    // finite_difference only: the layer, and N and dN/ds at each of its states.
    DifferenceLayer difference;
    std::vector<double> difference_n, difference_rate;
    bool difference_separated_first{};  // its separation ended the branch
};
EnvelopeBranch march_envelope(std::span<const EdgeSample> edge, double nu, const EnvelopeSettings& settings);

enum class TransitionCause { amplification, trip, laminar_separation, trailing_edge };
enum class AtLaminarSeparation { fail, transition };
const char* cause_name(TransitionCause cause);

struct SideOnset {
    double s{};
    TransitionCause cause{};
    std::optional<double> predicted;   // s where N = n_critical
    std::optional<double> separation;  // s where the laminar march separates (with finite_difference, the first of the two layers)
    std::optional<double> difference_separation; // finite_difference: s where that layer separates, if it does
    std::optional<double> trip;        // the trip, if it lies on the branch
    bool trip_beyond_branch{};
    double n_at_onset{}, n_clamped_at_onset{};
    std::optional<double> n_at_separation;
    double intermittency_at_end{};
    std::optional<double> blend_cut;   // where the blend was ended at laminar separation
    std::optional<double> shape_held_from; // first station whose laminar state, also inside the blend, is past the displacement fit, lambda > 0.1 (held states: 0.1)
};
struct PredictedBranch {
    std::vector<AttachedState> rows;
    std::vector<std::optional<double>> amplification; // N up to and including the onset row
    std::vector<std::optional<double>> rate_shape;    // H fed to the rate, on the same rows
    SideOnset onset;
};

// Onset where N reaches n_critical, at the trip, or at laminar separation,
// whichever comes first; at the last station if none of them happens.
// A trip therefore only moves transition upstream. The branch downstream of
// the onset is march_fixed_trip's, except that it may end inside the blend
// and that a blend whose laminar part separates ends there (intermittency 1).
struct OnsetPlan {
    EnvelopeBranch envelope;
    SideOnset onset;
    std::vector<LaminarState> laminar; // Thwaites states from 0 to the onset
};
OnsetPlan plan_onset(std::span<const EdgeSample> edge, double nu, std::optional<double> trip,
                     const EnvelopeSettings& settings);
// Throws LayerFailure (empty side) for laminar separation under fail, and
// for failures of the turbulent march. laminar_edge: the speeds, at the same stations, that the plan was made
// with, if they are others than the turbulent layer's. The laminar part of the blend then keeps them.
PredictedBranch continue_onset(std::span<const EdgeSample> edge, double nu, const OnsetPlan& plan,
                               AtLaminarSeparation at_separation, double length, TurbulentModel model,
                               std::span<const EdgeSample> laminar_edge = {});
PredictedBranch march_transition(std::span<const EdgeSample> edge, double nu, std::optional<double> trip,
                                 const EnvelopeSettings& settings, AtLaminarSeparation at_separation,
                                 double length = 0, TurbulentModel model = TurbulentModel::head);

// Both sides of an airfoil, on the fixed-trip branches. Plan both onsets
// first, so they can be reported even when a turbulent march fails.
struct AirfoilTransitionPlan {
    AirfoilEdges edges;
    OnsetPlan upper, lower;
};
AirfoilTransitionPlan plan_airfoil_transition(std::span<const AirfoilStation> stations, double nu, int stride,
                                              std::optional<TripArcs> trip, const EnvelopeSettings& settings);
struct AirfoilTransition {
    double stagnation_arc;
    Point stagnation;
    PredictedBranch upper, lower;
};
// Throws LayerFailure with the side named.
AirfoilTransition continue_airfoil_transition(const AirfoilTransitionPlan& plan, double nu,
                                              AtLaminarSeparation at_separation, double length, TurbulentModel model);
}
