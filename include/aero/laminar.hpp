#pragma once
#include "aero/airfoil.hpp"
#include <optional>
#include <span>
#include <vector>

namespace aero {
struct EdgeSample { double s, speed; };
struct LaminarState {
    double s, speed, momentum, lambda;
    std::optional<double> displacement;
};
struct LaminarBranch {
    std::vector<LaminarState> states;
    bool separated{};
};
// Attached incompressible layer with zero incoming momentum deficit.
// Speed is piecewise linear over strictly increasing downstream arc length.
// With `past_separation` the march goes on behind lambda = -0.09, `separated` stays false, and every state is
// held (thwaites_held).
LaminarBranch march_thwaites(std::span<const EdgeSample> edge, double nu, bool past_separation = false);
// Sample a downstream linear segment, including its right-hand gradient at x=0.
// With hold_shape, a state past the displacement fit (lambda > 0.1) keeps the fit's last shape factor.
LaminarState thwaites_segment(const LaminarState& from, EdgeSample end, double x, double nu, bool hold_shape = false);
// The same sample without the separation and shape-fit checks. lambda may
// lie beyond -0.09 and displacement may be empty.
LaminarState thwaites_sample(const LaminarState& from, EdgeSample end, double x, double nu);
inline constexpr double thwaites_separation_lambda = -0.09;
// The displacement fit ends at lambda = 0.1. This is its shape factor there.
inline constexpr double thwaites_fit_end_lambda = 0.1;
inline constexpr double thwaites_fit_end_shape = 2.61-3.75*0.1+5.24*0.1*0.1;
// The fit itself, for lambda from -0.1 to 0.1.
double laminar_shape(double lambda);
std::optional<double> thwaites_cf(const LaminarState& p, double nu);
// The state with a gradient that is that of the interval ahead at each station of `edge` and linear between them, so
// that the shape factor does not jump at the stations, and with lambda kept in [-0.09, 0.1], so that it always has a displacement.
LaminarState thwaites_held(LaminarState p, std::span<const EdgeSample> edge, double nu);

struct AirfoilEdges {
    double stagnation_arc, perimeter;
    Point stagnation;
    std::vector<EdgeSample> upper, lower;
};
AirfoilEdges airfoil_edges(std::span<const AirfoilStation> stations, int stride);

struct AirfoilLayer {
    double stagnation_arc;
    Point stagnation;
    LaminarBranch upper, lower;
};
// Airfoil station order: upper TE around the nose to lower TE.
AirfoilLayer airfoil_laminar(std::span<const AirfoilStation> stations, double nu, int stride);
}
