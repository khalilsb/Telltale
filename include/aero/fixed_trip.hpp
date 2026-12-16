#pragma once
#include "aero/laminar.hpp"
#include <stdexcept>
#include <string>

namespace aero {
enum class TurbulentModel { head, energy_shear_lag };
// A branch that leaves the attached model. what() keeps the model's own reason;
// side ("upper" or "lower", empty from march_fixed_trip) and arc length s from
// stagnation say where it happened.
struct LayerFailure : std::domain_error {
    LayerFailure(const std::string& reason, std::string side_, double s_)
        : std::domain_error(reason), side(std::move(side_)), s(s_) {}
    std::string side;
    double s;
};
struct AttachedState {
    double s, speed, momentum, displacement, shape;
    std::optional<double> cf; // local edge dynamic pressure, undefined at the origin
    bool turbulent;
    double intermittency;
    std::optional<double> energy_shape, shear_coefficient; // turbulent component, from onset
};

// Incompressible verification model. Insert the trip exactly, preserving theta
// and delta*. Zero length gives the abrupt trip and downstream skin friction.
// Otherwise prescribe the 25%-75% intermittency distance in arc-length units.
// Reject incomplete branches instead of returning them as attached solutions.
std::vector<AttachedState> march_fixed_trip(std::span<const EdgeSample> edge,
                                           double nu, double trip, double transition_length=0,
                                           TurbulentModel model=TurbulentModel::head);

// Surface distance from stagnation to the trip on each side.
struct TripArcs { double upper, lower; };
struct FixedTripLayer {
    double stagnation_arc;
    Point stagnation;
    std::vector<AttachedState> upper, lower;
    TripArcs trip{};
};
// Trip distance is measured on each branch from the interpolated stagnation point.
FixedTripLayer airfoil_fixed_trip(std::span<const AirfoilStation> stations,double nu,
                                 int stride,double trip,double transition_length=0,
                                 TurbulentModel model=TurbulentModel::head);
FixedTripLayer airfoil_fixed_trip(std::span<const AirfoilStation> stations,double nu,
                                 int stride,TripArcs trip,double transition_length=0,
                                 TurbulentModel model=TurbulentModel::head);
// Distance from stagnation, along each side, to where the wall first reaches
// x = x_nose + fraction*(x_te - x_nose). Wind-tunnel trips are placed this way.
TripArcs trip_arcs_at_x(std::span<const AirfoilStation> stations,int stride,double fraction);
// The inverse: x/c, measured as in trip_arcs_at_x from the smallest to the
// largest corner x, of the wall point at arc length s from stagnation on one
// side. Not unique where x is not monotone along the side near the nose.
double arc_to_x_over_c(std::span<const AirfoilStation> stations,int stride,bool upper,double s);
// The branches the fixed-trip and transition marches use: airfoil_edges with
// one more sample at the trailing edge, on the straight line through the last
// two samples of each branch. Where that line is not positive at the edge, the
// sample keeps the last speed.
AirfoilEdges airfoil_trip_edges(std::span<const AirfoilStation> stations,int stride);
}
