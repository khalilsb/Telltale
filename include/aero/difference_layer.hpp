#pragma once
#include "aero/laminar.hpp"
#include <span>
#include <vector>

namespace aero {
// Prandtl's laminar boundary-layer equations, solved by finite differences on
// a piecewise-linear edge speed (issue #45). With eta = y sqrt(U/(nu s)) and
// f' = u/U the layer obeys
//
//     f''' + (m+1)/2 f f'' + m (1 - f'^2) = s (f' df'/ds - f'' df/ds),   m = (s/U) dU/ds.
//
// Each station is solved by Newton's method for f and f' together, with central
// differences across the layer and second-order backward differences in ln s.
// The discretization is that of verification/attached/laminar_reference.py; the
// stations are not. They are the edge stations, subdivided, and m is exact on
// each linear segment. A step that finds no solution, or whose wall shear is not
// positive, is halved until it is shorter than min_step: the layer then ends at
// its last good station, which lies just ahead of separation.
struct DifferenceSettings {
    int points = 480;            // intervals across the layer
    double stretch = 1.01;       // ratio of neighbouring intervals across the layer
    double eta_max = 10;         // outer edge of the grid
    double max_step = 0.0025;    // longest step, as a fraction of the branch length
    double max_log_step = 0.05;  // longest step in ln s
    double start = 1e-3;         // first station, as a fraction of the first edge interval
    double min_step = 1e-7;      // shortest halved step, as a fraction of the branch length
};
struct DifferenceState {
    double s, speed, momentum, shape;
    double shear;                // f''(0): the wall shear in the variables above
};
enum class DifferenceEnd { end, zero_shear, no_solution };
const char* difference_end_name(DifferenceEnd end);
struct DifferenceLayer {
    // From s = 0, which repeats the similar profile of the first station.
    std::vector<DifferenceState> states;
    DifferenceEnd end{};
};
DifferenceLayer march_difference(std::span<const EdgeSample> edge, double nu, const DifferenceSettings& settings = {});
}
