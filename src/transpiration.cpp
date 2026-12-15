#include "aero/transpiration.hpp"
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace aero {
namespace {
void check_grid(std::span<const double> grid) {
    if (grid.size() < 2) throw std::invalid_argument("wall grid needs two endpoints");
    for (std::size_t i = 0; i < grid.size(); ++i)
        if (!std::isfinite(grid[i]) || (i && grid[i] <= grid[i-1]))
            throw std::invalid_argument("wall coordinates must be finite and increasing");
}

double sample_attached(std::span<const double> stations, std::span<const double> defect,
                       std::size_t& interval, double s) {
    while (stations[interval+1] < s) ++interval;
    const double t = (s-stations[interval])/(stations[interval+1]-stations[interval]);
    return std::lerp(defect[interval], defect[interval+1], t);
}

template<class Sample>
std::vector<double> integrate_faces(std::span<const double> edges, double left, Sample sample) {
    std::vector<double> flux(edges.size()-1);
    for (std::size_t face = 0; face < flux.size(); ++face) {
        const double right = sample(edges[face+1]);
        flux[face] = left-right; // CV wall normal points into solid
        left = right;
    }
    return flux;
}
}

std::vector<double> smooth_wall_increment(std::span<const double> lengths,
        std::span<const double> increment, double width) {
    if (lengths.empty() || lengths.size() != increment.size() || !(std::isfinite(width) && width >= 0))
        throw std::invalid_argument("invalid wall smoothing patch or width");
    for (std::size_t i = 0; i < lengths.size(); ++i)
        if (!(std::isfinite(lengths[i]) && lengths[i] > 0 && std::isfinite(increment[i])))
            throw std::invalid_argument("wall smoothing requires positive lengths and finite increments");
    // Eliminate from the left. carry is the effective interface conductance
    // after elimination, written without subtracting nearly equal diagonals.
    std::vector<double> right_weight(lengths.size()), result(lengths.size());
    double carry = 0;
    for (std::size_t i = 0; i < lengths.size(); ++i) {
        const double right = i+1 == lengths.size() ? 0 :
            width * (width / std::midpoint(lengths[i], lengths[i+1]));
        const double diagonal = lengths[i] + carry + right;
        if (!std::isfinite(diagonal)) throw std::overflow_error("wall smoothing coefficients overflow");
        right_weight[i] = right/diagonal;
        // Store the upstream mean for the next elimination and back solve.
        const double upstream = lengths[i] + carry;
        result[i] = i ? std::lerp(increment[i], result[i-1], carry/upstream) : increment[i];
        carry = right_weight[i]*upstream;
    }
    for (std::size_t i = result.size()-1; i > 0; --i)
        result[i-1] = std::lerp(result[i-1], result[i], right_weight[i-1]);
    return result;
}

std::vector<double> displacement_wall_flux(
    std::span<const double> stations, std::span<const double> previous_defect,
    std::span<const double> current_defect, std::span<const double> face_edges,
    double current_weight) {
    check_grid(stations);
    check_grid(face_edges);
    if (previous_defect.size() != stations.size() || current_defect.size() != stations.size())
        throw std::invalid_argument("one defect per station is required");
    if (face_edges.front() != stations.front() || face_edges.back() != stations.back())
        throw std::invalid_argument("wall faces must cover the complete station patch");
    if (!(current_weight >= 0 && current_weight <= 1))
        throw std::invalid_argument("transpiration weight must be in [0,1]");

    std::vector<double> defect(stations.size());
    for (std::size_t i = 0; i < stations.size(); ++i) {
        if (!std::isfinite(previous_defect[i]) || !std::isfinite(current_defect[i]))
            throw std::invalid_argument("nonfinite displacement mass defect");
        defect[i] = std::lerp(previous_defect[i], current_defect[i], current_weight);
    }
    // Integrate the piecewise-linear defect gradient by endpoint differences.
    // Interpolation and differencing are linear, so damping here also damps
    // the face transpiration with the same weight on a fixed grid.
    std::size_t j = 0;
    return integrate_faces(face_edges, defect.front(), [&](double s) {
        return sample_attached(stations, defect, j, s);
    });
}

std::vector<double> continued_displacement_wall_flux(
    std::span<const double> stations, std::span<const double> defect,
    std::span<const double> face_edges, double plateau_start, double plateau_defect) {
    check_grid(stations);
    check_grid(face_edges);
    if (defect.size()!=stations.size() || face_edges.front()!=stations.front())
        throw std::invalid_argument("attached stations and wall faces must share a start and have valid defect data");
    const double end = stations.back();
    if (!(end < plateau_start && plateau_start <= face_edges.back()) || !std::isfinite(plateau_defect))
        throw std::invalid_argument("expected a finite plateau within the downstream wall interval");
    for (double value : defect)
        if (!std::isfinite(value)) throw std::invalid_argument("nonfinite displacement mass defect");
    const auto prev = stations.size()-2;
    const double slope = (defect.back()-defect[prev])/(end-stations[prev]);
    const double width = plateau_start-end;
    std::size_t j = 0;
    return integrate_faces(face_edges, defect.front(), [&](double s) {
        if (s<=end) return sample_attached(stations, defect, j, s);
        if (s>=plateau_start) return plateau_defect;
        const double t = (s-end)/width;
        return std::lerp(defect.back(), plateau_defect, t*t*(3-2*t))
               + width*slope*t*(1-t)*(1-t);
    });
}
}
