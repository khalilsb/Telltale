#include "aero/transpiration.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

int main() {
    // Apply the nonuniform finite-volume operator to a known solution,
    // including the zero diffusive flux at both boundaries.
    constexpr std::array lengths{0.25, 0.75, 0.5};
    constexpr std::array exact{1., -2., 0.5};
    constexpr double width = 0.5;
    auto rhs = exact;
    for (std::size_t i = 1; i < lengths.size(); ++i) {
        const double exchange = width*width*(exact[i-1]-exact[i])/std::midpoint(lengths[i-1],lengths[i]);
        rhs[i-1] += exchange/lengths[i-1];
        rhs[i] -= exchange/lengths[i];
    }
    auto smoothed = aero::smooth_wall_increment(lengths, rhs, width);
    for (std::size_t i = 0; i < lengths.size(); ++i)
        if (!(std::abs(smoothed[i]-exact[i]) < 1e-14)) return 1;
    constexpr std::array stations{0., 0.25, 0.75, 1.};
    constexpr std::array previous{0.25, 0.5, 0.75, 1.};
    constexpr std::array current{0.5, 1.5, 0.5, 2.};
    constexpr std::array edges{0., 0.125, 0.5, 0.875, 1.};
    // Analytic signed integrals over faces crossing different station segments.
    constexpr std::array old_flux{-0.125, -0.25, -0.25, -0.125};
    constexpr std::array new_flux{-0.5, 0., -0.25, -0.75};
    for (double weight : {0., 0.25, 0.5, 1.}) {
        auto flux = aero::displacement_wall_flux(stations, previous, current, edges, weight);
        for (std::size_t i = 0; i < flux.size(); ++i) {
            const double expected = old_flux[i]*(1-weight) + new_flux[i]*weight;
            if (std::abs(flux[i]-expected) > 1e-14) {
                std::cerr << "unexpected wall flux on face " << i << '\n';
                return 1;
            }
        }
        const double total = std::accumulate(flux.begin(), flux.end(), 0.);
        if (std::abs(total + 0.75*(1-weight) + 1.5*weight) > 1e-14) return 1;
    }
    try {
        aero::displacement_wall_flux(stations, previous, current, std::array{0., 1.25}, 0.5);
        return 1;
    } catch (const std::invalid_argument&) {}
}
