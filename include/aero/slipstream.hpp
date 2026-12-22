#pragma once
#include "aero/wing.hpp"
#include <optional>
#include <span>
#include <vector>

// A wing in round slipstreams of uniform speed (#81, chapter 14 of the guide). Inside a tube the onset speed is U_j, outside
// it is the free stream's, 1. With psi = U phi, the local speed times the perturbation potential, the pressure is the same on
// both sides of a tube's edge when psi is continuous, and the flow is parallel to the edge on both sides when psi_n / U^2 is
// continuous. One layer of sources on each tube meets both. The lattice is solved in g = U Gamma, the lift per unit span and
// density, together with the sources.
namespace aero {
// What a propeller's slipstream does inside its tube, as the distance r from the axis (chapter 14): for each side, the onset
// speed over the free stream's and the upwash, the velocity normal to the free stream and the span, over the free stream's
// speed. Linear between the radii, held beyond the first and the last. For a tube at y > 0 the inboard side is |y| < y_j, on
// the tube and on its mirror image alike, so the mirror image carries the mirrored swirl; for a tube at y = 0 it is y < 0. A
// strip whose middle is within a quarter of its width of the axis takes the mean of the two sides.
struct SlipstreamProfile {
    struct Side { std::vector<double> speed, upwash; };
    std::vector<double> r;  // increasing, from 0
    Side inboard, outboard;
};

struct Slipstream {
    double y{};                // the axis; a tube at y > 0 has its mirror image at -y
    double radius{};
    double speed{1};           // inside, over the free stream's; with a profile, the speed at the edge
    double ahead{}, behind{};  // the tube starts this far ahead of the leading edge at y, and ends this far behind the trailing edge
    int around{24};            // panels around the whole circle, a multiple of 4
    int along{32};             // panels along the tube, even
    std::optional<SlipstreamProfile> profile;  // without one, every strip inside meets `speed` and no upwash
};

// The edges of the tubes that cross the wing, as positive span positions, for LatticeSettings::cuts. Throws unless the
// tubes lie as chapter 14 allows: each crosses the wing at both edges, at least one mean strip width from a tip, or holds the
// whole wing and lies on its middle; no two tubes, mirror images included, closer than one mean strip width; the trailing
// edge level across each tube; and each profile well formed.
std::vector<double> slipstream_cuts(const Wing& wing, std::span<const Slipstream> tubes, const LatticeSettings& settings);

struct SlipstreamSolution {
    WingSolution wing;                  // only the lift, the strips and the circulation are set
    std::vector<double> strip_speed;    // the onset speed each strip meets
    std::vector<double> strip_upwash;   // the upwash each strip meets, over the free stream's speed
    std::vector<double> largest_source; // per tube as given, its mirror image included
    int tube_panels{};
};
// `lattice` must have been built with the cuts of `tubes`, which is checked. No sideslip. Circulation and strip circulation
// are Gamma, g / U.
SlipstreamSolution solve_in_slipstreams(const Wing& wing, const Lattice& lattice, std::span<const Slipstream> tubes,
                                        double alpha_degrees);

// Velocity at p of a flat source panel of unit strength with corners a, b, c, d in order (Hess and Smith). Its normal is
// cross(c - a, d - b); on that side, next to the panel, the normal velocity is +1/2.
Vec3 source_panel_velocity(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d, const Vec3& p);
}  // namespace aero
