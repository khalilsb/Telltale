#pragma once
#include "aero/wing.hpp"
#include <optional>
#include <span>
#include <string>
#include <vector>

// Several lifting surfaces that feel each other, such as a wing, a tailplane and a fin. Each is a vortex lattice as in
// wing.hpp, with a straight wake along the free stream, in the same axes.
namespace aero {
struct Surface {
    std::string name;
    Wing wing;               // in its own axes, with the first section at y = 0
    LatticeSettings lattice;
    Vec3 position{};         // where the origin of its axes lies
    // Degrees about its own y axis through `position`, nose up positive.
    double setting{};
    // A fin: one half only, from the root upwards. Its own y axis points up and its upper side to the left (-y).
    bool vertical{};
    // Name of the surface that one end of this one lies on, such as a fin's on a tailplane. Only for a vertical surface.
    std::string joined_to{};
};
struct PlacedSurface {
    std::string name;
    Lattice lattice;             // moved to its place; the areas and the span are its own
    std::vector<double> width;   // per strip edge: the mean width of the strips beside it
    int body = -1;               // surfaces with the same number, if not negative, are joined
    int end = -1, edge = -1;     // of a surface joined to another: its strip edge at the joint, and that of the other
};
PlacedSurface place(const Surface& surface);
// All surfaces, with the joined ones attached: their end takes the nodes of the strip edge it lies on, also when that
// surface is turned, and the rest of them follows in proportion to height. Throws if an end does not fit or is not flat, or
// if two surfaces that are not joined to each other touch or cut each other.
std::vector<PlacedSurface> place(std::span<const Surface> surfaces);

// Part of the velocity of a wake's vortex line that another surface feels at distance d from it, for strips of width s
// beside the line. A row of lines stands for a smooth sheet. Close to a line its velocity has no bound, and the sheet's
// does. Joined surfaces feel each other's lines in full, as one surface does its own.
double wake_core(double distance, double width);

struct AircraftReference {
    double area{}, chord{}, span{};
    Vec3 point{};                  // the moments are about it
};
struct SurfaceStrip {
    Vec3 at{};                     // middle of its leading edge
    double chord{}, circulation{};
};
// Coefficients as in WingSolution, all on the same reference.
struct SurfaceLoads {
    WingForces force;              // near field. Joined surfaces share the force on their common edge
    Vec3 moment{};
    std::vector<double> circulation;   // per panel
    std::vector<SurfaceStrip> strips;
};
struct AircraftSolution {
    double alpha{}, beta{};
    WingForces near_field;         // the sum of the surfaces'
    WingForces far_field;          // from all wakes together
    Vec3 moment{};
    std::vector<SurfaceLoads> surfaces;
};
// Solves for the circulation, or uses `circulation` (one value per panel, surface after surface) if given.
AircraftSolution solve_aircraft(std::span<const PlacedSurface> surfaces, double alpha_degrees, double beta_degrees,
                                const AircraftReference& reference, std::span<const double> circulation = {});

// Change of the loads per degree. The wakes turn with the stream, so it is a central difference of whole solutions.
struct LoadSlope {
    WingForces near_field, far_field;
    Vec3 moment{};
    Vec3 force{};              // of the near field along x, y, z, on the same area
};
struct Stability {
    static constexpr double step = 0.01;   // degrees
    LoadSlope alpha, beta;
    std::vector<std::optional<LoadSlope>> setting;   // per surface; a joined one has no setting of its own
    // Where the line through the reference point along x meets the point about which the pitching moment does
    // not change with incidence. None if the force along z does not change.
    std::optional<double> neutral_x;
};
Stability stability(std::span<const Surface> surfaces, double alpha_degrees, double beta_degrees, const AircraftReference& reference);

// The incidence and the setting of surface `turned` at which the far-field lift is `lift` and there is no pitching
// moment about the reference point. Starts from the settings given. Throws if it finds none.
struct Trim {
    static constexpr int max_passes = 20;
    static constexpr double tolerance = 1e-10;   // degrees, of the last correction: a load has units in it
    double alpha{}, setting{};
    int passes{};
    AircraftSolution solution;
};
Trim trim(std::vector<Surface> surfaces, std::size_t turned, double lift, double beta_degrees, const AircraftReference& reference);
}  // namespace aero
