#include "aero/aircraft.hpp"
#include <cmath>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

// Properties of several surfaces together. The comparisons with other methods are in verification/aircraft/.
namespace {
int failures = 0;
void check(bool ok, const std::string& what) {
    if (!ok) { std::cerr << "FAILED: " << what << '\n'; ++failures; }
}
bool near(double a, double b, double tolerance) { return std::abs(a-b) <= tolerance; }
using aero::Vec3;

const aero::Wing cranked{{{0, 0, 0, 1, 2}, {1, .2, .05, .8, 1}, {2.5, .7, .3, .4, -2}}, .03, .3};
aero::Surface surface(const char* name, aero::Wing wing, int chordwise, int spanwise, Vec3 position = {}, double setting = 0, bool vertical = false) {
    return {name, std::move(wing), {chordwise, spanwise}, position, setting, vertical};
}
aero::AircraftReference own(const aero::PlacedSurface& s, Vec3 point = {}) {
    return {s.lattice.area, s.lattice.mean_chord, s.lattice.span, point};
}
double worst(const aero::WingForces& a, const aero::WingForces& b) {
    return std::max({std::abs(a.lift-b.lift), std::abs(a.drag-b.drag), std::abs(a.side-b.side)});
}

void core() {
    check(aero::wake_core(0, 1) == 0 && near(aero::wake_core(1e-4, 1), 3e-8, 1e-12), "no velocity on a line of another surface");
    check(near(aero::wake_core(4, 1), 1, 4e-6) && aero::wake_core(7, 1) == 1, "the whole velocity beyond a few strip widths");
    // A row of lines whose strength grows in proportion to y: between -L and L the sheet's normal velocity at y = 0
    // is that of the continuous one, the integral of y/y, but for a small ripple. Poisson's summation gives the ripple.
    for (double shift : {0., .1, .25, .5}) {
        double sum = 0;
        for (int k = -200; k < 200; ++k) { const double y = k+shift+1e-9; sum += y/y*aero::wake_core(std::abs(y), 1); }
        const double k = 2*std::numbers::pi;
        check(near(sum, 400-std::sqrt(std::numbers::pi)*k*k*std::exp(-k*k/4)*std::cos(k*shift), 1e-6), "a row of lines stands for the sheet, shift "+std::to_string(shift)+": "+std::to_string(sum));
    }
}

void one_surface() {
    const auto placed = aero::place(surface("wing", cranked, 3, 14));
    const auto reference = own(placed, {.3, 0, -.5});
    const std::vector<aero::PlacedSurface> all{placed};
    for (double beta : {0., 7.}) {
        const auto mine = aero::solve_aircraft(all, 5, beta, reference);
        const auto wing = aero::solve_wing(aero::build_lattice(cranked, {3, 14}), 5, beta, reference.point);
        double largest = std::max(worst(mine.near_field, wing.near_field), worst(mine.far_field, wing.far_field));
        for (int k = 0; k < 3; ++k) largest = std::max(largest, std::abs(mine.moment[k]-wing.moment[k]));
        for (std::size_t k = 0; k < wing.circulation.size(); ++k)
            largest = std::max(largest, std::abs(mine.surfaces[0].circulation[k]-wing.circulation[k]));
        check(largest < 1e-13, "one surface alone is the wing: "+std::to_string(largest*1e12)+"e-12");
    }
}

// A fin in sideslip is the same plate, stood up, as a flat wing at that incidence.
void fin_alone() {
    const aero::Wing half{{{0, 0, 0, 1}, {1, 0, 0, 1}}}, fin{{{0, 0, 0, 1}, {2, 0, 0, 1}}};
    for (double setting : {0., 3.}) {
        const auto placed = aero::place(surface("fin", fin, 2, 12, {1, 0, 4}, setting, true));
        const auto s = aero::solve_aircraft(std::vector{placed}, 0, 6, own(placed));
        const auto flat = aero::solve_wing(aero::build_lattice(half, {2, 12}), 6+setting, 0);
        check(near(s.far_field.side, -flat.far_field.lift, 1e-13) && near(s.far_field.drag, flat.far_field.drag, 1e-13),
              "fin in sideslip as a flat wing at that incidence");
        check(near(s.near_field.side, -flat.near_field.lift, 1e-13) && near(s.near_field.lift, 0, 1e-13), "the same in the near field");
        check(s.moment[0] > 0 && s.moment[2] < 0, "a fin above and behind the reference point");
    }
}

std::vector<aero::Surface> aircraft(Vec3 tail) {
    const aero::Wing tailplane{{{0, 0, 0, .6}, {1, .1, 0, .4}}}, fin{{{0, 0, 0, .9}, {1.2, .5, 0, .6}}};
    return {surface("wing", cranked, 3, 14), surface("tailplane", tailplane, 2, 10, tail, -1),
            surface("fin", fin, 2, 7, {tail[0]-.5, 0, tail[2]-1.2}, 0, true)};
}
std::vector<aero::PlacedSurface> place(const std::vector<aero::Surface>& all) {
    std::vector<aero::PlacedSurface> out;
    for (const auto& s : all) out.push_back(aero::place(s));
    return out;
}

void together() {
    const auto placed = place(aircraft({5, 0, 1.3}));
    const aero::AircraftReference reference = own(placed[0], {.5, 0, 0});
    const auto right = aero::solve_aircraft(placed, 4, 5, reference), left = aero::solve_aircraft(placed, 4, -5, reference);
    check(near(right.far_field.lift, left.far_field.lift, 1e-13) && near(right.far_field.side, -left.far_field.side, 1e-13)
          && near(right.moment[0], -left.moment[0], 1e-13) && near(right.moment[1], left.moment[1], 1e-13)
          && near(right.moment[2], -left.moment[2], 1e-13), "sideslip to the other side mirrors the loads");
    aero::WingForces sum{};
    for (const auto& s : right.surfaces) { sum.lift += s.force.lift; sum.drag += s.force.drag; sum.side += s.force.side; }
    check(worst(sum, right.near_field) < 1e-14, "the surfaces' forces add up");
    const auto straight = aero::solve_aircraft(placed, 4, 0, reference);
    check(near(straight.surfaces[2].force.side, 0, 1e-13), "no side force on the fin without sideslip");
    // The wing lowers the incidence of the tail.
    const auto alone = aero::solve_aircraft(std::span(placed).subspan(1), 4, 0, reference);
    check(straight.surfaces[1].force.lift < alone.surfaces[0].force.lift-1e-3, "downwash at the tail");
    // At given circulation the far-field drag does not depend on where the surfaces are along the stream (Munk).
    std::vector<double> gamma;
    for (const auto& s : straight.surfaces) gamma.insert(gamma.end(), s.circulation.begin(), s.circulation.end());
    const Vec3 t = aero::freestream(4, 0);
    auto behind = aircraft({5, 0, 1.3});
    for (std::size_t k : {1, 2}) for (int i = 0; i < 3; ++i) behind[k].position[i] += 30*t[i];
    const auto moved = aero::solve_aircraft(place(behind), 4, 0, reference, gamma);
    check(near(moved.far_field.drag/straight.far_field.drag, 1, 1e-11), "Munk's stagger theorem");
}

void far_apart() {
    const auto a = aircraft({5, 0, 1.3});
    for (Vec3 away : {Vec3{0, 5e4, 0}, Vec3{0, 0, 5e4}}) {
        auto b = a[1];
        b.position = away;
        const auto both = place({a[0], b});
        const auto reference = own(both[0]);
        const auto s = aero::solve_aircraft(both, 4, 3, reference);
        const auto first = aero::solve_aircraft(std::span(both).first(1), 4, 3, reference), second = aero::solve_aircraft(std::span(both).last(1), 4, 3, reference);
        check(worst(s.surfaces[0].force, first.near_field) < 1e-8 && worst(s.surfaces[1].force, second.near_field) < 1e-8, "far apart, the surfaces do not feel each other");
        check(near(s.far_field.drag, first.far_field.drag+second.far_field.drag, 1e-9), "far apart, the drags add up");
    }
}

void stability_and_trim() {
    const auto all = aircraft({5, 0, 1.3});
    const auto placed = place(all);
    const aero::AircraftReference reference = own(placed[0], {.5, 0, .1});
    const auto s = aero::stability(all, 4, 0, reference);
    // About the neutral point the pitching moment does not change with incidence.
    auto about = reference;
    about.point[0] = s.neutral_x.value();
    const auto there = aero::stability(all, 4, 0, about);
    check(std::abs(there.alpha.moment[1]) < 1e-10 && std::abs(s.alpha.moment[1]) > 1e-3, "no change of moment about the neutral point");
    check(*s.neutral_x > reference.point[0], "the tail puts the neutral point behind the reference point");
    // Sideslip changes nothing but side force, roll and yaw, to first order, and the fin turns the nose into the wind.
    check(near(s.beta.near_field.lift, 0, 1e-10) && near(s.beta.moment[1], 0, 1e-10) && s.beta.moment[2] < -1e-4 && s.beta.near_field.side < -1e-4,
          "sideslip of a symmetric aircraft");
    // Turning the tail up lowers the nose. Turning the fin leaves the lift alone.
    check(s.setting.size() == 3 && s.setting[1].moment[1] < -1e-3 && near(s.setting[2].near_field.lift, 0, 1e-9), "settings of the surfaces");
    const auto t = aero::trim(all, 1, .5, 0, reference);
    auto again = all;
    again[1].setting = t.setting;
    const auto check_run = aero::solve_aircraft(place(again), t.alpha, 0, reference);
    check(near(check_run.far_field.lift, .5, 1e-10) && near(check_run.moment[1], 0, 1e-10) && t.passes < 8,
          "trimmed, in "+std::to_string(t.passes)+" passes");
    auto refused = [&](std::size_t k) { try { aero::trim(all, k, .5, 0, reference); } catch (const std::exception&) { return true; } return false; };
    check(refused(2) && refused(3), "a fin or a missing surface cannot trim");
}

// The wake meets the control points of the tail head on, and nothing jumps.
void through_the_wake() {
    const aero::Wing flat{{{0, 0, 0, 1}, {3, 0, 0, 1}}}, small{{{0, 0, 0, .4}, {1, 0, 0, .4}}};
    double before = 0, change = 0, least = 1e9, most = -1e9;
    for (int k = -60; k <= 60; ++k) {
        const auto placed = place({surface("wing", flat, 1, 20, {}, 4), surface("tail", small, 1, 12, {6, 0, 5e-3*k}, 4)});
        const double lift = aero::solve_aircraft(placed, 0, 0, own(placed[1])).surfaces[1].force.lift;
        if (k > -60) change = std::max(change, std::abs(lift-before));
        before = lift;
        least = std::min(least, lift);
        most = std::max(most, lift);
    }
    check(change < .02*most && least > 0 && most < 2*least, "the tail's lift changes smoothly through the wake: step "
          +std::to_string(change)+", from "+std::to_string(least)+" to "+std::to_string(most));
}
}  // namespace

int main() {
    core();
    one_surface();
    fin_alone();
    together();
    far_apart();
    stability_and_trim();
    through_the_wake();
    if (failures) return 1;
    std::cout << "several surfaces: all checks passed\n";
}
