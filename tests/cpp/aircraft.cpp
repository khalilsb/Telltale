#include "aero/aircraft.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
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
    return {name, std::move(wing), {chordwise, spanwise}, position, setting, vertical, {}};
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
    std::vector<aero::Surface> out{surface("wing", cranked, 3, 14), surface("tailplane", tailplane, 2, 10, tail, -1),
                                   surface("fin", fin, 2, 7, {tail[0]-.5, 0, tail[2]-1.2}, 0, true)};
    out[2].joined_to = "tailplane";
    return out;
}
std::vector<aero::PlacedSurface> place(const std::vector<aero::Surface>& all) {
    return aero::place(std::span<const aero::Surface>(all));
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
    for (int k = 0; k < 3; ++k) {
        double moment = 0;
        for (const auto& s : right.surfaces) moment += s.moment[k];
        check(near(moment, right.moment[k], 1e-14), "the surfaces' moments add up");
    }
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
    // Turning the tail up lowers the nose. The fin is joined to it, so it has no setting of its own.
    check(s.setting.size() == 3 && s.setting[0] && s.setting[1]->moment[1] < -1e-3 && !s.setting[2], "settings of the surfaces");
    const auto t = aero::trim(all, 1, .5, 0, reference);
    auto again = all;
    again[1].setting = t.setting;
    const auto check_run = aero::solve_aircraft(place(again), t.alpha, 0, reference);
    check(near(check_run.far_field.lift, .5, 1e-10) && near(check_run.moment[1], 0, 1e-10) && t.passes < 8,
          "trimmed, in "+std::to_string(t.passes)+" passes");
    // The same state, whatever the unit of length and the reference.
    auto small = all;
    for (auto& one : small) {
        for (auto& section : one.wing.sections) for (double* v : {&section.y, &section.x_leading, &section.z, &section.chord}) *v *= 1000;
        for (double& v : one.position) v *= 1000;
    }
    const auto units = aero::trim(small, 1, .5*reference.area*1e6, 0, {1, 1, 1, {500, 0, 100}});
    check(near(units.setting, t.setting, 1e-8) && near(units.alpha, t.alpha, 1e-8), "trimmed in other units");
    auto steep = all;
    steep[1].setting = 89.995;
    auto names_it = [](auto&& run) {
        try { run(); } catch (const std::invalid_argument& e) { return std::string(e.what()).find("derivatives turn \"tailplane\"") != std::string::npos; }
        return false;
    };
    check(names_it([&] { aero::stability(steep, 4, 0, reference); }), "derivatives without room for the step");
    check(names_it([&] { aero::trim(steep, 1, .5, 0, reference); }), "trim without room for the step");
    auto refused = [&](std::size_t k) { try { aero::trim(all, k, .5, 0, reference); } catch (const std::exception&) { return true; } return false; };
    check(refused(2) && refused(3), "a fin or a missing surface cannot trim");
}

// A fin cut in two and joined again is the whole fin.
void cut_in_two() {
    const auto plate = [](std::vector<double> edges) {
        aero::Wing out;
        for (double y : edges) out.sections.push_back({y-edges[0], 0, 0, 1});
        return out;
    };
    const std::vector<double> low{0, .2, .5, .8, 1}, high{1, 1.5, 2};
    auto fin = [&](const char* name, std::vector<double> edges) {
        auto out = surface(name, plate(edges), 3, 0, {0, 0, edges[0]}, 0, true);
        out.lattice.spacing = aero::SpanSpacing::sections;
        return out;
    };
    const auto whole = place({fin("whole", {0, .2, .5, .8, 1, 1.5, 2})});
    const auto reference = own(whole[0], {.3, 0, .2});
    for (const char* guest : {"high", "low"}) {
        std::vector<aero::Surface> parts{fin("low", low), fin("high", high)};
        parts[parts[0].name == guest ? 0 : 1].joined_to = parts[0].name == guest ? "high" : "low";
        const auto a = aero::solve_aircraft(whole, 2, 5, reference), b = aero::solve_aircraft(place(parts), 2, 5, reference);
        double largest = std::max(worst(a.near_field, b.near_field), worst(a.far_field, b.far_field));
        for (int k = 0; k < 3; ++k) largest = std::max(largest, std::abs(a.moment[k]-b.moment[k]));
        check(largest < 1e-13, std::string("a fin cut in two, ")+guest+" joined to the other: "+std::to_string(largest*1e12)+"e-12");
    }
}

void joint() {
    auto all = aircraft({5, 0, 1.3});
    all[1].setting = -6;
    const auto placed = place(all);
    const auto &tail = placed[1].lattice, &fin = placed[2].lattice;
    for (int i = 0; i <= fin.rows; ++i) check(fin.node(i, fin.strips) == tail.node(i, tail.strips/2), "the fin's end follows the tailplane");
    const auto flat = aero::place(all[2]).lattice;
    for (int i = 0; i <= fin.rows; ++i) check(fin.node(i, 0) == flat.node(i, 0), "its foot stays where it is");
    bool inside = true;
    for (const auto& p : fin.panels) {
        const double top = .25*fin.node(p.row, fin.strips)[2]+.75*fin.node(p.row+1, fin.strips)[2];
        inside = inside && p.control[2] < top && p.control[1] == 0;
    }
    check(inside, "the fin's control points stay below its end");
    auto refused = [](std::vector<aero::Surface> s, const std::string& why) {
        try { place(s); } catch (const std::invalid_argument& e) { return std::string(e.what()).find(why) != std::string::npos; }
        return false;
    };
    const auto good = aircraft({5, 0, 1.3});
    auto changed = [&good](auto&& change) { auto s = good; change(s); return s; };
    check(refused(changed([](auto& s) { s[2].joined_to.clear(); }), "joined_to"), "an end on a surface without a joint");
    check(refused(changed([](auto& s) { s[2].joined_to = "none"; }), "none"), "a joint to nothing");
    check(refused(changed([](auto& s) { s[2].joined_to = "fin"; }), "fin"), "a joint to itself");
    check(refused(changed([](auto& s) { s[2].joined_to = "wing"; s[2].lattice.chordwise = 3; }), "neither end"), "a joint to a surface elsewhere");
    check(refused(changed([](auto& s) { s[2].position[2] -= .2; }), "neither end"), "an end that does not meet the tailplane");
    check(refused(changed([](auto& s) { s[2].setting = 1; }), "setting"), "a joined surface with a setting");
    check(refused(changed([](auto& s) { s[2].lattice.chordwise = 3; }), "chord"), "rows that do not match");
    check(refused(changed([](auto& s) { s[1].joined_to = "fin"; s[2].joined_to.clear(); }), "vertical"), "a tailplane joined to a fin");
    check(refused(changed([](auto& s) { auto twin = s[0]; twin.name = "twin"; s.push_back(twin); }), "same place"), "a surface given twice");

    auto accepted = [](const std::vector<aero::Surface>& s, const std::string& what) {
        try { place(s); } catch (const std::invalid_argument& e) { check(false, what+": "+e.what()); }
    };
    // Every row of the fin follows evenly, forward as well as up, and the normals stay square to its panels.
    all[1].setting = 20;
    all[2].lattice.spanwise = 30;
    all[2].wing.sections[1].z = -.3;   // cant
    all[2].position[1] = -.3;
    accepted(all, "a canted fin");
    const auto bent = place(all);
    const auto& l = bent[2].lattice;
    bool even = true, square = true;
    for (int i = 0; i <= l.rows; ++i)
        for (int j = 1; j < l.strips; ++j) {
            const auto a = l.node(i, j-1), b = l.node(i, j), c = l.node(i, j+1);
            even = even && near((b[0]-a[0])/(b[2]-a[2]), (c[0]-b[0])/(c[2]-b[2]), 1e-9);
        }
    for (const auto& p : l.panels) {
        const auto a = l.node(p.row, p.strip), b = l.node(p.row, p.strip+1), c = l.node(p.row+1, p.strip+1), d = l.node(p.row+1, p.strip);
        double one = 0, two = 0;
        for (int k = 0; k < 3; ++k) { one += (c[k]-a[k])*p.normal[k]; two += (b[k]-d[k])*p.normal[k]; }
        square = square && near(one, 0, 1e-13) && near(two, 0, 1e-13);
    }
    check(even, "the rows of a fin stay straight when the tailplane turns");
    check(square, "the normals of a canted fin turn with its panels");

    // Contact without a joint.
    const auto flat_wing = [](double camber, double twist) {
        aero::Wing w;
        w.sections = {{0, 0, 0, 1, twist}, {3, 0, 0, 1, twist}};
        w.camber = camber;
        return w;
    };
    aero::Wing plate;
    plate.sections = {{0, 0, 0, 1}, {1, 0, 0, 1}};
    auto pair = [&](const aero::Wing& host, aero::Vec3 at, bool joined) {
        std::vector<aero::Surface> s{surface("host", host, 4, 12), surface("fin", plate, 4, 6, at, 0, true)};
        if (joined) s[1].joined_to = "host";
        return s;
    };
    accepted(pair(flat_wing(.04, 0), {0, 0, 0}, true), "a fin on a cambered wing");   // only the edges have to meet
    accepted(pair(flat_wing(0, 2), {0, 0, 0}, true), "a fin on a twisted wing");
    // The joint would flatten a fin with a shape of its own.
    auto shaped = [&](double camber, double twist, double lean, double host_camber) {
        auto s = pair(flat_wing(host_camber, 0), {0, 0, 0}, true);
        s[1].wing.camber = camber;
        for (auto& section : s[1].wing.sections) section.twist = twist;
        s[1].wing.sections[1].z = lean;
        return s;
    };
    accepted(shaped(0, 0, -1, 0), "a fin that leans on a flat wing");
    for (const auto& s : {shaped(.02, 0, 0, 0), shaped(0, 2, 0, 0), shaped(0, -1, 0, 0), shaped(0, 0, -1, .04)}) check(refused(s, "at the joint"), "a fin that is not flat at the joint");
    // The end may be up to 5% of the chord beside the strip edge, or above it.
    auto beside = shaped(0, 0, 0, 0);
    beside[1].position[1] = .03;
    accepted(beside, "a fin a little beside the strip edge");
    beside = shaped(0, 0, -1, 0);
    beside[1].position[2] = .03;
    accepted(beside, "a fin that leans, a little above the wing");
    // A low fin has both ends near the wing. The one that touches it is joined.
    for (double height : {.03, .045})
        for (double below : {0., 1.}) {
            auto low = pair(flat_wing(0, 0), {0, 0, -below*height}, true);
            low[1].wing.sections[1].y = height;
            accepted(low, "a low fin, hanging "+std::to_string(below));
            const auto p = place(low);
            check(p[1].end == (below > 0 ? p[1].lattice.strips : 0), "the end of a low fin that touches the wing is joined");
        }
    // Washout and dihedral: a strip edge beside the tip can fit better than the tip itself.
    for (double height : {.4, 1.5})
        for (int strips : {40, 80, 120, 160}) {
            const aero::Wing wing{{{0, 0, 0, 2.57}, {4.9, 0, 0, 2.57}, {12.28, .3, .32, 1.41, -2}}, .02, .4}, small{{{0, 0, 0, 1.41}, {height, 0, 0, 1.41}}};
            std::vector<aero::Surface> s{surface("wing", wing, 4, strips), surface("left", small, 4, 8, {.3, -12.28, .32}, 0, true), surface("right", small, 4, 8, {.3, 12.28, .32}, 0, true)};
            s[1].joined_to = s[2].joined_to = "wing";
            accepted(s, "winglets on the example's wing");
            const auto p = place(s);
            check(p[1].edge == 0 && p[2].edge == strips, "a winglet is joined at the tip, "+std::to_string(strips)+" strips");
        }
    accepted(pair(flat_wing(0, 0), {0, 0, .05}, false), "a gap");
    accepted(pair(flat_wing(0, 0), {1.1, 0, -.5}, false), "a fin behind the wing");
    for (const auto& s : {pair(flat_wing(.04, 0), {0, 0, 0}, false), pair(flat_wing(0, 2), {0, 0, 0}, false), pair(flat_wing(0, 0), {0, .1, 0}, false),
                          pair(flat_wing(0, 0), {.6, 0, 0}, false), pair(flat_wing(0, 0), {0, 0, -.37}, false)})
        check(refused(s, "host"), "a fin that touches or passes through a wing without a joint");
    auto between = pair(flat_wing(0, 0), {0, 0, 0}, true);
    between.push_back(surface("upper", flat_wing(0, 0), 4, 12, {0, 0, 1}));
    check(refused(between, "upper"), "a fin between two surfaces");
    auto crossed = std::vector<aero::Surface>{surface("flat", flat_wing(0, 0), 4, 12, {0, 0, .2}), surface("steep", flat_wing(0, 0), 4, 12, {0, 0, 0}, -30)};
    check(refused(crossed, "steep"), "two wings through each other");
    for (double shift : {.3, .5, 1.}) {   // in one plane, and at 1 the trailing edge on the other's leading edge
        crossed = {surface("front", flat_wing(0, 0), 4, 12), surface("rear", plate, 4, 6, {shift, 0, 0})};
        check(refused(crossed, "rear"), "two wings in one plane on each other, shift "+std::to_string(shift));
        auto fins = std::vector<aero::Surface>{surface("front", plate, 4, 6, {}, 0, true), surface("rear", plate, 4, 6, {shift, 0, .2}, 0, true)};
        fins[1].wing.sections[1].y = .6;
        check(refused(fins, "rear"), "two fins in one plane on each other, shift "+std::to_string(shift));
        if (shift < 1) continue;
        crossed[1].position[0] = fins[1].position[0] = 1.02;
        accepted(crossed, "two wings behind each other");
        accepted(fins, "two fins behind each other");
    }
    auto line = std::vector<aero::Surface>{surface("lower", plate, 2, 4, {}, 0, true), surface("upper", plate, 2, 4, {0, 0, 1.015}, 0, true)};
    accepted(line, "two fins in line with a gap");
    line[1].position[2] = 1.005;
    check(refused(line, "upper"), "two fins in line that almost touch");
    // A fin above and one below may share a strip edge. Two fins that stand on one surface must not touch.
    auto two = pair(flat_wing(0, 0), {0, 0, 0}, true);
    two.push_back(two[1]);
    two[2].name = "other";
    two[2].position = {0, 0, -1};
    accepted(two, "a fin above and one below");
    two[2].position = {0, 0, 0};
    two[2].wing.sections[1].y = .6;
    check(refused(two, "same side"), "two fins on the same side of one strip edge");
    const double edge = place(two = {two[0]})[0].lattice.node(0, 8)[1];
    for (double lean : {.3, 1., 1.4}) {   // apart, meeting at their tips, and crossed
        auto pairs = pair(flat_wing(0, 0), {0, edge, 0}, true);
        pairs.push_back(pairs[1]);
        pairs[2].name = "other";
        pairs[2].position = {0, -edge, 0};
        pairs[1].wing.sections[1].z = lean*edge;   // its upper side points to -y
        pairs[2].wing.sections[1].z = -lean*edge;
        if (lean < 1) accepted(pairs, "two fins that lean towards each other");
        else check(refused(pairs, "other"), "two fins on one wing that touch, lean "+std::to_string(lean));
    }
    // The tip of a swept wing that turns leaves the fin, which stands where the tip was.
    auto clear = pair(flat_wing(0, 0), {5, 3, 0}, false);
    clear[0].wing.sections[1].x_leading = 5;
    check(refused(clear, "host"), "a fin on the tip of a swept wing without a joint");
    clear[0].setting = 5;
    accepted(clear, "the same fin with the wing turned away from it");
    auto tip = pair(flat_wing(0, 0), {0, 0, 0}, true);
    tip[0].wing.sections[1].x_leading = 5;
    tip[1].position = {5, 3, 0};
    tip[1].wing.sections[1].y = .4;
    accepted(tip, "a fin on the tip of a swept wing");
    tip[0].setting = 5;
    check(refused(tip, "height"), "a short fin far from the axis of the wing that turns");
}

// Two upright winglets: the load of each, and not only the whole, settles with more strips.
void winglets() {
    const aero::Wing flat{{{0, 0, 0, 1}, {3, 0, 0, 1}}}, small{{{0, 0, 0, 1}, {.5, 0, 0, 1}}};
    double first = 0;
    for (int n : {1, 2}) {
        std::vector<aero::Surface> all{surface("wing", flat, 2, 16*n), surface("left", small, 2, 5*n, {0, -3, 0}, 0, true), surface("right", small, 2, 5*n, {0, 3, 0}, 0, true)};
        all[1].joined_to = all[2].joined_to = "wing";
        const auto placed = place(all);
        const auto s = aero::solve_aircraft(placed, 5, 0, own(placed[0]));
        const double side = s.surfaces[2].force.side;
        if (n > 1) check(near(side/first, 1, .05), "side force of a winglet with twice the strips: "+std::to_string(side/first));
        first = side;
        check(near(s.surfaces[1].force.side, -side, 1e-13) && side*(s.surfaces[2].strips[0].circulation) < 0, "the winglets mirror each other");
        check(std::abs(s.surfaces[2].force.lift) < .1*std::abs(side), "an upright winglet has no pressure that lifts");
    }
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
    cut_in_two();
    joint();
    winglets();
    through_the_wake();
    if (failures) return 1;
    std::cout << "several surfaces: all checks passed\n";
}
