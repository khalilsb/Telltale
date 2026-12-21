#include "aero/slipstream.hpp"
#include "aero/wing.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

// Closed-form and property checks of a wing in round slipstreams (#81). The checks against known flows and Lan (1974) are in
// verification/wing/slipstream.py.
namespace {
int failures = 0;
void check(bool ok, const std::string& what) {
    if (!ok) { std::cerr << "FAILED: " << what << '\n'; ++failures; }
}
constexpr double pi = std::numbers::pi;
using aero::Vec3;

aero::Wing rectangle(double semispan, double chord) {
    aero::Wing w;
    w.sections = {{0, 0, 0, chord}, {semispan, 0, 0, chord}};
    return w;
}

// A flat source panel against the same panel as many point sources, on and off its plane. The part of the velocity in the
// panel's plane had the wrong sign in the trials, which a test of the normal part alone does not see.
void source_panel() {
    const Vec3 a{0, 0, 0}, b{1, 0, 0}, c{1, 0.6, 0.1}, d{0, 0.6, 0.1};
    const Vec3 n{0, -0.1/std::sqrt(0.37), 0.6/std::sqrt(0.37)};
    double worst = 0;
    for (const Vec3& p : {Vec3{3, 0.3, 0.05}, Vec3{-2, 1.5, -1}, Vec3{0.5, 2.5, 0.2}, Vec3{0.5, 0.3, 2}, Vec3{4, -3, 1}}) {
        const int k = 400;
        Vec3 sum{};
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) {
                const double u = (i+0.5)/k, v = (j+0.5)/k;
                const Vec3 q{u, 0.6*v, 0.1*v}, r{p[0]-q[0], p[1]-q[1], p[2]-q[2]};
                const double l = std::sqrt(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]);
                for (int m = 0; m < 3; ++m) sum[m] += r[m]/(l*l*l);
            }
        const double area = std::sqrt(0.37);
        const Vec3 v = aero::source_panel_velocity(a, b, c, d, p);
        double error = 0, size = 0;
        for (int m = 0; m < 3; ++m) {
            const double ref = sum[m]*area/(k*k)/(4*pi);
            error += (v[m]-ref)*(v[m]-ref);
            size += ref*ref;
        }
        worst = std::max(worst, std::sqrt(error/size));
    }
    check(worst < 1e-5, "source panel against point sources: worst relative error " + std::to_string(worst));
    // Just off the middle of the panel the normal velocity is +1/2 on the side of its normal and -1/2 on the other.
    const Vec3 mid{0.5, 0.3, 0.05};
    for (double side : {1., -1.}) {
        const Vec3 p{mid[0]+side*1e-7*n[0], mid[1]+side*1e-7*n[1], mid[2]+side*1e-7*n[2]};
        const Vec3 v = aero::source_panel_velocity(a, b, c, d, p);
        const double normal = v[0]*n[0]+v[1]*n[1]+v[2]*n[2];
        check(std::abs(normal-0.5*side) < 1e-5, "source panel: normal velocity beside its middle is " + std::to_string(normal));
    }
}

// The cuts are strip edges on both halves, and the strips are symmetric with an edge at the root.
void cut_strips() {
    aero::LatticeSettings settings;
    settings.chordwise = 2;
    settings.spanwise = 40;
    const aero::Wing wing = rectangle(3, 1);
    const std::vector<aero::Slipstream> tubes{{1.6, 0.5, 1.3, 5, 5}};
    settings.cuts = aero::slipstream_cuts(wing, tubes, settings);
    check(settings.cuts == std::vector<double>{1.1, 2.1}, "cuts of a tube at 1.6 of radius 0.5");
    const auto lattice = aero::build_lattice(wing, settings);
    std::vector<double> y;
    for (int k = 0; k <= lattice.strips; ++k) y.push_back(lattice.node(0, k)[1]);
    for (double cut : {-2.1, -1.1, 1.1, 2.1})
        check(std::find(y.begin(), y.end(), cut) != y.end(), "a strip edge on the cut at " + std::to_string(cut));
    check(std::find(y.begin(), y.end(), 0.) != y.end(), "a strip edge at the root");
    double asymmetry = 0;
    for (std::size_t k = 0; k < y.size(); ++k) asymmetry = std::max(asymmetry, std::abs(y[k]+y[y.size()-1-k]));
    check(asymmetry < 1e-14, "strips with cuts are symmetric");
}

// With the free stream's speed in the tube there are no sources, and the lift is that of the same lattice without a tube.
void equal_speeds() {
    aero::LatticeSettings settings;
    settings.chordwise = 3;
    settings.spanwise = 30;
    const aero::Wing wing = rectangle(3, 1);
    const std::vector<aero::Slipstream> tubes{{0, 1, 1, 6, 14}};
    settings.cuts = aero::slipstream_cuts(wing, tubes, settings);
    const auto lattice = aero::build_lattice(wing, settings);
    const auto with = aero::solve_in_slipstreams(wing, lattice, tubes, 4);
    const auto without = aero::solve_wing(lattice, 4, 0);
    check(with.largest_source[0] == 0, "equal speeds: no sources");
    check(std::abs(with.wing.near_field.lift-without.near_field.lift) < 1e-12*std::abs(without.near_field.lift),
          "equal speeds: the lift of the lattice without a tube");
    double worst = 0;
    for (std::size_t k = 0; k < without.circulation.size(); ++k)
        worst = std::max(worst, std::abs(with.wing.circulation[k]-without.circulation[k]));
    check(worst < 1e-12, "equal speeds: the circulation of the lattice without a tube");
}

// A tube beside the middle has its mirror image, so the loads are symmetric; and a faster slipstream adds lift.
void mirror_image() {
    aero::LatticeSettings settings;
    settings.chordwise = 2;
    settings.spanwise = 40;
    const aero::Wing wing = rectangle(3, 1);
    const std::vector<aero::Slipstream> tubes{{1.5, 0.6, 1.3, 4, 8, 16, 16}};
    settings.cuts = aero::slipstream_cuts(wing, tubes, settings);
    const auto lattice = aero::build_lattice(wing, settings);
    const auto s = aero::solve_in_slipstreams(wing, lattice, tubes, 3);
    const auto& strips = s.wing.strips;
    double asymmetry = 0, largest = 0;
    for (std::size_t k = 0; k < strips.size(); ++k) {
        asymmetry = std::max(asymmetry, std::abs(strips[k].lift-strips[strips.size()-1-k].lift));
        largest = std::max(largest, std::abs(strips[k].lift));
    }
    check(asymmetry < 1e-11*largest, "a tube and its mirror image: symmetric strip loads");
    check(s.tube_panels == 2*16*16, "a tube and its mirror image: both have panels");
    check(s.largest_source.size() == 1 && s.largest_source[0] > 0, "the largest source of the tube as given");
    const auto alone = aero::solve_wing(lattice, 3, 0);
    check(s.wing.near_field.lift > alone.near_field.lift, "a faster slipstream adds lift");
    int inside = 0;
    for (double u : s.strip_speed) inside += u != 1;
    check(inside > 0 && inside%2 == 0, "strips inside the tube and its mirror image meet its speed");
}

// A narrow jet at 0.5 and 7.1 degrees, where the first code had a step: the wing is laid flat for the tubes, so the model
// stays linear. Limits in slipstream-limits.md, "Review of piece 1".
void incidence() {
    aero::LatticeSettings settings;
    settings.chordwise = 4;
    settings.spanwise = 40;
    const aero::Wing wing = rectangle(3, 1);
    std::vector<aero::Slipstream> jet{{1.5, 0.15, 1.3, 10, 10, 16, 16}}, still = jet;
    still[0].speed = 1;
    settings.cuts = aero::slipstream_cuts(wing, jet, settings);
    const auto lattice = aero::build_lattice(wing, settings);
    auto added = [&](double alpha) {
        return aero::solve_in_slipstreams(wing, lattice, jet, alpha).wing.near_field.lift
               /aero::solve_in_slipstreams(wing, lattice, still, alpha).wing.near_field.lift-1;
    };
    auto source = [&](double alpha) { return aero::solve_in_slipstreams(wing, lattice, jet, alpha).largest_source[0]/alpha; };
    const double low = added(0.5), high = added(7.1);
    check(std::abs(high/low-1) < 0.02, "a narrow jet: lift added at 7.1 deg over that at 0.5 deg, minus 1, is " + std::to_string(high/low-1));
    const double s0 = source(0.5), s1 = source(7.1);
    check(std::abs(s1/s0-1) < 0.01, "a narrow jet: largest source over the incidence at 7.1 deg against 0.5 deg, minus 1, is "
                                    + std::to_string(s1/s0-1));
}

void refused(const std::string& what, const std::function<void()>& f) {
    try {
        f();
        check(false, "refused: " + what);
    } catch (const std::invalid_argument&) {
    }
}

void bad_layouts() {
    aero::LatticeSettings settings;
    settings.spanwise = 40;   // mean strip width 0.15 on a span of 6
    const aero::Wing wing = rectangle(3, 1);
    auto cuts = [&](std::vector<aero::Slipstream> tubes, const aero::Wing& w) { return aero::slipstream_cuts(w, tubes, settings); };
    refused("one edge on the wing", [&] { cuts({{2.5, 1, 1.3, 1, 1}}, wing); });
    refused("a tube beside the wing", [&] { cuts({{5, 1, 1.3, 1, 1}}, wing); });
    refused("an edge within a strip width of the tip", [&] { cuts({{2, 0.9, 1.3, 1, 1}}, wing); });
    refused("a tube on the middle with its edge at the tip", [&] { cuts({{0, 3, 1.3, 1, 1}}, wing); });
    refused("a tube on the middle with its edge just beyond the tip", [&] { cuts({{0, 3.0001, 1.3, 1, 1}}, wing); });
    refused("a tube touching its mirror image", [&] { cuts({{0.5, 0.5, 1.3, 1, 1}}, wing); });
    refused("overlapping tubes", [&] { cuts({{0, 0.5, 1.3, 1, 1}, {1, 0.6, 1.3, 1, 1}}, wing); });
    refused("tubes closer than a strip width", [&] { cuts({{0, 0.5, 1.3, 1, 1}, {1.2, 0.6, 1.3, 1, 1}}, wing); });
    refused("a speed of zero", [&] { cuts({{0, 0.5, 0, 1, 1}}, wing); });
    refused("no length behind", [&] { cuts({{0, 0.5, 1.3, 1, 0}}, wing); });
    refused("panels around not a multiple of 4", [&] { cuts({{0, 0.5, 1.3, 1, 1, 18, 16}}, wing); });
    refused("an odd number of panels along", [&] { cuts({{0, 0.5, 1.3, 1, 1, 16, 15}}, wing); });
    aero::Wing dihedral = wing;
    dihedral.sections[1].z = 0.3;
    refused("dihedral across a tube", [&] { cuts({{0, 0.5, 1.3, 1, 1}}, dihedral); });
    aero::Wing twisted = wing;
    twisted.sections.insert(twisted.sections.begin()+1, aero::WingSection{1, 0, 0, 1, 2});
    refused("a change of twist across a tube", [&] { cuts({{1, 0.5, 1.3, 1, 1}}, twisted); });
    aero::LatticeSettings sections = settings;
    sections.spacing = aero::SpanSpacing::sections;
    refused("sections spacing", [&] { aero::slipstream_cuts(wing, std::vector<aero::Slipstream>{{0, 0.5, 1.3, 1, 1}}, sections); });
    aero::LatticeSettings half = settings;
    half.half = true;
    refused("a half wing", [&] { aero::slipstream_cuts(wing, std::vector<aero::Slipstream>{{0, 0.5, 1.3, 1, 1}}, half); });
    // A tube that holds the whole wing lies on its middle and needs no cuts.
    check(cuts({{0, 10, 1.3, 1, 1}}, wing).empty(), "a tube holding the whole wing needs no cuts");
}
}  // namespace

int main() {
    source_panel();
    cut_strips();
    equal_speeds();
    mirror_image();
    incidence();
    bad_layouts();
    if (failures) {
        std::cerr << failures << " check(s) failed\n";
        return 1;
    }
    std::cout << "all slipstream checks passed\n";
    return 0;
}
