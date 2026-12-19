#include "aero/wing.hpp"
#include "aero/coupled_section.hpp"
#include <cmath>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

// Closed-form and property checks of the vortex lattice. The accuracy checks
// against lifting-line theory are in verification/wing/.
namespace {
int failures = 0;
void check(bool ok, const std::string& what) {
    if (!ok) { std::cerr << "FAILED: " << what << '\n'; ++failures; }
}
bool near(double a, double b, double tolerance) { return std::abs(a-b) <= tolerance; }
constexpr double pi = std::numbers::pi;
using aero::Vec3;

void segments() {
    // Perpendicular bisector of a segment along +y, half-length L, at distance d on +x.
    const double L = 0.7, d = 0.3;
    const Vec3 v = aero::segment_velocity({0, -L, 0}, {0, L, 0}, {d, 0, 0});
    const double expected = 1/(4*pi*d)*2*L/std::sqrt(L*L+d*d);
    check(near(v[2], -expected, 1e-14) && near(v[0], 0, 1e-15) && near(v[1], 0, 1e-15),
          "segment on its bisector: magnitude and right-hand direction");
    // Beside the start of a semi-infinite line along +x: half an infinite line's speed.
    const Vec3 w = aero::semi_infinite_velocity({0, 0, 0}, {1, 0, 0}, {0, d, 0});
    check(near(w[2], 1/(4*pi*d), 1e-14), "semi-infinite line beside its start");
    const Vec3 far = aero::semi_infinite_velocity({0, 0, 0}, {1, 0, 0}, {1e7, d, 0});
    check(near(far[2], 1/(2*pi*d), 1e-6), "semi-infinite line far downstream");
    // A long segment approaches the semi-infinite line.
    const Vec3 s = aero::segment_velocity({0, 0, 0}, {1e9, 0, 0}, {0.4, d, 0.1});
    const Vec3 t = aero::semi_infinite_velocity({0, 0, 0}, {1, 0, 0}, {0.4, d, 0.1});
    check(near(s[1], t[1], 1e-8) && near(s[2], t[2], 1e-8), "long segment against semi-infinite line");
    // On the line itself, and beyond its ends, a segment induces nothing.
    const Vec3 on = aero::segment_velocity({0, 0, 0}, {1, 0, 0}, {0.5, 0, 0});
    const Vec3 beyond = aero::segment_velocity({0, 0, 0}, {1, 0, 0}, {2, 0, 0});
    check(on == Vec3{} && beyond == Vec3{}, "no velocity on a segment's line");
}

// Elliptic circulation on cosine strips: the Trefftz plane must give e = 1.
void trefftz_elliptic() {
    const int n = 400;
    const double b = 2;
    std::vector<Vec3> trace;
    std::vector<double> g, fraction;
    for (int k = 0; k <= n; ++k) trace.push_back({1, -std::cos(pi*k/n), 0});
    for (int j = 0; j < n; ++j) {
        const double y = -std::cos(pi*(j+0.5)/n);
        g.push_back(std::sqrt(1-y*y));
        fraction.push_back((y-trace[j][1])/(trace[j+1][1]-trace[j][1]));
    }
    // At the cosine midpoints the discrete downwash of this load is exactly uniform.
    const auto f = aero::trefftz(trace, g, {1, 0, 0}, fraction);
    const double e = 2*f.lift*f.lift/(pi*b*b*f.drag);
    check(near(e, 1, 1e-12), "Trefftz plane, elliptic circulation: e = " + std::to_string(e));
    check(near(f.lift, pi*b/4, 1e-5), "Trefftz plane, elliptic circulation: lift");
    // At the strip midpoints it is not: e is above 1 by about 0.3% here.
    const auto m = aero::trefftz(trace, g, {1, 0, 0});
    check(2*m.lift*m.lift/(pi*b*b*m.drag) > 1.001, "Trefftz plane at strip midpoints");
    check(near(f.side, 0, 1e-12), "Trefftz plane, planar wake: no side force");
}

aero::Wing rectangle(double semi, double twist = 0) {
    return {{{0, 0, 0, 1, twist}, {semi, 0, 0, 1, twist}}, 0, 0.4};
}

void symmetry_and_consistency() {
    aero::Wing wing = rectangle(3);
    wing.sections[1].x_leading = 1;    // swept
    wing.sections[1].z = 0.3;          // dihedral
    wing.sections[1].chord = 0.5;      // tapered
    wing.camber = 0.02;
    const auto lattice = aero::build_lattice(wing, {4, 24, aero::SpanSpacing::cosine});
    check(lattice.panels.size() == 96, "lattice size");
    const auto s = aero::solve_wing(lattice, 4, 0);
    double asymmetry = 0, largest = 0;
    for (int i = 0; i < lattice.rows; ++i)
        for (int j = 0; j < lattice.strips; ++j) {
            const double a = s.circulation[i*lattice.strips+j];
            const double m = s.circulation[i*lattice.strips+lattice.strips-1-j];
            asymmetry = std::max(asymmetry, std::abs(a-m));
            largest = std::max(largest, std::abs(a));
        }
    check(asymmetry <= 1e-12*largest, "mirror-symmetric circulation at zero sideslip");
    check(near(s.near_field.side, 0, 1e-12) && near(s.far_field.side, 0, 1e-12), "no side force at zero sideslip");
    check(near(s.near_field.lift, s.far_field.lift, 0.01*s.far_field.lift), "near- and far-field lift");
    // The strip loads, tips included, add up to the wing's near-field lift.
    double strip_sum = 0;
    for (const auto& strip : s.strips) strip_sum += strip.lift;
    check(near(strip_sum/lattice.area, s.near_field.lift, 1e-12*std::abs(s.near_field.lift)),
          "strip lifts sum to the near-field lift");
    // Prescribing the solved circulation gives the same loads.
    const auto p = aero::solve_wing(lattice, 4, 0, {}, std::span<const double>(s.circulation));
    check(p.far_field.lift == s.far_field.lift && p.near_field.drag == s.near_field.drag, "prescribed circulation");
    // Sideslip reverses the side force and the rolling moment.
    const auto plus = aero::solve_wing(lattice, 4, 5), minus = aero::solve_wing(lattice, 4, -5);
    check(near(plus.far_field.side, -minus.far_field.side, 1e-10) && plus.far_field.side != 0,
          "side force odd in sideslip");
    check(near(plus.moment[0], -minus.moment[0], 1e-10), "rolling moment odd in sideslip");
    check(near(plus.far_field.lift, minus.far_field.lift, 1e-10), "lift even in sideslip");
}

// A narrow strip on a swept, twisted wing, and the same wing far from the origin: the
// near-field lift must stay with the far-field lift. A segment evaluated at its own
// midpoint once gave forces of order 1e4 here.
void narrow_strips_and_offsets() {
    auto section = [](double y, double offset) {
        return aero::WingSection{y, offset+0.9*y, -0.06*y, 1-0.3*y, -4.52*y};
    };
    for (double offset : {0., 1000.}) {
        const aero::Wing wing{{section(0, offset), section(0.9, offset), section(0.9+1e-6, offset),
                               section(1, offset)}, 0, 0.4};
        const auto s = aero::solve_wing(aero::build_lattice(wing, {4, 0, aero::SpanSpacing::sections}), 5, 0);
        check(near(s.near_field.lift, s.far_field.lift, 0.01*s.far_field.lift),
              "near-field lift with a strip of 1e-6 chord, offset " + std::to_string(offset));
        const auto c = aero::solve_wing(aero::build_lattice({{section(0, offset), section(1, offset)}, 0, 0.4},
                                                            {4, 160, aero::SpanSpacing::cosine}), 5, 0);
        check(near(c.near_field.lift, c.far_field.lift, 0.01*c.far_field.lift),
              "near-field lift, cosine 160 x 4, offset " + std::to_string(offset));
    }
}

void flat_wing_at_zero_incidence() {
    const auto lattice = aero::build_lattice(rectangle(2), {3, 10, aero::SpanSpacing::cosine});
    const auto s = aero::solve_wing(lattice, 0, 0);
    double largest = 0;
    for (double g : s.circulation) largest = std::max(largest, std::abs(g));
    check(largest < 1e-14, "a flat wing at zero incidence carries no circulation");
}

void bad_input() {
    bool threw = false;
    try { aero::build_lattice(rectangle(2), {3, 9, aero::SpanSpacing::cosine}); }
    catch (const std::invalid_argument&) { threw = true; }
    check(threw, "odd spanwise count is rejected");
    threw = false;
    try { aero::build_lattice({{{0.1, 0, 0, 1, 0}, {2, 0, 0, 1, 0}}, 0, 0.4}, {}); }
    catch (const std::invalid_argument&) { threw = true; }
    check(threw, "a wing must start at the root");
    threw = false;
    try { aero::build_lattice({{{0, 0, 0, 1, 0}, {1e-9, 0, 0, 1, 0}, {2, 0, 0, 1, 0}}, 0, 0.4},
                              {1, 0, aero::SpanSpacing::sections}); }
    catch (const std::invalid_argument&) { threw = true; }
    check(threw, "a strip narrower than 1e-8 of the chord is rejected");
    threw = false;
    try { aero::build_lattice(rectangle(2), {100, 100, aero::SpanSpacing::cosine}); }
    catch (const std::invalid_argument&) { threw = true; }
    check(threw, "more than 8192 panels is rejected");
}

// Layers that displace nothing must give the one-way wing, whether or not they stay attached: at the
// true speed of the trailing edge they do not. A wing lowered evenly is the wing at a lower incidence.
void coupled_wing() {
    aero::Wing wing = rectangle(3);
    wing.sections[1].x_leading = 0.5;
    wing.sections[1].z = 0.2;
    wing.sections[1].chord = 0.6;
    wing.camber = 0.02;
    const auto lattice = aero::build_lattice(wing, {3, 12, aero::SpanSpacing::cosine});
    const aero::DisplacedSection section(aero::naca_section(0.02, 0.4, 0.12, 200, aero::ShortestPanels{0.004, 0.002}), 0.5, 20);
    aero::StripLayerSettings layer;
    layer.reynolds = 6e6;
    layer.trip = 0.05;
    layer.transition_length = 0.01;
    layer.model = aero::TurbulentModel::energy_shear_lag;
    aero::CouplingSettings none;
    none.strength = 0;
    const auto without = aero::couple_wing(wing, lattice, 3, {}, section, layer, none);
    const auto one_way = aero::solve_wing(lattice, 3, 0);
    double gap = 0;
    for (std::size_t k = 0; k < one_way.circulation.size(); ++k)
        gap = std::max(gap, std::abs(without.solution.circulation[k]-one_way.circulation[k]));
    std::ostringstream said;
    said << "no displacement gives the one-way wing: " << gap;
    check(gap < 1e-12, said.str());
    check(near(without.solution.far_field.lift, one_way.far_field.lift, 1e-12), "no displacement: the same lift");

    const auto with = aero::couple_wing(wing, lattice, 3, {}, section, layer);
    const double kept = with.solution.far_field.lift/with.one_way.far_field.lift;
    check(with.converged && with.layers.drag, "a coupled wing converges");
    check(kept > 0.85 && kept < 0.97, "the layers take lift off: " + std::to_string(kept));
    const int n = lattice.strips;
    double uneven = 0;
    for (int j = 0; j < n; ++j)
        uneven = std::max(uneven, std::abs(with.layers.strips[j].lowered-with.layers.strips[n-1-j].lowered));
    check(uneven < 1e-5, "both halves lose the same incidence");

    // A flat wing lowered evenly by d is the wing at an incidence lower by d, to second order in d.
    const aero::Wing flat = rectangle(3);
    const auto plain = aero::build_lattice(flat, {3, 12, aero::SpanSpacing::cosine});
    const aero::StripResponse response(plain, 3);
    const auto lowered = response.circulation(std::vector<double>(plain.strips, 0.01));
    const auto lower = aero::solve_wing(plain, 2.99, 0);
    double off = 0;
    for (std::size_t k = 0; k < lowered.size(); ++k) off = std::max(off, std::abs(lowered[k]-lower.circulation[k]));
    check(off < 2e-6, "an evenly lowered wing: " + std::to_string(off));
}
}  // namespace

int main() {
    segments();
    trefftz_elliptic();
    symmetry_and_consistency();
    narrow_strips_and_offsets();
    flat_wing_at_zero_incidence();
    bad_input();
    coupled_wing();
    if (failures) return 1;
    std::cout << "vortex lattice: all checks passed\n";
    return 0;
}
