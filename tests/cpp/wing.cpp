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
    none.start = aero::CouplingSettings::Start::standard;   // no start succeeds without displacement, and the gentle one is slow to say so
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

    // A section that the standard start loses is found by the gentle one (issue #100).
    const aero::DisplacedSection thick(aero::naca_section(0.04, 0.4, 0.12, aero::CouplingSettings::panels, aero::CouplingSettings::shortest),
                                       aero::CouplingSettings::wake_length, aero::CouplingSettings::wake_intervals);
    layer.trip = 0.08;
    aero::CouplingSettings first;
    first.start = aero::CouplingSettings::Start::standard;
    const aero::SectionTarget four{aero::SectionTarget::Kind::alpha, 4};
    const auto lost = aero::couple_section(thick, four, 4e6, layer, first), found = aero::couple_section(thick, four, 4e6, layer);
    check(!lost.converged && !lost.gentle_start && lost.failure, "NACA 4412 at 4 degrees: the standard start fails");
    check(found.converged && found.gentle_start && !found.failure && found.drag, "the gentle start finds it");
    check(found.lift > 0.88 && found.lift < 0.89, "its lift: " + std::to_string(found.lift));
    const aero::SectionTarget two{aero::SectionTarget::Kind::alpha, 2};
    const auto easy = aero::couple_section(thick, two, 4e6, layer, first), same = aero::couple_section(thick, two, 4e6, layer);
    check(easy.converged && same.converged && !same.gentle_start && same.lift == easy.lift && same.updates == easy.updates,
          "a section that the standard start finds is left to it");
    // At 8 degrees no start finds it while the onset feels the switch. The gentle one stops when it is stuck and not after its
    // 100 retreats, 178 updates (issue #103). Without that suction the gentle start finds it. At 8.5 degrees both ways fail.
    aero::CouplingSettings feels;
    feels.onset_feels_switch = true;
    const aero::SectionTarget eight{aero::SectionTarget::Kind::alpha, 8};
    const auto stuck = aero::couple_section(thick, eight, 4e6, layer, feels), freed = aero::couple_section(thick, eight, 4e6, layer);
    check(!stuck.converged && stuck.gentle_start && stuck.failure && stuck.updates < 140, "a stuck start gives up: " + std::to_string(stuck.updates));
    check(freed.converged && freed.gentle_start && !freed.failure && freed.drag, "an onset that does not feel the switch finds it");
    const auto neither = aero::couple_section(thick, {aero::SectionTarget::Kind::alpha, 8.5}, 4e6, layer);
    check(!neither.converged && neither.failure && neither.updates < 140, "both ways give up: " + std::to_string(neither.updates));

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
// Goethert's rule against simple sweep theory, which a wrong stretching of the planform cannot pass.
void mach_number() {
    for (double mach : {0.3, 0.5, 0.7}) for (double sweep : {0., 30.}) {
        aero::Wing wing = rectangle(1e6);
        wing.sections[1].x_leading = 1e6*std::tan(sweep*pi/180);
        const double b = aero::stretching(mach), alpha = 0.1;
        const aero::LatticeSettings settings{4, 0, aero::SpanSpacing::sections};
        const auto real = aero::build_lattice(wing, settings);
        const auto flow = aero::build_lattice(aero::stretched(wing, b), settings);
        const auto s = aero::unstretched(aero::solve_wing(flow, b*alpha, 0), flow, real, alpha, b);
        // Two strips, each a swept wing far from the tip and the kink.
        const double c = std::cos(sweep*pi/180), wanted = 2*pi*c/std::sqrt(1-mach*mach*c*c)*alpha*pi/180;
        std::ostringstream text;
        text << "lift of a long wing at Mach " << mach << ", swept by " << sweep << " degrees: " << 2*s.strips[0].circulation/wanted-1;
        check(near(2*s.strips[0].circulation, wanted, 1e-3*wanted), text.str());
        check(near(s.strips[0].y, real.node(0, 0)[1]/2, 1e-6), "strips of the real wing");
    }
    // Lowering the reference point by one chord adds the force along x times one chord to the pitching moment.
    aero::Wing cranked = rectangle(3, 2);
    cranked.sections[1] = {3, 1, 0.4, 0.4, -3};
    for (double mach : {0.3, 0.7}) {
        const double b = aero::stretching(mach), alpha = 2;
        const auto real = aero::build_lattice(cranked, {4, 12}), flow = aero::build_lattice(aero::stretched(cranked, b), {4, 12});
        auto at = [&](double height) { return aero::unstretched(aero::solve_wing(flow, b*alpha, 0, {0, 0, b*height}), flow, real, alpha, b); };
        const auto low = at(-1), high = at(0);
        const double along = high.near_field.drag*std::cos(alpha*pi/180)-high.near_field.lift*std::sin(alpha*pi/180);
        std::ostringstream text;
        text << "pitching moment about a lower point at Mach " << mach << ": " << (low.moment[1]-high.moment[1])*real.mean_chord/along-1;
        check(near((low.moment[1]-high.moment[1])*real.mean_chord, along, 1e-3*std::abs(along)), text.str());
    }
    check(near(aero::critical_pressure(0.5), -2.1334, 1e-4) && near(aero::critical_pressure(1), 0, 1e-12), "critical pressure coefficient");
    for (double mach : {-0.1, 1., 1.2}) {
        bool refused = false;
        try { aero::stretching(mach); } catch (const std::invalid_argument&) { refused = true; }
        check(refused, "a Mach number outside 0 to 1 is refused");
    }
}

// The lattice in two dimensions, and the thickness of a strip's section in the lift.
void thick_wing() {
    auto said = [](const std::string& what, double value) { std::ostringstream s; s << what << ": " << value; return s.str(); };
    const double degree = pi/180;
    for (int rows : {1, 2, 3, 4, 8, 16}) {
        const auto flat = aero::lattice_section(rectangle(1), rows);
        check(std::abs(flat.zero) < 1e-12 && near(flat.ninety, 2*pi, 1e-12), "a flat strip has the exact slope");
    }
    // The slope of the mean line is taken at the control points: a parabola of height m has zero lift at -2m radians
    // with any number of rows.
    aero::Wing parabola = rectangle(1);
    parabola.camber = 1e-4;
    parabola.camber_position = 0.5;
    for (int rows : {1, 2, 4, 8}) {
        const double zero = *aero::lattice_section(parabola, rows).alpha_for(0)*degree;
        check(near(zero, -2e-4, 2e-10), said("zero lift of a parabola with few rows", zero));
    }
    // The same on long wings whose panels do not lie along y. With dihedral the zero-lift incidence stays. Swept and in
    // sideslip each side meets the flow across its leading edge, cos(sweep -+ beta), and carries 2 pi m c times that.
    for (int rows : {1, 2, 4}) {
        const double span = 1e4, m = 1e-4, sweep = 30*degree, beta = 8*degree;
        aero::Wing raised = parabola;
        raised.sections = {{0, 0, 0, 1, 0}, {span, 0, span, 1, 0}};
        const aero::LatticeSettings settings{rows, 0, aero::SpanSpacing::sections};
        for (const auto& strip : aero::solve_wing(aero::build_lattice(raised, settings), -2*m/degree, 0).strips)
            check(near(strip.circulation/(2*pi*m), 0, 1e-3), said("zero lift of a parabola with 45 degrees of dihedral", strip.circulation));
        aero::Wing swept = parabola;
        swept.sections = {{0, 0, 0, 1, 0}, {span, span*std::tan(sweep), 0, 1, 0}};
        const auto side = aero::solve_wing(aero::build_lattice(swept, settings), 0, beta/degree).strips;
        check(near(side[0].circulation/(2*pi*m), std::cos(sweep+beta), 1e-3) && near(side[1].circulation/(2*pi*m), std::cos(sweep-beta), 1e-3),
              said("a swept parabola in sideslip, right side", side[1].circulation/(2*pi*m)));
    }

    // In the middle of a wing of enormous span a strip is in two-dimensional flow.
    for (double camber : {0., 0.02}) for (double twist : {0., 1.5}) {
        aero::Wing wing = rectangle(1e6, twist);
        wing.camber = camber;
        const auto lattice = aero::build_lattice(wing, {4, 0, aero::SpanSpacing::sections});
        const auto thin = aero::solve_wing(lattice, 4, 0);
        const aero::SectionFlow flow(aero::naca_section(camber, 0.4, 0.12, 400));
        const aero::Thickness thickness{{flow.lift(0), flow.lift(90)}, aero::lattice_section(wing, 4)};
        const double a = (4+twist)*degree;
        const double section = thickness.thin.zero*std::cos(a)+thickness.thin.ninety*std::sin(a);
        check(near(2*thin.strips[0].circulation, section, 1e-5), said("a strip is the lattice's section", 2*thin.strips[0].circulation-section));
        const auto thick = aero::thicken_wing(lattice, aero::StripResponse(lattice, 4), thin, {}, thickness);
        const double lift = 2*thick.solution.strips[0].circulation, wanted = flow.lift(4+twist);
        // Lowering by d adds -d to the stream instead of turning it, which makes it faster by d*d/2.
        const double d = thick.lowered[0]*degree, faster = 0.5*d*d*lift*flow.lift(90)/(2*pi);
        check(thick.converged && near(lift, wanted+faster, 5e-5),
              said("a strip of a long wing has the thick section's lift", lift-wanted-faster));
    }

    const aero::Wing wing = rectangle(3);
    const auto lattice = aero::build_lattice(wing, {3, 12, aero::SpanSpacing::cosine});
    const aero::DisplacedSection section(aero::naca_section(0, 0.4, 0.12, 200, aero::ShortestPanels{0.004, 0.002}), 0.5, 20);
    const std::vector<double> wall(section.panels()), wake(section.intervals());
    const aero::Thickness thickness{{section.solve(0, wall, wake).lift, section.solve(90, wall, wake).lift}, aero::lattice_section(wing, 3)};
    auto thicken = [&](double alpha) {
        return aero::thicken_wing(lattice, aero::StripResponse(lattice, alpha), aero::solve_wing(lattice, alpha, 0), {}, thickness);
    };
    const auto up = thicken(3), down = thicken(-3), level = thicken(0);
    check(std::abs(level.solution.far_field.lift) < 1e-12, "a flat thick wing carries nothing at zero incidence");
    check(near(up.solution.far_field.lift, -down.solution.far_field.lift, 1e-10), "a flat thick wing upside down");
    const double gain = up.solution.far_field.lift/up.thin.far_field.lift;
    check(up.converged && gain > 1.04 && gain < 1.1, said("thickness adds lift", gain));

    // Layers that displace nothing leave the thick wing.
    aero::StripLayerSettings layer;
    layer.reynolds = 6e6;
    layer.trip = 0.05;
    layer.transition_length = 0.01;
    layer.model = aero::TurbulentModel::energy_shear_lag;
    aero::CouplingSettings none;
    none.strength = 0;
    none.start = aero::CouplingSettings::Start::standard;   // no start succeeds without displacement, and the gentle one is slow to say so
    const auto coupled = aero::couple_wing(wing, lattice, 3, {}, section, layer, none, &thickness);
    double gap = 0;
    for (std::size_t k = 0; k < coupled.solution.circulation.size(); ++k)
        gap = std::max(gap, std::abs(coupled.solution.circulation[k]-up.solution.circulation[k]));
    check(gap < 1e-12, said("no displacement gives the thick wing", gap));

    // A lift the section cannot carry is said, not hidden.
    const aero::Thickness weak{{0, 0.1}, aero::lattice_section(wing, 3)};
    check(!weak.lowered(1) && !aero::thicken_wing(lattice, aero::StripResponse(lattice, 3), aero::solve_wing(lattice, 3, 0), {}, weak).converged,
          "a lift beyond the section");
}

// Sections that vary along the span.
void varying_sections() {
    const aero::MeanLine low{0.01, 0.3}, high{0.04, 0.6};
    const aero::MixedLine middle(low, high, 0.25);
    for (double x : {0.1, 0.45, 0.8})
        check(near(middle.height(x), 0.75*low.height(x)+0.25*high.height(x), 1e-16)
              && near(middle.slope(x), 0.75*low.slope(x)+0.25*high.slope(x), 1e-16), "a mean line between two others");

    // The same section everywhere gives the wing with one section, to the last bit.
    aero::Wing one{{{0, 0, 0, 1.2, 2}, {1.5, 0.4, 0.1, 0.8, 0}, {3, 1, 0.3, 0.4, -3}}, 0.03, 0.4};
    aero::Wing each = one;
    each.camber = 0;
    for (auto& s : each.sections) { s.mean_line = aero::MeanLine{0.03, 0.4}; s.thickness = 0.12; }
    const auto a = aero::build_lattice(one, {4, 12}), b = aero::build_lattice(each, {4, 12});
    check(a.nodes == b.nodes && aero::solve_wing(a, 4, 0).circulation == aero::solve_wing(b, 4, 0).circulation,
          "the same mean line at every section");
    check(*aero::thickness_at(each, 1) == 0.12 && !aero::thickness_at(one, 1), "thickness between sections");

    // Strips of a wing of enormous span are in two-dimensional flow, each with its own section, and the two halves agree.
    aero::Wing wing;
    for (int k = 0; k <= 6; ++k) {
        aero::WingSection s{k*1e6, 0, 0, 1, 0};
        s.mean_line = aero::MeanLine{0.02*k/6, 0.4};
        s.thickness = 0.18-0.06*k/6;
        wing.sections.push_back(s);
    }
    const auto lattice = aero::build_lattice(wing, {4, 0, aero::SpanSpacing::sections});
    std::vector<aero::SectionFlow> flow;
    std::vector<aero::Thickness> thickness;
    for (int j = 0; j < lattice.strips/2; ++j) {
        const double y = 0.5*(lattice.node(0, j)[1]+lattice.node(0, j+1)[1]);
        flow.emplace_back(aero::naca_section(aero::mean_line_at(wing, y), *aero::thickness_at(wing, y), 400));
        thickness.push_back({{flow.back().lift(0), flow.back().lift(90)}, aero::lattice_section(aero::mean_line_at(wing, y), 4)});
    }
    const auto found = aero::thicken_wing(lattice, aero::StripResponse(lattice, 2), aero::solve_wing(lattice, 2, 0), {},
                                          std::span<const aero::Thickness>(thickness));
    double worst = 0, apart = 0;
    for (int j = 0; j < lattice.strips; ++j) {
        const double lift = 2*found.solution.strips[j].circulation;
        worst = std::max(worst, std::abs(lift/aero::of_strip(std::span<const aero::SectionFlow>(flow), j, lattice.strips).lift(2)-1));
        apart = std::max(apart, std::abs(lift-2*found.solution.strips[lattice.strips-1-j].circulation));
    }
    std::ostringstream text;
    text << "strips of a long wing have their own sections' lift: " << worst;
    check(found.converged && worst < 2e-3, text.str());
    check(apart < 1e-12, "both halves have the same sections");
    bool refused = false;
    try {
        thickness.pop_back();
        aero::thicken_wing(lattice, aero::StripResponse(lattice, 2), aero::solve_wing(lattice, 2, 0), {}, std::span<const aero::Thickness>(thickness));
    } catch (const std::invalid_argument&) { refused = true; }
    check(refused, "a wrong number of sections is refused");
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
    mach_number();
    thick_wing();
    varying_sections();
    if (failures) return 1;
    std::cout << "vortex lattice: all checks passed\n";
    return 0;
}
