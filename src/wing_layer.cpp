#include "aero/wing_layer.hpp"
#include "aero/viscous_wake.hpp"
#include "in_parallel.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace aero {
void march_side(StripSide& side, double nu, const StripLayerSettings& settings, bool quick, std::span<const EdgeSample> ahead) {
    const auto trip = settings.trip ? std::optional(side.flow.arc_at(*settings.trip)) : std::nullopt;
    std::span<const EdgeSample> edge(side.flow.edge);
    const auto laminar_edge = ahead;
    auto envelope = settings.envelope;
    if (quick) {
        envelope.tolerance = 1e-8;
        if (trip) {
            const auto past = std::upper_bound(edge.begin(), edge.end(), *trip, [](double s, const EdgeSample& e) { return s < e.s; });
            edge = edge.first(std::min(edge.size(), static_cast<std::size_t>(past-edge.begin())+1));
            if (!ahead.empty()) ahead = ahead.first(edge.size());
        }
    }
    auto predict = [&] {
        if (ahead.empty()) return plan_onset(edge, nu, trip, envelope);
        if (settings.at_separation == AtLaminarSeparation::fail) {
            auto plan = plan_onset(ahead, nu, trip, envelope);
            if (plan.onset.cause == TransitionCause::laminar_separation) return plan;   // continue_onset refuses it
        }
        auto past = envelope;
        past.past_separation = true;
        return plan_onset(ahead, nu, trip, past);
    };
    const auto plan = predict();
    side.onset = plan.onset;
    side.onset_x = side.flow.x_at(plan.onset.s);
    auto branch = continue_onset(side.flow.edge, nu, plan, settings.at_separation, settings.transition_length, settings.model,
                                 laminar_edge);
    side.onset = branch.onset;
    side.rows = std::move(branch.rows);
}

namespace {
constexpr double degrees = 180/std::numbers::pi;
double norm(const Vec3& v) { return std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]); }
double dot(const Vec3& a, const Vec3& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Vec3 minus(const Vec3& a, const Vec3& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }

// The section flow at the strip's lift, both layers, and the drag; or why not.
void march_strip(StripLayer& strip, const SectionFlow& section, const StripLayerSettings& settings) {
    strip.section_alpha = section.alpha_for(strip.lift);
    std::string at;
    try {
        if (!strip.section_alpha) throw std::domain_error("the section cannot carry this lift");
        auto sides = section.sides(*strip.section_alpha, settings.drag_station);
        strip.upper.flow = std::move(sides.upper);
        strip.lower.flow = std::move(sides.lower);
        const double nu = 1/strip.reynolds;
        // March both sides even if the first fails, so that each can be looked at.
        for (auto* side : {&strip.upper, &strip.lower}) {
            at = side == &strip.upper ? "upper" : "lower";
            try {
                march_side(*side, nu, settings);
            } catch (const LayerFailure& e) {
                if (!strip.failure) strip.failure = StripFailure{at, e.what(), side->flow.x_at(e.s)};
            } catch (const std::domain_error& e) {
                if (!strip.failure) strip.failure = StripFailure{at, e.what(), std::nullopt};
            }
        }
        at.clear();
        if (!strip.failure) {
            auto exit = [](const StripSide& side) {
                const auto& p = side.rows.back();
                return LayerExit{p.speed, p.momentum, p.displacement};
            };
            strip.drag = extrapolated_wake_drag(join_wake(exit(strip.upper), exit(strip.lower), 1), 1, 1);
        }
    } catch (const std::domain_error& e) {
        strip.failure = StripFailure{at, e.what(), std::nullopt};
    }
}
}  // namespace

WingLayers list_strips(const Wing& wing, const Lattice& lattice, const WingSolution& solution, double reynolds) {
    if (solution.beta != 0) throw std::invalid_argument("boundary-layer strips need beta = 0");
    if (!(reynolds > 0 && reynolds <= 1e9)) throw std::invalid_argument("the Reynolds number must be above 0 and at most 1e9");
    const int n = lattice.strips, rows = lattice.rows;
    // The quarter-chord line across each strip, and the strip's width square to the stream direction x.
    std::vector<Vec3> quarter(n+1), line(n);
    for (int k = 0; k <= n; ++k) {
        const Vec3 &a = lattice.node(0, k), &b = lattice.node(rows, k);
        for (int d = 0; d < 3; ++d) quarter[k][d] = a[d]+0.25*(b[d]-a[d]);
    }
    std::vector<double> width(n);
    for (int j = 0; j < n; ++j) {
        line[j] = minus(quarter[j+1], quarter[j]);
        width[j] = std::hypot(line[j][1], line[j][2]);
    }
    auto circulation = [&](int j) { return j < 0 || j >= n ? 0. : solution.strips[j].circulation; };
    // Shed vorticity per unit width at edge k: the change of circulation between strip centres.
    auto shed = [&](int k) {
        const double across = 0.5*((k > 0 ? width[k-1] : 0)+(k < n ? width[k] : 0));
        return std::abs(circulation(k)-circulation(k-1))/across;
    };
    // Where the wing's quarter-chord line turns, from its sections and their mirror
    // images: the lattice's own edges would split a turn that falls inside a strip.
    std::vector<Vec3> corner;
    for (const auto& s : wing.sections) {
        const double twist = s.twist/degrees;
        corner.push_back({s.x_leading+0.25*s.chord*std::cos(twist), s.y, s.z-0.25*s.chord*std::sin(twist)});
    }
    std::vector<double> kinks;   // y >= 0
    for (std::size_t k = 0; k+1 < corner.size(); ++k) {
        const Vec3 after = minus(corner[k+1], corner[k]);
        const Vec3 before = k > 0 ? minus(corner[k], corner[k-1]) : Vec3{-after[0], after[1], -after[2]};
        const double cosine = dot(before, after)/(norm(before)*norm(after));
        if (std::acos(std::clamp(cosine, -1., 1.))*degrees > StripLimits::kink_angle) kinks.push_back(corner[k][1]);
    }

    WingLayers out;
    for (int j = 0; j < n; ++j) {
        StripLayer strip;
        strip.strip = j;
        strip.y = solution.strips[j].y;
        strip.chord = solution.strips[j].chord;
        strip.area = strip.chord*width[j]/lattice.area;
        strip.reynolds = reynolds*strip.chord/lattice.mean_chord;
        strip.lift = 2*circulation(j)/strip.chord;
        strip.sweep = std::atan(std::abs(line[j][0])/width[j])*degrees;
        strip.spanwise_speed = 0.5*std::max(shed(j), shed(j+1));

        auto flag = [&](const char* name) { strip.flags.emplace_back(name); };
        // The strip's edges as distances from the centre plane, which is itself an edge.
        const double inner = std::min(std::abs(quarter[j][1]), std::abs(quarter[j+1][1]));
        const double outer = std::max(std::abs(quarter[j][1]), std::abs(quarter[j+1][1]));
        if (0.5*lattice.span-outer < StripLimits::tip*lattice.mean_chord) flag("tip");
        bool root = false, kink = false;
        for (double y : kinks)
            if (std::abs(std::abs(strip.y)-y) < StripLimits::kink*strip.chord || (inner <= y && y <= outer))
                (y == 0 ? root : kink) = true;
        if (root) flag("root");
        if (kink) flag("kink");
        if (strip.sweep > StripLimits::sweep) flag("sweep");
        if (strip.spanwise_speed > StripLimits::spanwise) flag("spanwise_flow");
        if (strip.reynolds < StripLimits::reynolds) flag("low_reynolds");
        out.strips.push_back(std::move(strip));
    }
    return out;
}

void sum_strips(WingLayers& out) {
    double total_area = 0;
    for (auto& strip : out.strips) {
        total_area += strip.area;
        if (!strip.flags.empty()) out.doubtful_area += strip.area;
        auto flag = [&](const char* name) { strip.flags.emplace_back(name); };
        auto any = [&](auto test) {
            return (strip.upper.onset && test(*strip.upper.onset)) || (strip.lower.onset && test(*strip.lower.onset));
        };
        if (any([](const SideOnset& o) { return o.cause == TransitionCause::laminar_separation; })) flag("laminar_separation");
        if (any([](const SideOnset& o) { return o.cause == TransitionCause::trailing_edge; })) flag("laminar_to_drag_station");
        if (any([](const SideOnset& o) { return o.shape_held_from.has_value(); })) flag("laminar_shape_held");
        if (strip.drag) {
            out.marched_drag += *strip.drag*strip.area;
            out.marched_area += strip.area;
        }
    }
    const bool complete = std::all_of(out.strips.begin(), out.strips.end(), [](const StripLayer& s) { return s.drag.has_value(); });
    if (complete) out.drag = out.marched_drag;
    out.marched_area = complete ? 1 : out.marched_area/total_area;
    out.doubtful_area /= total_area;
}

WingLayers march_strips(const Wing& wing, const Lattice& lattice, const WingSolution& solution,
                        std::span<const SectionFlow> sections, const StripLayerSettings& settings) {
    check_strips(sections.size(), lattice.strips);
    if (!(settings.drag_station >= 0.8 && settings.drag_station < 1)) throw std::invalid_argument("the drag station must be at least 0.8 and below 1");
    if (settings.trip && !(*settings.trip > 0 && *settings.trip < settings.drag_station))
        throw std::invalid_argument("the trip must lie between the nose and the drag station");
    auto out = list_strips(wing, lattice, solution, settings.reynolds);
    detail::in_parallel(static_cast<int>(out.strips.size()), [&](int j) {
        march_strip(out.strips[j], of_strip(sections, j, lattice.strips), settings);
    });
    sum_strips(out);
    return out;
}
}  // namespace aero
