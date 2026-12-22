#include "aero/coupled_section.hpp"
#include "in_parallel.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace aero {
namespace {
// Fills the values of strips that are not `known` by straight lines in y between those that are.
void bridge(std::vector<double>& value, const std::vector<bool>& known, const std::vector<StripLayer>& strips) {
    const int n = static_cast<int>(value.size());
    int before = -1;
    for (int j = 0; j < n; ++j) {
        if (known[j]) { before = j; continue; }
        int after = j+1;
        while (after < n && !known[after]) ++after;
        if (before < 0 && after == n) value[j] = 0;
        else if (before < 0) value[j] = value[after];
        else if (after == n) value[j] = value[before];
        else value[j] = std::lerp(value[before], value[after],
                                  (strips[j].y-strips[before].y)/(strips[after].y-strips[before].y));
    }
}
}  // namespace

CoupledWing couple_wing(const Wing& wing, const Lattice& lattice, double alpha, const Vec3& moment_reference,
                        std::span<const DisplacedSection> sections, const StripLayerSettings& layer,
                        const CouplingSettings& settings, std::span<const Thickness> thickness) {
    check_strips(sections.size(), lattice.strips);
    if (layer.trip && !(*layer.trip > 0 && *layer.trip < 1))
        throw std::invalid_argument("the trip must lie between the nose and the trailing edge");
    CoupledWing out;
    out.one_way = solve_wing(lattice, alpha, 0, moment_reference);
    out.layers = list_strips(wing, lattice, out.one_way, layer.reynolds);
    const StripResponse response(lattice, alpha);
    if (!thickness.empty()) {
        out.thick = thicken_wing(lattice, response, std::move(out.one_way), moment_reference, thickness);
        out.one_way = out.thick->solution;
    }
    const int n = lattice.strips;
    const double lift_per_degree = std::numbers::pi*std::numbers::pi/90;
    std::vector<double> lowered(n), circulation;
    std::vector<CoupledSection> strips(n);
    std::vector<bool> coupled(n), ever(n);   // ever: coupled on some pass
    out.updates.assign(n, 0);
    out.gentle_start.assign(n, false);
    std::vector<double> by_thickness(n);
    bool carried = true;   // every strip's lift is one that both sections can carry
    double step = 1, last_change = INFINITY;
    for (out.passes = 1; ; ++out.passes) {
        circulation = response.circulation(lowered);
        std::vector<double> lift(n);
        for (std::size_t p = 0; p < circulation.size(); ++p) lift[lattice.panels[p].strip] += circulation[p];
        for (int j = 0; j < n; ++j) lift[j] *= 2/out.layers.strips[j].chord;
        detail::in_parallel(n, [&](int j) {
            const DisplacedSection& section = of_strip(sections, j, n);
            const SectionTarget target{SectionTarget::Kind::lift, lift[j]};
            const double reynolds = out.layers.strips[j].reynolds;
            // Start from this strip's last flow. Where that fails, the layers are built up afresh.
            if (strips[j].converged) {
                const auto start = std::move(strips[j].displacement);
                strips[j] = couple_section(section, target, reynolds, layer, settings, &start);
                out.updates[j] += strips[j].updates;
                if (strips[j].converged) return;
            }
            strips[j] = couple_section(section, target, reynolds, layer, settings);
            out.updates[j] += strips[j].updates;
            out.gentle_start[j] = strips[j].gentle_start;
        });
        std::vector<double> wanted(n);
        bool joined = false;   // a strip has coupled for the first time, after the first pass
        for (int j = 0; j < n; ++j) {
            coupled[j] = strips[j].converged;
            if (coupled[j] && !ever[j]) {
                ever[j] = true;
                joined = joined || out.passes > 1;
            }
            if (coupled[j]) wanted[j] = strips[j].alpha-strips[j].alpha_one_way;
        }
        bridge(wanted, coupled, out.layers.strips);
        if (!thickness.empty()) {
            carried = true;
            for (int j = 0; j < n; ++j) {
                const auto part = of_strip(thickness, j, n).lowered(lift[j]);
                carried = carried && part;
                by_thickness[j] = part.value_or(0);
                wanted[j] += by_thickness[j];
            }
        }
        double change = 0;
        for (int j = 0; j < n; ++j) change = std::max(change, std::abs(wanted[j]-lowered[j])*lift_per_degree);
        const bool still = change <= CouplingSettings::lift_tolerance;
        if (still || out.passes == CoupledWing::max_passes) {
            out.converged = still && carried && std::all_of(coupled.begin(), coupled.end(), [](bool c) { return c; });
            break;
        }
        // Near its highest lift a section answers a small change of lift with a large one of incidence. A strip that
        // couples for the first time also makes the change large, once: it had its neighbours' incidence until then.
        if (change > 0.7*last_change && !joined) step = std::max(0.5*step, 0.1);
        last_change = change;
        for (int j = 0; j < n; ++j) lowered[j] += step*(wanted[j]-lowered[j]);
    }

    out.solution = solve_wing(lattice, alpha, 0, moment_reference, std::span<const double>(circulation));
    out.layers = list_strips(wing, lattice, out.solution, layer.reynolds);
    double area = 0;
    for (int j = 0; j < n; ++j) {
        auto& strip = out.layers.strips[j];
        auto& found = strips[j];
        strip.lowered = lowered[j];
        strip.lowered_by_thickness = by_thickness[j];
        strip.section_alpha = found.alpha;
        strip.upper = std::move(found.upper);
        strip.lower = std::move(found.lower);
        strip.drag = found.drag;
        strip.failure = std::move(found.failure);
        area += strip.area;
        if (coupled[j]) out.coupled_area += strip.area;
    }
    out.coupled_area /= area;
    sum_strips(out.layers);
    return out;
}
}  // namespace aero
