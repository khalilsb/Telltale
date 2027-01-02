#include "aero/coupled_section.hpp"
#include "aero/viscous_wake.hpp"
#include <algorithm>
#include <cmath>
#include <deque>
#include <numbers>
#include <stdexcept>

namespace aero {
namespace {
using Vector = std::vector<double>;
constexpr int depth = 8, settled_passes = 3, longest_wait = 6;
// Weight of the mixing where transition is predicted without the suction of the switch, for either start. The laminar
// layer close to separation answers a small change of the speed with a large one of its displacement.
constexpr double predicted_weight = 0.05;
// Without displacement the speed falls too steeply at the trailing edge for an attached
// layer. The first passes continue it in a straight line from `from` instead, and the
// later ones bring in the true speed: a quarter more of it whenever the residual falls
// below `calm`, or half the last step after a layer has separated.
constexpr double first_rise = 0.25, calm = 5e-3;
// The standard start is the one every result before issue #100 was found with. It is tried first, so that
// a section it finds is found as before. It leaves the wake's speed as it is, which dips behind the edge, and its
// straight line keeps the steep fall that a thick section already has at 0.95. The gentle start begins the
// line earlier, brings the wake's speed in with the wall's, from the speed at the edge, mixes with half the
// weight, and may go back more often and take more updates. It gives up when only a step of less than `smallest`
// keeps the layers attached before the true speed is in: at that part of the speed the iteration cannot move.
struct Start {
    double from;      // x/c where the straight line begins
    bool wake;        // the wake's speed is brought in as the wall's is
    double weight;    // of the mixing
    int retreats, updates;
    double smallest;  // largest change of a speed in a step that is still worth trying; 0 tries every step
};
constexpr Start standard{0.95, false, 0.5, 20, CouplingSettings::max_updates, 0}, gentle{0.85, true, 0.25, 100, 400, 1e-3};

double dot(const Vector& a, const Vector& b) {
    double sum = 0;
    for (std::size_t i = 0; i < a.size(); ++i) sum += a[i]*b[i];
    return sum;
}
double largest(const Vector& a, std::size_t from, std::size_t to) {
    double out = 0;
    for (std::size_t i = from; i < to; ++i) out = std::max(out, std::abs(a[i]));
    return out;
}

// Both sides from stagnation to the trailing edge. The stations are the middles of the
// panels, as in the cut-cell solver; the last one continues the speed of the two
// before it in a straight line to the edge.
// With `other`, the sides have its speeds, at the stations that belong to `speed`.
SectionSides sides(const DisplacedSection& section, const Vector& speed, double true_part, double start_x,   // Start::from
                   const Vector* other = nullptr) {
    const auto& nodes = section.nodes();
    const auto& arc = section.arc();
    const std::size_t n = section.panels();
    Vector u(n), s(n), x(n);
    for (std::size_t k = 0; k < n; ++k) {
        u[k] = 0.5*(speed[k]+speed[k+1]);
        s[k] = 0.5*(arc[k]+arc[k+1]);
        x[k] = 0.5*(nodes[k][0]+nodes[k+1][0]);
    }
    std::optional<std::size_t> before;  // the last middle on the upper side of stagnation
    for (std::size_t k = 0; k+1 < n; ++k)
        if (u[k] > 0 && u[k+1] <= 0) {
            if (before) throw std::domain_error("more than one stagnation point on the section");
            before = k;
        }
    if (!before) throw std::domain_error("no stagnation point on the section");
    const std::size_t b = *before;
    const double f = u[b]/(u[b]-u[b+1]), s0 = std::lerp(s[b], s[b+1], f), x0 = std::lerp(x[b], x[b+1], f);
    auto side = [&](std::ptrdiff_t from, int step) {  // upper side: step -1, where u is positive
        SectionSide out{{{0, 0}}, {x0}};
        auto& e = out.edge;
        std::vector<EdgeSample> ahead;   // the two stations just ahead of start_x
        // The speed at `at` on the straight line through the last two stations.
        auto line = [&e](double at) {
            const auto &p = e[e.size()-1], &q = e[e.size()-2];
            return p.speed+(p.speed-q.speed)*(at-p.s)/(p.s-q.s);
        };
        for (std::ptrdiff_t k = from; k >= 0 && k < static_cast<std::ptrdiff_t>(n); k += step) {
            const double distance = std::abs(s[k]-s0);
            if (distance < 1e-9) continue;
            double v = -step*u[k];
            if (other)
                if (const double w = -step*0.5*((*other)[k]+(*other)[k+1]); w > 0) v = w;
            if (true_part < 1 && x[k] > start_x && e.size() > 10) {
                if (ahead.size() < 2) ahead = {e[e.size()-2], e.back()};
                const auto &p = ahead[1], &q = ahead[0];
                v = std::lerp(p.speed+(p.speed-q.speed)*(distance-p.s)/(p.s-q.s), v, true_part);
            }
            if (!(v > 0)) throw std::domain_error("the wall flow reverses before the trailing edge");
            e.push_back({distance, v});
            out.x.push_back(x[k]);
        }
        if (e.size() < 4) throw std::domain_error("stagnation lies at the trailing edge");
        const double end = step < 0 ? s0 : arc.back()-s0, v = line(end);
        e.push_back({end, v > 0 ? v : e.back().speed});
        out.x.push_back(nodes[0][0]);
        return out;
    };
    return {side(static_cast<std::ptrdiff_t>(b), -1), side(static_cast<std::ptrdiff_t>(b)+1, 1)};
}

// Mass defect U delta* at distance s from stagnation, on straight lines between the stations.
double mass_at(const std::vector<AttachedState>& rows, double s) {
    auto mass = [](const AttachedState& r) { return r.speed*r.displacement; };
    if (s <= rows.front().s) return mass(rows.front());
    if (s >= rows.back().s) return mass(rows.back());
    const auto next = std::upper_bound(rows.begin(), rows.end(), s, [](double v, const AttachedState& r) { return v < r.s; });
    const auto& a = *(next-1);
    return std::lerp(mass(a), mass(*next), (s-a.s)/(next->s-a.s));
}

// Damped Anderson mixing: the affine combination of the kept residuals with the
// smallest norm, applied to the relaxed iterates.
class Mixer {
public:
    Vector next(const Vector& applied, const Vector& residual, double step) {
        const std::size_t size = applied.size();
        Vector trial(applied);
        for (std::size_t i = 0; i < size; ++i) trial[i] += step*residual[i];
        std::vector<Vector> directions, moves;
        Vector left(residual), out(trial);   // left: what the combination still leaves
        // Newest first; a direction already covered by newer ones is left out.
        for (auto it = memory_.rbegin(); it != memory_.rend(); ++it) {
            Vector r(it->first), move(it->second);
            for (std::size_t i = 0; i < size; ++i) { r[i] -= residual[i]; move[i] -= trial[i]; }
            const double full = std::sqrt(dot(r, r));
            for (int twice = 0; twice < 2; ++twice)
                for (std::size_t j = 0; j < directions.size(); ++j) {
                    const double c = dot(directions[j], r);
                    for (std::size_t i = 0; i < size; ++i) { r[i] -= c*directions[j][i]; move[i] -= c*moves[j][i]; }
                }
            const double rest = std::sqrt(dot(r, r));
            if (!(rest > 1e-8*full)) continue;
            for (std::size_t i = 0; i < size; ++i) { r[i] /= rest; move[i] /= rest; }
            const double c = -dot(r, left);
            for (std::size_t i = 0; i < size; ++i) { left[i] += c*r[i]; out[i] += c*move[i]; }
            directions.push_back(std::move(r));
            moves.push_back(std::move(move));
        }
        memory_.emplace_back(residual, std::move(trial));
        if (memory_.size() > depth) memory_.pop_front();
        return out;
    }
    void clear() { memory_.clear(); }
private:
    std::deque<std::pair<Vector, Vector>> memory_;
};

struct Pass {
    double alpha{}, lift{};
    StripSide upper, lower;
    Vector target;              // wall panels, then wake intervals
    Vector wake_speed;
    double drag{};
};

struct Problem {
    const DisplacedSection& section;
    SectionTarget target;
    double nu;
    const StripLayerSettings& layer;
    double strength;
    Start start;
    bool onset_feels_switch;

    // Fills `pass` as far as it gets; returns why it stopped, if it did.
    std::optional<StripFailure> run(const Vector& applied, double true_part, Pass& pass) const {
        const std::size_t n = section.panels(), m = section.intervals();
        const std::span<const double> wall(applied.data(), n), wake(applied.data()+n, m);
        std::string at;
        try {
            if (target.kind == SectionTarget::Kind::alpha) {
                pass.alpha = target.value;
            } else {
                const auto alpha = section.alpha_for(target.value, wall, wake);
                if (!alpha) throw std::domain_error("the section cannot carry this lift");
                pass.alpha = *alpha;
            }
            auto flow = section.solve(pass.alpha, wall, wake);
            pass.lift = flow.lift;
            auto both = sides(section, flow.wall, true_part, start.from);
            pass.upper.flow = std::move(both.upper);
            pass.lower.flow = std::move(both.lower);
            // The displacement grows everywhere but where the layer turns turbulent: only there does the wall suck.
            std::optional<SectionSides> ahead;
            if (!onset_feels_switch) {
                Vector blowing(wall.begin(), wall.end());
                for (double& v : blowing) v = std::max(v, 0.);
                const auto other = section.solve(pass.alpha, blowing, wake).wall;
                ahead = sides(section, flow.wall, true_part, start.from, &other);
            }
            // March both sides even if the first fails, so that each can be looked at.
            std::optional<StripFailure> failure;
            for (auto* side : {&pass.upper, &pass.lower}) {
                at = side == &pass.upper ? "upper" : "lower";
                try {
                    march_side(*side, nu, layer, true, !ahead ? std::span<const EdgeSample>()
                                                       : side == &pass.upper ? ahead->upper.edge : ahead->lower.edge);
                } catch (const LayerFailure& e) {
                    if (!failure) failure = StripFailure{at, e.what(), side->flow.x_at(e.s)};
                } catch (const std::domain_error& e) {
                    if (!failure) failure = StripFailure{at, e.what(), std::nullopt};
                }
            }
            if (failure) return failure;
            at = "wake";
            const auto &a = pass.upper.rows.back(), &b = pass.lower.rows.back();
            const auto inlet = join_wake({a.speed, a.momentum, a.displacement}, {b.speed, b.momentum, b.displacement}, 1);
            pass.drag = extrapolated_wake_drag(inlet, 1, 1);
            std::optional<double> shear;
            if (a.shear_coefficient && b.shear_coefficient)
                shear = matched_shear(a.momentum, *a.shear_coefficient, b.momentum, *b.shear_coefficient);
            // The march wants the speed at the end of each interval, the flow gives it in the middle.
            if (start.wake && true_part < 1)
                for (double& v : flow.wake) v = std::lerp(inlet.speed, v, true_part);
            Vector ends(m);
            for (std::size_t j = 0; j+1 < m; ++j) ends[j] = 0.5*(flow.wake[j]+flow.wake[j+1]);
            ends[m-1] = m > 1 ? 1.5*flow.wake[m-1]-0.5*flow.wake[m-2] : flow.wake[0];
            const double step = section.wake_length()/m;
            const auto path = transport_wake(inlet, ends, step, nu, 1, shear);

            // What blows out of a piece is the growth of the mass defect along it.
            pass.target.assign(n+m, 0);
            const auto& arc = section.arc();
            const double s0 = pass.upper.flow.edge.back().s;
            auto above = [&](double s) { return s < s0 ? mass_at(pass.upper.rows, s0-s) : 0.; };
            auto below = [&](double s) { return s > s0 ? mass_at(pass.lower.rows, s-s0) : 0.; };
            for (std::size_t k = 0; k < n; ++k)
                pass.target[k] = strength*(above(arc[k])-above(arc[k+1])+below(arc[k+1])-below(arc[k]))/(arc[k+1]-arc[k]);
            double mass = inlet.mass_defect;
            for (std::size_t j = 0; j < m; ++j) {
                pass.target[n+j] = strength*(path[j+1].flow.mass_defect-mass)/step;
                mass = path[j+1].flow.mass_defect;
            }
            pass.wake_speed = std::move(flow.wake);
            return std::nullopt;
        } catch (const std::domain_error& e) {
            return StripFailure{at, e.what(), std::nullopt};
        }
    }
};
}  // namespace

CoupledSection couple_section(const DisplacedSection& section, SectionTarget target, double reynolds,
                              const StripLayerSettings& layer, const CouplingSettings& settings,
                              const Displacement* start) {
    const std::size_t n = section.panels(), m = section.intervals();
    if (!(reynolds > 0 && std::isfinite(reynolds))) throw std::invalid_argument("the Reynolds number must be positive");
    if (start && (start->wall.size() != n || start->wake.size() != m))
        throw std::invalid_argument("the starting displacement belongs to another section");
    CoupledSection out;
    const Vector none(n+m);
    const std::span<const double> no_wall(none.data(), n), no_wake(none.data()+n, m);
    const bool by_lift = target.kind == SectionTarget::Kind::lift;
    const auto one_way = by_lift ? section.alpha_for(target.value, no_wall, no_wake) : std::optional(target.value);
    if (!one_way) {
        out.failure = StripFailure{"", "the section cannot carry this lift", std::nullopt};
        return out;
    }
    out.alpha_one_way = *one_way;
    out.lift_one_way = section.solve(*one_way, no_wall, no_wake).lift;

    // One start, to convergence or failure. Fills the fields of `out` that belong to the coupled flow.
    auto run = [&](Start how, bool feels) {
        if (!feels) how.weight = predicted_weight;
        const Problem problem{section, target, 1/reynolds, layer, settings.strength, how, feels};
        out.wall_residual = out.wake_residual = 0;   // not those of a start that was tried before
        Vector applied(none), good;   // good: the last displacement whose layers stayed attached
        if (start) {
            std::copy(start->wall.begin(), start->wall.end(), applied.begin());
            std::copy(start->wake.begin(), start->wake.end(), applied.begin()+n);
        }
        // The part of the true edge speed, in this pass and in the last one that stayed attached.
        double part = start ? 1 : 0, good_part = part, rise = first_rise;
        int waited = 0;
        Mixer mixer;
        int settled = 0, retreats = 0;
        double previous = 0;
        for (int i = 0; ; ++i) {
            Pass pass;
            auto failure = problem.run(applied, part, pass);
            const bool last = i >= how.updates;
            bool stuck = false;
            if (failure && !good.empty() && !last && ++retreats <= how.retreats) {
                // A step can leave the attached model although the solution lies in it: go back half way.
                if (part > good_part) {
                    rise *= 0.5;
                    part = good_part;
                    applied = good;
                    waited = 0;
                } else {
                    double moved = 0;
                    for (std::size_t k = 0; k < applied.size(); ++k) {
                        applied[k] = 0.5*(applied[k]+good[k]);
                        moved = std::max(moved, std::abs(applied[k]-good[k]));
                    }
                    stuck = part < 1 && moved < how.smallest;
                }
                if (!stuck) {
                    mixer.clear();
                    settled = 0;
                    continue;
                }
            }
            Vector residual;
            if (!failure) {
                good = applied;
                good_part = part;
                residual = pass.target;
                for (std::size_t k = 0; k < residual.size(); ++k) residual[k] -= applied[k];
                out.wall_residual = largest(residual, 0, n);
                out.wake_residual = largest(residual, n, n+m);
                // At a given lift the incidence moves instead: the lift it is worth, 2 pi per radian.
                const double measure = by_lift ? pass.alpha*std::numbers::pi*std::numbers::pi/90 : pass.lift;
                const bool steady = part == 1 && i > 0 && std::abs(measure-previous) <= CouplingSettings::lift_tolerance;
                previous = measure;
                settled = steady && std::max(out.wall_residual, out.wake_residual) <= CouplingSettings::tolerance ? settled+1 : 0;
                if (last && settled < settled_passes)
                    failure = StripFailure{"", "the layers and the outer flow did not agree", std::nullopt};
            }
            if (failure || settled >= settled_passes) {
                out.converged = !failure;
                out.failure = std::move(failure);
                out.updates += i;
                out.alpha = pass.alpha;
                out.lift = pass.lift;
                out.upper = std::move(pass.upper);
                out.lower = std::move(pass.lower);
                out.drag = out.converged ? std::optional(pass.drag) : std::nullopt;
                out.wake_speed = std::move(pass.wake_speed);
                out.displacement = {Vector(applied.begin(), applied.begin()+n), Vector(applied.begin()+n, applied.end())};
                return;
            }
            applied = mixer.next(applied, residual, how.weight);
            if (part < 1 && (std::max(out.wall_residual, out.wake_residual) < calm || ++waited >= longest_wait)) {
                part = std::min(1., part+rise);
                waited = 0;
                mixer.clear();   // the fixed point has moved
            }
        }
    };
    const bool old = settings.onset_feels_switch || layer.envelope.shape == AmplificationShape::finite_difference;
    // Transition of a side is not at the trip. A side of a run that failed keeps the onset it had.
    auto predicted = [&out] {
        auto one = [](const StripSide& side) { return side.onset && side.onset->cause != TransitionCause::trip; };
        return one(out.upper) || one(out.lower);
    };
    // One start in the way that the case calls for. With a trip that is the old one, unless a side turns turbulent ahead
    // of the trip, or did when the run failed. What the new way then finds with both sides at the trip is not taken for a
    // run that failed: that is for the old way to find.
    auto attempt = [&](const Start& how) {
        if (!old && !layer.trip) return run(how, false);
        run(how, true);
        if (old || !predicted()) return;
        const auto first = out;
        run(how, false);
        if (first.converged || !out.converged || predicted()) return;
        const int updates = out.updates;
        out = first;
        out.updates = updates;
    };
    // The gentle start is tried only if the standard one finds nothing, so it changes no answer of that. A given
    // displacement is its own start. The caller starts again without one if it fails.
    using Choice = CouplingSettings::Start;
    if (start || settings.start != Choice::gentle) attempt(standard);
    if (!start && !out.converged && settings.start != Choice::standard) {
        out.gentle_start = true;
        attempt(gentle);
    }
    return out;
}
}  // namespace aero
