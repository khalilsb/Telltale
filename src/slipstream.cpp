#include "aero/slipstream.hpp"
#include "dense.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

namespace aero {
namespace {
constexpr double pi = std::numbers::pi;
Vec3 operator+(const Vec3& a, const Vec3& b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
Vec3 operator-(const Vec3& a, const Vec3& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
Vec3 operator*(double s, const Vec3& a) { return {s*a[0], s*a[1], s*a[2]}; }
Vec3& operator+=(Vec3& a, const Vec3& b) { a = a+b; return a; }
double dot(const Vec3& a, const Vec3& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Vec3 cross(const Vec3& a, const Vec3& b) { return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]}; }
double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
Vec3 unit(const Vec3& a) { return (1/norm(a))*a; }

// The tubes and their mirror images, each once.
struct Tube { double y, radius, lambda; const Slipstream* given; std::size_t index; };
std::vector<Tube> all_tubes(std::span<const Slipstream> tubes) {
    std::vector<Tube> out;
    for (std::size_t k = 0; k < tubes.size(); ++k) {
        const auto& s = tubes[k];
        const double u2 = s.speed*s.speed, lambda = (u2-1)/(u2+1);
        out.push_back({s.y, s.radius, lambda, &s, k});
        if (s.y > 0) out.push_back({-s.y, s.radius, lambda, &s, k});
    }
    return out;
}

// The section at |y|, linear between the wing's sections, as the lattice takes it.
WingSection section_at(const Wing& wing, double y) {
    const auto& s = wing.sections;
    const double a = std::abs(y);
    std::size_t k = 1;
    while (k+1 < s.size() && s[k].y < a) ++k;
    const double f = std::clamp((a-s[k-1].y)/(s[k].y-s[k-1].y), 0., 1.);
    auto lerp = [f](double u, double v) { return u+f*(v-u); };
    return {y, lerp(s[k-1].x_leading, s[k].x_leading), lerp(s[k-1].z, s[k].z), lerp(s[k-1].chord, s[k].chord),
            lerp(s[k-1].twist, s[k].twist)};
}
Vec3 trailing_edge(const WingSection& s) {
    const double theta = s.twist*pi/180;
    return {s.x_leading+s.chord*std::cos(theta), s.y, s.z-s.chord*std::sin(theta)};
}

// beta with sinh(beta) / beta = ratio >= 1, by bisection.
double stretch(double ratio) {
    if (ratio <= 1) return 0;
    double lo = 0, hi = 1;
    while (std::sinh(hi)/hi < ratio) hi *= 2;
    for (int k = 0; k < 200; ++k) {
        const double mid = 0.5*(lo+hi);
        (mid > 0 && std::sinh(mid)/mid < ratio ? lo : hi) = mid;
    }
    return 0.5*(lo+hi);
}
// n panels over `length` from the wing outwards, the first about `first` long, growing as sinh.
std::vector<double> stretched(double length, int n, double first) {
    const double beta = stretch(length/(n*first));
    std::vector<double> out(n+1);
    for (int k = 0; k <= n; ++k)
        out[k] = beta == 0 ? length*k/n : length*std::sinh(beta*k/n)/std::sinh(beta);
    out[n] = length;
    return out;
}

struct TubePanel { Vec3 a, b, c, d, control, normal; double scale; std::size_t tube; };
// The panels of one tube: flat quadrilaterals with their corners on the circle, edges in the tube's middle plane at angles 0 and
// pi, narrow there, and narrow along the tube next to the wing.
void add_panels(const Wing& wing, const Tube& tube, const Vec3& t, std::size_t index, std::vector<TubePanel>& out) {
    const Slipstream& s = *tube.given;
    const WingSection section = section_at(wing, tube.y);
    const Vec3 axis = trailing_edge(section);
    const Vec3 side{0, 1, 0}, up = cross(t, side);
    const int quarter = s.around/4, half = s.along/2;
    std::vector<double> q(quarter+1), theta;
    for (int k = 0; k <= quarter; ++k) q[k] = 0.5*pi*(1-std::cos(0.5*pi*k/quarter));
    for (int k = 0; k < quarter; ++k) theta.push_back(q[k]);
    for (int k = quarter; k > 0; --k) theta.push_back(pi-q[k]);
    for (int k = 0; k < quarter; ++k) theta.push_back(pi+q[k]);
    for (int k = quarter; k > 0; --k) theta.push_back(2*pi-q[k]);
    theta.push_back(2*pi);
    // Along the axis from the trailing edge: the middle of the chord, then out to both ends.
    const double chord = section.chord, first = 2*pi*s.radius/s.around;
    const auto front = stretched(0.5*chord+s.ahead, half, first), back = stretched(0.5*chord+s.behind, half, first);
    std::vector<double> u;
    for (int k = half; k > 0; --k) u.push_back(-0.5*chord-front[k]);
    for (int k = 0; k <= half; ++k) u.push_back(-0.5*chord+back[k]);
    const double r = s.radius;
    auto at = [&](double along, double angle) {
        return axis+along*t+r*std::cos(angle)*side+r*std::sin(angle)*up;
    };
    for (std::size_t i = 0; i+1 < u.size(); ++i)
        for (std::size_t j = 0; j+1 < theta.size(); ++j) {
            const double middle = 0.5*(theta[j]+theta[j+1]), width = theta[j+1]-theta[j];
            TubePanel p{at(u[i], theta[j]), at(u[i+1], theta[j]), at(u[i+1], theta[j+1]), at(u[i], theta[j+1]),
                        at(0.5*(u[i]+u[i+1]), middle), std::cos(middle)*side+std::sin(middle)*up,
                        0.5*width/std::sin(0.5*width), index};
            out.push_back(p);
        }
}

// Velocity of a source panel with the area of the curved piece of the tube it stands for.
Vec3 tube_velocity(const TubePanel& p, const Vec3& at) {
    return p.scale*source_panel_velocity(p.a, p.b, p.c, p.d, at);
}

// Velocity at p of the horseshoe of panel (row, strip), unit strength: as in the lattice of wing.cpp.
Vec3 horseshoe(const Lattice& lattice, int row, int strip, const Vec3& t, const Vec3& p) {
    const Panel& panel = lattice.panels[row*lattice.strips+strip];
    Vec3 v = segment_velocity(panel.bound_start, panel.bound_end, p);
    auto leg = [&](const Vec3& start, int edge) {
        Vec3 w = segment_velocity(start, lattice.node(row+1, edge), p);
        for (int r = row+1; r < lattice.rows; ++r) w += segment_velocity(lattice.node(r, edge), lattice.node(r+1, edge), p);
        return w+semi_infinite_velocity(lattice.node(lattice.rows, edge), t, p);
    };
    return v+leg(panel.bound_end, strip+1)-leg(panel.bound_start, strip);
}

// A vortex segment on the wing with its net strength in g, and the strips on either side.
struct Segment { Vec3 a, b; double strength; int left, right; bool bound; };

// The wing laid flat, as linear theory has it, for what it does to one tube and the tube to it: every point, the trailing
// edge included, moved along `up` (normal to the free stream and the span) onto the tube's middle plane, through `axis`.
// The wakes, along the free stream from the trailing edge, then lie in that plane, a strip edge on a cut lies on the
// tube's panel edges at every incidence and for any trailing edge, and a control point lies inside the tube if its strip
// does.
Lattice flattened(const Lattice& lattice, const Vec3& up, const Vec3& axis) {
    Lattice flat = lattice;
    auto onto = [&](const Vec3& p) { return p-dot(p-axis, up)*up; };
    for (auto& node : flat.nodes) node = onto(node);
    for (auto& p : flat.panels) {
        p.bound_start = onto(p.bound_start);
        p.bound_end = onto(p.bound_end);
        p.control = onto(p.control);
    }
    return flat;
}

// The vortex segments of the lattice, in the order the force is summed: bound vortices, then each strip edge's chordwise
// pieces from the leading edge, with their net strengths from g.
std::vector<Segment> wing_segments(const Lattice& lattice, std::span<const double> g) {
    const int rows = lattice.rows, strips = lattice.strips;
    auto strength = [&](int row, int strip) { return strip < 0 || strip >= strips ? 0. : g[row*strips+strip]; };
    std::vector<Segment> segments;
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < strips; ++j) {
            const Panel& p = lattice.panels[i*strips+j];
            segments.push_back({p.bound_start, p.bound_end, strength(i, j), j, j, true});
        }
    for (int k = 0; k <= strips; ++k) {
        double s = 0;
        for (int i = 0; i < rows; ++i) {
            s += strength(i, k-1)-strength(i, k);
            const Vec3 &n0 = lattice.node(i, k), &n1 = lattice.node(i+1, k);
            segments.push_back({n0+0.25*(n1-n0), n1, s, k-1, k, false});
            if (i+1 < rows) {
                const Vec3& n2 = lattice.node(i+2, k);
                segments.push_back({n1, n1+0.25*(n2-n1), s, k-1, k, false});
            }
        }
    }
    return segments;
}
}  // namespace

Vec3 source_panel_velocity(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d, const Vec3& p) {
    // Solid angle of a triangle by van Oosterom and Strackee; the normal part of the velocity is -Omega n / (4 pi).
    auto solid = [&p](const Vec3& u, const Vec3& v, const Vec3& w) {
        const Vec3 ru = u-p, rv = v-p, rw = w-p;
        const double lu = norm(ru), lv = norm(rv), lw = norm(rw);
        return 2*std::atan2(dot(ru, cross(rv, rw)), lu*lv*lw+dot(ru, rv)*lw+dot(ru, rw)*lv+dot(rv, rw)*lu);
    };
    const Vec3 n = unit(cross(c-a, d-b));
    Vec3 v = -(solid(a, b, c)+solid(a, c, d))*n;
    const Vec3* corners[] = {&a, &b, &c, &d, &a};
    for (int k = 0; k < 4; ++k) {
        const Vec3 &s = *corners[k], &e = *corners[k+1];
        const Vec3 edge = e-s;
        const double l = norm(edge), l1 = norm(p-s), l2 = norm(p-e);
        v += (std::log((l1+l2+l)/std::max(l1+l2-l, 1e-300))/l)*cross(edge, n);
    }
    return (1/(4*pi))*v;
}

std::vector<double> slipstream_cuts(const Wing& wing, std::span<const Slipstream> tubes, const LatticeSettings& settings) {
    if (tubes.empty()) return {};
    if (settings.spacing != SpanSpacing::cosine || settings.half)
        throw std::invalid_argument("slipstreams need cosine spacing across the whole span");
    if (settings.spanwise < 2) throw std::invalid_argument("spanwise panels must be at least 2");
    if (wing.sections.size() < 2) throw std::invalid_argument("a wing needs at least two sections");
    const double semi = wing.sections.back().y, strip = 2*semi/settings.spanwise;
    std::vector<double> cuts;
    for (const auto& s : tubes) {
        if (!(s.y >= 0 && std::isfinite(s.y))) throw std::invalid_argument("a slipstream's y must be at least 0");
        if (!(s.radius > 0 && std::isfinite(s.radius))) throw std::invalid_argument("a slipstream's radius must be above 0");
        if (!(s.speed > 0 && std::isfinite(s.speed))) throw std::invalid_argument("a slipstream's speed must be above 0");
        if (!(s.ahead > 0 && std::isfinite(s.ahead)) || !(s.behind > 0 && std::isfinite(s.behind)))
            throw std::invalid_argument("a slipstream's ahead and behind must be above 0");
        if (s.around < 8 || s.around%4 || s.along < 4 || s.along%2)
            throw std::invalid_argument("a slipstream needs at least 8 panels around, a multiple of 4, and at least 4 along, even");
        if (s.profile) {
            const auto& p = *s.profile;
            if (p.r.empty()) throw std::invalid_argument("a slipstream's profile needs at least one radius");
            for (std::size_t k = 0; k < p.r.size(); ++k)
                if (!(std::isfinite(p.r[k]) && p.r[k] >= 0 && (k == 0 || p.r[k] > p.r[k-1])))
                    throw std::invalid_argument("a slipstream's profile radii must be finite, at least 0 and increasing");
            for (const auto* side : {&p.inboard, &p.outboard}) {
                if (side->speed.size() != p.r.size() || side->upwash.size() != p.r.size())
                    throw std::invalid_argument("a slipstream's profile needs a speed and an upwash at each radius, on each side");
                for (std::size_t k = 0; k < p.r.size(); ++k)
                    if (!(side->speed[k] > 0 && std::isfinite(side->speed[k]) && std::isfinite(side->upwash[k])))
                        throw std::invalid_argument("a slipstream's profile speeds must be above 0 and its upwash finite");
            }
        }
        const double inner = s.y-s.radius, outer = s.y+s.radius;
        if (outer >= semi) {
            if (s.y != 0) throw std::invalid_argument("a slipstream must cross the wing at both edges, or hold all of it on its middle");
            if (outer-semi < strip) throw std::invalid_argument("a slipstream's edge lies within one mean strip width of a tip");
        } else {
            if (semi-outer < strip) throw std::invalid_argument("a slipstream's edge lies within one mean strip width of a tip");
            if (s.y > 0 && inner < 0.5*strip)
                throw std::invalid_argument("a slipstream lies within one mean strip width of its mirror image");
            cuts.push_back(outer);
            if (s.y > 0) cuts.push_back(inner);
        }
        // The trailing edge level across the tube.
        const double height = trailing_edge(section_at(wing, s.y))[2];
        std::vector<double> at{std::max(inner, -semi), std::min(outer, semi)};
        for (const auto& w : wing.sections)
            if (w.y > inner && w.y < outer) at.push_back(w.y);
        for (double y : at)
            if (std::abs(trailing_edge(section_at(wing, y))[2]-height) > 1e-9*s.radius)
                throw std::invalid_argument("the trailing edge must be level across a slipstream: no dihedral or change of twist there");
    }
    for (std::size_t i = 0; i < tubes.size(); ++i)
        for (std::size_t j = i+1; j < tubes.size(); ++j) {
            const double gap = std::abs(tubes[i].y-tubes[j].y)-tubes[i].radius-tubes[j].radius;
            const double mirror = tubes[i].y+tubes[j].y-tubes[i].radius-tubes[j].radius;
            if (gap < strip || mirror < strip) throw std::invalid_argument("two slipstreams lie within one mean strip width of each other");
        }
    std::sort(cuts.begin(), cuts.end());
    return cuts;
}

SlipstreamSolution solve_in_slipstreams(const Wing& wing, const Lattice& lattice, std::span<const Slipstream> given,
                                        double alpha_degrees) {
    const Vec3 t = freestream(alpha_degrees, 0);
    const auto tubes = all_tubes(given);
    const int rows = lattice.rows, strips = lattice.strips;
    const std::size_t nw = lattice.panels.size();

    // The lattice must have a strip edge on every edge of a tube that crosses the wing.
    const double semi = 0.5*lattice.span;
    for (const auto& tube : tubes)
        for (const double edge : {tube.y-tube.radius, tube.y+tube.radius}) {
            if (std::abs(edge) >= semi) continue;
            bool found = false;
            for (int j = 0; j <= strips && !found; ++j) found = std::abs(lattice.node(0, j)[1]-edge) <= 1e-12*lattice.span;
            if (!found) throw std::invalid_argument("the lattice has no strip edge on a slipstream's edge: build it with slipstream_cuts");
        }

    // The speed and the upwash each strip meets: those of the tube its middle lies in, from its profile if it has one.
    SlipstreamSolution out;
    out.strip_speed.assign(strips, 1.);
    out.strip_upwash.assign(strips, 0.);
    for (int j = 0; j < strips; ++j) {
        const double left = lattice.node(0, j)[1], right = lattice.node(0, j+1)[1];
        const double middle = 0.5*(left+right);
        for (const auto& tube : tubes) {
            if (!(std::abs(middle-tube.y) < tube.radius)) continue;
            out.strip_speed[j] = tube.given->speed;
            if (!tube.given->profile) continue;
            const auto& p = *tube.given->profile;
            const double r = std::abs(middle-tube.y);
            auto at = [&](const std::vector<double>& v) {
                if (r <= p.r.front()) return v.front();
                if (r >= p.r.back()) return v.back();
                const std::size_t k = static_cast<std::size_t>(std::upper_bound(p.r.begin(), p.r.end(), r)-p.r.begin());
                const double f = (r-p.r[k-1])/(p.r[k]-p.r[k-1]);
                return v[k-1]+f*(v[k]-v[k-1]);
            };
            // A strip whose middle is within a quarter of its width of the axis straddles it and takes the mean of the two
            // sides, so that it and its mirror image agree whatever the rounding of their middles. Every other strip lies half
            // a strip or more from the axis and takes the side of its middle.
            if (r < 0.25*std::abs(right-left)) {
                out.strip_speed[j] = 0.5*(at(p.inboard.speed)+at(p.outboard.speed));
                out.strip_upwash[j] = 0.5*(at(p.inboard.upwash)+at(p.outboard.upwash));
                continue;
            }
            const bool inboard = tube.y > 0 ? middle < tube.y : tube.y < 0 ? middle > tube.y : middle < 0;
            const auto& side = inboard ? p.inboard : p.outboard;
            out.strip_speed[j] = at(side.speed);
            out.strip_upwash[j] = at(side.upwash);
        }
    }
    // Counted before any panel is built, so that a huge count is refused without allocating it.
    std::size_t counted = nw;
    for (const auto& tube : tubes) counted += static_cast<std::size_t>(tube.given->around)*static_cast<std::size_t>(tube.given->along);
    if (counted > 8192) throw std::invalid_argument("more than 8192 panels on the wing and the slipstreams: the dense matrix would need more than 0.5 GB");
    std::vector<TubePanel> panels;
    for (std::size_t k = 0; k < tubes.size(); ++k) add_panels(wing, tubes[k], t, k, panels);
    const std::size_t nt = panels.size(), n = nw+nt;
    out.tube_panels = static_cast<int>(nt);

    const Vec3 up = unit(cross(t, Vec3{0, 1, 0}));
    std::vector<Lattice> flat;
    for (const auto& tube : tubes) flat.push_back(flattened(lattice, up, trailing_edge(section_at(wing, tube.y))));
    std::vector<double> m(n*n, 0.), x(n, 0.);
    for (std::size_t p = 0; p < nw; ++p) {
        const Panel& target = lattice.panels[p];
        for (std::size_t q = 0; q < nw; ++q) {
            const Panel& source = lattice.panels[q];
            m[p*n+q] = dot(horseshoe(lattice, source.row, source.strip, t, target.control), target.normal);
        }
        for (std::size_t k = 0; k < nt; ++k) m[p*n+nw+k] = dot(tube_velocity(panels[k], flat[panels[k].tube].panels[p].control), target.normal);
        const double u = out.strip_speed[target.strip], w = out.strip_upwash[target.strip];
        x[p] = -u*u*dot(t, target.normal);
        if (w != 0) x[p] -= u*w*dot(up, target.normal);
    }
    // At a tube's edge sigma = -2 lambda m, with m the mean of the normal derivative of psi on both sides. A panel's own
    // normal velocity there is the mean of both sides, zero.
    for (std::size_t i = 0; i < nt; ++i) {
        const TubePanel& target = panels[i];
        const double twice = 2*tubes[target.tube].lambda;
        const std::size_t row = (nw+i)*n;
        m[row+nw+i] = 1;
        if (twice == 0) continue;
        for (std::size_t q = 0; q < nw; ++q) {
            const Panel& source = lattice.panels[q];
            m[row+q] = twice*dot(horseshoe(flat[target.tube], source.row, source.strip, t, target.control), target.normal);
        }
        for (std::size_t k = 0; k < nt; ++k)
            if (k != i) m[row+nw+k] = twice*dot(tube_velocity(panels[k], target.control), target.normal);
    }
    detail::solve_dense(m, x, "singular slipstream matrix");
    const std::span<const double> g(x.data(), nw), sigma(x.data()+nw, nt);
    out.largest_source.assign(given.size(), 0.);
    for (std::size_t k = 0; k < nt; ++k) {
        double& largest = out.largest_source[tubes[panels[k].tube].index];
        largest = std::max(largest, std::abs(sigma[k]));
    }

    // The wing's vortices in g, as vortex_system in wing.cpp lays them out, and the same laid flat for each tube.
    auto strength = [&](int row, int strip) { return strip < 0 || strip >= strips ? 0. : g[row*strips+strip]; };
    const std::vector<Segment> segments = wing_segments(lattice, g);
    std::vector<std::vector<Segment>> flat_segments;
    for (const auto& f : flat) flat_segments.push_back(wing_segments(f, g));
    std::vector<std::pair<Vec3, double>> wake;
    for (int k = 0; k <= strips; ++k) {
        double s = 0;
        for (int i = 0; i < rows; ++i) s += strength(i, k-1)-strength(i, k);
        wake.push_back({lattice.node(rows, k), s});
    }
    // The tubes' velocity on segment `index`, each tube's at the segment laid flat for it, moved by `offset`.
    auto from_tubes = [&](std::size_t index, const Vec3& offset) {
        Vec3 v{};
        for (std::size_t k = 0; k < nt; ++k)
            if (sigma[k] != 0) {
                const Segment& f = flat_segments[panels[k].tube][index];
                v += sigma[k]*tube_velocity(panels[k], 0.5*(f.a+f.b)+offset);
            }
        return v;
    };
    // Force per unit density on each segment: g (t + grad psi / U^2) x dl, with U the speed the segment meets. On an edge
    // between strips of the same speed, that speed. On a cut the segment lies on the tube's panel edges; there the tubes'
    // part is taken just to either side, each with its own 1 / U^2, and the two are averaged.
    auto inverse = [&](int strip) { const double u = out.strip_speed[strip]; return 1/(u*u); };
    // The upwash turns the onset: t + (w / U) e on a strip, the mean of the two strips on an edge between them.
    auto tilt = [&](int strip) { return out.strip_upwash[strip]/out.strip_speed[strip]; };
    const Vec3 lift_axis = unit(cross(t, Vec3{0, 1, 0})), side{0, 1, 0};
    std::vector<Vec3> strip_force(strips);
    Vec3 force{};
    for (std::size_t index = 0; index < segments.size(); ++index) {
        const Segment& s = segments[index];
        if (s.strength == 0) continue;
        const Vec3 mid = 0.5*(s.a+s.b);
        Vec3 grad{};
        for (std::size_t k = 0; k < segments.size(); ++k)
            if (k != index && segments[k].strength != 0) grad += segments[k].strength*segment_velocity(segments[k].a, segments[k].b, mid);
        for (const auto& [a, w] : wake) if (w != 0) grad += w*semi_infinite_velocity(a, t, mid);
        Vec3 scaled;
        if (s.left < 0 || s.right >= strips || s.bound) {
            const double scale = inverse(s.left < 0 ? s.right : s.left);
            scaled = scale*(grad+from_tubes(index, {}));
        } else if (out.strip_speed[s.left] == out.strip_speed[s.right]) {
            scaled = inverse(s.left)*(grad+from_tubes(index, {}));
        } else {
            const double step = 1e-6*std::max(lattice.span, 1e-300);
            scaled = 0.5*(inverse(s.left)*(grad+from_tubes(index, -step*side))+inverse(s.right)*(grad+from_tubes(index, step*side)));
        }
        const bool one = s.left < 0 || s.right >= strips || s.bound;
        const double turn = one ? tilt(s.left < 0 ? s.right : s.left) : 0.5*(tilt(s.left)+tilt(s.right));
        const Vec3 onset = turn != 0 ? t+turn*up : t;
        const Vec3 f = s.strength*cross(onset+scaled, s.b-s.a);
        force += f;
        if (s.bound || s.left < 0) strip_force[s.bound ? s.left : s.right] += f;
        else if (s.right >= strips) strip_force[s.left] += f;
        else {
            strip_force[s.left] += 0.5*f;
            strip_force[s.right] += 0.5*f;
        }
    }
    const double q = 0.5, qs = q*lattice.area;
    WingSolution& w = out.wing;
    w.alpha = alpha_degrees;
    w.near_field.lift = dot(force, lift_axis)/qs;
    w.circulation.assign(nw, 0.);
    std::vector<double> strip_g(strips, 0.);
    for (std::size_t p = 0; p < nw; ++p) {
        const int j = lattice.panels[p].strip;
        w.circulation[p] = g[p]/out.strip_speed[j];
        strip_g[j] += g[p];
    }
    for (int j = 0; j < strips; ++j) {
        const Vec3 &l0 = lattice.node(0, j), &l1 = lattice.node(0, j+1);
        const Vec3 &t0 = lattice.node(rows, j), &t1 = lattice.node(rows, j+1);
        w.strips.push_back({0.5*(l0[1]+l1[1]), 0.5*(norm(t0-l0)+norm(t1-l1)), strip_g[j]/out.strip_speed[j],
                            dot(strip_force[j], lift_axis)/q});
    }
    return out;
}
}  // namespace aero
