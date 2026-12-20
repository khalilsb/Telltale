#include "aero/aircraft.hpp"
#include "dense.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace aero {
namespace {
constexpr double pi = std::numbers::pi;
constexpr std::size_t max_panels = 8192;
Vec3 operator+(const Vec3& a, const Vec3& b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
Vec3 operator-(const Vec3& a, const Vec3& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
Vec3 operator*(double s, const Vec3& a) { return {s*a[0], s*a[1], s*a[2]}; }
Vec3& operator+=(Vec3& a, const Vec3& b) { a = a+b; return a; }
double dot(const Vec3& a, const Vec3& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }

// Distance from p to the part of the line from a along the unit vector t that ends after `length`.
double distance(const Vec3& a, const Vec3& t, double length, const Vec3& p) {
    const Vec3 r = p-a;
    return norm(r-std::clamp(dot(r, t), 0., length)*t);
}

// A straight vortex: from a to b, or from a along the stream without end.
struct Line { Vec3 a, b; double width; bool endless; };
Vec3 velocity(const Line& line, const Vec3& t, const Vec3& p, bool other_surface) {
    const Vec3 v = line.endless ? semi_infinite_velocity(line.a, t, p) : segment_velocity(line.a, line.b, p);
    if (!other_surface || v == Vec3{}) return v;
    const Vec3 along = line.b-line.a;
    const double length = line.endless ? INFINITY : norm(along);
    return wake_core(distance(line.a, line.endless ? t : (1/length)*along, length, p), line.width)*v;
}

// The lines of one lattice: the bound vortex of every panel, and along every strip edge the pieces between the
// panels' edges and quarter points, then the wake. A panel's horseshoe is its bound vortex and what lies behind it.
struct Lines {
    int rows, strips;
    const PlacedSurface& surface;
    explicit Lines(const PlacedSurface& s) : rows(s.lattice.rows), strips(s.lattice.strips), surface(s) {}
    Vec3 quarter(int i, int k) const {
        const Vec3 &a = surface.lattice.node(i, k), &b = surface.lattice.node(i+1, k);
        return a+0.25*(b-a);
    }
    Line bound(int i, int j) const {
        const auto& p = surface.lattice.panels[i*strips+j];
        return {p.bound_start, p.bound_end, 0.5*(surface.width[j]+surface.width[j+1]), false};
    }
    Line ahead(int i, int k) const { return {surface.lattice.node(i, k), quarter(i, k), surface.width[k], false}; }
    Line behind(int i, int k) const { return {quarter(i, k), surface.lattice.node(i+1, k), surface.width[k], false}; }
    Line wake(int k) const { return {surface.lattice.node(rows, k), {}, surface.width[k], true}; }

    // Velocity at p from each panel's horseshoe of unit circulation.
    void horseshoes(const Vec3& t, const Vec3& p, bool other, std::vector<Vec3>& out) const {
        out.resize(static_cast<std::size_t>(rows)*strips);
        std::vector<Vec3> leg(static_cast<std::size_t>(rows)*(strips+1));
        for (int k = 0; k <= strips; ++k) {
            Vec3 rest = velocity(wake(k), t, p, other);
            for (int i = rows; i-- > 0;) {
                rest += velocity(behind(i, k), t, p, other);
                leg[i*(strips+1)+k] = rest;
                rest += velocity(ahead(i, k), t, p, other);
            }
        }
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < strips; ++j)
                out[i*strips+j] = velocity(bound(i, j), t, p, other)+leg[i*(strips+1)+j+1]-leg[i*(strips+1)+j];
    }
};

// A line with the circulation of all horseshoes that share it.
struct Loaded { Line line; double strength; int strip_left, strip_right; std::size_t surface; };
std::vector<Loaded> loaded_lines(const Lines& lines, std::span<const double> gamma, std::size_t surface) {
    std::vector<Loaded> out;
    const int rows = lines.rows, strips = lines.strips;
    auto g = [&](int i, int j) { return j < 0 || j >= strips ? 0. : gamma[i*strips+j]; };
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < strips; ++j) out.push_back({lines.bound(i, j), g(i, j), j, j, surface});
    for (int k = 0; k <= strips; ++k) {
        double strength = 0;   // along the stream, the sum over the rows ahead
        for (int i = 0; i < rows; ++i) {
            if (i > 0) out.push_back({lines.ahead(i, k), strength, k-1, k, surface});
            strength += g(i, k-1)-g(i, k);
            out.push_back({lines.behind(i, k), strength, k-1, k, surface});
        }
        out.push_back({lines.wake(k), strength, k-1, k, surface});
    }
    return out;
}

WingForces components(const Vec3& force, const Vec3& t, double scale) {
    Vec3 lift = cross(t, Vec3{0, 1, 0});
    lift = (1/norm(lift))*lift;
    return {dot(force, lift)/scale, dot(force, t)/scale, dot(force, cross(lift, t))/scale};
}

// Far downstream the wakes of all surfaces cross one plane. Forces per unit density and speed.
WingForces far_field(std::span<const PlacedSurface> surfaces, std::span<const std::vector<double>> strip_circulation,
                     const Vec3& t) {
    auto project = [&t](const Vec3& v) { return v-dot(v, t)*t; };
    Vec3 force{};
    double drag = 0;
    for (std::size_t a = 0; a < surfaces.size(); ++a) {
        const auto& at = surfaces[a].lattice;
        for (int j = 0; j < at.strips; ++j) {
            const Vec3 &left = at.node(at.rows, j), &right = at.node(at.rows, j+1);
            const Vec3 point = left+at.control_fraction[j]*(right-left);
            Vec3 wash{};
            for (std::size_t b = 0; b < surfaces.size(); ++b) {
                const auto& from = surfaces[b].lattice;
                const auto& g = strip_circulation[b];
                for (int k = 0; k <= from.strips; ++k) {
                    const double shed = (k > 0 ? g[k-1] : 0.)-(k < from.strips ? g[k] : 0.);
                    const Vec3 r = project(point-from.node(from.rows, k));
                    const double r2 = dot(r, r);
                    if (r2 > 0) wash += (shed*(a == b ? 1. : wake_core(std::sqrt(r2), surfaces[b].width[k]))/(2*pi*r2))*cross(t, r);
                }
            }
            const Vec3 across = cross(t, project(right-left));   // normal times the width of the strip's wake
            force += strip_circulation[a][j]*across;
            drag -= 0.5*strip_circulation[a][j]*dot(wash, across);
        }
    }
    auto out = components(force, t, 1);
    out.drag = drag;
    return out;
}
}  // namespace

double wake_core(double distance, double width) {
    const double u = distance*distance/(width*width);
    return u > 40 ? 1. : 1-(1-2*u)*std::exp(-u);
}

PlacedSurface place(const Surface& surface) {
    auto settings = surface.lattice;
    settings.half = surface.vertical;
    PlacedSurface out{surface.name, build_lattice(surface.wing, settings), {}};
    if (!std::isfinite(surface.setting) || std::abs(surface.setting) > 90)
        throw std::invalid_argument("the setting of a surface must be within 90 degrees");
    for (double v : surface.position) if (!std::isfinite(v)) throw std::invalid_argument("the position of a surface must be finite");
    auto& lattice = out.lattice;
    out.width.assign(lattice.strips+1, 0);
    for (int k = 0; k <= lattice.strips; ++k) {
        auto strip = [&](int j) { const Vec3 d = lattice.node(0, j+1)-lattice.node(0, j); return std::hypot(d[1], d[2]); };
        out.width[k] = 0.5*(strip(std::max(k-1, 0))+strip(std::min(k, lattice.strips-1)));
    }
    const double angle = surface.setting*pi/180, co = std::cos(angle), si = std::sin(angle);
    auto turned = [&](const Vec3& v) {
        const Vec3 w{v[0]*co+v[2]*si, v[1], v[2]*co-v[0]*si};
        return surface.vertical ? Vec3{w[0], -w[2], w[1]} : w;
    };
    auto moved = [&](const Vec3& v) { return turned(v)+surface.position; };
    for (auto& node : lattice.nodes) node = moved(node);
    for (auto& p : lattice.panels) {
        p.bound_start = moved(p.bound_start);
        p.bound_end = moved(p.bound_end);
        p.control = moved(p.control);
        p.normal = turned(p.normal);
    }
    return out;
}

AircraftSolution solve_aircraft(std::span<const PlacedSurface> surfaces, double alpha_degrees, double beta_degrees,
                                const AircraftReference& reference, std::span<const double> circulation) {
    if (surfaces.empty()) throw std::invalid_argument("an aircraft needs at least one surface");
    for (double v : {reference.area, reference.chord, reference.span})
        if (!(v > 0 && std::isfinite(v))) throw std::invalid_argument("the reference area, chord and span must be positive");
    std::vector<std::size_t> first{0};
    for (const auto& s : surfaces) first.push_back(first.back()+s.lattice.panels.size());
    const std::size_t n = first.back();
    if (n > max_panels) throw std::invalid_argument("more than 8192 panels: the dense matrix would need more than 0.5 GB");
    const Vec3 t = freestream(alpha_degrees, beta_degrees);

    std::vector<double> gamma(n);
    if (!circulation.empty()) {
        if (circulation.size() != n) throw std::invalid_argument("prescribed circulation needs one value per panel, "+std::to_string(n));
        std::copy(circulation.begin(), circulation.end(), gamma.begin());
    } else {
        std::vector<double> matrix(n*n);
        std::vector<Vec3> from;
        for (std::size_t a = 0; a < surfaces.size(); ++a)
            for (std::size_t p = first[a]; p < first[a+1]; ++p) {
                const auto& panel = surfaces[a].lattice.panels[p-first[a]];
                gamma[p] = -dot(t, panel.normal);
                for (std::size_t b = 0; b < surfaces.size(); ++b) {
                    Lines(surfaces[b]).horseshoes(t, panel.control, a != b, from);
                    for (std::size_t q = 0; q < from.size(); ++q) matrix[p*n+first[b]+q] = dot(from[q], panel.normal);
                }
            }
        detail::solve_dense(matrix, gamma, "singular vortex-lattice matrix");
    }

    AircraftSolution out;
    out.alpha = alpha_degrees;
    out.beta = beta_degrees;
    std::vector<std::vector<double>> strip_circulation;
    std::vector<Loaded> all;
    for (std::size_t a = 0; a < surfaces.size(); ++a) {
        const auto& lattice = surfaces[a].lattice;
        const std::span<const double> own(gamma.data()+first[a], gamma.data()+first[a+1]);
        auto& sums = strip_circulation.emplace_back(lattice.strips, 0.);
        SurfaceLoads loads;
        loads.circulation.assign(own.begin(), own.end());
        for (std::size_t p = 0; p < own.size(); ++p) sums[lattice.panels[p].strip] += own[p];
        for (int j = 0; j < lattice.strips; ++j) {
            const Vec3 &l0 = lattice.node(0, j), &l1 = lattice.node(0, j+1);
            loads.strips.push_back({0.5*(l0+l1), 0.5*(norm(lattice.node(lattice.rows, j)-l0)+norm(lattice.node(lattice.rows, j+1)-l1)), sums[j]});
        }
        out.surfaces.push_back(std::move(loads));
        const auto lines = loaded_lines(Lines(surfaces[a]), own, a);
        all.insert(all.end(), lines.begin(), lines.end());
    }
    // Kutta-Joukowski on every line that is bound to a surface, at its middle.
    const double scale = 0.5*reference.area;
    std::vector<Vec3> force(surfaces.size()), moment(surfaces.size());
    for (std::size_t k = 0; k < all.size(); ++k) {
        const auto& s = all[k];
        if (s.line.endless || s.strength == 0) continue;
        const Vec3 middle = 0.5*(s.line.a+s.line.b);
        Vec3 v = t;
        for (std::size_t q = 0; q < all.size(); ++q)
            if (q != k && all[q].strength != 0) v += all[q].strength*velocity(all[q].line, t, middle, all[q].surface != s.surface);
        const Vec3 f = s.strength*cross(v, s.line.b-s.line.a);
        force[s.surface] += f;
        moment[s.surface] += cross(middle-reference.point, f);
    }
    Vec3 total{};
    const Vec3 arm{reference.span, reference.chord, reference.span};
    for (std::size_t a = 0; a < surfaces.size(); ++a) {
        total += force[a];
        out.surfaces[a].force = components(force[a], t, scale);
        for (int k = 0; k < 3; ++k) out.moment[k] += out.surfaces[a].moment[k] = moment[a][k]/(scale*arm[k]);
    }
    out.near_field = components(total, t, scale);
    out.far_field = far_field(surfaces, strip_circulation, t);
    for (double* v : {&out.far_field.lift, &out.far_field.drag, &out.far_field.side}) *v /= scale;
    return out;
}

namespace {
std::vector<PlacedSurface> placed(std::span<const Surface> surfaces) {
    std::vector<PlacedSurface> out;
    for (const auto& s : surfaces) out.push_back(place(s));
    return out;
}

// Near-field force along x, y, z from its components along the lift, the stream and the side.
Vec3 along_axes(const WingForces& f, const Vec3& t) {
    Vec3 lift = cross(t, Vec3{0, 1, 0});
    lift = (1/norm(lift))*lift;
    return f.lift*lift+f.drag*t+f.side*cross(lift, t);
}

LoadSlope slope(const AircraftSolution& up, const AircraftSolution& down, double difference) {
    auto of = [difference](double a, double b) { return (a-b)/difference; };
    auto forces = [&of](const WingForces& a, const WingForces& b) {
        return WingForces{of(a.lift, b.lift), of(a.drag, b.drag), of(a.side, b.side)};
    };
    const Vec3 a = along_axes(up.near_field, freestream(up.alpha, up.beta)), b = along_axes(down.near_field, freestream(down.alpha, down.beta));
    LoadSlope out{forces(up.near_field, down.near_field), forces(up.far_field, down.far_field)};
    for (int k = 0; k < 3; ++k) {
        out.moment[k] = of(up.moment[k], down.moment[k]);
        out.force[k] = of(a[k], b[k]);
    }
    return out;
}
}  // namespace

Stability stability(std::span<const Surface> surfaces, double alpha_degrees, double beta_degrees, const AircraftReference& reference) {
    constexpr double h = Stability::step;
    Stability out;
    const auto here = placed(surfaces);
    auto at = [&](double alpha, double beta) { return solve_aircraft(here, alpha, beta, reference); };
    out.alpha = slope(at(alpha_degrees+h, beta_degrees), at(alpha_degrees-h, beta_degrees), 2*h);
    out.beta = slope(at(alpha_degrees, beta_degrees+h), at(alpha_degrees, beta_degrees-h), 2*h);
    for (std::size_t k = 0; k < surfaces.size(); ++k) {
        auto turned = [&](double by) {
            auto all = here;
            Surface s = surfaces[k];
            s.setting += by;
            all[k] = place(s);
            return solve_aircraft(all, alpha_degrees, beta_degrees, reference);
        };
        out.setting.push_back(slope(turned(h), turned(-h), 2*h));
    }
    // Moving the reference point back by d adds d times the force along z to the moment.
    if (std::abs(out.alpha.force[2]) > 1e-12)
        out.neutral_x = reference.point[0]-out.alpha.moment[1]*reference.chord/out.alpha.force[2];
    return out;
}

Trim trim(std::vector<Surface> surfaces, std::size_t turned, double lift, double beta_degrees, const AircraftReference& reference) {
    if (turned >= surfaces.size()) throw std::invalid_argument("trim needs one of the surfaces");
    if (surfaces[turned].vertical) throw std::invalid_argument("a vertical surface cannot trim the pitching moment");
    if (!std::isfinite(lift)) throw std::invalid_argument("the lift to trim for must be finite");
    constexpr double h = Stability::step;
    auto all = placed(surfaces);
    auto at = [&](double alpha, double setting) {
        surfaces[turned].setting = setting;
        all[turned] = place(surfaces[turned]);
        return solve_aircraft(all, alpha, beta_degrees, reference);
    };
    Trim out;
    out.setting = surfaces[turned].setting;
    for (out.passes = 1; ; ++out.passes) {
        out.solution = at(out.alpha, out.setting);
        const double miss = out.solution.far_field.lift-lift, moment = out.solution.moment[1];
        if (std::abs(miss) < Trim::tolerance && std::abs(moment) < Trim::tolerance) return out;
        if (out.passes == Trim::max_passes) break;
        const auto a1 = at(out.alpha+h, out.setting), a0 = at(out.alpha-h, out.setting);
        const auto s1 = at(out.alpha, out.setting+h), s0 = at(out.alpha, out.setting-h);
        const double la = (a1.far_field.lift-a0.far_field.lift)/(2*h), ls = (s1.far_field.lift-s0.far_field.lift)/(2*h);
        const double ma = (a1.moment[1]-a0.moment[1])/(2*h), ms = (s1.moment[1]-s0.moment[1])/(2*h);
        const double det = la*ms-ls*ma;
        if (!(std::abs(det) > 1e-9*(std::abs(la*ms)+std::abs(ls*ma)))) break;   // the surface turns the aircraft no other way than incidence does
        out.alpha -= (miss*ms-moment*ls)/det;
        out.setting -= (moment*la-miss*ma)/det;
        if (!(std::abs(out.alpha) < 90-h && std::abs(out.setting) < 90-h)) break;
    }
    throw std::runtime_error("no trimmed state found for this lift");
}
}  // namespace aero
