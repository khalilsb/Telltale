#include "aero/wing.hpp"
#include "dense.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>

namespace aero {
namespace {
constexpr double pi = std::numbers::pi;
Vec3 operator+(const Vec3& a, const Vec3& b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
Vec3 operator-(const Vec3& a, const Vec3& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
Vec3 operator*(double s, const Vec3& a) { return {s*a[0], s*a[1], s*a[2]}; }
Vec3& operator+=(Vec3& a, const Vec3& b) { a = a+b; return a; }
double dot(const Vec3& a, const Vec3& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
Vec3 unit(const Vec3& a) { return (1/norm(a))*a; }
double radians(double degrees) { return degrees*pi/180; }

// Points this close to a vortex line, relative to the segment, induce nothing.
constexpr double line_tolerance = 1e-10;
// A strip narrower than this, relative to the largest chord, is rejected. Near 1e-9
// its control points approach the line cutoff of its own legs and the near-field
// forces lose accuracy.
constexpr double narrowest_strip = 1e-8;
constexpr long long max_panels = 8192;

// How much steeper the mean line is at the control point of a row than the panel's straight
// line from edge to edge, in radians. The flow condition belongs to the slope at that point: with
// the panel's own slope a lattice of n rows misses about 1/n of the lift from camber.
double slope_excess(const MixedLine& line, int row, int rows) {
    if (line.flat()) return 0;
    const double front = static_cast<double>(row)/rows, back = static_cast<double>(row+1)/rows, xi = front+0.75*(back-front);
    return std::atan(line.slope(xi))-std::atan2(line.height(back)-line.height(front), back-front);
}

// The two sections that y lies between, and how far from the first to the second.
struct Between { const WingSection &inner, &outer; double fraction; };
Between sections_around(const Wing& wing, double y) {
    const auto& s = wing.sections;
    const double a = std::abs(y);
    auto upper = std::upper_bound(s.begin(), s.end(), a, [](double v, const WingSection& w) { return v < w.y; });
    if (upper == s.end()) upper = s.end()-1;
    if (upper == s.begin()) upper = s.begin()+1;
    const auto& w1 = *(upper-1);
    const auto& w2 = *upper;
    return {w1, w2, std::clamp((a-w1.y)/(w2.y-w1.y), 0., 1.)};
}

WingSection section_at(const Wing& wing, double y) {
    const auto [w1, w2, f] = sections_around(wing, y);
    auto lerp = [f = f](double u, double v) { return u+f*(v-u); };
    return {y, lerp(w1.x_leading, w2.x_leading), lerp(w1.z, w2.z), lerp(w1.chord, w2.chord),
            lerp(w1.twist, w2.twist)};
}

void check_wing(const Wing& wing, const LatticeSettings& settings) {
    const auto& s = wing.sections;
    if (s.size() < 2) throw std::invalid_argument("a wing needs at least two sections");
    if (s.front().y != 0) throw std::invalid_argument("the first wing section must be at y = 0");
    for (std::size_t k = 1; k < s.size(); ++k)
        if (!(s[k].y > s[k-1].y)) throw std::invalid_argument("wing sections must have increasing y");
    for (std::size_t k = 0; k < s.size(); ++k)
        if (!(s[k].chord > 0) && !(k+1 == s.size() && s[k].chord == 0))
            throw std::invalid_argument("chords must be positive, except zero at the tip");
    if (wing.camber != 0 && !(wing.camber_position > 0 && wing.camber_position < 1))
        throw std::invalid_argument("the camber position must lie between 0 and 1");
    for (const auto& section : s) {
        if (section.mean_line && section.mean_line->camber != 0
            && !(section.mean_line->position > 0 && section.mean_line->position < 1))
            throw std::invalid_argument("the camber position must lie between 0 and 1");
        // Here and not only at the strips, whose middles can miss a section.
        if (section.thickness && !(*section.thickness > 0 && *section.thickness <= 0.4))
            throw std::invalid_argument("section thickness must be above 0 and at most 0.4 chords");
    }
    if (settings.chordwise < 1) throw std::invalid_argument("chordwise panels must be at least 1");
    if (settings.spacing == SpanSpacing::cosine && !settings.half && (settings.spanwise < 2 || settings.spanwise%2))
        throw std::invalid_argument("spanwise panels must be even and at least 2");
    if (!settings.cuts.empty() && (settings.spacing != SpanSpacing::cosine || settings.half))
        throw std::invalid_argument("cuts need cosine spacing across the whole span");
    if (settings.half && settings.spacing == SpanSpacing::cosine && settings.spanwise < 1)
        throw std::invalid_argument("spanwise panels must be at least 1");
    const long long strips = settings.spacing == SpanSpacing::cosine
        ? settings.spanwise : (settings.half ? 1 : 2)*static_cast<long long>(s.size()-1);
    if (static_cast<long long>(settings.chordwise)*strips > max_panels)
        throw std::invalid_argument("more than " + std::to_string(max_panels) +
                                    " panels: the dense matrix would need more than 0.5 GB");
}

// Velocity at p of the horseshoe of panel (row, strip): bound segment, legs
// along the panel edges to the trailing edge, then along t.
Vec3 horseshoe(const Lattice& lattice, int row, int strip, const Vec3& t, const Vec3& p) {
    const Panel& panel = lattice.panels[row*lattice.strips+strip];
    Vec3 v = segment_velocity(panel.bound_start, panel.bound_end, p);
    auto leg = [&](const Vec3& start, int edge) {
        Vec3 w = segment_velocity(start, lattice.node(row+1, edge), p);
        for (int r = row+1; r < lattice.rows; ++r)
            w += segment_velocity(lattice.node(r, edge), lattice.node(r+1, edge), p);
        return w+semi_infinite_velocity(lattice.node(lattice.rows, edge), t, p);
    };
    return v+leg(panel.bound_end, strip+1)-leg(panel.bound_start, strip);
}

// The wing's vortex system with each segment's net circulation.
struct Segment { Vec3 a, b; double strength; int strip_left, strip_right; bool bound; int panel; };
struct VortexSystem {
    std::vector<Segment> wing;                    // bound and edge segments
    std::vector<std::pair<Vec3, double>> wake;    // semi-infinite, from each trailing-edge node
    Vec3 t;
    // The velocity at p, leaving out wing segment `own`: a segment induces nothing on
    // its own line, and at its own midpoint roundoff in the line test can say otherwise
    // when the segment is short against its distance from the origin.
    Vec3 velocity(const Vec3& p, std::size_t own = static_cast<std::size_t>(-1)) const {
        Vec3 v{};
        for (std::size_t k = 0; k < wing.size(); ++k)
            if (k != own && wing[k].strength != 0) v += wing[k].strength*segment_velocity(wing[k].a, wing[k].b, p);
        for (const auto& [a, g] : wake) if (g != 0) v += g*semi_infinite_velocity(a, t, p);
        return v;
    }
};
VortexSystem vortex_system(const Lattice& lattice, std::span<const double> gamma, const Vec3& t) {
    VortexSystem system{{}, {}, t};
    const int rows = lattice.rows, strips = lattice.strips;
    auto g = [&](int row, int strip) {
        return strip < 0 || strip >= strips ? 0. : gamma[row*strips+strip];
    };
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < strips; ++j) {
            const Panel& p = lattice.panels[i*strips+j];
            system.wing.push_back({p.bound_start, p.bound_end, g(i, j), j, j, true, i*strips+j});
        }
    for (int k = 0; k <= strips; ++k) {
        double strength = 0;   // downstream, the sum over the rows ahead
        for (int i = 0; i < rows; ++i) {
            strength += g(i, k-1)-g(i, k);
            const Vec3& n0 = lattice.node(i, k);
            const Vec3& n1 = lattice.node(i+1, k);
            const Vec3 quarter = n0+0.25*(n1-n0);
            system.wing.push_back({quarter, n1, strength, k-1, k, false, -1});
            if (i+1 < rows) {
                const Vec3& n2 = lattice.node(i+2, k);
                system.wing.push_back({n1, n1+0.25*(n2-n1), strength, k-1, k, false, -1});
            }
        }
        system.wake.push_back({lattice.node(rows, k), strength});
    }
    return system;
}

Vec3 lift_direction(const Vec3& t) { return unit(cross(t, Vec3{0, 1, 0})); }
}  // namespace

Vec3 segment_velocity(const Vec3& a, const Vec3& b, const Vec3& p) {
    const Vec3 r1 = p-a, r2 = p-b, r0 = b-a;
    const Vec3 c = cross(r1, r2);
    const double c2 = dot(c, c);
    const double l1 = norm(r1), l2 = norm(r2);
    if (c2 <= line_tolerance*line_tolerance*dot(r0, r0)*(l1*l1+l2*l2) || l1 == 0 || l2 == 0) return {};
    return (dot(r0, (1/l1)*r1-(1/l2)*r2)/(4*pi*c2))*c;
}

Vec3 semi_infinite_velocity(const Vec3& a, const Vec3& t, const Vec3& p) {
    const Vec3 r = p-a;
    const Vec3 c = cross(t, r);
    const double c2 = dot(c, c);
    const double l = norm(r);
    if (l == 0 || c2 <= line_tolerance*line_tolerance*l*l) return {};
    return ((1+dot(t, r)/l)/(4*pi*c2))*c;
}

Vec3 freestream(double alpha_degrees, double beta_degrees) {
    const double a = radians(alpha_degrees), b = radians(beta_degrees);
    return {std::cos(a)*std::cos(b), -std::sin(b), std::sin(a)*std::cos(b)};
}

MixedLine mean_line_at(const Wing& wing, double y) {
    const auto [inner, outer, fraction] = sections_around(wing, y);
    const MeanLine shared{wing.camber, wing.camber_position};
    return {inner.mean_line.value_or(shared), outer.mean_line.value_or(shared), fraction};
}

std::optional<double> thickness_at(const Wing& wing, double y) {
    const auto [inner, outer, fraction] = sections_around(wing, y);
    if (!inner.thickness || !outer.thickness) return std::nullopt;
    return *inner.thickness+fraction*(*outer.thickness-*inner.thickness);
}

void check_strips(std::size_t given, int strips) {
    if (given != 1 && given != static_cast<std::size_t>((strips+1)/2))
        throw std::invalid_argument("sections of strips: give one, or one for each strip of a half-wing");
}

Lattice build_lattice(const Wing& wing, const LatticeSettings& settings) {
    check_wing(wing, settings);
    const double semi = wing.sections.back().y;
    std::vector<double> edges, controls;
    if (settings.half && settings.spacing == SpanSpacing::cosine) {
        const int n = settings.spanwise;
        for (int k = 0; k <= n; ++k) edges.push_back(k == n ? semi : 0.5*semi*(1-std::cos(pi*k/n)));
        for (int j = 0; j < n; ++j)
            controls.push_back((0.5*semi*(1-std::cos(pi*(j+0.5)/n))-edges[j])/(edges[j+1]-edges[j]));
    } else if (settings.spacing == SpanSpacing::cosine && !settings.cuts.empty()) {
        // Pieces between the tips and the cuts, each with cosine spacing; the middle one has an even number, so an edge at 0.
        std::vector<double> breaks{-semi};
        for (auto c = settings.cuts.rbegin(); c != settings.cuts.rend(); ++c) breaks.push_back(-*c);
        for (double c : settings.cuts) breaks.push_back(c);
        breaks.push_back(semi);
        for (std::size_t k = 1; k < breaks.size(); ++k)
            if (!(breaks[k] > breaks[k-1]) || (k > 1 && k+1 < breaks.size() && breaks[k] == 0))
                throw std::invalid_argument("cuts must be positive, increasing and below the tip");
        edges.push_back(-semi);
        for (std::size_t k = 0; k+1 < breaks.size(); ++k) {
            const double a = breaks[k], b = breaks[k+1];
            const bool middle = a < 0 && b > 0;
            int n = std::max(2, static_cast<int>(std::lround(settings.spanwise*(b-a)/(2*semi))));
            if (middle) n += n%2;
            for (int i = 1; i <= n; ++i)
                edges.push_back(i == n ? b : middle && 2*i == n ? 0. : a+0.5*(b-a)*(1-std::cos(pi*i/n)));
            for (int j = 0; j < n; ++j) {
                const double y = a+0.5*(b-a)*(1-std::cos(pi*(j+0.5)/n)), left = edges[edges.size()-1-n+j];
                controls.push_back((y-left)/(edges[edges.size()-n+j]-left));
            }
        }
    } else if (settings.spacing == SpanSpacing::cosine) {
        const int n = settings.spanwise;
        for (int k = 0; k <= n; ++k) edges.push_back(2*k == n ? 0. : -semi*std::cos(pi*k/n));
        for (int j = 0; j < n; ++j) {
            const double y = -semi*std::cos(pi*(j+0.5)/n);
            controls.push_back((y-edges[j])/(edges[j+1]-edges[j]));
        }
    } else {
        for (auto s = wing.sections.rbegin(); s != wing.sections.rend() && !settings.half; ++s) if (s->y > 0) edges.push_back(-s->y);
        for (const auto& s : wing.sections) edges.push_back(s.y);
        controls.assign(edges.size()-1, 0.5);
    }
    double scale = 0;
    for (const auto& s : wing.sections) scale = std::max(scale, s.chord);
    for (std::size_t k = 1; k < edges.size(); ++k)
        if (!(edges[k]-edges[k-1] > narrowest_strip*scale))
            throw std::invalid_argument(settings.spacing == SpanSpacing::cosine
                ? "the tip strips are narrower than 1e-8 of the largest chord; use fewer spanwise panels"
                : "a strip is narrower than 1e-8 of the largest chord; move the sections apart");
    Lattice lattice;
    lattice.rows = settings.chordwise;
    lattice.strips = static_cast<int>(edges.size())-1;
    lattice.control_fraction = controls;
    for (int i = 0; i <= lattice.rows; ++i) {
        const double xi = static_cast<double>(i)/lattice.rows;
        for (double y : edges) {
            const WingSection s = section_at(wing, y);
            const double c = s.chord, theta = radians(s.twist);
            const double x = c*xi, z = c*mean_line_at(wing, y).height(xi);
            lattice.nodes.push_back({s.x_leading+x*std::cos(theta)+z*std::sin(theta), y,
                                     s.z-x*std::sin(theta)+z*std::cos(theta)});
        }
    }
    for (int i = 0; i < lattice.rows; ++i) {
        for (int j = 0; j < lattice.strips; ++j) {
            const double excess = slope_excess(mean_line_at(wing, 0.5*(edges[j]+edges[j+1])), i, lattice.rows);
            const Vec3 &a = lattice.node(i, j), &b = lattice.node(i, j+1);
            const Vec3 &d = lattice.node(i+1, j), &c = lattice.node(i+1, j+1);
            Panel p;
            p.row = i;
            p.strip = j;
            p.bound_start = a+0.25*(d-a);
            p.bound_end = b+0.25*(c-b);
            const Vec3 left = a+0.75*(d-a), right = b+0.75*(c-b);
            p.control = left+controls[j]*(right-left);
            const Vec3 n = cross(c-a, b-d);
            p.normal = unit(n);
            if (excess != 0) {
                // Camber lies in planes of constant y. There the surface is steeper than the panel; along the
                // line through the control points it is not. Both directions together give the normal.
                const Vec3 back = c+d-a-b, across = right-left;
                const double co = std::cos(excess), si = std::sin(excess);
                const Vec3 steeper{co*back[0]-si*back[2], 0, si*back[0]+co*back[2]};
                p.normal = unit(cross(steeper, across-dot(across, p.normal)*p.normal));
            }
            p.area = 0.5*norm(n);
            lattice.area += 0.5*std::abs(n[2]);
            lattice.panels.push_back(p);
        }
    }
    lattice.span = settings.half ? semi : 2*semi;
    lattice.mean_chord = lattice.area/lattice.span;
    lattice.aspect_ratio = lattice.span*lattice.span/lattice.area;
    return lattice;
}

WingForces trefftz(std::span<const Vec3> trace, std::span<const double> strip_circulation, const Vec3& t,
                   std::span<const double> fraction) {
    const std::size_t strips = strip_circulation.size();
    if (trace.size() != strips+1) throw std::invalid_argument("a Trefftz trace needs one more point than strips");
    if (!fraction.empty() && fraction.size() != strips)
        throw std::invalid_argument("a Trefftz trace needs one evaluation point per strip");
    auto project = [&t](const Vec3& v) { return v-dot(v, t)*t; };
    // Trailing vortex k, downstream, carries the drop in circulation across it.
    std::vector<double> shed(strips+1);
    for (std::size_t k = 0; k <= strips; ++k)
        shed[k] = (k > 0 ? strip_circulation[k-1] : 0.)-(k < strips ? strip_circulation[k] : 0.);
    Vec3 force{};
    double drag = 0;
    for (std::size_t j = 0; j < strips; ++j) {
        const double f = fraction.empty() ? 0.5 : fraction[j];
        const Vec3 mid = trace[j]+f*(trace[j+1]-trace[j]);
        const Vec3 ds = project(trace[j+1]-trace[j]);
        Vec3 w{};
        for (std::size_t k = 0; k <= strips; ++k) {
            const Vec3 r = project(mid-trace[k]);
            const double r2 = dot(r, r);
            if (r2 > 0) w += (shed[k]/(2*pi*r2))*cross(t, r);
        }
        const Vec3 lift_per = cross(t, ds);   // normal times segment length
        force += strip_circulation[j]*lift_per;
        drag -= 0.5*strip_circulation[j]*dot(w, lift_per);
    }
    const Vec3 lift_axis = lift_direction(t);
    return {dot(force, lift_axis), drag, dot(force, cross(lift_axis, t))};
}

namespace {
// Normal velocity at each panel (row) from each horseshoe of unit circulation (column).
std::vector<double> influence(const Lattice& lattice, const Vec3& t) {
    const int n = static_cast<int>(lattice.panels.size());
    std::vector<double> a(static_cast<std::size_t>(n)*n);
    for (int q = 0; q < n; ++q) {
        const Panel& source = lattice.panels[q];
        for (int p = 0; p < n; ++p) {
            const Panel& target = lattice.panels[p];
            a[static_cast<std::size_t>(p)*n+q] =
                dot(horseshoe(lattice, source.row, source.strip, t, target.control), target.normal);
        }
    }
    return a;
}
}  // namespace

WingSolution solve_wing(const Lattice& lattice, double alpha_degrees, double beta_degrees,
                        const Vec3& moment_reference, std::optional<std::span<const double>> circulation) {
    const Vec3 t = freestream(alpha_degrees, beta_degrees);
    const int n = static_cast<int>(lattice.panels.size());
    std::vector<double> gamma(n);
    if (circulation) {
        if (static_cast<int>(circulation->size()) != n)
            throw std::invalid_argument("prescribed circulation needs one value per panel, " + std::to_string(n));
        std::copy(circulation->begin(), circulation->end(), gamma.begin());
    } else {
        auto a = influence(lattice, t);
        for (int p = 0; p < n; ++p) gamma[p] = -dot(t, lattice.panels[p].normal);
        detail::solve_dense(a, gamma, "singular vortex-lattice matrix");
    }

    WingSolution out;
    out.alpha = alpha_degrees;
    out.beta = beta_degrees;
    out.circulation = gamma;
    const double q = 0.5, qs = q*lattice.area;
    const Vec3 lift_axis = lift_direction(t), side_axis = cross(lift_axis, t);
    const VortexSystem system = vortex_system(lattice, gamma, t);
    const double root_z = lattice.node(0, lattice.strips/2)[2];
    std::vector<Vec3> strip_force(lattice.strips);
    Vec3 force{}, moment{}, along{};
    double bending = 0;
    out.pressure_jump.assign(n, 0);
    for (std::size_t index = 0; index < system.wing.size(); ++index) {
        const Segment& s = system.wing[index];
        if (s.strength == 0) continue;
        const Vec3 mid = 0.5*(s.a+s.b);
        const Vec3 f = s.strength*cross(t+system.velocity(mid, index), s.b-s.a);
        force += f;
        moment += cross(mid-moment_reference, f);
        along += cross(mid-moment_reference, Vec3{f[0], 0, 0});
        if (mid[1] > 0) bending += mid[1]*f[2]-(mid[2]-root_z)*f[1];
        if (s.bound) {
            strip_force[s.strip_left] += f;
            const Panel& p = lattice.panels[s.panel];
            out.pressure_jump[s.panel] = dot(f, p.normal)/(q*p.area);
        } else {
            // An edge between two strips shares its force; a tip edge gives all of it to its one strip.
            if (s.strip_left < 0) strip_force[s.strip_right] += f;
            else if (s.strip_right >= lattice.strips) strip_force[s.strip_left] += f;
            else {
                strip_force[s.strip_left] += 0.5*f;
                strip_force[s.strip_right] += 0.5*f;
            }
        }
    }
    out.near_field = {dot(force, lift_axis)/qs, dot(force, t)/qs, dot(force, side_axis)/qs};

    std::vector<Vec3> trace;
    std::vector<double> strip_circulation(lattice.strips, 0.);
    for (int k = 0; k <= lattice.strips; ++k) trace.push_back(lattice.node(lattice.rows, k));
    for (int i = 0; i < lattice.rows; ++i)
        for (int j = 0; j < lattice.strips; ++j) strip_circulation[j] += gamma[i*lattice.strips+j];
    const WingForces far = trefftz(trace, strip_circulation, t, lattice.control_fraction);
    out.far_field = {far.lift/qs, far.drag/qs, far.side/qs};

    const Vec3 size{qs*lattice.span, qs*lattice.mean_chord, qs*lattice.span};
    for (int k = 0; k < 3; ++k) {
        out.moment[k] = moment[k]/size[k];
        out.moment_along[k] = along[k]/size[k];
    }
    out.root_bending = bending/(qs*lattice.span);
    for (int j = 0; j < lattice.strips; ++j) {
        const Vec3 &l0 = lattice.node(0, j), &l1 = lattice.node(0, j+1);
        const Vec3 &t0 = lattice.node(lattice.rows, j), &t1 = lattice.node(lattice.rows, j+1);
        out.strips.push_back({0.5*(l0[1]+l1[1]), 0.5*(norm(t0-l0)+norm(t1-l1)), strip_circulation[j],
                              dot(strip_force[j], lift_axis)/q});
    }
    return out;
}

StripResponse::StripResponse(const Lattice& lattice, double alpha_degrees) : strips_(lattice.strips) {
    const Vec3 t = freestream(alpha_degrees, 0);
    const std::size_t n = lattice.panels.size(), columns = 1+strips_;
    columns_.assign(n*columns, 0);
    for (std::size_t p = 0; p < n; ++p) {
        const Panel& panel = lattice.panels[p];
        const Vec3 line = lattice.node(0, panel.strip+1)-lattice.node(0, panel.strip);
        const double width = std::hypot(line[1], line[2]);
        const Vec3 span{0, line[1]/width, line[2]/width};
        columns_[p*columns] = -dot(t, panel.normal);
        // Lowering by d adds -d times the strip's lift direction, t x span, to the free stream.
        columns_[p*columns+1+panel.strip] = dot(cross(t, span), panel.normal);
    }
    auto a = influence(lattice, t);
    detail::solve_dense(a, columns_, columns, "singular vortex-lattice matrix");
}

std::vector<double> StripResponse::circulation(std::span<const double> lowered) const {
    if (lowered.size() != strips_) throw std::invalid_argument("expected one change of incidence per strip");
    const std::size_t columns = 1+strips_;
    std::vector<double> out(columns_.size()/columns);
    for (std::size_t p = 0; p < out.size(); ++p) {
        out[p] = columns_[p*columns];
        for (std::size_t j = 0; j < strips_; ++j) out[p] += columns_[p*columns+1+j]*lowered[j]*std::numbers::pi/180;
    }
    return out;
}

double stretching(double mach) {
    if (!(mach >= 0 && mach < 1)) throw std::invalid_argument("mach must be at least 0 and below 1");
    return std::sqrt(1-mach*mach);
}

Wing stretched(const Wing& wing, double b) {
    Wing out = wing;
    out.camber *= b;
    for (auto& s : out.sections) {
        s.y *= b;
        s.z *= b;
        s.twist *= b;
        if (s.mean_line) s.mean_line->camber *= b;
    }
    return out;
}

WingSolution unstretched(WingSolution s, const Lattice& flow, const Lattice& lattice, double alpha_degrees, double b) {
    const double b2 = b*b, b3 = b2*b;
    // Without twist the stretched wing has b times the area, and the same mean chord.
    const double area = flow.area/(b*lattice.area);
    s.alpha = alpha_degrees;
    // Lift is pressure times dx dy over S, and dy / S does not change. Drag is that times a slope, which is b times smaller.
    auto real = [&](WingForces& f) { f.lift *= area/b2; f.side *= area/b2; f.drag *= area/b3; };
    real(s.near_field);
    real(s.far_field);
    // A force is pressure times area over b^3, or over b^4 along x, where the area faces a slope. A lever across the
    // stream, y or z, adds another b. Pitch is on the mean chord and not on the span, so twist enters twice.
    const Vec3 along = s.moment_along, rest = s.moment-along;
    s.moment_along = {0, area*area*along[1]/(b2*b2), area*along[2]/b3};
    s.moment = s.moment_along+Vec3{area*rest[0]/b2, area*area*rest[1]/b2, area*rest[2]/b};
    s.root_bending *= area/b2;
    for (double& g : s.circulation) g /= b2;
    for (double& p : s.pressure_jump) p /= b2;
    for (int j = 0; j < lattice.strips; ++j) {
        auto& strip = s.strips[j];
        const Vec3 &l0 = lattice.node(0, j), &l1 = lattice.node(0, j+1);
        const Vec3 &t0 = lattice.node(lattice.rows, j), &t1 = lattice.node(lattice.rows, j+1);
        strip.y = 0.5*(l0[1]+l1[1]);
        strip.chord = 0.5*(norm(t0-l0)+norm(t1-l1));
        strip.circulation /= b2;
        strip.lift /= b3;   // pressure times area, and the strip is b times narrower
    }
    return s;
}

double critical_pressure(double mach) {
    constexpr double g = 1.4;
    const double m2 = mach*mach;
    if (m2 == 0) return -INFINITY;
    return 2/(g*m2)*(std::pow((2+(g-1)*m2)/(g+1), g/(g-1))-1);
}

std::optional<double> LiftCurve::alpha_for(double lift) const {
    const double ratio = lift/std::hypot(zero, ninety);
    if (!(std::abs(ratio) <= 1)) return std::nullopt;
    return (std::asin(ratio)-std::atan2(zero, ninety))*180/pi;
}

LiftCurve lattice_section(const Wing& wing, int chordwise) {
    return lattice_section(MixedLine(MeanLine{wing.camber, wing.camber_position}), chordwise);
}

LiftCurve lattice_section(const MixedLine& line, int chordwise) {
    if (chordwise < 1) throw std::invalid_argument("chordwise panels must be at least 1");
    const std::size_t n = chordwise;
    std::vector<double> x(n+1), z(n+1), a(n*n), b(2*n);
    for (std::size_t i = 0; i <= n; ++i) {
        x[i] = static_cast<double>(i)/n;
        z[i] = line.height(x[i]);
    }
    for (std::size_t i = 0; i < n; ++i) {
        const double dx = x[i+1]-x[i], dz = z[i+1]-z[i], length = std::hypot(dx, dz);
        // The panel turned to the mean line's slope at its control point.
        const double excess = slope_excess(line, static_cast<int>(i), chordwise);
        const double tx = dx*std::cos(excess)-dz*std::sin(excess), tz = dx*std::sin(excess)+dz*std::cos(excess);
        for (std::size_t k = 0; k < n; ++k) {
            // From the vortex a quarter along panel k to the control point three quarters along panel i.
            const double rx = x[i]+0.75*dx-(x[k]+0.25*(x[k+1]-x[k])), rz = z[i]+0.75*dz-(z[k]+0.25*(z[k+1]-z[k]));
            a[i*n+k] = (rx*tx+rz*tz)/(length*2*pi*(rx*rx+rz*rz));
        }
        b[2*i] = -tz/length;
        b[2*i+1] = tx/length;
    }
    detail::solve_dense(a, b, 2, "singular vortex-lattice matrix");
    LiftCurve out;
    for (std::size_t k = 0; k < n; ++k) {
        out.zero += 2*b[2*k];
        out.ninety += 2*b[2*k+1];
    }
    return out;
}

std::optional<double> Thickness::lowered(double lift) const {
    const auto with = thick.alpha_for(lift), without = thin.alpha_for(lift);
    if (!with || !without) return std::nullopt;
    return *with-*without;
}

ThickWing thicken_wing(const Lattice& lattice, const StripResponse& response, WingSolution thin,
                       const Vec3& moment_reference, std::span<const Thickness> thickness) {
    check_strips(thickness.size(), lattice.strips);
    ThickWing out;
    const std::size_t n = lattice.strips;
    const double lift_per_degree = pi*pi/90;
    out.lowered.assign(n, 0);
    std::vector<double> circulation;
    for (out.passes = 1; ; ++out.passes) {
        circulation = response.circulation(out.lowered);
        std::vector<double> lift(n), wanted(n);
        for (std::size_t p = 0; p < circulation.size(); ++p) lift[lattice.panels[p].strip] += circulation[p];
        double change = 0;
        bool carried = true;
        for (std::size_t j = 0; j < n; ++j) {
            const auto lowered = of_strip(thickness, static_cast<int>(j), lattice.strips).lowered(2*lift[j]/thin.strips[j].chord);
            carried = carried && lowered;
            wanted[j] = lowered.value_or(0);
            change = std::max(change, std::abs(wanted[j]-out.lowered[j])*lift_per_degree);
        }
        const bool still = change <= ThickWing::lift_tolerance;
        if (still || out.passes == ThickWing::max_passes) {
            out.converged = still && carried;
            break;
        }
        out.lowered = std::move(wanted);
    }
    out.solution = solve_wing(lattice, thin.alpha, 0, moment_reference, std::span<const double>(circulation));
    out.thin = std::move(thin);
    return out;
}
}  // namespace aero
