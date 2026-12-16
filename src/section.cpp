#include "aero/section.hpp"
#include "dense.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>
#include <string>

namespace aero {
namespace {
using Complex = std::complex<double>;
constexpr double pi = std::numbers::pi;

// Real parts of the integrals of log(z - xi) and xi log(z - xi) for xi from 0 to length.
std::pair<double, double> log_integrals(Complex z, double length) {
    const Complex a = z, b = z-length;
    auto log_of = [](Complex u) { return u == Complex{} ? Complex{} : std::log(u); };  // u log u -> 0
    const Complex la = log_of(a), lb = log_of(b);
    const Complex first = a*la-b*lb-length;
    auto primitive = [z](Complex u, Complex l) { return z*(u*l-u)-(0.5*u*u*l-0.25*u*u); };
    return {first.real(), (primitive(a, la)-primitive(b, lb)).real()};
}
}  // namespace

std::vector<Point> naca_section(double camber, double p, double thickness, int panels) {
    if (!(thickness > 0 && thickness <= 0.4)) throw std::invalid_argument("section thickness must be above 0 and at most 0.4 chords");
    if (!(std::abs(camber) <= 0.2)) throw std::invalid_argument("section camber must be at most 0.2 chords");
    if (!(p > 0 && p < 1)) throw std::invalid_argument("camber position must lie between 0 and 1");
    if (panels < 20 || panels > 2000 || panels%2) throw std::invalid_argument("section panels must be an even number from 20 to 2000");
    const int half = panels/2;
    std::vector<Point> points(panels);
    for (int i = 0; i <= half; ++i) {
        const double x = i == half ? 1 : 0.5*(1-std::cos(pi*i/half));
        // The last coefficient is -0.1036 instead of -0.1015, which closes the trailing edge.
        const double y = i == half ? 0
            : 5*thickness*(0.2969*std::sqrt(x)+x*(-0.1260+x*(-0.3516+x*(0.2843-0.1036*x))));
        const bool fore = x < p;
        const double line = camber == 0 ? 0 : fore ? camber/(p*p)*(2*p*x-x*x)
                                                   : camber/((1-p)*(1-p))*(1-2*p+2*p*x-x*x);
        const double slope = camber == 0 ? 0 : 2*camber*(p-x)/(fore ? p*p : (1-p)*(1-p));
        const double angle = std::atan(slope), dx = -std::sin(angle)*y, dy = std::cos(angle)*y;
        points[half-i] = {x+dx, line+dy};
        if (i > 0 && i < half) points[half+i] = {x-dx, line-dy};
    }
    return points;
}

double SectionSide::arc_at(double target) const {
    std::size_t k = std::min_element(x.begin(), x.end())-x.begin();
    if (!(target > x[k])) throw std::domain_error("the trip lies ahead of this side's stagnation point");
    for (++k; k < x.size(); ++k)
        if (x[k] >= target) return std::lerp(edge[k-1].s, edge[k].s, (target-x[k-1])/(x[k]-x[k-1]));
    throw std::domain_error("the trip lies beyond the end of the layer");
}

double SectionSide::x_at(double s) const {
    const auto after = std::upper_bound(edge.begin(), edge.end(), s, [](double v, EdgeSample e) { return v < e.s; });
    const std::size_t k = std::clamp<std::ptrdiff_t>(after-edge.begin(), 1, edge.size()-1);
    return std::lerp(x[k-1], x[k], std::clamp((s-edge[k-1].s)/(edge[k].s-edge[k-1].s), 0., 1.));
}

SectionFlow::SectionFlow(std::vector<Point> points) : nodes_(std::move(points)) {
    const std::size_t n = nodes_.size();
    if (n < 5) throw std::invalid_argument("a section needs at least five points");
    nodes_.push_back(nodes_.front());
    std::vector<Complex> z;
    for (const auto& p : nodes_) z.emplace_back(p[0], p[1]);
    std::vector<double> length(n);
    arc_.assign(n+1, 0);
    for (std::size_t k = 0; k < n; ++k) {
        length[k] = std::abs(z[k+1]-z[k]);
        if (!(length[k] > 0 && std::isfinite(length[k]))) throw std::invalid_argument("section points must be finite and distinct");
        arc_[k+1] = arc_[k]+length[k];
    }
    // Unknowns: the sheet strength at the n+1 nodes, then the stream function of the wall.
    const std::size_t size = n+2;
    std::vector<double> matrix(size*size);
    auto at = [&](std::size_t row, std::size_t column) -> double& { return matrix[row*size+column]; };
    for (std::size_t k = 0; k < n; ++k) {
        const Complex turn = (z[k+1]-z[k])/length[k];
        for (std::size_t i = 0; i < n; ++i) {
            // Nodes k and k+1 lie on the panel: set them there exactly.
            const Complex local = i == k ? Complex{} : i == (k+1)%n ? Complex{length[k]} : (z[i]-z[k])/turn;
            const auto [g1, g2] = log_integrals(local, length[k]);
            at(i, k) += (g1-g2/length[k])/(2*pi);
            at(i, k+1) += g2/length[k]/(2*pi);
        }
    }
    for (std::size_t i = 0; i < n; ++i) at(i, n+1) = -1;
    // Kutta condition: the two sides leave the trailing edge with equal speeds.
    at(n, 0) = at(n, n) = 1;
    // Nodes 0 and n coincide, so their rows do too. The flow inside the body is at
    // rest: ask for no velocity along the bisector just inside the trailing edge.
    const Complex first = (z[1]-z[0])/length[0], last = (z[n-1]-z[n])/length[n-1];
    const Complex bisector = (first+last)/std::abs(first+last);
    const Complex probe = z[0]+0.1*std::min(length[0], length[n-1])*bisector;
    for (std::size_t k = 0; k < n; ++k) {
        const Complex turn = (z[k+1]-z[k])/length[k], local = (probe-z[k])/turn;
        const Complex g = std::log(local)-std::log(local-length[k]), h = local*g-length[k];
        auto along = [&](Complex part) { return (Complex{0, 1}/(2*pi)*part/turn*bisector).real(); };
        at(n+1, k) += along(g-h/length[k]);
        at(n+1, k+1) += along(h/length[k]);
    }
    auto solve = [&](Complex stream) {  // stream = cos(alpha) + i sin(alpha)
        std::vector<double> a = matrix, b(size);
        for (std::size_t i = 0; i < n; ++i) b[i] = -(z[i].imag()*stream.real()-z[i].real()*stream.imag());
        b[n+1] = -(stream*std::conj(bisector)).real();
        detail::solve_dense(a, b, "singular section panel matrix");
        b.pop_back();
        return b;
    };
    auto lift_of = [&](const std::vector<double>& g) {
        double circulation = 0;
        for (std::size_t k = 0; k < n; ++k) circulation += 0.5*(g[k]+g[k+1])*length[k];
        return 2*circulation;
    };
    at_zero_ = solve({1, 0});
    at_ninety_ = solve({0, 1});
    lift_zero_ = lift_of(at_zero_);
    lift_ninety_ = lift_of(at_ninety_);
}

double SectionFlow::lift(double alpha) const {
    const double a = alpha*pi/180;
    return std::cos(a)*lift_zero_+std::sin(a)*lift_ninety_;
}

std::optional<double> SectionFlow::alpha_for(double lift) const {
    const double ratio = lift/std::hypot(lift_zero_, lift_ninety_);
    if (!(std::abs(ratio) <= 1)) return std::nullopt;
    return (std::asin(ratio)-std::atan2(lift_zero_, lift_ninety_))*180/pi;
}

std::vector<double> SectionFlow::speed(double alpha) const {
    const double c = std::cos(alpha*pi/180), s = std::sin(alpha*pi/180);
    std::vector<double> out(nodes_.size());
    for (std::size_t i = 0; i < out.size(); ++i) out[i] = c*at_zero_[i]+s*at_ninety_[i];
    return out;
}

SectionSides SectionFlow::sides(double alpha, double x_end) const {
    const auto u = speed(alpha);
    std::optional<std::size_t> before;  // the last node on the upper side of stagnation
    for (std::size_t i = 0; i+1 < u.size(); ++i)
        if (u[i] > 0 && u[i+1] <= 0) {
            if (before) throw std::domain_error("more than one stagnation point on the section");
            before = i;
        }
    if (!before) throw std::domain_error("no stagnation point on the section");
    const std::size_t k = *before;
    const double f = u[k]/(u[k]-u[k+1]);
    const double s0 = std::lerp(arc_[k], arc_[k+1], f), x0 = std::lerp(nodes_[k][0], nodes_[k+1][0], f);
    auto side = [&](std::ptrdiff_t from, int step) {  // upper side: step -1, where u is positive
        SectionSide out{{{0, 0}}, {x0}};
        double nose = x0;
        for (std::ptrdiff_t i = from; i >= 0 && i < static_cast<std::ptrdiff_t>(u.size()); i += step) {
            const double s = std::abs(arc_[i]-s0), v = -step*u[i], x = nodes_[i][0];
            if (s < 1e-9) continue;  // a node at the stagnation point itself
            const double previous = out.x.back();
            if (x >= x_end && x > previous && previous >= nose) {
                const double g = (x_end-previous)/(x-previous);
                out.edge.push_back({std::lerp(out.edge.back().s, s, g), std::lerp(out.edge.back().speed, v, g)});
                out.x.push_back(x_end);
                if (!(out.edge.back().speed > 0)) break;
                return out;
            }
            if (!(v > 0)) break;
            nose = std::min(nose, x);
            out.edge.push_back({s, v});
            out.x.push_back(x);
        }
        throw std::domain_error("the wall flow reverses before the drag station");
    };
    return {side(k, -1), side(k+1, 1)};
}
}  // namespace aero
