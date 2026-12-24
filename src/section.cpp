#include "aero/section.hpp"
#include "dense.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>
#include <utility>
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

// Imaginary part of the integral of log(z - xi) for xi from 0 to length, with the jump
// of each log along the direction `cut`.
double source_stream(Complex z, double length, Complex cut) {
    auto part = [cut](Complex u) { return u == Complex{} ? Complex{} : u*(std::log(-u/cut)+std::log(-cut)); };
    return (part(z)-part(z-length)).imag();
}
// Velocity u - iv at `local`, in the axes of a piece with unit strength on it, times 2 pi.
Complex source_velocity(Complex local, double length) { return std::log(local)-std::log(local-length); }

// The panels of a closed contour and the equations for the vortex sheet on them.
// Unknowns: the sheet strength at the n+1 nodes, then the stream function of the wall.
struct PanelSystem {
    std::vector<Complex> z;      // nodes, the first repeated at the end
    std::vector<double> length, arc;
    std::vector<double> matrix;  // n+2 square
    Complex bisector, probe;     // of the trailing edge, into the body; a point just inside it
};

// Appends the first node to `nodes`.
PanelSystem panel_system(std::vector<Point>& nodes) {
    PanelSystem system;
    auto& z = system.z;
    auto &length = system.length, &arc = system.arc, &matrix = system.matrix;
    const std::size_t n = nodes.size();
    if (n < 5) throw std::invalid_argument("a section needs at least five points");
    nodes.push_back(nodes.front());
    for (const auto& p : nodes) z.emplace_back(p[0], p[1]);
    length.resize(n);
    arc.assign(n+1, 0);
    for (std::size_t k = 0; k < n; ++k) {
        length[k] = std::abs(z[k+1]-z[k]);
        if (!(length[k] > 0 && std::isfinite(length[k]))) throw std::invalid_argument("section points must be finite and distinct");
        arc[k+1] = arc[k]+length[k];
    }
    const std::size_t size = n+2;
    matrix.resize(size*size);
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
    system.bisector = (first+last)/std::abs(first+last);
    const Complex bisector = system.bisector, probe = z[0]+0.1*std::min(length[0], length[n-1])*bisector;
    system.probe = probe;
    for (std::size_t k = 0; k < n; ++k) {
        const Complex turn = (z[k+1]-z[k])/length[k], local = (probe-z[k])/turn;
        const Complex g = std::log(local)-std::log(local-length[k]), h = local*g-length[k];
        auto along = [&](Complex part) { return (Complex{0, 1}/(2*pi)*part/turn*bisector).real(); };
        at(n+1, k) += along(g-h/length[k]);
        at(n+1, k+1) += along(h/length[k]);
    }
    return system;
}

// The same section with other points, from a fine one with equal numbers on both sides: cosine
// spacing in arc length with `half` panels a side, made even where it would fall below the
// shortest panel allowed at either end.
std::vector<Point> respaced(const std::vector<Point>& fine, int half, ShortestPanels shortest) {
    std::vector<double> step(half+1);  // 0 at the tail, 1 at the nose
    for (int i = 0; i <= half; ++i) step[i] = 0.5*(1-std::cos(pi*i/half));
    const double middle = step[half/2+1]-step[half/2];
    for (double v : {shortest.tail, shortest.nose})
        if (!(v > 0 && v <= middle))
            throw std::invalid_argument("the shortest panel must be above 0 and no longer than the panels at mid-chord");
    // Even from each end to the first cosine step that is long enough; the steps are the same at both ends.
    auto near_end = [&](double length) {
        int first = 1;
        while (step[first]-step[first-1] < length) ++first;
        const int even = std::max(1, static_cast<int>(std::lround(step[first]/length)));
        return std::pair(first, even);
    };
    const auto [tail, tail_count] = near_end(shortest.tail);
    const auto [nose, nose_count] = near_end(shortest.nose);
    std::vector<double> at;
    for (int i = 0; i < tail_count; ++i) at.push_back(step[tail]*i/tail_count);
    at.insert(at.end(), step.begin()+tail, step.begin()+(half-nose));
    for (int i = nose_count; i >= 0; --i) at.push_back(1-step[nose]*i/nose_count);

    const int total = static_cast<int>(fine.size()), side = total/2;
    auto walk = [&](int direction) {   // along one side from the tail to the nose
        std::vector<Complex> z(side+1);
        std::vector<double> arc(side+1);
        for (int i = 0; i <= side; ++i) {
            const auto& q = fine[(total+direction*i)%total];
            z[i] = {q[0], q[1]};
            if (i) arc[i] = arc[i-1]+std::abs(z[i]-z[i-1]);
        }
        std::vector<Point> out;
        for (double a : at) {
            const double s = a*arc[side];
            // The cubic through the four nearest points.
            const auto k = static_cast<int>(std::upper_bound(arc.begin(), arc.end(), s)-arc.begin());
            const int low = std::clamp(k-2, 0, side-3);
            Complex sum{};
            for (int i = low; i < low+4; ++i) {
                double c = 1;
                for (int j = low; j < low+4; ++j) if (j != i) c *= (s-arc[j])/(arc[i]-arc[j]);
                sum += c*z[i];
            }
            out.push_back({sum.real(), sum.imag()});
        }
        return out;
    };
    auto points = walk(1);
    const auto lower = walk(-1);
    for (std::size_t i = lower.size()-1; --i > 0;) points.push_back(lower[i]);
    return points;
}
}  // namespace

std::vector<Point> naca_section(double camber, double p, double thickness, int panels,
                                std::optional<ShortestPanels> shortest) {
    return naca_section(MixedLine(MeanLine{camber, p}), thickness, panels, shortest);
}

std::vector<Point> naca_section(const MixedLine& mean, double thickness, int panels,
                                std::optional<ShortestPanels> shortest) {
    if (!(thickness > 0 && thickness <= 0.4)) throw std::invalid_argument("section thickness must be above 0 and at most 0.4 chords");
    for (const auto& line : {mean.inner, mean.outer}) {
        if (!(std::abs(line.camber) <= 0.2)) throw std::invalid_argument("section camber must be at most 0.2 chords");
        if (!(line.position > 0 && line.position < 1)) throw std::invalid_argument("camber position must lie between 0 and 1");
    }
    if (panels < 20 || panels > 2000 || panels%2) throw std::invalid_argument("section panels must be an even number from 20 to 2000");
    const int half = panels/2;
    if (shortest) return respaced(naca_section(mean, thickness, 2000), half, *shortest);
    std::vector<Point> points(panels);
    for (int i = 0; i <= half; ++i) {
        const double x = i == half ? 1 : 0.5*(1-std::cos(pi*i/half));
        // The last coefficient is -0.1036 instead of -0.1015, which closes the trailing edge.
        const double y = i == half ? 0
            : 5*thickness*(0.2969*std::sqrt(x)+x*(-0.1260+x*(-0.3516+x*(0.2843-0.1036*x))));
        const double line = mean.height(x);
        const double angle = std::atan(mean.slope(x)), dx = -std::sin(angle)*y, dy = std::cos(angle)*y;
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
    const auto system = panel_system(nodes_);
    const auto& z = system.z;
    const auto &length = system.length, &matrix = system.matrix;
    const Complex bisector = system.bisector;
    const std::size_t n = length.size(), size = n+2;
    arc_ = system.arc;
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

DisplacedSection::DisplacedSection(std::vector<Point> points, double wake_length, int wake_intervals,
                                   std::optional<double> wake_angle, bool edge_feels_wake)
    : nodes_(std::move(points)), intervals_(std::max(wake_intervals, 0)), wake_length_(wake_length) {
    if (!(wake_length > 0 && std::isfinite(wake_length)) || wake_intervals < 1)
        throw std::invalid_argument("the wake needs a positive length and at least one interval");
    auto system = panel_system(nodes_);
    const auto& z = system.z;
    const Complex bisector = system.bisector, probe = system.probe;
    length_ = system.length;
    arc_ = system.arc;
    const std::size_t n = length_.size(), m = intervals_, columns = 2+n+m;
    const double step = wake_length/m;
    const Complex along = wake_angle ? std::polar(1., *wake_angle*pi/180) : -bisector;
    auto interval = [&](std::size_t j) { return z[0]+along*(step*j); };
    // Each source's cut leaves the body: square to the wall, or downstream along the wake.
    // The stream function inside the body is then constant, as without sources.
    std::vector<double> b((n+2)*columns);
    auto at = [&](std::size_t row, std::size_t column) -> double& { return b[row*columns+column]; };
    for (std::size_t i = 0; i < n; ++i) {
        at(i, 0) = -z[i].imag();
        at(i, 1) = z[i].real();
        for (std::size_t k = 0; k < n; ++k) {
            const Complex local = i == k ? Complex{} : i == (k+1)%n ? Complex{length_[k]}
                                                     : (z[i]-z[k])/((z[k+1]-z[k])/length_[k]);
            at(i, 2+k) = -source_stream(local, length_[k], {0, -1})/(2*pi);
        }
        for (std::size_t j = 0; j < m; ++j)
            at(i, 2+n+j) = -source_stream((z[i]-interval(j))/along, step, {1, 0})/(2*pi);
    }
    at(n+1, 0) = -std::conj(bisector).real();
    at(n+1, 1) = -(Complex{0, 1}*std::conj(bisector)).real();
    // Speed along `direction` at `point` from a unit source on a piece.
    auto speed = [&](Complex point, Complex start, Complex turn, double length, Complex direction) {
        return (source_velocity((point-start)/turn, length)/turn*direction).real()/(2*pi);
    };
    for (std::size_t k = 0; k < n; ++k)
        at(n+1, 2+k) = -speed(probe, z[k], (z[k+1]-z[k])/length_[k], length_[k], bisector);
    if (edge_feels_wake)
        for (std::size_t j = 0; j < m; ++j) at(n+1, 2+n+j) = -speed(probe, interval(j), along, step, bisector);
    detail::solve_dense(system.matrix, b, columns, "singular section panel matrix");
    b.resize((n+1)*columns);
    wall_ = std::move(b);

    wake_.assign(m*columns, 0);
    for (std::size_t i = 0; i < m; ++i) {
        const Complex point = z[0]+along*(step*(i+0.5));
        double* row = &wake_[i*columns];
        row[0] = along.real();
        row[1] = along.imag();
        for (std::size_t k = 0; k < n; ++k) {
            const Complex turn = (z[k+1]-z[k])/length_[k], local = (point-z[k])/turn;
            row[2+k] += speed(point, z[k], turn, length_[k], along);
            const Complex g = source_velocity(local, length_[k]), h = local*g-length_[k];
            auto sheet = [&](Complex part) { return (Complex{0, 1}/(2*pi)*part/turn*along).real(); };
            const double first = sheet(g-h/length_[k]), second = sheet(h/length_[k]);
            for (std::size_t c = 0; c < columns; ++c)
                row[c] += first*wall_[k*columns+c]+second*wall_[(k+1)*columns+c];
        }
        // An interval drives no speed along itself at its own middle.
        for (std::size_t j = 0; j < m; ++j)
            if (j != i) row[2+n+j] += speed(point, interval(j), along, step, along);
    }
}

DisplacedSection::Flow DisplacedSection::solve(double alpha, std::span<const double> wall,
                                               std::span<const double> wake) const {
    const std::size_t n = length_.size(), columns = 2+n+intervals_;
    if (wall.size() != n || wake.size() != intervals_)
        throw std::invalid_argument("expected one speed per wall panel and per wake interval");
    std::vector<double> x{std::cos(alpha*pi/180), std::sin(alpha*pi/180)};
    x.insert(x.end(), wall.begin(), wall.end());
    x.insert(x.end(), wake.begin(), wake.end());
    auto times = [&](const std::vector<double>& rows) {
        std::vector<double> out(rows.size()/columns);
        for (std::size_t i = 0; i < out.size(); ++i)
            for (std::size_t c = 0; c < columns; ++c) out[i] += rows[i*columns+c]*x[c];
        return out;
    };
    Flow flow{times(wall_), times(wake_)};
    for (std::size_t k = 0; k < n; ++k) flow.lift += (flow.wall[k]+flow.wall[k+1])*length_[k];
    return flow;
}

std::optional<double> DisplacedSection::alpha_for(double lift, std::span<const double> wall,
                                                  std::span<const double> wake) const {
    // The lift is zero*cos(alpha)+ninety*sin(alpha), plus the part of the sources.
    const std::vector<double> none(length_.size()+intervals_);
    const std::span<const double> no_wall(none.data(), length_.size()), no_wake(none.data()+length_.size(), intervals_);
    const double zero = solve(0, no_wall, no_wake).lift, ninety = solve(90, no_wall, no_wake).lift;
    const double ratio = (lift-(solve(0, wall, wake).lift-zero))/std::hypot(zero, ninety);
    if (!(std::abs(ratio) <= 1)) return std::nullopt;
    return (std::asin(ratio)-std::atan2(zero, ninety))*180/pi;
}
}  // namespace aero
