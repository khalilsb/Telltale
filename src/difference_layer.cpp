#include "aero/difference_layer.hpp"
#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace aero {
namespace {
// Banded LU with partial pivoting (as LAPACK dgbsv). Row r holds columns
// r - kl to r + ku + kl; the extra kl columns take the fill from row swaps.
class Band {
public:
    Band(int n, int kl, int ku) : n_(n), kl_(kl), ku_(ku), w_(2*kl+ku+1), a_(std::size_t(n)*w_, 0.) {}
    double& at(int r, int c) { return a_[std::size_t(r)*w_+(c-r+kl_)]; }
    void clear() { std::fill(a_.begin(), a_.end(), 0.); }
    // Overwrites b with the solution. False if a pivot is zero or not finite.
    bool solve(std::vector<double>& b) {
        for (int k = 0; k < n_; ++k) {
            const int last = std::min(n_-1, k+kl_);
            int pivot = k;
            for (int r = k+1; r <= last; ++r) if (std::abs(at(r, k)) > std::abs(at(pivot, k))) pivot = r;
            if (!(std::isfinite(at(pivot, k)) && at(pivot, k) != 0)) return false;
            const int right = std::min(n_-1, k+kl_+ku_);
            if (pivot != k) {
                for (int c = k; c <= right; ++c) std::swap(at(k, c), at(pivot, c));
                std::swap(b[k], b[pivot]);
            }
            for (int r = k+1; r <= last; ++r) {
                const double f = at(r, k)/at(k, k);
                if (f == 0) continue;
                for (int c = k+1; c <= right; ++c) at(r, c) -= f*at(k, c);
                b[r] -= f*b[k];
            }
        }
        for (int k = n_-1; k >= 0; --k) {
            double sum = b[k];
            for (int c = k+1; c <= std::min(n_-1, k+kl_+ku_); ++c) sum -= at(k, c)*b[c];
            b[k] = sum/at(k, k);
        }
        return true;
    }
private:
    int n_, kl_, ku_, w_;
    std::vector<double> a_;
};

struct Profile { std::vector<double> f, u; };

class Layer {
public:
    explicit Layer(const DifferenceSettings& s) : n_(s.points+1), h_(s.points), band_(2*n_, 3, 3) {
        if (!(s.points >= 4 && s.stretch > 0 && s.eta_max > 0 && std::isfinite(s.stretch) && std::isfinite(s.eta_max)))
            throw std::invalid_argument("invalid finite-difference layer grid");
        double total = 0, step = 1;
        for (int k = 0; k < s.points; ++k) { h_[k] = step; total += step; step *= s.stretch; }
        for (auto& v : h_) v *= s.eta_max/total;
        guess_.f.assign(n_, 0.);
        guess_.u.assign(n_, 0.);
        double eta = 0;
        for (int j = 0; j < n_; ++j) {
            if (j) eta += h_[j-1];
            guess_.u[j] = 1-std::exp(-1.2*eta);
            if (j) guess_.f[j] = guess_.f[j-1]+.5*h_[j-1]*(guess_.u[j]+guess_.u[j-1]);
        }
    }
    const Profile& guess() const { return guess_; }

    // One station: m, the backward-difference weight c0 on this station, and
    // the weighted earlier profiles old. Starts from p; nullopt if Newton fails.
    std::optional<Profile> solve(double m, double c0, const Profile& old, Profile p) {
        const int n = n_;
        std::vector<double> r(2*n);
        for (int iteration = 0; iteration < 30; ++iteration) {
            band_.clear();
            std::fill(r.begin(), r.end(), 0.);
            r[0] = p.f[0]; r[1] = p.u[0]; r[2*n-1] = p.u[n-1]-1;
            band_.at(0, 0) = 1; band_.at(1, 1) = 1; band_.at(2*n-1, 2*n-1) = 1;
            for (int j = 1; j < n-1; ++j) {
                const double b = h_[j-1], a = h_[j];
                const double d0 = -a/(b*(b+a)), d1 = (a-b)/(b*a), d2 = b/(a*(b+a));
                const double e0 = 2/(b*(b+a)), e1 = -2/(b*a), e2 = 2/(a*(b+a));
                const double uj = p.u[j];
                const double du = d0*p.u[j-1]+d1*uj+d2*p.u[j+1];
                const double ddu = e0*p.u[j-1]+e1*uj+e2*p.u[j+1];
                const double change = c0*uj-old.u[j];
                const double factor = (m+1)/2*p.f[j]+c0*p.f[j]-old.f[j];
                const int row = 2*j+1;
                r[row] = ddu+factor*du+m*(1-uj*uj)-uj*change;
                band_.at(row, row-2) += e0+factor*d0;
                band_.at(row, row) += e1+factor*d1-2*m*uj-change-uj*c0;
                band_.at(row, row+2) += e2+factor*d2;
                band_.at(row, row-1) += ((m+1)/2+c0)*du;
            }
            for (int j = 1; j < n; ++j) {   // f is the integral of u
                const int row = 2*j;
                r[row] = p.f[j]-p.f[j-1]-.5*h_[j-1]*(p.u[j]+p.u[j-1]);
                band_.at(row, row) += 1;
                band_.at(row, row-2) += -1;
                band_.at(row, row+1) += -.5*h_[j-1];
                band_.at(row, row-1) += -.5*h_[j-1];
            }
            for (auto& v : r) v = -v;
            if (!band_.solve(r)) return std::nullopt;
            double largest = 0;
            for (int j = 0; j < n; ++j) {
                if (!(std::isfinite(r[2*j]) && std::isfinite(r[2*j+1]))) return std::nullopt;
                p.f[j] += r[2*j];
                p.u[j] += r[2*j+1];
                largest = std::max({largest, std::abs(r[2*j]), std::abs(r[2*j+1])});
            }
            if (largest < 1e-10) return p;
        }
        return std::nullopt;
    }

    // Momentum and displacement thickness in eta, and the wall slope f''(0).
    void thickness(const Profile& p, double& momentum, double& displacement, double& shear) const {
        momentum = displacement = 0;
        for (int j = 1; j < n_; ++j) {
            momentum += .5*h_[j-1]*(p.u[j]*(1-p.u[j])+p.u[j-1]*(1-p.u[j-1]));
            displacement += .5*h_[j-1]*((1-p.u[j])+(1-p.u[j-1]));
        }
        const double h0 = h_[0], h1 = h_[1];
        shear = (h0+h1)/(h0*h1)*p.u[1]-h0/(h1*(h0+h1))*p.u[2];
    }
private:
    int n_;
    std::vector<double> h_;
    Band band_;
    Profile guess_;
};

void check_edge(std::span<const EdgeSample> edge, double nu) {
    if (!(nu > 0 && std::isfinite(nu)) || edge.size() < 2 || edge.front().s != 0)
        throw std::invalid_argument("the finite-difference layer needs positive viscosity and a branch starting at s = 0");
    for (std::size_t i = 0; i < edge.size(); ++i) {
        const auto [s, u] = edge[i];
        if (!std::isfinite(s) || !std::isfinite(u) || u < 0 || (i && (s <= edge[i-1].s || u == 0)))
            throw std::invalid_argument("invalid downstream arc length or edge speed");
    }
}

// Stations on [a, b] no longer than max_step and with ln steps no longer than
// max_log: greedy steps under both limits, scaled to end exactly at b.
void subdivide(double a, double b, double max_step, double max_log, std::vector<double>& out) {
    std::vector<double> greedy{a};
    while (greedy.back() < b) greedy.push_back(std::min(greedy.back()*std::exp(max_log), greedy.back()+max_step));
    const double scale = (b-a)/(greedy.back()-a);
    for (std::size_t i = 1; i+1 < greedy.size(); ++i) out.push_back(a+(greedy[i]-a)*scale);
    out.push_back(b);
}
}

const char* difference_end_name(DifferenceEnd end) {
    switch (end) {
    case DifferenceEnd::end: return "end";
    case DifferenceEnd::zero_shear: return "zero_shear";
    case DifferenceEnd::no_solution: return "no_solution";
    }
    return "unknown";
}

DifferenceLayer march_difference(std::span<const EdgeSample> edge, double nu, const DifferenceSettings& settings) {
    check_edge(edge, nu);
    if (!(settings.max_step > 0 && settings.max_log_step > 0 && settings.start > 0 && settings.start < 1 &&
          settings.min_step > 0 && settings.min_step < settings.max_step))
        throw std::invalid_argument("invalid finite-difference layer stations");
    const double length = edge.back().s;
    const std::size_t segments = edge.size()-1;
    auto slope = [&](std::size_t k) { return (edge[k+1].speed-edge[k].speed)/(edge[k+1].s-edge[k].s); };
    auto speed = [&](double x, std::size_t k) { return edge[k].speed+slope(k)*(x-edge[k].s); };

    // The segment that holds x, with s_k < x <= s_k+1: a station on a knot
    // takes the gradient of the segment it ends.
    auto segment = [&](double x) {
        const auto above = std::lower_bound(edge.begin(), edge.end(), x, [](EdgeSample p, double v) { return p.s < v; });
        return std::size_t(std::max<std::ptrdiff_t>(1, above-edge.begin())-1);
    };
    const double first = settings.start*edge[1].s;
    std::vector<double> targets;
    for (std::size_t k = 0; k < segments; ++k)
        subdivide(k ? edge[k].s : first, edge[k+1].s, settings.max_step*length, settings.max_log_step, targets);

    Layer layer(settings);
    DifferenceLayer out;
    auto record = [&](double x, std::size_t k, const Profile& p) {
        double momentum, displacement, shear;
        layer.thickness(p, momentum, displacement, shear);
        const double u = speed(x, k);
        out.states.push_back({x, u, momentum*std::sqrt(nu*x/u), displacement/momentum, shear});
        return shear;
    };
    // The first station: the similar profile of a stagnation point (speed 0 at
    // s = 0, so U = k s on the first segment) or of a flat plate.
    const double m0 = edge.front().speed == 0 ? 1. : 0.;
    auto start = layer.solve(m0, 0, Profile{std::vector<double>(layer.guess().f.size(), 0.),
                                            std::vector<double>(layer.guess().u.size(), 0.)}, layer.guess());
    if (!start) throw std::runtime_error("the finite-difference layer found no similar starting profile");
    record(first, 0, *start);
    {   // s = 0 has the same profile. Its momentum thickness is the limit of sqrt(nu s/U).
        auto zero = out.states.front();
        zero.s = 0;
        zero.speed = edge.front().speed;
        if (m0 == 0) zero.momentum = 0;   // on U = k s it is sqrt(nu/k) at every station of the first segment
        out.states.insert(out.states.begin(), zero);
    }

    struct Past { double s; Profile p; };
    Past last{first, *start}, older = last;
    bool two = false;
    out.end = DifferenceEnd::end;
    const double shortest = settings.min_step*length;
    std::size_t i = 0;
    double x = targets[0];
    while (i < targets.size()) {
        const std::size_t k = segment(x);
        const double m = x*slope(k)/speed(x, k);
        const double a = std::log(x/last.s);
        double k1 = 1/a, k2 = 0;
        if (two) {
            const double b = std::log(x/older.s);
            k1 = b/(a*(b-a));
            k2 = -a/(b*(b-a));
        }
        Profile old{std::vector<double>(last.p.f.size()), std::vector<double>(last.p.u.size())};
        for (std::size_t j = 0; j < old.f.size(); ++j) {
            old.f[j] = k1*last.p.f[j]+k2*older.p.f[j];
            old.u[j] = k1*last.p.u[j]+k2*older.p.u[j];
        }
        auto next = layer.solve(m, k1+k2, old, last.p);
        double momentum = 0, displacement = 0, shear = 0;
        if (next) layer.thickness(*next, momentum, displacement, shear);
        if (!next || !(shear > 0)) {
            if (x-last.s < shortest) {
                out.end = next ? DifferenceEnd::zero_shear : DifferenceEnd::no_solution;
                break;
            }
            x = (last.s+x)/2;   // halve the step and try again
            continue;
        }
        record(x, k, *next);
        older = std::move(last);
        last = {x, std::move(*next)};
        two = true;
        if (x == targets[i]) ++i;
        if (i < targets.size()) x = targets[i];
    }
    return out;
}
}
