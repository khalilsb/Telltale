// Velocity of a flat vortex sheet in the plane z = 0 whose jump in potential is C(x) G(y).
//
// C rises from 0 behind the nose to 1 at the trailing edge, with dC/dx piecewise linear, and stays 1 along the
// wake. G is a quadratic spline. Both have a continuous slope, so the vorticity is continuous and the velocity is
// finite everywhere, also beside the wall at the thin trailing edge. With d = (X, Y) from the point P to a point of
// the sheet, z the height of P and R^2 = X^2+Y^2+z^2,
//
//     u = z/4pi  integral C' G / R^3,   v = z/4pi  integral C G' / R^3,   w = 1/4pi  integral (C' G X + C G' Y) / R^3 .
//
// Over a rectangle every term is a difference of closed forms at its corners.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <thread>
#include <vector>

struct Sheet {
    using Quadratic = std::array<double,3>;                 // c0 + c1 s + c2 s^2, s from the middle of the interval
    std::vector<double> xs, ys;                             // edges of the panels
    std::vector<Quadratic> chord;                           // C on each interval of xs, the last one the wake
    std::vector<std::vector<Quadratic>> span;               // span[b][j]: basis b on interval j of ys

    int count() const { return int(span.size()); }

    static double value(const Quadratic& q, double s) { return q[0]+s*(q[1]+s*q[2]); }
    double strength(int b, double y) const {                // G of one basis
        for (std::size_t j = 0; j+1 < ys.size(); ++j)
            if (y >= ys[j] && y <= ys[j+1]) return value(span[b][j], y-.5*(ys[j]+ys[j+1]));
        return 0;
    }

    // `front` to `tail`: the sheet in the wing. (1-q^2)^(5/2) at the knots, straight between them.
    void set_chord(double front, double tail, int n, double wake) {
        xs.clear(); chord.clear();
        std::vector<double> g;
        for (int i = 0; i <= n; ++i) {
            const double q = -std::cos(3.14159265358979323846*i/n);
            xs.push_back(.5*(front+tail)+.5*(tail-front)*q);
            g.push_back(std::pow(std::max(0., 1-q*q), 2.5));
        }
        double total = 0;
        for (int i = 0; i < n; ++i) total += .5*(g[i]+g[i+1])*(xs[i+1]-xs[i]);
        double sum = 0;
        for (int i = 0; i < n; ++i) {
            const double d = xs[i+1]-xs[i], mean = .5*(g[i]+g[i+1])/total, slope = (g[i+1]-g[i])/d/total;
            chord.push_back({sum+.5*d*mean-.125*slope*d*d, mean, .5*slope});
            sum += mean*d;
        }
        xs.push_back(tail+wake);
        chord.push_back({1., 0., 0.});
    }
    // A constant jump over a very long span: the flow of a section.
    void set_section(double half) { ys = {-half, half}; span = {{Quadratic{1., 0., 0.}}}; }
    // Knots from the root to the tip, as the sine of even angles.
    static std::vector<double> sine_knots(double tip, int n) {
        std::vector<double> y;
        for (int k = 0; k <= n; ++k) y.push_back(tip*std::sin(.5*3.14159265358979323846*k/n));
        return y;
    }
    // Knots from the root to the tip: the last piece is `last` long, each further in `ratio` times longer, up to `most`.
    // The load falls to the tip like a square root, which takes such pieces to follow.
    static std::vector<double> graded_knots(double tip, double last, double ratio, double most) {
        std::vector<double> out{0.};                        // distances from the tip
        for (double d = last; d < most && out.back()+d < tip; d *= ratio) out.push_back(out.back()+d);
        const double left = tip-out.back();
        const int n = std::max(1, int(std::ceil(left/most-1e-9)));
        const double inner = out.back();
        for (int k = 1; k <= n; ++k) out.push_back(inner+left*k/n);
        std::vector<double> y;
        for (std::size_t k = out.size(); k-- > 0;) y.push_back(k+1 == out.size() ? 0. : tip-out[k]);
        return y;
    }
    // Quadratic B-splines on the knots and their mirror images, in pairs that mirror each other.
    // None has a value or a slope at a tip, so no vortex line lies along the edge of the wake.
    void set_span(const std::vector<double>& knots) {
        ys.clear(); span.clear();
        const int n = int(knots.size())-1, m = 2*n;
        for (int k = n; k > 0; --k) ys.push_back(-knots[k]);
        ys.insert(ys.end(), knots.begin(), knots.end());
        const auto spline = [&](int b, double y) {          // on ys[b] ... ys[b+3]
            const double *t = &ys[b];
            if (y <= t[0] || y >= t[3]) return 0.;
            if (y < t[1]) return (y-t[0])*(y-t[0])/((t[2]-t[0])*(t[1]-t[0]));
            if (y > t[2]) return (t[3]-y)*(t[3]-y)/((t[3]-t[1])*(t[3]-t[2]));
            return (y-t[0])*(t[2]-y)/((t[2]-t[0])*(t[2]-t[1]))+(t[3]-y)*(y-t[1])/((t[3]-t[1])*(t[2]-t[1]));
        };
        for (int b = n-1; b <= m-3; ++b) {
            const int other = m-3-b;
            std::vector<Quadratic> pieces(m);
            for (int j = 0; j < m; ++j) {
                const double c = .5*(ys[j]+ys[j+1]), d = .25*(ys[j+1]-ys[j]);
                const auto f = [&](double y) { return spline(b, y)+(other != b ? spline(other, y) : 0.); };
                const double lo = f(c-d), mid = f(c), hi = f(c+d);
                pieces[j] = {mid, (hi-lo)/(2*d), (hi-2*mid+lo)/(2*d*d)};
            }
            span.push_back(pieces);
        }
    }

    // out[3*b+d]: velocity component d of basis b at P.
    void velocity(const double* p, double* out) const {
        const int nx = int(xs.size()), ny = int(ys.size());
        const double z = std::abs(p[2]) < 1e-12 ? 1e-12 : p[2], z2 = z*z;
        enum { L00z, L10, L01, L11, L20, L02, L21, L12, L22, N };        // L00z is z times the integral of 1/R^3
        thread_local std::vector<std::array<double,N>> corner;
        corner.resize(std::size_t(nx)*ny);
        for (int i = 0; i < nx; ++i) for (int j = 0; j < ny; ++j) {
            const double X = xs[i]-p[0], Y = ys[j]-p[1], X2 = X*X, Y2 = Y*Y, r = std::sqrt(X2+Y2+z2);
            const double A = std::log(X >= 0 ? X+r : (Y2+z2)/(r-X)), B = std::log(Y >= 0 ? Y+r : (X2+z2)/(r-Y));
            const double T = std::atan(X*Y/(z*r));
            corner[std::size_t(i)*ny+j] = {T, -B, -A, -r, Y*A-z*T, X*B-z*T,
                .5*((Y2+z2)*A-X*r), .5*((X2+z2)*B-Y*r), (Y2*Y*A+X2*X*B-X*Y*r+z*z2*T)/3};
        }
        std::fill(out, out+3*count(), 0.);
        const double scale = 1/(4*3.14159265358979323846);
        for (int i = 0; i+1 < nx; ++i) {
            const auto& q = chord[i];
            const double a = p[0]-.5*(xs[i]+xs[i+1]);                    // s = a + X
            const double C[3] = {value(q, a), q[1]+2*q[2]*a, q[2]}, D[2] = {C[1], 2*C[2]};
            const bool wake = i+2 == nx;
            for (int j = 0; j+1 < ny; ++j) {
                std::array<double,N> L;
                const auto &c00 = corner[std::size_t(i)*ny+j], &c01 = corner[std::size_t(i)*ny+j+1],
                           &c10 = corner[std::size_t(i+1)*ny+j], &c11 = corner[std::size_t(i+1)*ny+j+1];
                for (int n = 0; n < N; ++n) L[n] = c11[n]-c10[n]-c01[n]+c00[n];
                // f[n]: integrals with Y^n of C'G and, in fx, C'G X; h[n]: of C G' and, in hy, C G' Y
                double f[3], fx[3], h[2], hy[2];
                if (wake) {
                    f[0] = f[1] = f[2] = fx[0] = fx[1] = fx[2] = 0;
                    h[0] = L[L00z]; h[1] = z*L[L01]; hy[0] = L[L01]; hy[1] = L[L02];
                } else {
                    f[0] = D[0]*L[L00z]+D[1]*z*L[L10]; f[1] = z*(D[0]*L[L01]+D[1]*L[L11]); f[2] = z*(D[0]*L[L02]+D[1]*L[L12]);
                    fx[0] = D[0]*L[L10]+D[1]*L[L20]; fx[1] = D[0]*L[L11]+D[1]*L[L21]; fx[2] = D[0]*L[L12]+D[1]*L[L22];
                    h[0] = C[0]*L[L00z]+z*(C[1]*L[L10]+C[2]*L[L20]); h[1] = z*(C[0]*L[L01]+C[1]*L[L11]+C[2]*L[L21]);
                    hy[0] = C[0]*L[L01]+C[1]*L[L11]+C[2]*L[L21]; hy[1] = C[0]*L[L02]+C[1]*L[L12]+C[2]*L[L22];
                }
                const double e = p[1]-.5*(ys[j]+ys[j+1]);
                for (int b = 0; b < count(); ++b) {
                    const auto& g = span[b][j];
                    if (g[0] == 0 && g[1] == 0 && g[2] == 0) continue;
                    const double G[3] = {value(g, e), g[1]+2*g[2]*e, g[2]}, H[2] = {G[1], 2*G[2]};
                    out[3*b]   += scale*(G[0]*f[0]+G[1]*f[1]+G[2]*f[2]);
                    out[3*b+1] += scale*(H[0]*h[0]+H[1]*h[1]);
                    out[3*b+2] += scale*(G[0]*fx[0]+G[1]*fx[1]+G[2]*fx[2]+H[0]*hy[0]+H[1]*hy[1]);
                }
            }
        }
    }
    // Velocities at many points, 3*count() numbers each.
    std::vector<double> velocities(const std::vector<double>& points, int threads) const {
        const std::size_t n = points.size()/3, width = std::size_t(3)*count();
        std::vector<double> out(n*width);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back([&, t] {
            for (std::size_t i = t; i < n; i += threads) velocity(&points[3*i], &out[i*width]);
        });
        for (auto& t : pool) t.join();
        return out;
    }
};
