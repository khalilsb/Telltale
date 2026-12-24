// Velocity of a flat vortex sheet whose jump in potential is C(x) G(y).
//
// C rises from 0 behind the nose to 1 at the trailing edge, with dC/dx piecewise linear, and stays 1 along the
// wake. G is a quadratic spline. Both have a continuous slope, so the vorticity is continuous and the velocity is
// finite everywhere, also beside the wall at the thin trailing edge.
//
// Each half of the sheet lies in one plane through the root's chord line. With `lean` its edge runs back along the
// span, and with `rise` it climbs. The two halves then meet in a fold, where the vorticity inside the wing turns.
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

    double lean = 0, rise = 0;                              // the sheet's shift in x and in z per unit of |y|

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
    // The load falls to the tip like a square root, which takes such pieces to follow. With `first` above 0 the pieces
    // grow from that length at the root in the same way: sweep and twist bend the load there, and a spline that is
    // its own mirror image has no slope at y = 0.
    static std::vector<double> graded_knots(double tip, double last, double ratio, double most, double first) {
        std::vector<double> out{0.};                        // distances from the tip
        for (double d = last; d < most && out.back()+d < tip; d *= ratio) out.push_back(out.back()+d);
        std::vector<double> near{0.};                       // distances from the root
        if (first > 0) for (double d = first; d < most && near.back()+d < tip-out.back(); d *= ratio) near.push_back(near.back()+d);
        const double left = tip-near.back()-out.back();
        const int n = std::max(1, int(std::ceil(left/most-1e-9)));
        const double inner = out.back();
        for (int k = 1; k <= n; ++k) out.push_back(inner+left*k/n);
        for (std::size_t k = near.size()-1; k-- > 0;) out.push_back(tip-near[k]);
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
        std::fill(out, out+3*count(), 0.);
        if (lean == 0 && rise == 0) { half(p, 0, 0, 0, int(ys.size())-1, out); return; }
        int root = 0;
        while (ys[root] < 0) ++root;                        // the root is an edge of the panels
        half(p, -lean, -rise, 0, root, out);
        half(p, lean, rise, root, int(ys.size())-1, out);
    }
    // Panels `from` to `to` along the span. A point of the sheet is (a+t b, b, s b), with C(a) G(b) its jump. With
    // e_a = (1, 0, 0) and e_b = (t, 1, s), and R from P to the sheet, the velocity is
    //
    //     1/4pi  integral  [ C G' (e_a x R) - C' G (e_b x R) ] / R^3  da db .
    //
    // (X, Y) are a and b from the foot of P on the plane, so R = X e_a + Y e_b + d n, and
    // R^2 = X^2 + 2t XY + q Y^2 + d^2 with q = 1+t^2+s^2. The integrals K(m,n) of X^m Y^n / R^3 follow from each other:
    //
    //     K(m+1,n) + t K(m,n+1) = m I(m-1,n) - [integral of X^m Y^n/R dY] between the ends in X,
    //     t K(m+1,n) + q K(m,n+1) = n I(m,n-1) - [integral of X^m Y^n/R dX] between the ends in Y,
    //     (m+n+1) I(m,n) = [X^(m+1) Y^n/R dY] + [X^m Y^(n+1)/R dX] - d^2 K(m,n),   I the integral of X^m Y^n / R.
    void half(const double* p, double t, double s, int from, int to, double* out) const {
        if (from == to) return;
        const int nx = int(xs.size()), ny = to-from+1;
        const double q = 1+t*t+s*s, flat = 1+s*s, root = std::sqrt(flat), rq = std::sqrt(q);
        const double normal[3] = {0, -s/root, 1/root};      // e_a x e_b over its length
        double height = p[2]*normal[2]+p[1]*normal[1];      // of P over the plane
        if (std::abs(height) < 1e-12) height = 1e-12;
        const double d = -height, d2 = d*d;                 // R = X e_a + Y e_b + d n
        const double foot[3] = {p[0], p[1]-height*normal[1], p[2]-height*normal[2]}, pb = foot[1], pa = foot[0]-t*pb;
        constexpr int M = 4;                                // powers of X and Y along the edges, 0 to 3
        // Along an edge the integral of v^n / R for v from the foot: R^2 = c v^2 + 2 b v + a.
        struct Edge { double X, Y, T, alongY[M], alongX[M]; };
        thread_local std::vector<Edge> corner;
        corner.resize(std::size_t(nx)*ny);
        const auto line = [](double v, double c, double rc, double b, double a, double r, double* f) {
            const double u = c*v+b, left = std::max(0., a*c-b*b);
            f[0] = std::log(u >= 0 ? u+rc*r : left/(rc*r-u))/rc;    // up to a constant along the edge
            f[1] = (r-b*f[0])/c;
            f[2] = (v*r-3*b*f[1]-a*f[0])/(2*c);
            f[3] = (v*v*r-5*b*f[2]-2*a*f[1])/(3*c);
        };
        for (int i = 0; i < nx; ++i) for (int j = 0; j < ny; ++j) {
            Edge& e = corner[std::size_t(i)*ny+j];
            const double X = xs[i]-pa, Y = ys[from+j]-pb;
            e.X = X; e.Y = Y;
            const double r = std::sqrt(std::max(0., X*X+2*t*X*Y+q*Y*Y+d2));
            line(Y, q, rq, t*X, X*X+d2, r, e.alongY);
            line(X, 1, 1, t*Y, q*Y*Y+d2, r, e.alongX);
            e.T = std::atan((X*Y*flat-t*d2)/(d*root*r));  // d(area)/R^3 over the corner, times d
        }
        const double scale = 1/(4*3.14159265358979323846);
        for (int i = 0; i+1 < nx; ++i) {
            const auto& c = chord[i];
            const double a = pa-.5*(xs[i]+xs[i+1]);         // the middle of the panel to the foot
            const double C[3] = {value(c, a), c[1]+2*c[2]*a, c[2]}, D[2] = {C[1], 2*C[2]};
            const bool wake = i+2 == nx;
            for (int j = 0; j+1 < ny; ++j) {
                bool any = false;
                for (int b = 0; b < count() && !any; ++b) { const auto& g = span[b][from+j]; any = g[0] != 0 || g[1] != 0 || g[2] != 0; }
                if (!any) continue;
                const Edge &c00 = corner[std::size_t(i)*ny+j], &c01 = corner[std::size_t(i)*ny+j+1],
                           &c10 = corner[std::size_t(i+1)*ny+j], &c11 = corner[std::size_t(i+1)*ny+j+1];
                // Integrals along the four edges, of X^m Y^n / R.
                double up[M], low[M], right[M], left[M];    // up, low: dX at the ends in Y; right, left: dY at the ends in X
                for (int n = 0; n < M; ++n) {
                    up[n] = c11.alongX[n]-c01.alongX[n]; low[n] = c10.alongX[n]-c00.alongX[n];
                    right[n] = c11.alongY[n]-c10.alongY[n]; left[n] = c01.alongY[n]-c00.alongY[n];
                }
                const double x0 = c00.X, x1 = c11.X, y0 = c00.Y, y1 = c11.Y;
                const double px0[4] = {1, x0, x0*x0, x0*x0*x0}, px1[4] = {1, x1, x1*x1, x1*x1*x1};
                const double py0[4] = {1, y0, y0*y0, y0*y0*y0}, py1[4] = {1, y1, y1*y1, y1*y1*y1};
                const auto dY = [&](int m, int n) { return px1[m]*right[n]-px0[m]*left[n]; };
                const auto dX = [&](int m, int n) { return py1[n]*up[m]-py0[n]*low[m]; };
                double K[4][4], I[3][3];
                K[0][0] = (c11.T-c10.T-c01.T+c00.T)/(d*root);
                const auto integral = [&](int m, int n) { I[m][n] = (dY(m+1, n)+dX(m, n+1)-d2*K[m][n])/(m+n+1); };
                const auto next = [&](int m, int n) {       // K(m+1,n) and K(m,n+1)
                    const double e = (m ? m*I[m-1][n] : 0)-dY(m, n), f = (n ? n*I[m][n-1] : 0)-dX(m, n);
                    K[m+1][n] = (q*e-t*f)/flat; K[m][n+1] = (f-t*e)/flat;
                };
                next(0, 0); integral(0, 0);
                if (wake) next(0, 1);                       // gives K(1,1) and K(0,2)
                else {
                    integral(1, 0); integral(0, 1);
                    next(1, 0); next(0, 1);                 // order 2
                    next(1, 1);                             // K(2,1) and K(1,2)
                    integral(0, 2); integral(1, 1);
                    next(1, 2);                             // K(2,2)
                }
                // Moments of C' G and C G' over R^3 with 1, X and Y.
                double f[3], fx[3], h[2], hy[2];
                for (int n = 0; n < 3; ++n) {
                    if (wake) { f[n] = fx[n] = 0; continue; }
                    f[n] = D[0]*K[0][n]+D[1]*K[1][n]; fx[n] = D[0]*K[1][n]+D[1]*K[2][n];
                }
                for (int n = 0; n < 2; ++n) {
                    h[n] = C[0]*K[0][n]; hy[n] = C[0]*K[0][n+1];
                    if (!wake) { h[n] += C[1]*K[1][n]+C[2]*K[2][n]; hy[n] += C[1]*K[1][n+1]+C[2]*K[2][n+1]; }
                }
                // e_b x R = X (e_b x e_a) + d (e_b x n),  e_a x R = Y (e_a x e_b) + d (e_a x n).
                const double ab[3] = {0, -s, 1}, bn[3] = {normal[2]-s*normal[1], -t*normal[2], t*normal[1]}, an[3] = {0, -normal[2], normal[1]};
                const double e = pb-.5*(ys[from+j]+ys[from+j+1]);
                for (int b = 0; b < count(); ++b) {
                    const auto& g = span[b][from+j];
                    if (g[0] == 0 && g[1] == 0 && g[2] == 0) continue;
                    const double G[3] = {value(g, e), g[1]+2*g[2]*e, g[2]}, H[2] = {G[1], 2*G[2]};
                    const double one = G[0]*f[0]+G[1]*f[1]+G[2]*f[2], x = G[0]*fx[0]+G[1]*fx[1]+G[2]*fx[2];
                    const double two = H[0]*h[0]+H[1]*h[1], y = H[0]*hy[0]+H[1]*hy[1];
                    for (int k = 0; k < 3; ++k) out[3*b+k] += scale*((x+y)*ab[k]-d*one*bn[k]+d*two*an[k]);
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
