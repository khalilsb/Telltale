// Checks of sheet.hpp: the closed forms against direct integration, no divergence and no curl off the sheet, for a flat
// sheet and for one that leans back and rises,
// and a very long span against the series of the two-dimensional solver (docs/theory/03-lift.md).
#include "sheet.hpp"
#include <complex>
#include <cstdio>

int main() {
    const double pi = 3.14159265358979323846;
    Sheet s;
    s.set_chord(.008, 1., 16, 1000.);
    s.set_span(Sheet::sine_knots(3., 12));
    std::vector<double> u(3*s.count()), a(u), b(u);
    double worst_sum = 0, worst_flow = 0, worst_section = 0;
    const double points[][3] = {{.5,.4,.06}, {.97,1.2,.02}, {.3,2.95,-.05}, {1.3,2.99,.04}, {-.2,3.3,.1}, {.6,.01,3.}, {.6,.03,.07}, {.9,.02,-.05}};
    for (const bool slanted : {false, true}) for (const auto& at : points) {
        s.lean = slanted ? .4 : 0; s.rise = slanted ? .1 : 0;
        const double p[3] = {at[0]+s.lean*at[1], at[1], at[2]+s.rise*at[1]};
        s.velocity(p, u.data());
        double worst = 0, size = 0;
        for (int k : {0, 5, s.count()-1}) {
            double q[3]{};
            for (std::size_t i = 0; i+1 < s.xs.size(); ++i) for (std::size_t j = 0; j+1 < s.ys.size(); ++j) {
                if (s.span[k][j][0] == 0 && s.span[k][j][1] == 0) continue;
                const bool wake = i+2 == s.xs.size();
                const int n = wake ? 1500 : 100, m = 200;
                const double cx = .5*(s.xs[i]+s.xs[i+1]), cy = .5*(s.ys[j]+s.ys[j+1]), dy = (s.ys[j+1]-s.ys[j])/m;
                const double reach = std::log(1+1000/.01);
                for (int ii = 0; ii < n; ++ii) {
                    double x, dx;
                    if (wake) { const double e = std::exp(reach*(ii+.5)/n); x = 1+.01*(e-1); dx = .01*reach*e/n; }
                    else { dx = (s.xs[i+1]-s.xs[i])/n; x = s.xs[i]+(ii+.5)*dx; }
                    const double C = Sheet::value(s.chord[i], x-cx), Cx = s.chord[i][1]+2*s.chord[i][2]*(x-cx);
                    for (int jj = 0; jj < m; ++jj) {
                        const double y = s.ys[j]+(jj+.5)*dy, G = Sheet::value(s.span[k][j], y-cy);
                        const double Gy = s.span[k][j][1]+2*s.span[k][j][2]*(y-cy);
                        const double t = y < 0 ? -s.lean : s.lean, r = y < 0 ? -s.rise : s.rise;
                        const double X = x+t*y-p[0], Y = y-p[1], Z = r*y-p[2], R = std::sqrt(X*X+Y*Y+Z*Z), w = dx*dy/(4*pi*R*R*R);
                        // C G' (1, 0, 0) x R - C' G (t, 1, r) x R
                        q[0] -= Cx*G*(Z-r*Y)*w; q[1] += (-C*Gy*Z-Cx*G*(r*X-t*Z))*w; q[2] += (C*Gy*Y-Cx*G*(t*Y-X))*w;
                    }
                }
            }
            for (int d = 0; d < 3; ++d) {
                worst = std::max(worst, std::abs(q[d]-u[3*k+d]));
                size = std::max(size, std::abs(q[d]));
            }
        }
        const double h = 1e-4;
        const int k = 5;
        double J[3][3];
        for (int d = 0; d < 3; ++d) {
            double x[3] = {p[0], p[1], p[2]};
            x[d] += h; s.velocity(x, a.data());
            x[d] -= 2*h; s.velocity(x, b.data());
            for (int c = 0; c < 3; ++c) J[c][d] = (a[3*k+c]-b[3*k+c])/(2*h);
        }
        const double div = std::abs(J[0][0]+J[1][1]+J[2][2]);
        const double curl = std::max({std::abs(J[2][1]-J[1][2]), std::abs(J[0][2]-J[2][0]), std::abs(J[1][0]-J[0][1])});
        std::printf("(%5.2f, %5.2f, %5.2f): direct sum differs by %.1e of %.1e, divergence %.1e, curl %.1e\n",
                    p[0], p[1], p[2], worst, size, div, curl);
        worst_sum = std::max(worst_sum, worst/size);
        worst_flow = std::max({worst_flow, div, curl});
    }
    using Z = std::complex<double>;
    Sheet t;
    t.set_chord(.008, 1., 64, 1000.);
    t.set_section(1e4);
    const auto series = [&](Z z) {
        const Z q = z/.496, w = q+std::sqrt(q-1.)*std::sqrt(q+1.), v = 1./(w*w);
        return std::log(w)+v*(.75+v*(-.15+v/60.));
    };
    for (double z : {.06, .02, 1.}) {
        const double p[3] = {.7, .2, z};
        double v[3];
        t.velocity(p, v);
        const Z at(p[0]-.504, z), flow = Z(0, 1)*(series(at+1e-5)-series(at-1e-5))/2e-5/(2*pi);    // u - i w
        const double e = std::abs(Z(v[0], -v[2])-flow);
        std::printf("section, z = %.2f: (%.6f, %.6f), series (%.6f, %.6f)\n", z, v[0], v[2], flow.real(), -flow.imag());
        worst_section = std::max(worst_section, e/std::abs(flow));
    }
    const bool good = worst_sum < 1e-3 && worst_flow < 1e-5 && worst_section < 2e-3;
    std::printf("%s: %.1e, %.1e, %.1e\n", good ? "pass" : "FAIL", worst_sum, worst_flow, worst_section);
    return good ? 0 : 1;
}
