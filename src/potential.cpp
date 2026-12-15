#include "aero/potential.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace aero {
double Gas::density(double u, double v) const {
    if (!(mach >= 0 && mach < 1 && gamma > 1 && std::isfinite(gamma)))
        throw std::invalid_argument("expected subsonic reference Mach and gamma > 1");
    const double speed2 = u*u + v*v;
    const double change = 0.5*(gamma-1)*mach*mach*(1-speed2);
    if (!(1+change > mach*mach*speed2))
        throw std::domain_error("trial velocity outside subsonic domain");
    return std::exp(std::log1p(change)/(gamma-1));
}

Outcome solve_square(int n, const Gas& gas, std::vector<double> phi,
                     const std::vector<double>& source, double tolerance, int max_sweeps) {
    if (n < 2 || n > 46339 || !(tolerance > 0 && std::isfinite(tolerance)) || max_sweeps < 0)
        throw std::invalid_argument("invalid grid or iteration controls");
    const int stride = n+1, size = stride*stride;
    if (phi.size() != static_cast<std::size_t>(size) || source.size() != phi.size())
        throw std::invalid_argument("grid and fields have incompatible sizes");
    for (int k=0; k<size; ++k)
        if (!(std::isfinite(phi[k]) && std::isfinite(source[k])))
            throw std::invalid_argument("nonfinite input field");
    const double h = 1.0/n;
    std::vector<double> east(size), north(size), flux_x(size), flux_y(size);
    for (int sweep=0; ; ++sweep) {
        // Each face uses its normal difference and a four-node transverse slope.
        for (int j=1; j<n; ++j) for (int i=0; i<n; ++i) {
            const int k = j*stride+i;
            const double u = (phi[k+1]-phi[k])/h;
            const double v = (phi[k+stride]-phi[k-stride] +
                              phi[k+1+stride]-phi[k+1-stride])/(4*h);
            east[k] = gas.density(u,v);
            flux_x[k] = east[k]*u;
        }
        for (int j=0; j<n; ++j) for (int i=1; i<n; ++i) {
            const int k = j*stride+i;
            const double v = (phi[k+stride]-phi[k])/h;
            const double u = (phi[k+1]-phi[k-1] +
                              phi[k+stride+1]-phi[k+stride-1])/(4*h);
            north[k] = gas.density(u,v);
            flux_y[k] = north[k]*v;
        }
        double residual_inf = 0, balance = 0;
        for (int j=1; j<n; ++j) for (int i=1; i<n; ++i) {
            const int k = j*stride+i;
            const double residual = (flux_x[k]-flux_x[k-1]+flux_y[k]-flux_y[k-stride])/h
                                    - source[k];
            if (!std::isfinite(residual)) throw std::domain_error("nonfinite residual");
            residual_inf = std::max(residual_inf,std::abs(residual));
            balance += h*h*residual;
        }
        if (residual_inf <= tolerance || sweep == max_sweeps)
            return {std::move(phi), sweep, residual_inf, balance, residual_inf <= tolerance};

        // Inexact Picard update: relax the frozen-density elliptic problem.
        for (int pass=0; pass<4; ++pass)
            for (int j=1; j<n; ++j) for (int i=1; i<n; ++i) {
                const int k = j*stride+i;
                const double diag = east[k]+east[k-1]+north[k]+north[k-stride];
                phi[k] = (east[k]*phi[k+1]+east[k-1]*phi[k-1]+north[k]*phi[k+stride]
                         +north[k-stride]*phi[k-stride]-h*h*source[k])/diag;
            }
    }
}
}
