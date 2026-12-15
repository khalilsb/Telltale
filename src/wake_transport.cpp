#include "aero/viscous_wake.hpp"
#include "turbulent.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace aero {
namespace {
// Incompressible, gap-free specialization of the MFOIL equations
// (5,6,8), Appendix B (49-55,64-68,77-79) and Table 2.
// https://websites.umich.edu/kfid/codes/mfoil/mfoil.pdf
using detail::EnergyFit;
using detail::ShearLag;
using State=std::array<double,3>; // log(theta), log(H*), log(c_tau)
bool positive(double x) { return x>0 && std::isfinite(x); }


TransportStation evaluate(State y,double u,double nu,double density) {
    const double theta=std::exp(y[0]), hs=std::exp(y[1]), ct=std::exp(y[2]);
    const double re=u*theta/nu;
    const double h=EnergyFit(re).shape(hs);
    const double r=1-1/h;
    const double di=std::max(ShearLag(h,hs,theta,re,0,false).outer_dissipation(hs,ct,re),
                             2.2*r*r/(h*re*hs));
    const double mass=density*u*theta*h, momentum=density*u*u*theta;
    if (!positive(ct) || !positive(di) || !positive(mass) || !positive(momentum))
        throw std::domain_error("invalid transported wake state");
    return {{u,theta,h*theta,mass,momentum},hs,ct,di};
}

State rate(State y,double u,double g,double nu) {
    const auto p=evaluate(y,u,nu,1.);
    const double h=p.flow.shape(), theta=p.flow.momentum;
    const ShearLag c(h,p.energy_shape,theta,u*theta/nu,0,false);
    return {-(2+h)*g, (h-1)*g+p.dissipation/theta,
            c.log_rate(p.shear_coefficient,g)};
}

State add(State x,State dx,double scale) {
    for (int i=0;i<3;++i) x[i]+=scale*dx[i];
    return x;
}
}

double matched_shear(double theta_u,double ct_u,double theta_l,double ct_l) {
    if (!positive(theta_u) || !positive(theta_l) || !positive(ct_u) || !positive(ct_l))
        throw std::invalid_argument("expected positive thicknesses and surface shear");
    // MFOIL Eq. 14 matches root shear, weighted by momentum thickness.
    const double root=(theta_u*std::sqrt(ct_u)+theta_l*std::sqrt(ct_l))/(theta_u+theta_l);
    if (!positive(root*root)) throw std::domain_error("invalid matched shear");
    return root*root;
}

std::vector<TransportStation> transport_wake(const WakeInlet& inlet,std::span<const double> speeds,
                                             double spacing,double nu,double density,
                                             std::optional<double> inlet_shear) {
    if (speeds.empty() || !positive(spacing) || !positive(nu) || !positive(density) ||
        !positive(inlet.speed) || !positive(inlet.momentum))
        throw std::invalid_argument("invalid wake transport inputs");
    const double h=inlet.shape(),theta=inlet.momentum;
    const double hs=EnergyFit(inlet.speed*theta/nu).energy(h);
    const double ct=inlet_shear.value_or(ShearLag(h,hs,theta,inlet.speed*theta/nu,0,false).eq);
    if (!positive(ct)) throw std::invalid_argument("invalid inlet shear");
    State y{std::log(theta),std::log(hs),std::log(ct)};
    std::vector<TransportStation> path;
    path.reserve(speeds.size()+1);
    path.push_back(evaluate(y,inlet.speed,nu,density));
    for (double u:speeds) {
        if (!positive(u)) throw std::domain_error("invalid wake transport speed");
        const double u0=path.back().flow.speed;
        const double change=std::log(u/u0),g=change/spacing;
        // Piecewise log-linear velocity. Resolve both momentum-thickness
        // and pressure-gradient scales independently of the outer grid.
        double s=0;
        for (int n=0;s<spacing;++n) {
            double ds=std::min(spacing-s,.25*std::exp(y[0]));
            if (g!=0) ds=std::min(ds,.002/std::abs(g));
            if (n>=100000 || !(ds>0 && s+ds>s)) throw std::domain_error("wake integration stalled");
            const double um=u0*std::exp(g*(s+.5*ds));
            const auto k1=rate(y,u0*std::exp(g*s),g,nu);
            const auto k2=rate(add(y,k1,.5*ds),um,g,nu);
            const auto k3=rate(add(y,k2,.5*ds),um,g,nu);
            const auto k4=rate(add(y,k3,ds),u0*std::exp(g*(s+ds)),g,nu);
            for (int j=0;j<3;++j) y[j]+=ds*(k1[j]+2*k2[j]+2*k3[j]+k4[j])/6;
            s+=ds;
        }
        path.push_back(evaluate(y,u,nu,density));
    }
    return path;
}
}
