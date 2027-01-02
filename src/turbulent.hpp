#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace aero::detail {
// Incompressible MFOIL, Eqs. 8, 17 and Appendix B, Table 2.
// https://websites.umich.edu/kfid/codes/mfoil/mfoil.pdf
struct EnergyFit {
    double limit,base;
    explicit EnergyFit(double re) : limit(std::min(3+400/re,4.)),
                                    base(1.5+4/std::max(re,200.)) {
        if (!(re>0 && std::isfinite(re))) throw std::domain_error("invalid momentum Reynolds number");
    }
    void check(double h) const {
        if (!(h>1.00005 && h<limit))
            throw std::domain_error("outside the attached turbulent energy branch");
    }
    double energy(double h) const {
        check(h);
        const double r=(limit-h)/(limit-1);
        return base+1.5*(2-base)*r*r/(h+.5);
    }
    double shape(double hs) const {
        // Only the smaller root lies on the attached branch.
        const double a=(hs-base)*(limit-1)*(limit-1)/(1.5*(2-base));
        if (!(a>0)) throw std::domain_error("no attached energy root");
        const double h=limit+.5*(a-std::sqrt(a*(a+4*limit+2)));
        check(h);
        return h;
    }
};

// Energy shape factor of a laminar layer, H < 4.35 (XFOIL 6.99 xblsys.f, SUBROUTINE HSL).
inline double laminar_energy(double h) {
    const double d=h-4.35;
    return (.0111*d*d-.0278*d*d*d)/(h+1)+1.528-.0002*d*d*h*h;
}

struct ShearLag {
    static constexpr double ga=6.7,gb=.75,lag=5.6;
    double us,eq,uq,delta,eta;
    ShearLag(double h,double hs,double theta,double re,double cf,bool wall) {
        eta=wall?1.:.9;
        const double r=(h-1)/h;
        const double rc=wall?r-18/(re*h):r;
        us=std::min(wall?.98:.99995,.5*hs*(1-r/gb));
        eq=hs*r*rc*rc/(2*ga*ga*gb*(1-us));
        uq=(cf/2-rc*rc/(ga*ga*eta*eta))/(gb*h*theta);
        delta=theta*std::min(12.,3.15+1.72/(h-1)+h);
    }
    double log_rate(double ct,double g) const {
        return lag*(std::sqrt(eq)-eta*std::sqrt(ct))/(delta*gb*(1+us))+2*(uq-g);
    }
    double outer_dissipation(double hs,double ct,double re) const {
        const double d=.995-us;
        return (2*ct*d+.3*d*d/re)/hs;
    }
};

struct TurbulentWall {
    double h,hs,re,cf;
    ShearLag shear;
    static double friction(double h,double re) {
        if (!(h>1.05)) throw std::domain_error("surface shape below turbulent fit");
        const double b=std::max(std::log10(re),1.303);
        // H is on the attached energy branch (H < 4).
        const double cf=.3*std::exp(-1.33*h)*std::pow(b,-1.74-.31*h)
                        +.00011*(std::tanh(4-h/.875)-1);
        if (!(cf>0 && std::isfinite(cf))) throw std::domain_error("turbulent wall separation");
        return cf;
    }
    TurbulentWall(double theta,double re,double hs)
        : h(EnergyFit(re).shape(hs)),hs(hs),re(re),cf(friction(h,re)),
          shear(h,hs,theta,re,cf,true) {}
    double trip_shear() const { return trip_shear(h,shear.eq); }
    // With the shape factor and the equilibrium shear of the layer before the switch.
    static double trip_shear(double h,double eq) {
        const double root=1.8*std::exp(-3.3/(h-1))*std::sqrt(eq);
        if (!(root>0)) throw std::domain_error("invalid shear at trip");
        return root*root;
    }
    double dissipation(double ct) const {
        const double wall=.5*cf*shear.us*(1+std::tanh((h-1)*std::log(re)/2.1))/hs;
        const double floor=(.00205*std::pow(4-h,5.5)+.207)/re;
        return std::max(wall+shear.outer_dissipation(hs,ct,re),floor);
    }
};
}
