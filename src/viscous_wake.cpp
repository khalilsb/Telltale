#include "aero/viscous_wake.hpp"
#include <cmath>
#include <stdexcept>

namespace aero {
namespace {
bool positive(double x) { return std::isfinite(x) && x>0; }

void check(LayerExit state) {
    if (!positive(state.speed) || !positive(state.momentum) ||
        !positive(state.displacement) || state.displacement<state.momentum)
        throw std::domain_error("inadmissible attached wake input");
}
}

WakeInlet join_wake(LayerExit upper, LayerExit lower, double density) {
    check(upper);
    check(lower);
    if (!positive(density)) throw std::invalid_argument("wake density must be positive and finite");
    // Sum dimensional defects before assigning a common edge speed. Retain
    // the sum of displacement thicknesses as the third matching condition.
    const double displacement = upper.displacement+lower.displacement;
    const double mass = density*(upper.speed*upper.displacement+lower.speed*lower.displacement);
    const double momentum = density*(upper.speed*upper.speed*upper.momentum+
                                     lower.speed*lower.speed*lower.momentum);
    const double speed = mass/(density*displacement);
    const double theta = momentum/(density*speed*speed);
    if (!positive(mass) || !positive(momentum) || !positive(displacement) ||
        !positive(speed) || !positive(theta) || theta>displacement)
        throw std::domain_error("incompatible viscous wake inlet");
    return {speed,theta,displacement,mass,momentum};
}

std::vector<WakeInlet> march_wake(const WakeInlet& inlet, std::span<const double> speeds,
                                  double spacing, double decay_length, double density) {
    check({inlet.speed,inlet.momentum,inlet.displacement});
    if (speeds.empty() || !positive(spacing) || !positive(decay_length) || !positive(density))
        throw std::invalid_argument("invalid downstream wake grid or density");
    std::vector<WakeInlet> states;
    states.reserve(speeds.size());
    for (double u : speeds) {
        if (!positive(u)) throw std::domain_error("invalid downstream wake edge speed");
        const auto& prev=states.empty()?inlet:states.back();
        const double s=spacing*(states.size()+1);
        const double h=1+(inlet.shape()-1)/std::sqrt(1+s/decay_length);
        // No wall shear. Integrate d ln(theta) = -(H+2) d ln(U)
        // with H and ln(U) linear over each sampled interval.
        const double theta=prev.momentum*std::pow(prev.speed/u,2+0.5*(prev.shape()+h));
        const double mass=density*u*h*theta, momentum=density*u*u*theta;
        if (!positive(s) || !positive(theta) || !positive(h*theta) ||
            !positive(mass) || !positive(momentum))
            throw std::domain_error("nonfinite downstream wake state");
        states.push_back({u,theta,h*theta,mass,momentum});
    }
    return states;
}

double extrapolated_wake_drag(const WakeInlet& wake, double freestream, double area) {
    check({wake.speed,wake.momentum,wake.displacement});
    if (!positive(freestream) || !positive(area))
        throw std::invalid_argument("invalid wake drag reference");
    const double theta_inf = wake.momentum*std::pow(wake.speed/freestream,(wake.shape()+5)/2);
    const double cd = 2*theta_inf/area;
    if (!positive(cd)) throw std::domain_error("invalid extrapolated wake drag");
    return cd;
}
}
