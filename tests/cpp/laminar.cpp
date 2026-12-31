#include "aero/laminar.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

static void close(double measured,double target,double tolerance) {
    if(!(std::abs(measured-target)<=tolerance)) throw std::runtime_error("laminar comparison failed");
}
int main() try {
    constexpr double nu=1e-5;
    const std::array<aero::EdgeSample,3> plate{{{0,1},{0.2,1},{1,1}}};
    auto bl=aero::march_thwaites(plate,nu);
    if(bl.separated || bl.states.size()!=3) return 1;
    for(const auto& p:bl.states) {
        close(p.lambda,0,1e-14);
        close(p.momentum,std::sqrt(0.45*nu*p.s),1e-14);
        close(p.momentum,0.664*std::sqrt(nu*p.s),0.011*0.664*std::sqrt(nu*p.s));
        close(p.displacement.value(),1.7208*std::sqrt(nu*p.s),0.018*1.7208*std::sqrt(nu*p.s));
    }
    const std::array<aero::EdgeSample,3> stagnation{{{0,0},{0.02,0.06},{1,3}}};
    const auto stagnation_layer=aero::march_thwaites(stagnation,nu);
    for(const auto& p:stagnation_layer.states) {
        close(p.momentum,std::sqrt(0.075*nu/3),1e-14);
        close(p.lambda,0.075,1e-13);
    }
    const std::array<aero::EdgeSample,2> deceleration{{{0,1},{0.4,0.6}}};
    auto adverse=aero::march_thwaites(deceleration,nu);
    if(!adverse.separated) return 1;
    close(adverse.states.back().s,1-std::pow(2.2,-1./6),1e-13);
    close(adverse.states.back().lambda,-0.09,1e-13);
    // Past separation the momentum integral goes on, theta^2 = 0.075 nu (U^-6 - 1) here, and the shape factor stays.
    auto held=aero::march_thwaites(deceleration,nu,true);
    if(held.separated || held.states.size()!=2) return 1;
    close(held.states.back().momentum,std::sqrt(0.075*nu*(std::pow(0.6,-6)-1)),1e-14);
    close(held.states.back().lambda,-0.09,0);
    close(held.states.back().displacement.value()/held.states.back().momentum,3.55,1e-12);
    // The gradient of a held state is that of the interval ahead at a station, -0.1, and between two stations linear.
    const std::array<aero::EdgeSample,3> kink{{{0,1},{0.1,0.99},{0.2,0.96}}};
    const aero::LaminarState state{.s=0.1,.speed=0.99,.momentum=5e-4};
    auto lambda=[&](double s){auto p=state; p.s=s; return aero::thwaites_held(p,kink,nu).lambda;};
    close(lambda(0.1),0.025*-0.1,1e-14);
    close(lambda(0.1+1e-9),lambda(0.1),1e-9);
    close(lambda(0.15),0.025*-0.2,1e-14);
    close(lambda(0.2),0.025*-0.3,1e-14);
    return 0;
} catch(const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
