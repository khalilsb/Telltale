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
    return 0;
} catch(const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
