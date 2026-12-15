#include "aero/viscous_wake.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
void close(double value, double expected) {
    if (!(std::abs(value-expected)<=1.e-12*std::abs(expected)))
        throw std::runtime_error("wake comparison failed");
}
template<class F> void rejects(F f) {
    try { f(); } catch (const std::logic_error&) { return; }
    throw std::runtime_error("invalid wake input accepted");
}
}

int main() try {
    using namespace aero;
    const LayerExit a{8.,.01,.015}, b{8.,.02,.03};
    const auto equal=join_wake(a,b,1.25);
    close(equal.speed,8.);
    close(equal.momentum,.03);
    close(equal.shape(),1.5);
    close(matched_shear(.01,.0004,.02,.0025),.0016);
    close(matched_shear(.02,.0025,.01,.0004),.0016);
    rejects([&]{matched_shear(.02,-1.,.01,.0004);});
    const auto matched=transport_wake(equal,std::vector<double>{8.},.05,1.e-5,1.25,.0016);
    close(matched.front().shear_coefficient,.0016);
    rejects([&]{transport_wake(equal,std::vector<double>{8.},.05,1.e-5,1.25,0.);});
    close(extrapolated_wake_drag(equal,8.,2.),.03);
    close(extrapolated_wake_drag(equal,10.,2.),.03*std::pow(.8,3.25));
    const std::vector<double> uniform{8.,8.,8.};
    const auto wake=march_wake(equal,uniform,1.,1.,1.25);
    for (const auto& p:wake) {
        close(p.momentum_defect,equal.momentum_defect);
        close(extrapolated_wake_drag(p,8.,2.),.03);
    }
    close(wake.back().shape(),1.25);
    close(wake.back().mass_defect,.375);
    const std::vector<double> rising{10.};
    const auto recovered=march_wake(equal,rising,3.,1.,1.25);
    close(recovered.back().momentum,.03*std::pow(.8,3.375));
    rejects([&]{march_wake(equal,rising,1.,0.,1.25);});
    rejects([&]{march_wake(equal,std::vector<double>{0.},1.,1.,1.25);});

    const LayerExit fast{12.,.02,.03};
    const auto mixed=join_wake(a,fast,1.25);
    close(mixed.speed,32./3);
    close(mixed.displacement,.045);
    close(mixed.mass_defect,.6);
    close(mixed.momentum_defect,4.4);
    close(1.25*mixed.speed*mixed.displacement,.6);
    close(1.25*mixed.speed*mixed.speed*mixed.momentum,4.4);
    const auto reversed=join_wake(fast,a,2.5);
    close(reversed.mass_defect,1.2);
    close(reversed.momentum_defect,8.8);
    close(extrapolated_wake_drag(mixed,11.,1.),extrapolated_wake_drag(reversed,11.,1.));
    rejects([&]{join_wake({0,.01,.02},b,1.);});
    rejects([&]{join_wake({8.,.03,.02},b,1.);});
    rejects([&]{join_wake(a,b,std::numeric_limits<double>::quiet_NaN());});
    rejects([&]{join_wake({1.,1.,1.1},{10.,1.,1.1},1.);});
    rejects([&]{extrapolated_wake_drag(equal,0.,2.);});
    rejects([&]{extrapolated_wake_drag(equal,1.,-1.);});
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
