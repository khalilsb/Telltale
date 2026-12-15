#include "aero/fixed_trip.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void check(bool ok) {
    if (!ok) throw std::runtime_error("fixed-trip interface check failed");
}
template<class Error, class F> void rejects(F f) {
    try { f(); } catch (const Error&) { return; }
    throw std::runtime_error("invalid branch accepted");
}
}

int main() try {
    constexpr double nu=1.e-5;
    using Sample=aero::EdgeSample;
    const std::array<Sample,3> plate{{{0,40},{0.1,40},{1,40}}};
    const auto layer=aero::march_fixed_trip(plate,nu,0.2);
    check(layer.size()==4 && !layer.front().cf && !layer[1].turbulent);
    check(layer[2].s==0.2 && layer[2].turbulent && layer[3].turbulent);
    check(std::abs(layer[2].momentum-0.00015)<1.e-15);
    check(std::abs(layer[2].displacement-2.61*0.00015)<1.e-15);
    check(layer[3].momentum>layer[2].momentum && layer[3].cf.value()>0);
    const std::array<Sample,4> explicit_trip{{{0,40},{0.1,40},{0.2,40},{1,40}}};
    const auto split=aero::march_fixed_trip(explicit_trip,nu,0.2);
    check(split.size()==4 && split.back().momentum==layer.back().momentum);
    const auto smooth=aero::march_fixed_trip(plate,nu,0.2,0.01);
    check(smooth[2].intermittency==0 && !smooth[2].turbulent && smooth[3].turbulent);
    check(smooth[2].momentum==layer[2].momentum && smooth[2].displacement==layer[2].displacement);
    check(std::abs(*smooth[2].cf-0.00075)<1.e-14);
    const std::array<Sample,5> resolved{{{0,40},{0.2,40},{0.21,40},{0.27,40},{1,40}}};
    const auto finite=aero::march_fixed_trip(resolved,nu,0.2,0.01);
    check(std::abs(finite[2].intermittency+std::expm1(-.412))<1.e-14 && !finite[2].turbulent);
    check(finite[3].intermittency==1 && finite[3].turbulent);
    check(std::abs(finite.back().momentum-smooth.back().momentum)<1.e-10);
    for (double bad : {-0.01,0.2})
        rejects<std::invalid_argument>([&]{aero::march_fixed_trip(plate,nu,0.2,bad);});
    const std::array<Sample,4> adverse{{{0,40},{0.2,40},{0.21,38},{1,38}}};
    rejects<std::domain_error>([&]{aero::march_fixed_trip(adverse,nu,0.2,0.01);});
    const std::array<Sample,3> ramp{{{0,40},{0.1,41},{1,50}}};
    check(aero::march_fixed_trip(ramp,nu,0.2)[2].speed==42.);
    for (double bad : {0.,1.,2.})
        rejects<std::invalid_argument>([&]{aero::march_fixed_trip(plate,nu,bad);});
    const std::array<Sample,3> invalid{{{0,40},{0.2,40},{1,0}}};
    rejects<std::invalid_argument>([&]{aero::march_fixed_trip(invalid,nu,0.2);});
    const std::array<Sample,2> separated{{{0,1},{0.4,0.6}}};
    rejects<std::domain_error>([&]{aero::march_fixed_trip(separated,nu,0.3);});
    // Failures say where the branch left the model: before the trip here,
    // and inside the transition length for the adverse step above.
    auto where=[&](auto f) {
        try { f(); } catch (const aero::LayerFailure& e) { return e.s; }
        throw std::runtime_error("expected a located failure");
    };
    const double early=where([&]{aero::march_fixed_trip(separated,nu,0.3);});
    check(early>0 && early<=0.3);
    check(where([&]{aero::march_fixed_trip(adverse,nu,0.2,0.01);})==0.21);
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
