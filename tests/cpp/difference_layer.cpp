#include "aero/difference_layer.hpp"
#include "aero/transition.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

// Property checks of the finite-difference laminar layer and of the envelope
// that it feeds. The comparisons with the independent reference layer and
// with closed forms are in verification/attached/envelope.py and
// verification/airfoil/shape_rules.py.
namespace {
int failures=0;
void check(bool ok,const std::string& what) {
    if (!ok) { std::cerr << "FAILED: " << what << '\n'; ++failures; }
}
using aero::EdgeSample;
std::vector<EdgeSample> edge(int n,double end,double (*u)(double)) {
    std::vector<EdgeSample> e;
    for (int i=0;i<=n;++i) { const double s=end*i/n; e.push_back({s,u(s)}); }
    return e;
}
double plate(double) { return 1; }
double stagnation(double s) { return s; }
double howarth(double s) { return 1-s; }
template<class F> bool throws(F f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
}

int main() {
    constexpr double nu=1e-6;
    {   // Blasius: H = 2.5911, theta = 0.66411 sqrt(nu s/U).
        const auto layer=aero::march_difference(edge(100,1,plate),nu);
        const auto& p=layer.states.back();
        check(layer.end==aero::DifferenceEnd::end,"flat plate runs to the end");
        check(std::abs(p.shape-2.5911)<3e-4,"flat plate shape factor");
        check(std::abs(p.momentum/std::sqrt(nu*p.s)-0.66411)<3e-4,"flat plate momentum thickness");
        check(layer.states.front().s==0 && layer.states.front().momentum==0,"flat plate starts with zero thickness");
        bool rising=true;
        for (std::size_t k=1;k<layer.states.size();++k) rising=rising && layer.states[k].s>layer.states[k-1].s;
        check(rising,"stations increase");
    }
    {   // Hiemenz: H = 2.2162, theta = 0.29234 sqrt(nu/a), the same at every station.
        const auto layer=aero::march_difference(edge(50,1,stagnation),nu);
        for (const auto& p:{layer.states.front(),layer.states[layer.states.size()/2],layer.states.back()}) {
            check(std::abs(p.shape-2.2162)<3e-4,"stagnation shape factor at s = "+std::to_string(p.s));
            check(std::abs(p.momentum/std::sqrt(nu)-0.29234)<1e-4,"stagnation momentum thickness at s = "+std::to_string(p.s));
        }
    }
    {   // Howarth's U = 1 - s separates at s = 0.1199.
        const auto layer=aero::march_difference(edge(200,.2,howarth),nu);
        check(layer.end!=aero::DifferenceEnd::end,"Howarth's flow separates");
        check(std::abs(layer.states.back().s-0.1199)<1e-3,"Howarth's separation point");
        check(layer.states.back().shear<1e-2,"the last station lies close to zero wall shear");
        // The envelope ends where this layer separates, before Thwaites' 0.123.
        const auto env=aero::march_envelope(edge(200,.2,howarth),nu,{9,aero::AmplificationShape::finite_difference});
        check(env.difference_separated_first && env.laminar.separated,"finite-difference separation ends the branch");
        check(env.laminar.states.back().s==layer.states.back().s,"the branch ends at the finite-difference separation");
        check(env.laminar.states.back().displacement.has_value(),"the last Thwaites state still has a displacement");
        const auto plan=aero::plan_onset(edge(200,.2,howarth),nu,std::nullopt,{9,aero::AmplificationShape::finite_difference});
        check(plan.onset.cause==aero::TransitionCause::laminar_separation,"Howarth's flow transitions at laminar separation");
        check(plan.onset.difference_separation==layer.states.back().s,"the onset reports the finite-difference separation");
    }
    {   // A long plate at a high Reynolds number reaches N = 9; N only rises.
        const auto env=aero::march_envelope(edge(200,4,plate),nu,{9,aero::AmplificationShape::finite_difference});
        check(env.s_critical.has_value(),"the plate reaches N = 9");
        if (env.s_critical) check(std::abs(env.amplification(*env.s_critical)-9)<1e-9,"N = 9 at s_critical");
        bool rising=true;
        for (std::size_t k=1;k<env.n.size();++k) rising=rising && env.n[k]>=env.n[k-1];
        check(rising,"N never falls");
        check(env.amplification_clamped(2.)==0,"nothing is clamped");
        check(std::abs(env.rate_shape(2.)-2.5911)<3e-4,"the rate sees the Blasius shape factor");
        const auto branch=aero::march_transition(edge(200,4,plate),nu,std::nullopt,
            {9,aero::AmplificationShape::finite_difference},aero::AtLaminarSeparation::fail);
        check(branch.onset.cause==aero::TransitionCause::amplification,"the plate transitions by amplification");
        check(branch.rate_shape.front().has_value(),"the rows carry the rate's shape factor");
    }
    check(throws([]{ aero::amplification_shape(0.,aero::AmplificationShape::finite_difference); }),
          "finite_difference has no rule in lambda");
    for (auto shape:{aero::AmplificationShape::falkner_skan_wedge,aero::AmplificationShape::falkner_skan_lambda,
                     aero::AmplificationShape::thwaites_fit,aero::AmplificationShape::finite_difference})
        check(aero::amplification_shape_from(aero::amplification_shape_name(shape))==shape,"shape names round trip");
    check(throws([]{ aero::amplification_shape_from("two_equation"); }),"unknown shape names are refused");
    check(throws([]{ aero::march_difference(std::vector<EdgeSample>{{0,1}},nu); }),"one station is refused");
    check(throws([]{ aero::march_difference(edge(10,1,plate),0.); }),"zero viscosity is refused");
    check(throws([]{ aero::march_difference(std::vector<EdgeSample>{{0,1},{.5,1},{.4,1}},nu); }),"falling arc length is refused");
    if (failures) return 1;
    std::cout << "difference layer checks passed\n";
    return 0;
}
