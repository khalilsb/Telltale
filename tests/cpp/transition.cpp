#include "aero/transition.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

// Plumbing and property checks of the predicted-transition march. The
// quantitative checks against closed forms and an independent integration
// are in verification/attached/envelope.py.
namespace {
int failures=0;
void check(bool ok,const std::string& what) {
    if (!ok) { std::cerr << "FAILED: " << what << '\n'; ++failures; }
}
using aero::EdgeSample;
using Rows=std::vector<aero::AttachedState>;

bool same(const aero::AttachedState& a,const aero::AttachedState& b) {
    return a.s==b.s && a.speed==b.speed && a.momentum==b.momentum && a.displacement==b.displacement &&
           a.shape==b.shape && a.cf==b.cf && a.turbulent==b.turbulent && a.intermittency==b.intermittency &&
           a.energy_shape==b.energy_shape && a.shear_coefficient==b.shear_coefficient;
}
bool same(const Rows& a,const Rows& b) {
    if (a.size()!=b.size()) return false;
    for (std::size_t i=0;i<a.size();++i) if (!same(a[i],b[i])) return false;
    return true;
}
std::vector<EdgeSample> edge(int n,double end,double (*u)(double)) {
    std::vector<EdgeSample> e;
    for (int i=0;i<=n;++i) { const double s=end*i/n; e.push_back({s,u(s)}); }
    return e;
}
double plate(double) { return 1; }
double howarth(double s) { return 1-s; }
double sink(double s) { return 1/(1-s); }
// Howarth's deceleration up to s = 0.13, past its separation, then constant speed.
double eased(double s) { return 1-std::min(s,0.13); }
}

int main() try {
    using namespace aero;
    // The rate never falls below zero, so N rises monotonically and the
    // bisection for N = N_crit is well posed.
    for (double h=2.05;h<=4.04;h+=0.01)
        for (double lr=0;lr<=5;lr+=0.01)
            if (!(envelope_rate(h,1e-3,std::pow(10.,lr))>=0)) { check(false,"negative rate"); break; }
    // Hand values at H = 4: A(1/3) = 0.35, dN/dRe_theta = 0.084 - 0.0345 exp(-(1.29 - 2.52)^2).
    const double slope=0.084-0.0345*std::exp(-(1.29-2.52)*(1.29-2.52));
    check(std::abs(envelope_rate(4,1e-3,1000)/(0.35*slope/1e-3)-1)<1e-13,"DAMPL at H = 4");
    check(envelope_rate(2.6,1e-3,100)==0,"no amplification below the ramp");
    check(envelope_rate(2.6,1e-3,0)==0 && envelope_rate(2.6,1e-3,-1)==0,"zero rate without a Reynolds number");

    // Shape lookups: table ends, clamps and the Blasius and stagnation rows.
    const auto sep=amplification_shape(-0.09,AmplificationShape::falkner_skan_wedge);
    check(sep.clamp==-1 && std::abs(sep.shape-4.0292)<1e-4,"separation clamp");
    check(amplification_shape(-0.07,AmplificationShape::falkner_skan_wedge).clamp==0,"inside the table");
    check(amplification_shape(0.095,AmplificationShape::falkner_skan_wedge).clamp==1,"favourable clamp");
    check(std::abs(amplification_shape(0,AmplificationShape::falkner_skan_wedge).shape-2.59110)<2e-5,"Blasius H");
    check(std::abs(amplification_shape(0.075,AmplificationShape::falkner_skan_wedge).shape-2.21623)<2e-5,"stagnation H");
    check(std::abs(amplification_shape(0,AmplificationShape::thwaites_fit).shape-2.61)<1e-15,"Thwaites fit at 0");
    check(amplification_shape(-0.2,AmplificationShape::thwaites_fit).clamp==-1,"Thwaites fit clamp");

    // A flat plate whose onset lies near s = 0.5, on two station sets.
    const double nu=0.5/3.0886e6;
    const EnvelopeSettings standard;
    const auto coarse=march_envelope(edge(200,1,plate),nu,standard);
    const auto fine=march_envelope(edge(1000,1,plate),nu,standard);
    check(coarse.s_critical && fine.s_critical,"plate reaches N_crit");
    check(std::abs(*coarse.s_critical / *fine.s_critical-1)<1e-9,"onset independent of the stations on a plate");
    check(std::abs(coarse.amplification(*coarse.s_critical)-9)<1e-9,"N = N_crit at the onset");
    check(coarse.amplification(coarse.laminar.states[57].s)==coarse.n[57],"N at a station is the stored value");
    check(coarse.n_clamped.back()==0,"no clamped shape on a plate");

    // Trip ahead of the predicted onset: the fixed-trip rows exactly (plumbing).
    const auto plate_edge=edge(200,1,plate);
    for (auto model:{TurbulentModel::head,TurbulentModel::energy_shear_lag})
        for (double length:{0.,0.01}) {
            const auto p=march_transition(plate_edge,nu,0.3,standard,AtLaminarSeparation::fail,length,model);
            check(p.onset.cause==TransitionCause::trip && p.onset.s==0.3,"trip cause");
            check(same(p.rows,march_fixed_trip(plate_edge,nu,0.3,length,model)),"trip rows equal the fixed trip");
            // Trip downstream of the predicted onset: the onset wins.
            const auto q=march_transition(plate_edge,nu,0.8,standard,AtLaminarSeparation::fail,length,model);
            check(q.onset.cause==TransitionCause::amplification && q.onset.s==*coarse.s_critical,"amplification cause");
            check(same(q.rows,march_fixed_trip(plate_edge,nu,*coarse.s_critical,length,model)),"onset rows equal the fixed trip");
            check(std::abs(q.onset.n_at_onset-9)<1e-9,"N at the onset");
        }
    // N is reported up to and including the onset row, and not after it.
    const auto free_plate=march_transition(plate_edge,nu,std::nullopt,standard,AtLaminarSeparation::fail);
    for (std::size_t i=0;i<free_plate.rows.size();++i)
        check(free_plate.amplification[i].has_value()==(free_plate.rows[i].s<=free_plate.onset.s),"N column extent");
    // A trip within rounding of the onset gives the same layer.
    const auto nudged=march_transition(plate_edge,nu,*coarse.s_critical*(1-1e-9),standard,AtLaminarSeparation::fail);
    check(std::abs(nudged.rows.back().momentum/free_plate.rows.back().momentum-1)<1e-7,"continuous at the onset");
    // A trip at a station, and one ulp before it.
    for (double trip:{0.3,std::nextafter(0.3,0.)}) {
        const auto p=march_transition(plate_edge,nu,trip,standard,AtLaminarSeparation::fail);
        bool increasing=true;
        for (std::size_t i=1;i<p.rows.size();++i) increasing=increasing && p.rows[i].s>p.rows[i-1].s;
        check(increasing,"rows strictly increasing with a trip at a station");
    }
    // A blend that cannot finish before the end runs; the fixed trip refuses it.
    // (Four times the viscosity puts the predicted onset beyond the end.)
    const auto late=march_transition(plate_edge,4*nu,0.95,standard,AtLaminarSeparation::fail,0.02);
    check(late.onset.cause==TransitionCause::trip && late.onset.intermittency_at_end<1,"incomplete blend at the end");
    try { march_fixed_trip(plate_edge,4*nu,0.95,0.02); check(false,"fixed trip accepted an incomplete blend"); }
    catch (const std::invalid_argument&) {}
    // A trip past the end is dropped and reported.
    const auto beyond=march_transition(plate_edge,nu,2.,standard,AtLaminarSeparation::fail);
    check(beyond.onset.trip_beyond_branch && beyond.onset.cause==TransitionCause::amplification,"trip beyond the branch");

    // No onset on a short plate: laminar to the end, then an abrupt switch.
    const auto short_edge=edge(100,0.1,plate);
    for (auto model:{TurbulentModel::head,TurbulentModel::energy_shear_lag}) {
        const auto p=march_transition(short_edge,nu,std::nullopt,standard,AtLaminarSeparation::fail,0.01,model);
        check(p.onset.cause==TransitionCause::trailing_edge && p.onset.s==0.1,"trailing-edge cause");
        check(p.rows.size()==short_edge.size() && p.rows.back().turbulent && !p.rows[p.rows.size()-2].turbulent,"laminar to the end");
        const auto lam=march_thwaites(short_edge,nu);
        check(p.rows[50].momentum==lam.states[50].momentum,"laminar rows equal the Thwaites march");
        if (model==TurbulentModel::energy_shear_lag) check(p.rows.back().shear_coefficient.has_value(),"shear at the end");
    }

    // Sink flow accelerates so strongly that lambda tends to 0.45/4 = 0.1125, past the
    // displacement fit. The shape is held there, and reported, instead of failing (#35).
    const auto sink_edge=edge(2000,0.95,sink);
    for (auto model:{TurbulentModel::head,TurbulentModel::energy_shear_lag}) {
        const auto p=march_transition(sink_edge,1e-6,std::nullopt,standard,AtLaminarSeparation::fail,0,model);
        check(p.onset.cause==TransitionCause::trailing_edge && p.onset.shape_held_from.has_value(),"sink flow runs and reports");
        const auto lam=march_thwaites(sink_edge,1e-6);
        check(std::abs(lam.states.back().lambda-0.1125)<2e-3,"sink flow: lambda at the end");
        for (std::size_t k=0;k+1<p.rows.size();++k) {
            const bool held=lam.states[k].lambda>0.1;
            check(held==(p.onset.shape_held_from && p.rows[k].s>=*p.onset.shape_held_from),"held from the first state past the fit");
            check(held ? std::abs(p.rows[k].shape-2.2874)<1e-12 : p.rows[k].displacement==*lam.states[k].displacement,"shape in and past the fit");
        }
        // Pohlhausen's exact layer: delta* = 3 sqrt(2) (1 - sqrt(2/3)) sqrt(nu/U'), U' = U^2.
        const auto& row=p.rows[p.rows.size()-2];
        const double exact=3*std::sqrt(2.)*(1-std::sqrt(2/3.))*std::sqrt(1e-6)/row.speed;
        check(std::abs(row.displacement/exact-1)<0.02,"sink flow: displacement thickness against the exact layer");
    }
    check(!march_transition(short_edge,nu,std::nullopt,standard,AtLaminarSeparation::fail).onset.shape_held_from,"nothing held on a plate");
    // The same inside a blend of finite length, with the trip ahead of the held stretch and in it.
    for (auto model:{TurbulentModel::head,TurbulentModel::energy_shear_lag})
        for (const auto& [trip,length]:{std::pair{0.3,0.1},std::pair{0.9,0.005}}) {
            const auto lam=march_thwaites(sink_edge,1e-6);
            const auto first=std::find_if(lam.states.begin(),lam.states.end(),[](const LaminarState& q){return q.lambda>0.1;});
            const auto p=march_transition(sink_edge,1e-6,trip,standard,AtLaminarSeparation::fail,length,model);
            check(p.onset.cause==TransitionCause::trip && p.onset.shape_held_from.has_value(),"a blend past the fit runs and reports");
            check(std::abs(*p.onset.shape_held_from-first->s)<1e-9,"held from the first state past the fit, blend or not");
            // Early in the blend the mean shape is still nearly the held one.
            const auto row=std::find_if(p.rows.begin(),p.rows.end(),[&](const AttachedState& r){return r.s>std::max(trip,first->s);});
            check(row->intermittency<1 && row->shape<=2.2874+1e-4 && row->shape>1.2,"mean shape between the held and the turbulent one");
        }
    try { march_fixed_trip(sink_edge,1e-6,0.9); check(false,"the fixed trip still requires the fit"); }
    catch (const LayerFailure&) {}

    // Howarth's decelerating flow separates before N_crit at this viscosity.
    const auto how=edge(300,0.3,howarth);
    const double nu_h=1e-6;
    const auto env=march_envelope(how,nu_h,standard);
    check(env.laminar.separated && !env.s_critical,"Howarth separates first");
    try {
        march_transition(how,nu_h,std::nullopt,standard,AtLaminarSeparation::fail);
        check(false,"separation under fail did not throw");
    } catch (const LayerFailure& e) {
        check(e.s==env.laminar.states.back().s,"failure at the separation point");
        check(std::string(e.what()).find("laminar separation before predicted transition")==0,"failure message");
    }
    const auto fallback=march_transition(edge(300,0.3,eased),nu_h,std::nullopt,standard,AtLaminarSeparation::transition);
    check(fallback.onset.cause==TransitionCause::laminar_separation,"separation cause");
    check(fallback.onset.s==env.laminar.states.back().s,"onset at the separation point");
    const std::size_t at=env.laminar.states.size()-1;
    check(fallback.rows[at].momentum==env.laminar.states[at].momentum && fallback.rows[at].turbulent,"turbulent from the separation point");
    check(fallback.onset.n_at_separation && *fallback.onset.n_at_separation==env.n_end,"N at separation");

    // Separation found at a station, where the gradient jumps: start from the
    // attached state with the incoming gradient (lambda = 0 here, so H = 2.61).
    const std::vector<EdgeSample> jump{{0,1},{0.05,1},{0.1,1},{0.11,0.97},{0.4,0.97}};
    const auto jumped=march_transition(jump,1e-5,std::nullopt,standard,AtLaminarSeparation::transition);
    check(jumped.onset.cause==TransitionCause::laminar_separation && jumped.onset.s==0.1,"station separation");
    check(std::abs(jumped.rows[2].shape-2.61)<1e-12 && jumped.rows[2].turbulent,"start shape at a station separation");

    // A blend whose laminar part separates ends there (intermittency 1).
    const double nu_b=1e-5;
    const auto cut=march_transition(how,nu_b,0.1,standard,AtLaminarSeparation::fail,0.01);
    const auto separation=march_thwaites(how,nu_b).states.back().s;
    check(cut.onset.blend_cut && std::abs(*cut.onset.blend_cut-separation)<1e-12,"blend cut near separation");
    for (const auto& row:cut.rows)
        if (cut.onset.blend_cut && row.s>=*cut.onset.blend_cut) check(row.intermittency==1 && row.turbulent,"intermittency after the cut");
    try { march_fixed_trip(how,nu_b,0.1,0.01); check(false,"fixed trip survived the separating blend"); }
    catch (const LayerFailure&) {}
    // A separation after the blend has ended on its own, in the same interval, cuts nothing.
    const std::vector<EdgeSample> plateau{{0,1},{0.5,1},{1,1},{2,0.85}};
    const auto ended=march_transition(plateau,1e-5,0.9,EnvelopeSettings{.n_critical=100},AtLaminarSeparation::transition,0.03);
    check(ended.onset.cause==TransitionCause::trip && !ended.onset.blend_cut,"blend ended before separation");
    // A blend short enough to finish before separation is not cut.
    const auto uncut=march_transition(how,nu_b,0.1,standard,AtLaminarSeparation::fail,0.001);
    check(!uncut.onset.blend_cut,"short blend finishes");

    // With past_separation N alone decides: no separation, and a larger critical N moves transition back.
    const auto adverse=edge(400,0.3,howarth);
    check(march_transition(adverse,1e-6,std::nullopt,standard,AtLaminarSeparation::transition).onset.cause==TransitionCause::laminar_separation,"separates before N = 9");
    double before=0;
    for (double n:{5.,9.,12.}) {
        const auto p=march_envelope(adverse,1e-6,{.n_critical=n,.past_separation=true});
        check(!p.laminar.separated && p.s_critical && *p.s_critical>before,"transition moves back with the critical N");
        if (p.s_critical) before=*p.s_critical;
    }
    check(before>march_thwaites(adverse,1e-6).states.back().s,"transition behind separation");
    // A shape factor held in fast flow is reported on speeds of its own, too.
    const auto sink_plan=plan_onset(sink_edge,1e-6,std::nullopt,{.past_separation=true});
    const auto sunk=continue_onset(sink_edge,1e-6,sink_plan,AtLaminarSeparation::transition,0,TurbulentModel::energy_shear_lag,sink_edge);
    const auto as_before=march_transition(sink_edge,1e-6,std::nullopt,standard,AtLaminarSeparation::fail,0,TurbulentModel::energy_shear_lag);
    check(sunk.onset.shape_held_from && std::abs(*sunk.onset.shape_held_from-*as_before.onset.shape_held_from)<2e-3,"held shape reported past the fit");
    try {
        march_envelope(adverse,1e-6,{.shape=AmplificationShape::finite_difference,.past_separation=true});
        check(false,"finite_difference accepted past_separation");
    } catch (const std::invalid_argument&) {}

    if (failures) { std::cerr << failures << " transition checks failed\n"; return 1; }
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
