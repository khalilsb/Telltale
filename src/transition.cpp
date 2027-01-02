#include "aero/transition.hpp"
#include "attached_march.hpp"
#include "falkner_skan_table.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

namespace aero {
namespace {
using detail::falkner_skan_rows;

// Linear interpolation of H in one lambda column of the generated table.
ShapeSample table_shape(double lambda, double detail::FalknerSkanRow::*column) {
    const auto& t=falkner_skan_rows;
    if (lambda<=t.front().*column) return {t.front().shape,lambda<t.front().*column ? -1 : 0};
    if (lambda>=t.back().*column) return {t.back().shape,lambda>t.back().*column ? 1 : 0};
    const auto k=std::upper_bound(t.begin(),t.end(),lambda,
        [&](double v,const detail::FalknerSkanRow& r){return v<r.*column;})-t.begin()-1;
    const auto& a=t[k];
    const auto& b=t[k+1];
    const double slope=(b.shape-a.shape)/(b.*column-a.*column);
    return {slope*(lambda-a.*column)+a.shape,0};
}

// 15-point Gauss–Kronrod rule with its embedded 7-point Gauss rule (QUADPACK qk15).
constexpr std::array<double,8> kronrod_x{0.991455371120812639206854697526329,0.949107912342758524526189684047851,
    0.864864423359769072789712788640926,0.741531185599394439863864773280788,0.586087235467691130294144845693013,
    0.405845151377397166906606412076961,0.207784955007898467600689403773245,0.};
constexpr std::array<double,8> kronrod_w{0.022935322010529224963732008058970,0.063092092629978553290700663189204,
    0.104790010322250183839876322541518,0.140653259715525918745189590510238,0.169004726639267902826583426598550,
    0.190350578064785409913256402421014,0.204432940075298892414161999234649,0.209482141084727828012999174891714};
constexpr std::array<double,4> gauss_w{0.129484966168869693270611432679082,0.279705391489276667901467771423780,
    0.381830050505118944950369775488975,0.417959183673469387755102040816327};

struct Pair { double total, clamped; };

// Amplification rate on one interval of the laminar march, sampled from the
// Thwaites state at its start with the interval's own (right-hand) gradient.
struct Interval {
    LaminarState from;
    EdgeSample end;
    double nu;
    AmplificationShape shape;
    double tolerance;

    Pair rate(double x) const {
        const auto p=thwaites_sample(from,end,x,nu);
        const double re=p.speed*p.momentum/nu;
        if (!(re>0)) return {0,0};
        const auto h=amplification_shape(p.lambda,shape);
        const double r=envelope_rate(h.shape,p.momentum,re);
        return {r,h.clamp ? r : 0.};
    }
};

Pair kronrod(const Interval& f,double a,double b,double tolerance,int depth) {
    const double c=(a+b)/2, h=(b-a)/2;
    Pair k{0,0},g{0,0};
    for (int i=0;i<8;++i) {
        const auto add=[&](Pair v){
            k.total+=kronrod_w[i]*v.total; k.clamped+=kronrod_w[i]*v.clamped;
            if (i%2==1) { g.total+=gauss_w[i/2]*v.total; g.clamped+=gauss_w[i/2]*v.clamped; }
        };
        if (i==7) add(f.rate(c));
        else { add(f.rate(c-h*kronrod_x[i])); add(f.rate(c+h*kronrod_x[i])); }
    }
    k.total*=h; k.clamped*=h; g.total*=h; g.clamped*=h;
    const double error=std::max(std::abs(k.total-g.total),std::abs(k.clamped-g.clamped));
    if (error<=tolerance || depth>=40) return k;
    const auto left=kronrod(f,a,c,tolerance/2,depth+1), right=kronrod(f,c,b,tolerance/2,depth+1);
    return {left.total+right.total,left.clamped+right.clamped};
}

Pair integrate(const Interval& f,double x) {
    if (!(x>0)) return {0,0};
    return kronrod(f,0,x,f.tolerance,0);
}

void check_edge(std::span<const EdgeSample> edge) {
    if (edge.size()<2 || edge.front().s!=0)
        throw std::invalid_argument("expected a branch starting at s = 0");
    for (std::size_t i=1;i<edge.size();++i)
        if (!(std::isfinite(edge[i].s) && edge[i].s>edge[i-1].s && std::isfinite(edge[i].speed) && edge[i].speed>0))
            throw std::invalid_argument("expected increasing stations and positive edge speeds");
}
}

ShapeSample amplification_shape(double lambda,AmplificationShape shape) {
    if (!std::isfinite(lambda)) throw std::domain_error("nonfinite pressure-gradient parameter");
    switch (shape) {
    case AmplificationShape::falkner_skan_wedge: return table_shape(lambda,&detail::FalknerSkanRow::lambda_thwaites);
    case AmplificationShape::falkner_skan_lambda: return table_shape(lambda,&detail::FalknerSkanRow::lambda_exact);
    case AmplificationShape::thwaites_fit: {
        // The march's own fit, defined on -0.1 <= lambda <= 0.1.
        const double l=std::clamp(lambda,-0.1,0.1);
        const double h=l<0 ? 2.088+0.0731/(l+0.14) : 2.61-3.75*l+5.24*l*l;
        return {h,lambda<-0.1 ? -1 : lambda>0.1 ? 1 : 0};
    }
    case AmplificationShape::finite_difference:
        throw std::invalid_argument("finite_difference takes H from its own layer, not from lambda");
    }
    throw std::invalid_argument("unknown amplification shape");
}

const char* amplification_shape_name(AmplificationShape shape) {
    switch (shape) {
    case AmplificationShape::falkner_skan_wedge: return "falkner_skan_wedge";
    case AmplificationShape::falkner_skan_lambda: return "falkner_skan_lambda";
    case AmplificationShape::thwaites_fit: return "thwaites_fit";
    case AmplificationShape::finite_difference: return "finite_difference";
    }
    return "unknown";
}

AmplificationShape amplification_shape_from(const std::string& name) {
    for (auto shape:{AmplificationShape::falkner_skan_wedge,AmplificationShape::falkner_skan_lambda,
                     AmplificationShape::thwaites_fit,AmplificationShape::finite_difference})
        if (name==amplification_shape_name(shape)) return shape;
    throw std::invalid_argument("amplification_shape must be falkner_skan_wedge, falkner_skan_lambda, thwaites_fit "
                                "or finite_difference");
}

double envelope_rate(double hk,double theta,double rt) {
    // XFOIL 6.99 xblsys.f, SUBROUTINE DAMPL (Drela, March 1991).
    if (!(hk>1 && theta>0 && std::isfinite(hk) && std::isfinite(theta)))
        throw std::domain_error("invalid shape factor or momentum thickness for amplification");
    if (!(rt>0)) return 0;
    constexpr double dgr=0.08;
    const double hmi=1/(hk-1);
    const double grcrit=2.492*std::pow(hmi,0.43)+0.7*(std::tanh(14*hmi-9.24)+1);
    const double gr=std::log10(rt);
    if (gr<grcrit-dgr) return 0;
    const double rnorm=(gr-(grcrit-dgr))/(2*dgr);
    const double rfac=rnorm>=1 ? 1. : 3*rnorm*rnorm-2*rnorm*rnorm*rnorm;
    const double arg=3.87*hmi-2.52;
    const double dadr=0.028*(hk-1)-0.0345*std::exp(-arg*arg);
    const double af=-0.05+2.7*hmi-5.5*hmi*hmi+3*hmi*hmi*hmi;
    return af*dadr/theta*rfac;
}

namespace {
bool uses_difference(const EnvelopeBranch& b) { return b.settings.shape==AmplificationShape::finite_difference; }

// The finite-difference states k-1 and k around s, with s_k-1 < s <= s_k; k = 0 at s = 0.
std::size_t difference_interval(const EnvelopeBranch& b,double s) {
    const auto& st=b.difference.states;
    if (!(s>=0 && s<=st.back().s)) throw std::invalid_argument("amplification requested outside the finite-difference layer");
    return std::lower_bound(st.begin(),st.end(),s,[](const DifferenceState& p,double v){return p.s<v;})-st.begin();
}
// dN/ds varies linearly between states, so N is the trapezoidal sum at states
// and a quadratic between them.
double difference_amplification(const EnvelopeBranch& b,double s) {
    const auto k=difference_interval(b,s);
    const auto& st=b.difference.states;
    if (st[k].s==s) return b.difference_n[k];
    const double t=s-st[k-1].s, d=st[k].s-st[k-1].s, ra=b.difference_rate[k-1], rb=b.difference_rate[k];
    return b.difference_n[k-1]+ra*t+(rb-ra)*t*t/(2*d);
}

void march_difference_envelope(EnvelopeBranch& b) {
    b.difference=march_difference(b.edge,b.nu);
    const auto& st=b.difference.states;
    for (std::size_t k=0;k<st.size();++k) {
        const auto& p=st[k];
        b.difference_rate.push_back(p.momentum>0 ? envelope_rate(p.shape,p.momentum,p.speed*p.momentum/b.nu) : 0.);
        b.difference_n.push_back(k ? b.difference_n.back()+(p.s-st[k-1].s)*(b.difference_rate[k-1]+b.difference_rate[k])/2 : 0.);
    }
    // Where the finite-difference layer separates first, the branch ends there.
    auto& laminar=b.laminar.states;
    const double end=st.back().s;
    if (b.difference.end!=DifferenceEnd::end && end<laminar.back().s) {
        // Thwaites' states lie on the edge stations up to its end.
        const auto keep=std::lower_bound(laminar.begin(),laminar.end(),end,
            [](const LaminarState& p,double v){return p.s<v;})-laminar.begin();
        if (laminar[keep].s==end) laminar.resize(keep+1);
        else {
            const auto from=laminar[keep-1];
            laminar.resize(keep);
            laminar.push_back(thwaites_sample(from,b.edge[keep],end-from.s,b.nu));
        }
        b.laminar.separated=true;
        b.difference_separated_first=true;
    }
    const double last=laminar.back().s;
    for (const auto& p:laminar) {
        b.n.push_back(difference_amplification(b,p.s));
        b.n_clamped.push_back(0);
    }
    const double target=b.settings.n_critical;
    for (std::size_t k=1;k<st.size() && st[k-1].s<last;++k) {
        if (b.difference_n[k]<target) continue;
        // N rises monotonically: bisect for the first crossing in this interval.
        double lo=st[k-1].s, hi=st[k].s;
        for (int iteration=0;iteration<60;++iteration) {
            const double mid=(lo+hi)/2;
            if (difference_amplification(b,mid)>=target) hi=mid; else lo=mid;
        }
        if (hi<=last) b.s_critical=hi;
        break;
    }
}

// Interval k of an envelope branch ends at laminar.states[k].s.
Interval interval(const EnvelopeBranch& b,std::size_t k) {
    return {b.laminar.states[k-1],b.edge[k],b.nu,b.settings.shape,b.settings.tolerance};
}
template<class F> double locate(const EnvelopeBranch& b,double s,F pick) {
    const auto& st=b.laminar.states;
    if (!(s>=0 && s<=st.back().s)) throw std::invalid_argument("amplification requested outside the laminar branch");
    const auto k=std::lower_bound(st.begin(),st.end(),s,[](const LaminarState& p,double v){return p.s<v;})-st.begin();
    if (st[k].s==s) return pick(b,k,Pair{0,0},true);
    return pick(b,k,integrate(interval(b,k),s-st[k-1].s),false);
}
}

double EnvelopeBranch::amplification(double s) const {
    if (uses_difference(*this)) {
        if (!(s>=0 && s<=laminar.states.back().s)) throw std::invalid_argument("amplification requested outside the laminar branch");
        return difference_amplification(*this,s);
    }
    return locate(*this,s,[](const EnvelopeBranch& b,std::size_t k,Pair p,bool exact){
        return exact ? b.n[k] : b.n[k-1]+p.total;});
}
double EnvelopeBranch::amplification_clamped(double s) const {
    if (uses_difference(*this)) {
        if (!(s>=0 && s<=laminar.states.back().s)) throw std::invalid_argument("amplification requested outside the laminar branch");
        return 0;
    }
    return locate(*this,s,[](const EnvelopeBranch& b,std::size_t k,Pair p,bool exact){
        return exact ? b.n_clamped[k] : b.n_clamped[k-1]+p.clamped;});
}

double EnvelopeBranch::rate_shape(double s) const {
    if (!(s>=0 && s<=laminar.states.back().s)) throw std::invalid_argument("shape requested outside the laminar branch");
    if (uses_difference(*this)) {
        const auto k=difference_interval(*this,s);
        const auto& st=difference.states;
        if (st[k].s==s) return st[k].shape;
        return std::lerp(st[k-1].shape,st[k].shape,(s-st[k-1].s)/(st[k].s-st[k-1].s));
    }
    const auto& st=laminar.states;
    const auto k=std::lower_bound(st.begin(),st.end(),s,[](const LaminarState& p,double v){return p.s<v;})-st.begin();
    const double lambda=st[k].s==s ? st[k].lambda : thwaites_sample(st[k-1],edge[k],s-st[k-1].s,nu).lambda;
    return amplification_shape(lambda,settings.shape).shape;
}

EnvelopeBranch march_envelope(std::span<const EdgeSample> edge,double nu,const EnvelopeSettings& settings) {
    if (!(settings.n_critical>0 && std::isfinite(settings.n_critical)))
        throw std::invalid_argument("critical amplification must be positive");
    if (settings.past_separation && settings.shape==AmplificationShape::finite_difference)
        throw std::invalid_argument("the finite-difference layer cannot run on past separation");
    EnvelopeBranch b;
    b.laminar=march_thwaites(edge,nu,settings.past_separation);
    b.edge.assign(edge.begin(),edge.end());
    b.nu=nu;
    b.settings=settings;
    if (uses_difference(b)) {
        march_difference_envelope(b);
        b.n_end=b.n.back();
        return b;
    }
    b.n.push_back(0);
    b.n_clamped.push_back(0);
    auto& st=b.laminar.states;
    for (std::size_t k=1;k<st.size();++k) {
        const auto f=interval(b,k);
        const double span=st[k].s-st[k-1].s;
        const auto p=integrate(f,span);
        b.n.push_back(b.n.back()+p.total);
        b.n_clamped.push_back(b.n_clamped.back()+p.clamped);
        if (!b.s_critical && b.n[k]>=settings.n_critical) {
            // N increases monotonically (the rate is never negative), so
            // bisect for the first crossing inside this interval.
            double lo=0,hi=span;
            for (int iteration=0;iteration<60;++iteration) {
                const double mid=(lo+hi)/2;
                if (b.n[k-1]+integrate(f,mid).total>=settings.n_critical) hi=mid; else lo=mid;
            }
            b.s_critical=hi==span ? st[k].s : st[k-1].s+hi;
            if (settings.past_separation) st.resize(k+1);
        }
    }
    b.n_end=b.n.back();
    return b;
}

const char* cause_name(TransitionCause cause) {
    switch (cause) {
    case TransitionCause::amplification: return "amplification";
    case TransitionCause::trip: return "trip";
    case TransitionCause::laminar_separation: return "laminar_separation";
    case TransitionCause::trailing_edge: return "trailing_edge";
    }
    return "unknown";
}

OnsetPlan plan_onset(std::span<const EdgeSample> edge,double nu,std::optional<double> trip,
                     const EnvelopeSettings& settings) {
    check_edge(edge);
    OnsetPlan plan{march_envelope(edge,nu,settings),{},{}};
    const auto& env=plan.envelope;
    auto& on=plan.onset;
    const double end=edge.back().s;
    on.predicted=env.s_critical;
    if (settings.shape==AmplificationShape::finite_difference && env.difference.end!=DifferenceEnd::end)
        on.difference_separation=env.difference.states.back().s;
    if (env.laminar.separated) {
        on.separation=env.laminar.states.back().s;
        on.n_at_separation=env.n_end;
    }
    if (trip) {
        if (!(*trip>0 && std::isfinite(*trip))) throw std::invalid_argument("trip must lie downstream of s = 0");
        if (*trip>=end) on.trip_beyond_branch=true;
        else on.trip=*trip;
    }
    std::optional<double> first=on.predicted;
    on.cause=TransitionCause::amplification;
    if (on.trip && (!first || *on.trip<=*first)) {
        first=on.trip;
        on.cause=TransitionCause::trip;
    }
    // The laminar states for the onset at s: the Thwaites march on the edge
    // prefix, with the speed interpolated at s.
    auto prefix=[&](double s) {
        const auto split=std::lower_bound(edge.begin(),edge.end(),s,[](EdgeSample p,double v){return p.s<v;});
        std::vector<EdgeSample> upstream(edge.begin(),split);
        if (split->s==s) upstream.push_back(*split);
        else {
            const auto a=upstream.back();
            upstream.push_back({s,std::lerp(a.speed,split->speed,(s-a.s)/(split->s-a.s))});
        }
        auto branch=march_thwaites(upstream,nu,settings.past_separation);
        // The last states need the gradient behind s, too.
        if (settings.past_separation) for (auto& p:branch.states) p=thwaites_held(p,edge,nu);
        return branch;
    };
    auto at_separation=[&]{
        on.cause=TransitionCause::laminar_separation;
        const auto& st=env.laminar.states;
        on.s=st.back().s;
        // When the march separates at a station because the gradient jumps
        // there, its last state carries the new gradient. Start from the
        // state with the incoming gradient instead, which is still attached.
        const auto station=std::find_if(edge.begin(),edge.end(),[&](EdgeSample p){return p.s==on.s;});
        if (station!=edge.end() && station!=edge.begin()) {
            auto upstream=march_thwaites(std::span(edge.begin(),station+1),nu);
            if (!upstream.separated) { plan.laminar=std::move(upstream.states); return; }
        }
        plan.laminar=st;
    };
    if (on.separation && (!first || *first>=*on.separation)) at_separation();
    else if (first && *first<end) {
        on.s=*first;
        auto upstream=prefix(on.s);
        if (upstream.separated) at_separation(); // within rounding of the separation point
        else plan.laminar=std::move(upstream.states);
    } else {
        on.cause=TransitionCause::trailing_edge;
        on.s=end;
        plan.laminar=env.laminar.states;
    }
    on.n_at_onset=env.amplification(std::min(on.s,env.laminar.states.back().s));
    on.n_clamped_at_onset=env.amplification_clamped(std::min(on.s,env.laminar.states.back().s));
    return plan;
}

PredictedBranch continue_onset(std::span<const EdgeSample> edge,double nu,const OnsetPlan& plan,
                               AtLaminarSeparation at_separation,double length,TurbulentModel model,
                               std::span<const EdgeSample> laminar_edge) {
    if (!laminar_edge.empty() && laminar_edge.size()!=edge.size()) throw std::invalid_argument("the laminar speeds need the same stations");
    if (!(length>=0 && std::isfinite(length))) throw std::invalid_argument("transition length must be nonnegative");
    const auto& on=plan.onset;
    PredictedBranch out{{},{},{},on};
    if (on.cause==TransitionCause::laminar_separation && at_separation==AtLaminarSeparation::fail) {
        char text[160];
        std::snprintf(text,sizeof text,"laminar separation before predicted transition (N = %.2f, N_crit = %g)",
                      on.n_at_separation.value_or(on.n_at_onset),plan.envelope.settings.n_critical);
        throw LayerFailure(text,{},on.s);
    }
    // A blend needs a laminar continuation, which neither separation nor the
    // last station has: both switch abruptly. With speeds of its own the laminar part runs on past separation.
    const bool own=!laminar_edge.empty();
    const bool abrupt=on.cause==TransitionCause::laminar_separation || on.cause==TransitionCause::trailing_edge;
    detail::TripBranch branch;
    try {
        branch=detail::continue_after_trip(edge,nu,plan.laminar,abrupt ? 0. : length,model,
                                           {.cut_blend_at_laminar_separation=!own,.hold_shape_above_fit=true,
                                            .laminar_edge=laminar_edge,.hold_past_separation=own,.keep_energy=own});
    } catch (const LayerFailure&) {
        throw;
    } catch (const std::domain_error& e) {
        throw LayerFailure(std::string(e.what())+" at the transition onset",{},on.s);
    }
    out.rows=std::move(branch.rows);
    out.onset.blend_cut=branch.blend_cut;
    out.onset.shape_held_from=branch.shape_held_from;
    out.onset.intermittency_at_end=out.rows.back().intermittency;
    const double last=plan.envelope.laminar.states.back().s;
    const auto shape=plan.envelope.settings.shape;
    for (std::size_t i=0;i<out.rows.size();++i) {
        const auto& row=out.rows[i];
        const bool before=row.s<=on.s && row.s<=last;
        out.amplification.push_back(before ? std::optional(plan.envelope.amplification(row.s)) : std::nullopt);
        // The first rows are the laminar states, in order.
        out.rate_shape.push_back(before && i<plan.laminar.size()
            ? std::optional(shape==AmplificationShape::finite_difference ? plan.envelope.rate_shape(row.s)
                                                                         : amplification_shape(plan.laminar[i].lambda,shape).shape)
            : std::nullopt);
    }
    return out;
}

PredictedBranch march_transition(std::span<const EdgeSample> edge,double nu,std::optional<double> trip,
                                 const EnvelopeSettings& settings,AtLaminarSeparation at_separation,
                                 double length,TurbulentModel model) {
    return continue_onset(edge,nu,plan_onset(edge,nu,trip,settings),at_separation,length,model);
}

AirfoilTransitionPlan plan_airfoil_transition(std::span<const AirfoilStation> stations,double nu,int stride,
                                              std::optional<TripArcs> trip,const EnvelopeSettings& settings) {
    auto edges=airfoil_trip_edges(stations,stride);
    auto side=[&](const std::vector<EdgeSample>& branch,std::optional<double> s) {
        return plan_onset(branch,nu,s,settings);
    };
    auto upper=side(edges.upper,trip ? std::optional(trip->upper) : std::nullopt);
    auto lower=side(edges.lower,trip ? std::optional(trip->lower) : std::nullopt);
    return {std::move(edges),std::move(upper),std::move(lower)};
}

AirfoilTransition continue_airfoil_transition(const AirfoilTransitionPlan& plan,double nu,
                                              AtLaminarSeparation at_separation,double length,TurbulentModel model) {
    auto march=[&](const std::vector<EdgeSample>& branch,const OnsetPlan& onset,const char* side) {
        try {
            return continue_onset(branch,nu,onset,at_separation,length,model);
        } catch (const LayerFailure& e) {
            throw LayerFailure(e.what(),side,e.s);
        }
    };
    auto upper=march(plan.edges.upper,plan.upper,"upper");
    auto lower=march(plan.edges.lower,plan.lower,"lower");
    return {plan.edges.stagnation_arc,plan.edges.stagnation,std::move(upper),std::move(lower)};
}
}
