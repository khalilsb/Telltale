#include "aero/fixed_trip.hpp"
#include "attached_march.hpp"
#include "turbulent.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace aero {
namespace {
// Head entrainment closure, Cebeci-Bradshaw fits, Ludwieg-Tillmann friction.
// https://elth.ucv.ro/fisiere/anale/2011/14.pdf equations 51-53.
double entrainment_shape(double h) {
    return 3.3 + (h <= 1.6 ? 0.8234*std::pow(h-1.1,-1.287)
                            : 1.5501*std::pow(h-0.6778,-3.064));
}

double shape(double h1) {
    if (!(std::isfinite(h1) && h1 > 3.3))
        throw std::domain_error("Head entrainment shape outside attached model");
    // The two fitted branches leave a small gap in H1 at H=1.6.
    if (h1 >= entrainment_shape(1.6))
        return 1.1 + std::pow(0.8234/(h1-3.3),1./1.287);
    return std::max(1.6,0.6778 + std::pow(1.5501/(h1-3.3),1./3.064));
}

struct State {
    double theta, auxiliary, log_shear{}; // auxiliary = U theta H1 (Head) or H* (energy)
    State add(double step, State rate) const {
        return {theta+step*rate.theta, auxiliary+step*rate.auxiliary,log_shear+step*rate.log_shear};
    }
};

struct Closure { double h1, h, cf; };
Closure closure(State y, double u, double nu) {
    const double re = u*y.theta/nu;
    if (!(re>0 && std::isfinite(re))) throw std::domain_error("invalid momentum Reynolds number");
    const double h1 = y.auxiliary/(u*y.theta);
    const double h = shape(h1);
    const double cf = 0.246*std::pow(10.,-0.678*h)*std::pow(re,-0.268);
    if (!(cf>0 && std::isfinite(cf))) throw std::domain_error("invalid turbulent friction");
    return {h1,h,cf};
}

struct Transition {
    double trip, length;
    LaminarState laminar;
    bool transport,hold_shape,past_separation;
    std::span<const EdgeSample> laminar_edge;
    double cut = std::numeric_limits<double>::infinity();

    double gamma(double s) const {
        // Dhawan-Narasimha. Truncate the laminar weight below 3.7e-7.
        if (s>=cut || s>=trip+6*length || length==0) return 1.;
        const double t=(s-trip)/length;
        return -std::expm1(-0.412*t*t);
    }

    // The laminar part at x behind the last station, on the way to l.
    LaminarState laminar_at(EdgeSample l,double x,double nu) const {
        return past_separation ? thwaites_held(thwaites_sample(laminar,l,x,nu),laminar_edge,nu) : thwaites_segment(laminar,l,x,nu,hold_shape);
    }
    Closure blend(Closure c,const LaminarState& p,double g,double nu) const {
        // One momentum equation, with Head's auxiliary entrainment flow
        // based on the mean theta. Only the closures are interpolated.
        c.h=std::lerp(*p.displacement/p.momentum,c.h,g);
        const double cf=thwaites_cf(p,nu).value();
        c.cf=std::lerp(past_separation ? std::max(cf,0.) : cf,c.cf,g);
        return c;
    }
};

// stop is a local position where a substep must end (the blend cut). l: the end of the interval for the laminar part of the blend.
State advance(State y, EdgeSample a, EdgeSample b, EdgeSample l, double nu,const Transition& tr,
              double stop=std::numeric_limits<double>::infinity()) {
    const double span = b.s-a.s, gradient = (b.speed-a.speed)/span;
    auto rate = [&](State z, double x) {
        const double u = std::lerp(a.speed,b.speed,x/span);
        const double g=tr.gamma(a.s+x);
        if (tr.transport) {
            const detail::TurbulentWall wall(z.theta,u*z.theta/nu,z.auxiliary);
            const double ct=std::exp(z.log_shear);
            // During transition the turbulent component evolves at the mean
            // theta. Weight only H and Cf in the common momentum balance.
            Closure mean{0,wall.h,wall.cf};
            if (g<1) mean=tr.blend(mean,tr.laminar_at(l,std::min(x,span),nu),g,nu);
            return State{mean.cf/2-(2+mean.h)*z.theta*gradient/u,
                         wall.hs*((wall.h-1)*gradient/u+(wall.dissipation(ct)-wall.cf/2)/z.theta),
                         wall.shear.log_rate(ct,gradient/u)};
        }
        auto c = closure(z,u,nu);
        if (g<1) c=tr.blend(c,tr.laminar_at(l,std::min(x,span),nu),g,nu);
        const auto [h1,h,cf] = c;
        return State{cf/2-(2+h)*z.theta*gradient/u, u*0.0306*std::pow(h1-3.,-0.6169)};
    };
    // Resolve the fast entrainment transient downstream of the trip even
    // when the supplied velocity stations are widely spaced.
    double x = 0;
    for (int count=0; x<span; ++count) {
        double ds = std::min(span-x, y.theta);
        if (tr.gamma(a.s+x)<1) ds=std::min(ds,tr.length/16);
        if (tr.transport) {
            ds=std::min(ds,.25*y.theta);
            if (gradient!=0) ds=std::min(ds,.002*std::min(a.speed,b.speed)/std::abs(gradient));
        }
        if (x<stop && x+ds>stop) ds=stop-x;
        if (count>=1000000 || !(x+ds>x)) throw std::domain_error("surface integration stalled");
        const auto k1 = rate(y,x);
        const auto k2 = rate(y.add(ds/2,k1),x+ds/2);
        const auto k3 = rate(y.add(ds/2,k2),x+ds/2);
        const auto k4 = rate(y.add(ds,k3),x+ds);
        y = y.add(ds/6,k1).add(ds/3,k2).add(ds/3,k3).add(ds/6,k4);
        x += ds;
    }
    return y;
}
}

namespace detail {
TripBranch continue_after_trip(std::span<const EdgeSample> edge,double nu,
                               const std::vector<LaminarState>& laminar,double length,
                               TurbulentModel model,TripOptions options) {
    const double trip=laminar.back().s;
    std::vector<AttachedState> result;
    std::optional<double> held_from;
    for (auto p:laminar) {
        // thwaites_held has set lambda to the end of the fit, and the displacement, where it is past it.
        if (options.hold_shape_above_fit && p.lambda>=thwaites_fit_end_lambda) {
            if (!p.displacement) p.displacement=thwaites_fit_end_shape*p.momentum;
            if (!held_from) held_from=p.s;
        }
        if (!p.displacement) throw LayerFailure("Thwaites displacement fit out of range",{},p.s);
        const double h = p.momentum>0 ? *p.displacement/p.momentum : 2.61;
        result.push_back({p.s,p.speed,p.momentum,*p.displacement,h,thwaites_cf(p,nu),false,0.});
    }
    auto& start = result.back();
    Transition tr{trip,length,laminar.back(),model==TurbulentModel::energy_shear_lag,
                  options.hold_shape_above_fit,options.hold_past_separation,
                  options.laminar_edge.empty() ? edge : options.laminar_edge};
    State y{start.momentum,0};
    if (tr.transport) {
        const double re=start.speed*y.theta/nu;
        y.auxiliary=options.keep_energy ? detail::laminar_energy(start.shape) : detail::EnergyFit(re).energy(start.shape);
        const detail::TurbulentWall wall(y.theta,re,y.auxiliary);
        start.energy_shape=wall.hs;
        start.shear_coefficient=options.keep_energy
            ? detail::TurbulentWall::trip_shear(start.shape,detail::ShearLag(start.shape,wall.hs,y.theta,re,wall.cf,true).eq)
            : wall.trip_shear();
        y.log_shear=std::log(*start.shear_coefficient);
        if (length==0) start.cf=wall.cf;
    } else {
        y.auxiliary=start.speed*y.theta*entrainment_shape(start.shape);
        if (length==0) start.cf=closure(y,start.speed,nu).cf;
    }
    if (length==0) {
        start.turbulent = true;
        start.intermittency = 1;
    }
    const auto split = std::lower_bound(edge.begin(),edge.end(),trip,
        [](EdgeSample p,double s){return p.s<s;});
    EdgeSample last{trip,laminar.back().speed};
    std::optional<double> blend_cut;
    for (auto it=split; it!=edge.end(); ++it) {
        if (it->s==trip) continue;
        const EdgeSample l=options.laminar_edge.empty() ? *it : options.laminar_edge[it-edge.begin()];
        try {
            double stop=std::numeric_limits<double>::infinity();
            if (options.cut_blend_at_laminar_separation && tr.gamma(last.s)<1 &&
                thwaites_sample(tr.laminar,l,it->s-last.s,nu).lambda<=thwaites_separation_lambda) {
                // The laminar part of the blend separates inside this interval.
                // lambda falls monotonically here because the gradient is adverse.
                double lo=0,hi=it->s-last.s;
                for (int iteration=0;iteration<60;++iteration) {
                    const double mid=(lo+hi)/2;
                    if (thwaites_sample(tr.laminar,l,mid,nu).lambda<=thwaites_separation_lambda) hi=mid; else lo=mid;
                }
                // A separation after the blend has ended on its own cuts nothing.
                if (last.s+lo<tr.trip+6*tr.length) {
                    stop=lo;
                    tr.cut=last.s+lo;
                    blend_cut=tr.cut;
                }
            }
            y = advance(y,last,*it,l,nu,tr,stop);
            Closure c{};
            if (tr.transport) {
                const detail::TurbulentWall wall(y.theta,it->speed*y.theta/nu,y.auxiliary);
                c={0,wall.h,wall.cf};
            } else c=closure(y,it->speed,nu);
            const double g=tr.gamma(it->s);
            if (g<1) {
                tr.laminar=tr.laminar_at(l,it->s-last.s,nu);
                if (tr.laminar.lambda>=thwaites_fit_end_lambda && !held_from) held_from=it->s;
                tr.laminar.s=it->s;
                c=tr.blend(c,tr.laminar,g,nu);
            }
            result.push_back({it->s,it->speed,y.theta,c.h*y.theta,c.h,c.cf,g==1,g});
            if (tr.transport) {
                const double ct=std::exp(y.log_shear);
                if (!(ct>0 && std::isfinite(ct))) throw std::domain_error("invalid surface shear");
                result.back().energy_shape=y.auxiliary;
                result.back().shear_coefficient=ct;
            }
        } catch (const std::domain_error& e) {
            throw LayerFailure(e.what(),{},it->s);
        }
        last = *it;
    }
    return {std::move(result),blend_cut,held_from};
}
}

std::vector<AttachedState> march_fixed_trip(std::span<const EdgeSample> edge,
                                           double nu, double trip,double length,TurbulentModel model) {
    if (edge.size()<2 || edge.front().s!=0 || !(trip>0 && trip<edge.back().s))
        throw std::invalid_argument("trip must lie inside a branch starting at zero");
    if (!(length>=0 && std::isfinite(length) && trip+6*length<=edge.back().s))
        throw std::invalid_argument("transition requires a nonnegative length and six lengths after trip");
    for (std::size_t i=1; i<edge.size(); ++i)
        if (!(std::isfinite(edge[i].s) && edge[i].s>edge[i-1].s &&
              std::isfinite(edge[i].speed) && edge[i].speed>0))
            throw std::invalid_argument("expected increasing stations and positive edge speeds");
    const auto split = std::lower_bound(edge.begin(),edge.end(),trip,
        [](EdgeSample p,double s){return p.s<s;});
    std::vector<EdgeSample> upstream(edge.begin(),split);
    const auto a = upstream.back();
    upstream.push_back({trip,std::lerp(a.speed,split->speed,(trip-a.s)/(split->s-a.s))});
    const auto laminar = march_thwaites(upstream,nu);
    if (laminar.separated)
        throw LayerFailure("laminar separation before or at trip",{},laminar.states.back().s);
    return detail::continue_after_trip(edge,nu,laminar.states,length,model).rows;
}

FixedTripLayer airfoil_fixed_trip(std::span<const AirfoilStation> stations,double nu,
                                 int stride,double trip,double length,TurbulentModel model) {
    return airfoil_fixed_trip(stations,nu,stride,TripArcs{trip,trip},length,model);
}

TripArcs trip_arcs_at_x(std::span<const AirfoilStation> stations,int stride,double fraction) {
    if (!(fraction>0 && fraction<1)) throw std::invalid_argument("trip x fraction must lie in (0,1)");
    const auto edge=airfoil_edges(stations,stride);
    // Panel corners in contour order, with their arc lengths.
    std::vector<double> arc{0},x;
    for (const auto& p:stations) {
        x.push_back(p.panel_start[0]);
        arc.push_back(arc.back()+2*std::hypot(p.position[0]-p.panel_start[0],p.position[1]-p.panel_start[1]));
    }
    x.push_back(x.front());
    const auto [lo,hi]=std::minmax_element(x.begin(),x.end());
    const double target=*lo+fraction*(*hi-*lo);
    const double stag=edge.stagnation_arc;
    const auto first=std::upper_bound(arc.begin(),arc.end(),stag)-arc.begin(); // corner after stagnation
    if (first<1 || first>=static_cast<std::ptrdiff_t>(arc.size()))
        throw std::domain_error("stagnation outside the contour");
    const double x_stag=std::lerp(x[first-1],x[first],(stag-arc[first-1])/(arc[first]-arc[first-1]));
    if (!(x_stag<target)) throw std::domain_error("trip x position lies ahead of stagnation");
    // Stagnation lies close to the nose. Walk away from it along each side to
    // the first corner at or past the target, and interpolate within that panel.
    auto crossing=[&](std::ptrdiff_t k,std::ptrdiff_t step) {
        double from_arc=stag,from_x=x_stag;
        for (; k>=0 && k<static_cast<std::ptrdiff_t>(arc.size()); k+=step) {
            if (x[k]>=target)
                return std::abs(std::lerp(from_arc,arc[k],(target-from_x)/(x[k]-from_x))-stag);
            from_arc=arc[k];
            from_x=x[k];
        }
        throw std::domain_error("trip x position not found on one side");
    };
    return {crossing(first-1,-1),crossing(first,1)};
}

AirfoilEdges airfoil_trip_edges(std::span<const AirfoilStation> stations,int stride) {
    auto edge=airfoil_edges(stations,stride);
    // Both branches keep the midpoint next to the trailing edge at every stride.
    // Continue the speed of the last two samples in a straight line to the edge.
    // Holding it instead leaves the last panel with too little displacement
    // growth, and coupled runs then blow through it in a zigzag (issue #49).
    // Where the line would reach zero first, which takes very coarse panels,
    // the speed is held.
    auto close=[](std::vector<EdgeSample>& branch,double end) {
        const auto& last=branch.back();
        double speed=last.speed;
        if (branch.size()>=2) {
            const auto& before=branch[branch.size()-2];
            const double line=last.speed+(last.speed-before.speed)*(end-last.s)/(last.s-before.s);
            if (line>0) speed=line;
        }
        branch.push_back({end,speed});
    };
    close(edge.upper,edge.stagnation_arc);
    close(edge.lower,edge.perimeter-edge.stagnation_arc);
    return edge;
}

double arc_to_x_over_c(std::span<const AirfoilStation> stations,int stride,bool upper,double s) {
    const auto edge=airfoil_edges(stations,stride);
    std::vector<double> arc{0},x;
    for (const auto& p:stations) {
        x.push_back(p.panel_start[0]);
        arc.push_back(arc.back()+2*std::hypot(p.position[0]-p.panel_start[0],p.position[1]-p.panel_start[1]));
    }
    x.push_back(x.front());
    const auto [lo,hi]=std::minmax_element(x.begin(),x.end());
    double target=edge.stagnation_arc+(upper ? -s : s);
    // stagnation_arc+(perimeter-stagnation_arc) can round one ulp past the end.
    const double slack=1e-12*arc.back();
    if (!(s>=0 && target>=-slack && target<=arc.back()+slack)) throw std::domain_error("arc length outside the contour");
    target=std::clamp(target,0.,arc.back());
    auto k=std::upper_bound(arc.begin(),arc.end(),target)-arc.begin();
    if (k>=static_cast<std::ptrdiff_t>(arc.size())) k=arc.size()-1;
    const double at=std::lerp(x[k-1],x[k],(target-arc[k-1])/(arc[k]-arc[k-1]));
    return (at-*lo)/(*hi-*lo);
}

FixedTripLayer airfoil_fixed_trip(std::span<const AirfoilStation> stations,double nu,
                                 int stride,TripArcs trip,double length,TurbulentModel model) {
    const auto edge=airfoil_trip_edges(stations,stride);
    auto march=[&](const std::vector<EdgeSample>& branch,const char* side) {
        try {
            return march_fixed_trip(branch,nu,side[0]=='u'?trip.upper:trip.lower,length,model);
        } catch (const LayerFailure& e) {
            throw LayerFailure(e.what(),side,e.s);
        }
    };
    auto upper=march(edge.upper,"upper");
    return {edge.stagnation_arc,edge.stagnation,std::move(upper),march(edge.lower,"lower"),trip};
}
}
