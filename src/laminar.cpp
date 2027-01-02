#include "aero/laminar.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace aero {
namespace {
constexpr double separation_lambda = thwaites_separation_lambda;

LaminarState state(double s,double u,double theta2_over_nu,double gradient,double nu) {
    const double theta=std::sqrt(nu*theta2_over_nu);
    const double lambda=theta2_over_nu*gradient;
    if(!std::isfinite(theta) || !std::isfinite(lambda)) throw std::domain_error("nonfinite BL state");
    std::optional<double> displacement;
    if(lambda>=-0.1 && lambda<=thwaites_fit_end_lambda) {
        displacement=laminar_shape(lambda)*theta;
    }
    return {s,u,theta,lambda,displacement};
}
// Exact integral of U^5 over a linear segment, scaled by the endpoint U^6.
double advance(double q,double u0,double u1,double ds) {
    const double ratio=u0/u1;
    double sum=1;
    for(int i=1;i<6;++i) sum=1+ratio*sum;
    return q*std::pow(ratio,6)+0.075*(ds/u1)*sum;
}
}

double laminar_shape(double lambda) {
    return lambda<0 ? 2.088+0.0731/(lambda+0.14) : 2.61-3.75*lambda+5.24*lambda*lambda;
}

LaminarState thwaites_sample(const LaminarState& from,EdgeSample end,double x,double nu) {
    const double span=end.s-from.s;
    if (!(span>0 && x>=0 && x<=span && nu>0 && from.speed>=0 && end.speed>0 && (from.speed>0 || x>0)))
        throw std::invalid_argument("invalid Thwaites segment");
    const double u=std::lerp(from.speed,end.speed,x/span);
    const double q=advance(from.momentum*from.momentum/nu,from.speed,u,x);
    return state(from.s+x,u,q,(end.speed-from.speed)/span,nu);
}

LaminarState thwaites_segment(const LaminarState& from,EdgeSample end,double x,double nu,bool hold_shape) {
    if (!(from.speed>0)) throw std::invalid_argument("invalid Thwaites segment");
    auto p=thwaites_sample(from,end,x,nu);
    if (p.lambda<=separation_lambda) throw std::domain_error("laminar separation during transition");
    if (!p.displacement && hold_shape && p.lambda>thwaites_fit_end_lambda) p.displacement=thwaites_fit_end_shape*p.momentum;
    if (!p.displacement) throw std::domain_error("Thwaites displacement fit out of range during transition");
    return p;
}

LaminarState thwaites_held(LaminarState p,std::span<const EdgeSample> edge,double nu) {
    const auto gradient=[&](std::size_t k){return (edge[k].speed-edge[k-1].speed)/(edge[k].s-edge[k-1].s);};  // of interval k
    const std::size_t k=std::lower_bound(edge.begin()+1,edge.end()-1,p.s,[](EdgeSample e,double s){return e.s<s;})-edge.begin();
    const double g=std::lerp(gradient(k>1 ? k-1 : k),gradient(k),(p.s-edge[k-1].s)/(edge[k].s-edge[k-1].s));
    p.lambda=std::clamp(p.momentum*p.momentum/nu*g,thwaites_separation_lambda,thwaites_fit_end_lambda);
    p.displacement=laminar_shape(p.lambda)*p.momentum;
    return p;
}

LaminarBranch march_thwaites(std::span<const EdgeSample> edge,double nu,bool past_separation) {
    if(!(nu>0 && std::isfinite(nu)) || edge.size()<2 || edge.front().s!=0)
        throw std::invalid_argument("BL requires positive viscosity and a branch starting at s=0");
    for(std::size_t i=0;i<edge.size();++i) {
        const auto [s,u]=edge[i];
        if(!std::isfinite(s) || !std::isfinite(u) || u<0 ||
           (i && (s<=edge[i-1].s || u==0)))
            throw std::invalid_argument("invalid downstream arc length or edge speed");
    }
    const double initial_gradient=(edge[1].speed-edge[0].speed)/edge[1].s;
    double q=edge.front().speed==0 ? 0.075/initial_gradient : 0;
    LaminarBranch branch;
    branch.states.push_back(state(0,edge[0].speed,q,initial_gradient,nu));
    for(std::size_t i=1;i<edge.size();++i) {
        const auto [s0,u0]=edge[i-1];
        const auto [s1,u1]=edge[i];
        const double ds=s1-s0, gradient=(u1-u0)/ds;
        if(!past_separation && q*gradient<=separation_lambda) {
            // The linear input gradient jumps at a data station.
            branch.states.back()=state(s0,u0,q,gradient,nu);
            branch.separated=true;
            break;
        }
        const double next=advance(q,u0,u1,ds);
        if(!past_separation && next*gradient<=separation_lambda) {
            double lo=0,hi=1;
            for(int iteration=0;iteration<50;++iteration) {
                const double t=(lo+hi)/2;
                const double local=advance(q,u0,std::lerp(u0,u1,t),t*ds);
                if(local*gradient<=separation_lambda) hi=t; else lo=t;
            }
            const double u=std::lerp(u0,u1,hi);
            branch.states.push_back(state(s0+hi*ds,u,advance(q,u0,u,hi*ds),gradient,nu));
            branch.separated=true;
            break;
        }
        q=next;
        branch.states.push_back(state(s1,u1,q,gradient,nu));
    }
    if(past_separation) for(auto& p:branch.states) p=thwaites_held(p,edge,nu);
    return branch;
}

std::optional<double> thwaites_cf(const LaminarState& p,double nu) {
    if (!p.displacement || p.s==0) return std::nullopt;
    // Substitute the derivative of the Thwaites integral into momentum balance.
    const double h=*p.displacement/p.momentum;
    return 2*nu*(0.225+(h-1)*p.lambda)/(p.speed*p.momentum);
}

AirfoilEdges airfoil_edges(std::span<const AirfoilStation> stations,int stride) {
    if(stride<1 || stations.size()<4 || static_cast<std::size_t>(stride)>stations.size()/4)
        throw std::invalid_argument("insufficient BL stations or invalid station stride");
    std::vector<double> boundaries{0};
    std::vector<EdgeSample> signed_edge;
    for(std::size_t i=0;i<stations.size();++i) {
        const auto& p=stations[i];
        const double length=2*std::hypot(p.position[0]-p.panel_start[0],p.position[1]-p.panel_start[1]);
        if(!(length>0 && std::isfinite(length)) || !std::isfinite(p.ut))
            throw std::invalid_argument("invalid airfoil panel or signed edge velocity");
        if(std::min(i,stations.size()-1-i)%stride==0)
            signed_edge.push_back({boundaries.back()+length/2,p.ut});
        boundaries.push_back(boundaries.back()+length);
    }
    // Both paths start at the front stagnation point. At positive incidence
    // the upper path traverses a short segment of the geometric lower side.
    auto right=std::find_if(signed_edge.begin(),signed_edge.end(),[](auto p){return p.speed>=0;});
    if(right==signed_edge.begin() || right==signed_edge.end() || signed_edge.back().speed<=0 ||
       std::any_of(right+1,signed_edge.end(),[](auto p){return p.speed<=0;}))
        throw std::domain_error("expected one interior negative-to-positive stagnation crossing");
    const auto left=right-1;
    const double stag=std::lerp(left->s,right->s,-left->speed/(right->speed-left->speed));
    const auto index=std::upper_bound(boundaries.begin(),boundaries.end(),stag)-boundaries.begin()-1;
    const double t=(stag-boundaries[index])/(boundaries[index+1]-boundaries[index]);
    Point location{};
    for(int d=0;d<2;++d)
        location[d]=stations[index].panel_start[d]+2*t*(stations[index].position[d]-stations[index].panel_start[d]);
    std::vector<EdgeSample> upper{{0,0}},lower{{0,0}};
    for(auto it=right;it!=signed_edge.begin();) {
        --it;
        upper.push_back({stag-it->s,-it->speed});
    }
    for(auto it=right;it!=signed_edge.end();++it)
        if(it->s>stag) lower.push_back({it->s-stag,it->speed});
    return {stag,boundaries.back(),location,std::move(upper),std::move(lower)};
}

AirfoilLayer airfoil_laminar(std::span<const AirfoilStation> stations,double nu,int stride) {
    const auto edge=airfoil_edges(stations,stride);
    return {edge.stagnation_arc,edge.stagnation,march_thwaites(edge.upper,nu),march_thwaites(edge.lower,nu)};
}
}
