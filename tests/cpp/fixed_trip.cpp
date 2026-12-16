#include "aero/fixed_trip.hpp"
#include <array>
#include <bit>
#include <cstdint>
#include <cmath>
#include <numbers>
#include <vector>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <string>

namespace {
void check(bool ok,std::source_location where=std::source_location::current()) {
    if (!ok) throw std::runtime_error("fixed-trip interface check failed at line "+std::to_string(where.line()));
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

    // Trips placed at x/c on an ellipse, contour from the trailing edge over the
    // upper side. Edge speed changes sign at a chosen stagnation arc.
    constexpr int panels=400;
    std::vector<aero::Point> corner;
    for (int k=0;k<=panels;++k) {
        const double a=2*std::numbers::pi*k/panels;
        corner.push_back({0.5*(1+std::cos(a)),0.06*std::sin(a)});
    }
    double perimeter=0;
    for (int k=0;k<panels;++k)
        perimeter+=std::hypot(corner[k+1][0]-corner[k][0],corner[k+1][1]-corner[k][1]);
    auto stations=[&](double stag) {
        std::vector<aero::AirfoilStation> out;
        double arc=0;
        for (int k=0;k<panels;++k) {
            const auto a=corner[k],b=corner[k+1];
            const double length=std::hypot(b[0]-a[0],b[1]-a[1]);
            out.push_back({{(a[0]+b[0])/2,(a[1]+b[1])/2},0.,(arc+length/2-stag)/perimeter,0.,0.,a});
            arc+=length;
        }
        return out;
    };
    const auto even=aero::trip_arcs_at_x(stations(perimeter/2+1e-9),1,0.05);
    check(std::abs(even.upper-even.lower)<1e-6 && even.upper>0.05 && even.upper<0.1);
    // Moving stagnation onto the lower side lengthens the upper path by the same amount.
    const auto moved=aero::trip_arcs_at_x(stations(perimeter/2+0.01),1,0.05);
    check(std::abs(moved.upper-even.upper-0.01)<1e-6 && std::abs(even.lower-moved.lower-0.01)<1e-6);
    rejects<std::invalid_argument>([&]{aero::trip_arcs_at_x(stations(perimeter/2),1,1.);});
    // arc_to_x_over_c inverts trip_arcs_at_x on both sides, away from the nose
    // where x is not monotone along a side.
    for (double stag:{perimeter/2+1e-9,perimeter/2+0.01})
        for (double x=0.05;x<0.91;x+=0.05) {
            const auto arcs=aero::trip_arcs_at_x(stations(stag),1,x);
            check(std::abs(aero::arc_to_x_over_c(stations(stag),1,true,arcs.upper)-x)<1e-12);
            check(std::abs(aero::arc_to_x_over_c(stations(stag),1,false,arcs.lower)-x)<1e-12);
        }
    // The lower-side trailing edge, s = perimeter - stagnation, maps to x/c = 1 for any
    // stagnation point, even when stagnation + s rounds past the perimeter; s clearly
    // past the end is still rejected. In round-to-nearest that overshoot needs a
    // perimeter with an odd last bit, so the ellipse is scaled until it has one.
    auto scaled=[&](double scale,double stag) {
        auto at=stations(stag/scale);
        for (auto& p:at) {
            p.position={scale*p.position[0],scale*p.position[1]};
            p.panel_start={scale*p.panel_start[0],scale*p.panel_start[1]};
        }
        return at;
    };
    double scale=0.83;
    while (!(std::bit_cast<std::uint64_t>(aero::airfoil_edges(scaled(scale,scale*perimeter/3),1).perimeter)&1))
        scale+=1e-3;
    int overshoots=0;
    for (int k=10;k<3990;++k) {
        const auto at=scaled(scale,scale*perimeter*(k+0.37)/4000);
        const auto edge=aero::airfoil_edges(at,1);
        const double end=edge.perimeter-edge.stagnation_arc;
        if (edge.stagnation_arc+end>edge.perimeter) ++overshoots;
        check(std::abs(aero::arc_to_x_over_c(at,1,false,end)-1)<1e-12);
        check(std::abs(aero::arc_to_x_over_c(at,1,true,edge.stagnation_arc)-1)<1e-12);
        rejects<std::domain_error>([&]{aero::arc_to_x_over_c(at,1,false,end*(1+1e-9)+1e-9);});
    }
    check(overshoots>0);  // the rounding case is exercised

    // The trailing-edge sample continues the last two samples in a straight line.
    // On a speed that falls steeply within 0.01 of the edge, as at a sharp
    // trailing edge, only the last two kept samples give the stored speed, at
    // every stride.
    auto curved=stations(perimeter/2+1e-9);
    {
        double s=0;
        for (auto& p:curved) {
            const double length=2*std::hypot(p.position[0]-p.panel_start[0],p.position[1]-p.panel_start[1]);
            const double d=(s+length/2-perimeter/2)/perimeter;
            p.ut=std::copysign(1-0.2*std::exp(-(0.5-std::abs(d))*perimeter/0.01),d);
            s+=length;
        }
    }
    for (int stride:{1,2,3}) {
        const auto edge=aero::airfoil_trip_edges(curved,stride);
        for (const auto* branch:{&edge.upper,&edge.lower}) {
            const auto n=branch->size();
            const auto& end=(*branch)[n-1];
            auto line=[&](std::size_t i,std::size_t j) {
                const auto& a=(*branch)[i];
                const auto& b=(*branch)[j];
                return b.speed+(b.speed-a.speed)*(end.s-b.s)/(b.s-a.s);
            };
            check(std::abs(end.speed-line(n-3,n-2))<1e-13);
            check(std::abs(end.speed-line(n-4,n-3))>1e-6 && std::abs(end.speed-line(n-4,n-2))>1e-6);
            check(std::abs(end.speed-(*branch)[n-2].speed)>1e-6);
        }
        // The kept samples next to the edge are the midpoints of panels 0 and `stride`.
        auto length=[&](int k) {
            const auto& p=curved[k];
            return 2*std::hypot(p.position[0]-p.panel_start[0],p.position[1]-p.panel_start[1]);
        };
        double ahead=length(0)/2;
        for (int k=1;k<stride;++k) ahead+=length(k);
        ahead+=length(stride)/2;
        const auto& a=edge.upper[edge.upper.size()-3];
        const auto& b=edge.upper[edge.upper.size()-2];
        check(std::abs(edge.upper.back().s-b.s-length(0)/2)<1e-12 && std::abs(b.s-a.s-ahead)<1e-12);
    }
    // Speeds that fall linearly along the contour keep falling to the edge.
    auto falling=stations(perimeter/2+1e-9);
    double along=0;
    for (auto& p:falling) {
        const double length=2*std::hypot(p.position[0]-p.panel_start[0],p.position[1]-p.panel_start[1]);
        p.ut=std::copysign(1.5-std::abs(along+length/2-perimeter/2)/perimeter,along+length/2-perimeter/2);
        along+=length;
    }
    const auto ends=aero::airfoil_trip_edges(falling,1);
    for (const auto* branch:{&ends.upper,&ends.lower}) {
        const auto& a=(*branch)[branch->size()-3];
        const auto& b=(*branch)[branch->size()-2];
        const auto& end=branch->back();
        check(end.speed<b.speed && std::abs(end.speed-(b.speed+(b.speed-a.speed)*(end.s-b.s)/(b.s-a.s)))<1e-12);
    }
    check(std::abs(ends.upper.back().speed-1)<1e-9 && std::abs(ends.lower.back().speed-1)<1e-9);
    check(ends.upper.back().s==ends.stagnation_arc);
    // A fall too steep to continue to the edge holds the last speed.
    auto steep=falling;
    steep.front().ut=-1e-3;
    steep.back().ut=1e-3;
    const auto held=aero::airfoil_trip_edges(steep,1);
    check(held.upper.back().speed==1e-3 && held.lower.back().speed==1e-3);
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
