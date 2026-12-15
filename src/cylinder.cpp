#include "aero/cylinder.hpp"
#include "cut_graph.hpp"
#include "aero/transpiration.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace aero {
namespace {
constexpr double tau = 2*std::numbers::pi;
// Open length of a line segment at fixed offset from the centre of a disk.
double aperture(double offset, double lo, double hi, double radius) {
    if (std::abs(offset)>=radius) return hi-lo;
    double cut = std::sqrt(radius*radius-offset*offset);
    if (lo < -cut && cut < hi)
        throw std::invalid_argument("two fluid intervals on one face: refine or shift the grid");
    return std::max(0., hi-lo-std::max(0.,std::min(hi,cut)-std::max(lo,-cut)));
}
using detail::Row;
struct Arc { double a,b; };

// Local harmonic quadratic fit at the arc midpoint with prescribed normal
// derivative. Samples have visible fluid-side centres. Coordinates scale by h.
double surface_slope(const Cylinder& c,const std::vector<double>& phi,
                     double angle,double dx,double dy,double normal_speed) {
    const double nx=std::cos(angle), ny=std::sin(angle), h=std::max(dx,dy);
    const double x=c.center[0]+c.radius*nx, y=c.center[1]+c.radius*ny;
    double m[4][5]{};
    int ix=int((x-c.lower[0])/dx), iy=int((y-c.lower[1])/dy);
    int rx=int(std::ceil(3.5*h/dx)), ry=int(std::ceil(3.5*h/dy));
    for(int j=std::max(0,iy-ry); j<=std::min(c.ny-1,iy+ry); ++j)
        for(int i=std::max(0,ix-rx); i<=std::min(c.nx-1,ix+rx); ++i) {
            double xx=(c.lower[0]+(i+0.5)*dx-x)/h, yy=(c.lower[1]+(j+0.5)*dy-y)/h;
            double n=xx*nx+yy*ny, t=-xx*ny+yy*nx, r2=n*n+t*t;
            if(n<0 || r2>3.5*3.5) continue;
            double basis[]{1,t,t*t-n*n,t*n}, w=1/(1+r2);
            for(int k=0;k<4;++k) {
                for(int l=0;l<4;++l) m[k][l]+=w*basis[k]*basis[l];
                m[k][4]+=w*basis[k]*(phi[j*c.nx+i]-normal_speed*n*h);
            }
        }
    for(int k=0;k<4;++k) {
        int p=k;
        for(int l=k+1;l<4;++l) if(std::abs(m[l][k])>std::abs(m[p][k])) p=l;
        if(std::abs(m[p][k])<1e-10) throw std::runtime_error("unresolved wall reconstruction");
        for(int l=k;l<=4;++l) std::swap(m[k][l],m[p][l]);
        double diag=m[k][k];
        for(int l=k;l<=4;++l) m[k][l]/=diag;
        for(int i=0;i<4;++i) if(i!=k) {
            double factor=m[i][k];
            for(int l=k;l<=4;++l) m[i][l]-=factor*m[k][l];
        }
    }
    return m[1][4]/h;
}
}

CylinderResult solve_cylinder(const Cylinder& c,double injection) {
    if(c.nx<8 || c.ny<8 || 1LL*c.nx*c.ny>4000000 || c.max_iterations<1 ||
       !(c.radius>0 && c.speed>0 && c.density>0 && c.area>0 && c.length>0 &&
         c.residual_tol>0 && c.balance_tol>0 && std::isfinite(injection)))
        throw std::invalid_argument("invalid cylinder geometry, state or solve controls");
    const double dx=(c.upper[0]-c.lower[0])/c.nx, dy=(c.upper[1]-c.lower[1])/c.ny;
    if(!(dx>0 && dy>0 && std::max(dx,dy)<=c.radius/2))
        throw std::invalid_argument("need at least four cells across cylinder diameter");
    for(int d=0;d<2;++d) if(!(c.center[d]-c.radius>c.lower[d]+4*std::max(dx,dy) &&
                              c.center[d]+c.radius<c.upper[d]-4*std::max(dx,dy)))
        throw std::invalid_argument("insufficient clearance for wall stencils");
    const double ux=c.speed*std::cos(c.alpha), uy=c.speed*std::sin(c.alpha);
    auto outer_phi=[&](double x,double y) {
        const double r2=x*x+y*y;
        if(!c.analytic_farfield) return ux*x+uy*y;
        return (ux*x+uy*y)*(1+c.radius*c.radius/r2)
            +injection*c.radius*std::log(std::sqrt(r2)/c.radius);
    };
    const int size=c.nx*c.ny;
    std::vector<Row> rows(size);
    std::vector<double> phi(size), bc_rhs(size);
    for(int j=0;j<c.ny;++j) for(int i=0;i<c.nx;++i) {
        int k=j*c.nx+i;
        double x=c.lower[0]-c.center[0]+i*dx, y=c.lower[1]-c.center[1]+j*dy;
        Row& row=rows[k];
        auto connect=[&](int other,double g,double& link) {
            link=g; row.diag+=g; rows[other].diag+=g;
        };
        auto boundary=[&](double g,double value) {row.diag+=g; row.boundary+=g; bc_rhs[k]+=g*value;};
        if(i) connect(k-1,aperture(x,y,y+dy,c.radius)/dx,row.west);
        else boundary(2*dy/dx,outer_phi(x,y+dy/2));
        if(j) connect(k-c.nx,aperture(y,x,x+dx,c.radius)/dy,row.south);
        else boundary(2*dx/dy,outer_phi(x+dx/2,y));
        if(i==c.nx-1) boundary(2*dy/dx,outer_phi(x+dx,y+dy/2));
        if(j==c.ny-1) boundary(2*dx/dy,outer_phi(x+dx/2,y+dy));
        phi[k]=ux*(x+dx/2)+uy*(y+dy/2);
    }
    // Break the exact circular wall at every Cartesian grid-line intersection.
    std::vector<double> angles{0,tau};
    auto angle=[&](double a){if(a<0) a+=tau; angles.push_back(a);};
    for(int i=1;i<c.nx;++i) {
        double v=(c.lower[0]+i*dx-c.center[0])/c.radius;
        if(std::abs(v)<=1) { angle(std::acos(v)); angle(-std::acos(v)); }
    }
    for(int j=1;j<c.ny;++j) {
        double v=(c.lower[1]+j*dy-c.center[1])/c.radius;
        if(std::abs(v)<=1) {angle(std::asin(v)); angle(std::numbers::pi-std::asin(v));}
    }
    std::sort(angles.begin(),angles.end());
    angles.erase(std::unique(angles.begin(),angles.end(),[](double a,double b){return b-a<1e-13;}),angles.end());
    angles.back()=tau;
    std::vector<double> edges;
    for(double a:angles) edges.push_back(a*c.radius);
    std::array station{0.,edges.back()}, defect{0.,edges.back()*c.density*injection};
    auto wall=displacement_wall_flux(station,defect,defect,edges,1);
    CylinderResult out;
    std::vector<Arc> arcs;
    for(int k=0;k<size;++k) rows[k].rhs=bc_rhs[k];
    for(std::size_t f=0;f<wall.size();++f) {
        double a=(angles[f]+angles[f+1])/2;
        int i=int((c.center[0]+c.radius*std::cos(a)-c.lower[0])/dx);
        int j=int((c.center[1]+c.radius*std::sin(a)-c.lower[1])/dy);
        int k=j*c.nx+i;
        if(rows[k].diag<=0) throw std::runtime_error("isolated cut fragment");
        arcs.push_back({angles[f],angles[f+1]});
        // A collects minus the Cartesian outward flux; the prescribed
        // outward wall contribution is therefore on the right-hand side.
        rows[k].rhs+=wall[f]/c.density;
        out.wall_flux+=wall[f];
    }
    auto linear=detail::solve_graph(rows,c.nx,phi,bc_rhs,c.density,out.wall_flux,
                                    c.residual_tol,c.balance_tol,c.max_iterations);
    out.iterations=linear.iterations; out.converged=linear.converged;
    out.residual=linear.residual; out.imbalance=linear.imbalance;
    out.farfield_flux=linear.farfield_flux;
    double fx=0,fy=0;
    for(auto arc:arcs) {
        double a=(arc.a+arc.b)/2, da=arc.b-arc.a;
        double ut=surface_slope(c,phi,a,dx,dy,injection);
        double exact=-2*c.speed*std::sin(a-c.alpha);
        double cp=1-(ut*ut+injection*injection)/(c.speed*c.speed);
        double ref=1-(exact*exact+injection*injection)/(c.speed*c.speed);
        out.surface.push_back({a,ut,cp,ref});
        out.cp_rms+=da/tau*(cp-ref)*(cp-ref);
        out.velocity_rms+=da/tau*(ut-exact)*(ut-exact);
        fx-=cp*c.radius*(std::sin(arc.b)-std::sin(arc.a))/c.area;
        fy-=cp*c.radius*(std::cos(arc.a)-std::cos(arc.b))/c.area;
    }
    out.cp_rms=std::sqrt(out.cp_rms); out.velocity_rms=std::sqrt(out.velocity_rms);
    out.drag=(fx*ux+fy*uy)/c.speed; out.lift=(fy*ux-fx*uy)/c.speed;
    out.moment=((c.center[0]-c.origin[0])*fy-(c.center[1]-c.origin[1])*fx)/c.length;
    return out;
}
}
