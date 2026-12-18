#include "aero/airfoil.hpp"
#include "cut_graph.hpp"
#include "nested_grid.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>
#include <string>

namespace aero {
namespace {
using Z = std::complex<double>;
constexpr double pi=std::numbers::pi, tau=2*pi;
struct Segment { Z a,b; double theta; };
// Closed wall polygon from the trailing edge over the upper side to the nose
// and back below. The chord line is y=0. `nose` is the first lower panel.
struct Section {
    std::vector<Segment> panels;
    std::size_t nose;
    double le,te;
    double trailing_angle=0.; // between the two sides at the trailing edge
    // Sides by index: the sides may cross y=0, and a grid line runs through the
    // leftmost vertex at height `front_y`.
    bool by_index=false;
    double front_y=0.;
};

// Symmetric generating circle passes through zeta=1. Insert the cusp and
// leading edge exactly so both sides share tagged endpoints.
Z mapped_point(double theta, const Airfoil& c) {
    Z zeta=(1+c.offset)*std::polar(1.,theta)-c.offset;
    return c.scale*(zeta+1./zeta);
}
Section joukowski_section(const Airfoil& c) {
    Section s{{},std::size_t(c.panels/2),mapped_point(pi,c).real(),2*c.scale};
    Z a(s.te,0);
    for(int k=1;k<=c.panels;++k) {
        Z b=mapped_point(tau*k/c.panels,c);
        if(k==c.panels || 2*k==c.panels) b.imag(0.);
        s.panels.push_back({a,b,tau*(k-0.5)/c.panels}); a=b;
    }
    return s;
}
// `theta` runs from 0 to pi over the upper side and to 2 pi over the lower
// side, in proportion to arc length.
Section point_section(const std::vector<Point>& points,int nose_index=-1) {
    const std::size_t n=points.size();
    auto at=[&](std::size_t k) { return Z(points[k%n][0],points[k%n][1]); };
    Section s{};
    for(const auto& p:points) if(!std::isfinite(p[0]) || !std::isfinite(p[1]))
        throw std::invalid_argument("nonfinite airfoil point");
    if(points[0][1]!=0.) throw std::invalid_argument("airfoil trailing edge must lie on y=0");
    if(nose_index>=0) {
        if(std::size_t(nose_index)>=n) throw std::invalid_argument("nose_index outside the points");
        s.nose=std::size_t(nose_index);
        s.by_index=true;
        std::size_t front=0;
        for(std::size_t k=1;k<n;++k) if(points[k][0]<points[front][0]) front=k;
        s.front_y=points[front][1];
    } else for(std::size_t k=1;k<n;++k) {
        const double y=points[k][1];
        if(y==0. && s.nose==0) { s.nose=k; continue; }
        if(!(s.nose==0 ? y>0. : y<0.)) throw std::invalid_argument(
            "airfoil points must run over the upper side, one nose point on y=0, then the lower side");
    }
    if(s.nose<8 || n-s.nose<8) throw std::invalid_argument("expected at least eight panels per side");
    if(s.by_index) {
        double area=0;
        for(std::size_t k=0;k<n;++k) area+=points[k][0]*points[(k+1)%n][1]-points[(k+1)%n][0]*points[k][1];
        if(!(area>0)) throw std::invalid_argument("airfoil points given with nose_index must run counterclockwise: "
                                                  "over the upper side to the nose, then back along the lower side");
    }
    s.le=at(s.nose).real(); s.te=at(0).real();
    if(!(s.te>s.le)) throw std::invalid_argument("airfoil nose must lie upstream of the trailing edge");
    double length[2]{};
    for(std::size_t k=0;k<n;++k) {
        const double ds=std::abs(at(k+1)-at(k));
        if(!(ds>0)) throw std::invalid_argument("repeated airfoil point");
        length[k>=s.nose]+=ds;
    }
    double arc=0;
    for(std::size_t k=0;k<n;++k) {
        const bool lower=k>=s.nose;
        if(k==s.nose) arc=0;
        const double ds=std::abs(at(k+1)-at(k));
        s.panels.push_back({at(k),at(k+1),pi*(lower+(arc+ds/2)/length[lower])});
        arc+=ds;
    }
    s.trailing_angle=std::arg(-(s.panels.back().b-s.panels.back().a)/(s.panels.front().b-s.panels.front().a));
    if(!(s.trailing_angle>=0. && s.trailing_angle<pi/3))
        throw std::invalid_argument("expected a trailing-edge angle from 0 to 60 degrees");
    return s;
}

// Decaying far-field terms Re(c_n (L/z)^n) and the net source q ln|z/L|/(2 pi).
struct Multipoles {
    static constexpr int order=6;
    double length=1.,source=0.;
    Z centre=0.;
    std::array<Z,order> c{};
    double operator()(Z z) const {
        const Z r=length/(z-centre);
        Z sum=0.;
        for(int n=order;n-->0;) sum=(sum+c[n])*r;
        return sum.real()-source*std::log(std::abs(r))/tau;
    }
};
struct SolidInterval { double lo{},hi{}; };
double open_length(SolidInterval solid,double a,double b) {
    if(solid.hi>solid.lo && a<solid.lo && solid.hi<b)
        throw std::domain_error("two fluid intervals on one face: refine or shift the grid");
    return std::max(0., b-a-std::max(0.,std::min(solid.hi,b)-std::max(solid.lo,a)));
}
SolidInterval intersect_line(const std::vector<Segment>& panels,double line,bool vertical) {
    std::vector<double> crossings;
    for(const auto& panel:panels) {
        Z a=panel.a,b=panel.b;
        double v=vertical?a.real():a.imag(), w=vertical?b.real():b.imag();
        if ((v>line)==(w>line)) continue;
        Z cross=a+(b-a)*((line-v)/(w-v));
        crossings.push_back(vertical?cross.imag():cross.real());
    }
    if(crossings.empty()) return {};
    if(crossings.size()!=2) throw std::domain_error("unresolved airfoil slice");
    const double lo=std::min(crossings[0],crossings[1]),hi=std::max(crossings[0],crossings[1]);
    // A line that only touches a vertex, as at a nose that lies on a grid line, holds no solid.
    // Rounding can leave such a touch a hair off the face's end, where it would split the face.
    if(hi-lo<=1e-12*std::max({1.,std::abs(lo),std::abs(hi)})) return {};
    return {lo,hi};
}
// Potential basis for the remote boundary and the optional exact-field replay.
// The vortex sits at `vortex`, on the chord line. Analytic fields ignore it.
std::array<double,2> potential_basis(Z z,const Airfoil& c,bool analytic,Z vortex=0.) {
    Z q=z/(2*c.scale), root=std::sqrt(q*q-1.);
    Z w1=q+root+c.offset,w2=q-root+c.offset;
    Z w=std::abs(w1)>std::abs(w2)?w1:w2;
    Z field=analytic ? c.scale*(w*std::polar(1.,-c.alpha)
                    +std::pow(1+c.offset,2)*std::polar(1.,c.alpha)/w)
                    : z*std::polar(1.,-c.alpha);
    double angle=std::arg(analytic?w:z-vortex);
    if(angle<0) angle+=tau;
    return {c.speed*field.real(),0.5-angle/tau};
}

// A rotated branch cut differs from a horizontal cut by one jump in the
// wedge between them. It uses the same conservative links in another gauge.
int branch_offset(Z z,double trailing_x,double beta) {
    double angle=std::arg(z-trailing_x);
    if(beta>0 && angle>=0 && angle<beta) return -1;
    if(beta<0 && angle<0 && angle>=beta) return 1;
    return 0;
}

struct Grid {
    std::vector<double> x,y;
    int nx,ny,seam;
    double h;
    Z centre(int i,int j) const {return {(x[i]+x[i+1])/2,(y[j]+y[j+1])/2};}
};
Grid grid(const Airfoil& c,std::optional<double> front_y={}) {
    Grid g{};
    for(int d=0;d<2;++d) {
        auto& faces=d?g.y:g.x;
        int n=d?c.ny:c.nx;
        double h=(c.upper[d]-c.lower[d])/n;
        if(!(h>0)) throw std::invalid_argument("invalid box");
        g.h=std::max(g.h,h);
        for(int k=0;k<=n;++k) faces.push_back(c.lower[d]-c.center[d]+k*h);
    }
    // One extra Cartesian line resolves the two sides of sub-cell-thick
    // trailing-edge panels even after a fractional-cell body translation.
    // With sides by index the nose may lie off the seam. A second line through the
    // leftmost vertex then keeps a short slice of the nose from lying inside one face.
    if(front_y && std::abs(*front_y)>1e-9*g.h) {
        auto line=std::lower_bound(g.y.begin(),g.y.end(),*front_y);
        if(line==g.y.end() || line==g.y.begin()) throw std::invalid_argument("airfoil outside box");
        if(std::abs(*line-*front_y)<1e-9*g.h) *line=*front_y;
        else if(std::abs(*(line-1)-*front_y)<1e-9*g.h) *(line-1)=*front_y;
        else g.y.insert(line,*front_y);
    }
    auto seam=std::lower_bound(g.y.begin(),g.y.end(),0.);
    if(seam==g.y.end() || seam==g.y.begin()) throw std::invalid_argument("airfoil outside box");
    if(std::abs(*seam)<1e-9*g.h) *seam=0;
    else if(std::abs(*(seam-1))<1e-9*g.h) { --seam; *seam=0.; }
    else seam=g.y.insert(seam,0.);
    g.seam=int(seam-g.y.begin()); g.nx=c.nx; g.ny=int(g.y.size())-1;
    return g;
}

// Estimate signed wall curvature from adjacent panel turns (CCW contour).
// The first and last panels abut the cusp, where no smooth curvature is defined.
double wall_curvature(const std::vector<Segment>& panels,std::size_t i) {
    if(i==0 || i+1==panels.size()) return 0.;
    const Z before=panels[i-1].b-panels[i-1].a;
    const Z edge=panels[i].b-panels[i].a;
    const Z after=panels[i+1].b-panels[i+1].a;
    const double span=std::abs(edge)+(std::abs(before)+std::abs(after))/2.;
    return std::max(0.,(std::arg(edge/before)+std::arg(after/edge))/span);
}

double smoothstep(double x) {
    x=std::clamp(x,0.,1.);
    return x*x*(3.-2.*x);
}

// Gauss-Jordan elimination with partial pivoting. The solution replaces column `count`.
template<int Rows,int Cols>
void eliminate(double (&mat)[Rows][Cols],int count) {
    for(int k=0;k<count;++k) {
        int pivot=k;
        for(int l=k+1;l<count;++l) if(std::abs(mat[l][k])>std::abs(mat[pivot][k])) pivot=l;
        if(std::abs(mat[pivot][k])<1e-10) throw std::domain_error("unresolved wall slope");
        for(int l=k;l<=count;++l) std::swap(mat[k][l],mat[pivot][l]);
        double diag=mat[k][k];
        for(int l=k;l<=count;++l) mat[k][l]/=diag;
        for(int l=0;l<count;++l) if(l!=k) {
            double factor=mat[l][k];
            for(int m=k;m<=count;++m) mat[l][m]-=factor*mat[k][m];
        }
    }
}

// Whether the straight path from a fluid point to a point on panel `self` leaves the
// fluid or crosses the wake cut, the ray y=0 behind the trailing edge. A sample is on the
// same potential branch and the same side of the body only if it does neither.
struct SightLine {
    const std::vector<Segment>& panels;
    double te;
    std::vector<std::size_t> near; // panels that can block, gathered for one target
    void gather(std::size_t self,Z target,double radius) {
        near.clear();
        for(std::size_t p=0;p<panels.size();++p) {
            if(p==self) continue;
            const Z a=panels[p].a,b=panels[p].b;
            if(std::min(a.real(),b.real())>target.real()+radius || std::max(a.real(),b.real())<target.real()-radius ||
               std::min(a.imag(),b.imag())>target.imag()+radius || std::max(a.imag(),b.imag())<target.imag()-radius) continue;
            near.push_back(p);
        }
    }
    static double cross(Z u,Z v) { return u.real()*v.imag()-u.imag()*v.real(); }
    bool blocked(Z from,Z to) const {
        if((from.imag()<0)!=(to.imag()<0)) {
            const double x=from.real()+(to.real()-from.real())*(0-from.imag())/(to.imag()-from.imag());
            if(x>te) return true;
        }
        for(const auto p:near) {
            const Z a=panels[p].a,b=panels[p].b;
            const double d1=cross(b-a,from-a),d2=cross(b-a,to-a),d3=cross(to-from,a-from),d4=cross(to-from,b-from);
            if(((d1>0)!=(d2>0)) && ((d3>0)!=(d4>0))) return true;
        }
        return false;
    }
};

// Nose fits reach full strength at 5% chord and end at 10%.
double nose_blend(double x_over_c) { return smoothstep((0.10-x_over_c)/0.05); }

// Harmonic local fit with prescribed normal speed at the panel midpoint. Keep samples
// on the same branch and on the fluid side of this panel and of the contour.
double surface_velocity(const Segment& panel,const Grid& g,const std::vector<double>& phi,
                        const std::vector<SolidInterval>& columns,double curvature,
                        WallFit fit,double leading_x,double chord,double normal_speed,
                        std::vector<NoseSample>* trace=nullptr,SightLine* sight=nullptr,std::size_t self=0) {
    Z mid=(panel.a+panel.b)/2., tangent=(panel.b-panel.a)/std::abs(panel.b-panel.a);
    if(sight) sight->gather(self,mid,4.*g.h);
    Z normal=tangent*Z(0,-1);
    // Blend velocities over 5-10% chord to avoid a jump in the BL edge speed.
    const bool constrained=fit==WallFit::constrained_cubic_nose;
    const bool cubic=constrained || fit==WallFit::cubic_nose;
    const double blend=cubic ?
        nose_blend((mid.real()-leading_x)/chord) : 0.;
    const int terms=blend>0 ? 5 : 4;
    double gram[5][6]{};
    auto first=[&](const auto& faces,double v){
        return std::max(0,int(std::lower_bound(faces.begin(),faces.end(),v-3.5*g.h)-faces.begin())-1);
    };
    for(int j=first(g.y,mid.imag()); j<g.ny && g.y[j]<mid.imag()+3.5*g.h; ++j)
        for(int i=first(g.x,mid.real()); i<g.nx && g.x[i]<mid.real()+3.5*g.h; ++i) {
            Z z=g.centre(i,j), offset=(z-mid)/g.h;
            double t=(offset*std::conj(tangent)).real(), n=(offset*std::conj(normal)).real();
            // A fluid centre upstream of the nose is on a continuous potential
            // branch. There the shared fit may use it from either nose panel.
            const bool shared=(fit==WallFit::tapered_shared_nose || cubic)
                              && z.real()<leading_x;
            const bool other=sight ? sight->blocked(z,mid) : !shared && z.imag()*mid.imag()<0;
            if(n<0 || std::norm(offset)>12.25 || other ||
               (z.imag()>columns[i].lo && z.imag()<columns[i].hi)) continue;
            double weight=1/(1+std::norm(offset));
            if(fit!=WallFit::original)
                weight*=smoothstep(3.5-std::abs(offset))*smoothstep(2*n);
            // The seam can split one full row into two. Scale the sample weights
            // by row height in the nose fit and recover the aft weights smoothly.
            const double row_fraction=(g.y[j+1]-g.y[j])/g.h;
            if(constrained) weight*=std::lerp(1.,row_fraction,blend);
            if(weight==0) continue;
            // z = w + (kappa*h/2) w^2 maps the imaginary axis to a
            // parabola matching the local wall tangent and curvature.
            // Its derivative at the target is one, so the fitted linear
            // coefficient still gives physical tangential velocity times h.
            if(curvature>0) {
                Z local(n,t);
                Z w=2.*local/(1.+std::sqrt(1.+2.*curvature*g.h*local));
                n=w.real(); t=w.imag();
            }
            // Re((t+i*n)^3) is harmonic and has zero normal derivative at n=0.
            double basis[]{1,t,t*t-n*n,t*n,t*(t*t-3*n*n)};
            if(trace) trace->push_back({j*g.nx+i,t,n,weight,phi[j*g.nx+i],0,row_fraction});
            for(int k=0;k<terms;++k) {
                for(int l=0;l<terms;++l) gram[k][l]+=weight*basis[k]*basis[l];
                gram[k][5]+=weight*basis[k]*(phi[j*g.nx+i]-g.h*n*normal_speed);
            }
        }
    auto slope=[&](bool higher_order) {
        // In the constrained fit the prescribed panel speed supplies the
        // entire local normal derivative. Replace t*n by the harmonic cubic
        // so the residual has zero normal derivative everywhere on n=0.
        const bool replace_mixed=higher_order && constrained;
        const int count=higher_order && !constrained ? 5 : 4;
        auto term=[&](int i) { return replace_mixed && i==3 ? 4 : i; };
        double mat[5][6]{};
        for(int k=0;k<count;++k) {
            for(int l=0;l<count;++l) mat[k][l]=gram[term(k)][term(l)];
            mat[k][count]=gram[term(k)][5];
        }
        eliminate(mat,count);
        return mat[1][count]/g.h;
    };
    if(blend==0.) return slope(false);
    if(blend==1.) return slope(true);
    return std::lerp(slope(false),slope(true),blend);
}

// Focus of the parabola that matches the nose vertex, tangent and curvature.
// The flow continued into the body has a square-root branch point near here.
struct NoseFocus { Z point,axis; };
NoseFocus nose_focus(const Section& section) {
    const auto& panels=section.panels;
    const auto half=section.nose;
    const Z nose=panels[half].a,a=panels[half-1].a-nose,b=panels[half].b-nose;
    // Centre of the circle through the nose vertex and its two neighbours.
    const Z centre=(std::norm(a)*b-std::norm(b)*a)/(std::conj(a)*b-a*std::conj(b));
    return {nose+centre/2.,centre/std::abs(centre)};
}

// Harmonic cubic in omega=sqrt(-(z-focus)/axis), where a parabolic nose is a
// straight wall. Least squares combines cell potentials with the normal speed
// of every panel in reach. `speeds` is empty for an impermeable wall.
double focal_velocity(const std::vector<Segment>& panels,std::size_t index,const Grid& g,
                      const std::vector<double>& phi,const std::vector<SolidInterval>& columns,
                      const NoseFocus& focus,const std::vector<double>& speeds) {
    constexpr int order=3,terms=2*order+1;
    constexpr double reach=3.5,wall_weight=10.;
    const Segment& panel=panels[index];
    const Z mid=(panel.a+panel.b)/2.,tangent=(panel.b-panel.a)/std::abs(panel.b-panel.a);
    auto omega=[&](Z z) { return std::sqrt(-(z-focus.point)/(focus.axis*g.h)); };
    auto slope=[&](Z w) { return -1./(2.*focus.axis*w); }; // h*d(omega)/dz
    // Scale s so that h*ds/dz=1 along the panel. Then the coefficient of
    // Re(s) is h times the tangential velocity.
    const Z origin=omega(mid),scale=1./(slope(origin)*tangent);
    double mat[terms][terms+1]{};
    auto add=[&](const double (&basis)[terms],double weight,double value) {
        for(int k=0;k<terms;++k) {
            for(int l=0;l<terms;++l) mat[k][l]+=weight*basis[k]*basis[l];
            mat[k][terms]+=weight*basis[k]*value;
        }
    };
    auto first=[&](const auto& faces,double v) {
        return std::max(0,int(std::lower_bound(faces.begin(),faces.end(),v-reach*g.h)-faces.begin())-1);
    };
    for(int j=first(g.y,mid.imag());j<g.ny && g.y[j]<mid.imag()+reach*g.h;++j)
        for(int i=first(g.x,mid.real());i<g.nx && g.x[i]<mid.real()+reach*g.h;++i) {
            const Z z=g.centre(i,j);
            const double r=std::abs(z-mid)/g.h;
            if(r>=reach || (z.imag()>columns[i].lo && z.imag()<columns[i].hi)) continue;
            const Z s=(omega(z)-origin)*scale;
            double basis[terms]{1.};
            Z power=1.;
            for(int k=1;k<=order;++k) {
                power*=s;
                basis[2*k-1]=power.real(); basis[2*k]=power.imag();
            }
            add(basis,smoothstep(reach-r)/(1.+r*r),phi[j*g.nx+i]);
        }
    for(std::size_t p=0;p<panels.size();++p) {
        const Z edge=panels[p].b-panels[p].a,z=(panels[p].a+panels[p].b)/2.;
        const double r=std::abs(z-mid)/g.h,length=std::abs(edge);
        if(r>=reach) continue;
        const Z w=omega(z),s=(w-origin)*scale,normal=edge/length*Z(0,-1);
        double basis[terms]{};
        Z power=slope(w)*scale*normal;
        for(int k=1;k<=order;++k) {
            basis[2*k-1]=k*power.real(); basis[2*k]=k*power.imag();
            power*=s;
        }
        add(basis,wall_weight*length/g.h*smoothstep(reach-r),speeds.empty()?0.:g.h*speeds[p]);
    }
    eliminate(mat,terms);
    return mat[1][terms]/g.h;
}

// Size of the singular flow around a wedge-shaped trailing edge, which the
// Kutta condition sets to zero. Between two walls that meet at angle t, the
// potential is a sum of r^(m k) cos(m k a) with k=pi/(2 pi-t), where `a` is
// measured from the upper wall. Only m=1 has infinite speed at the edge. Fit a
// constant and the first modes to the cells in reach. `sheet` is the potential
// jump across the cut, upper minus lower.
// Sources on the walls and on the wake near a trailing edge of finite angle.
// zeta = (r/h)^k exp(i k a), with a the angle from the upper wall through the fluid,
// opens the corner to a half plane with both walls on its real axis. A source there
// has the potential of itself and its mirror image. Subtracting that potential leaves
// a field that the source-free modes of `edge_singularity` can fit.
class EdgeSources {
public:
    EdgeSources(const Section& section,double h)
        : te(section.te),h(h),k(pi/(tau-section.trailing_angle)),
          wall(std::arg(section.panels.front().b-section.panels.front().a)) {}

    // A straight stretch of wall from distance r0 to r1 along it, blowing `speed` into the fluid.
    void add_wall(bool upper,double r0,double r1,double speed) {
        const double a=upper ? 0. : pi/k;
        stretch([&](double t){return std::polar(std::lerp(r0,r1,t)/h,a);},(r1-r0)/h,r0/h,r1/h,speed);
    }
    // A straight stretch of wake that gives off `speed` per unit length, both sides together.
    void add_wake(Z from,Z to,double speed) {
        auto corner=[&](double t){const Z z=(from+(to-from)*t-te)/h;return std::polar(std::abs(z),wall-std::arg(z));};
        stretch(corner,std::abs(to-from)/h,std::abs(from-te)/h,std::abs(to-te)/h,speed);
    }
    static constexpr double reach=30.; // cells. What lies farther is smooth over the fit

    // `scaled` is the place relative to the trailing edge, in cells.
    Z opened(Z scaled) const { return open(std::polar(std::abs(scaled),wall-std::arg(scaled))); }
    // Change of `opened` for a small step from there.
    Z opened_step(Z scaled,Z step) const {
        const Z corner=std::polar(1.,wall)*std::conj(scaled);
        return k*opened(scaled)/corner*std::polar(1.,wall)*std::conj(step);
    }
    double potential(Z scaled) const { return at_opened(opened(scaled)); }
    // The same without its singular mode, which the rest of the flow cancels at the edge.
    double regular_potential(Z scaled) const { return regular(opened(scaled)); }
    // That part on a wall, at distance r along it.
    double regular_on_wall(bool upper,double r) const { return regular(std::pow(r/h,k)*(upper ? 1. : -1.)); }

private:
    double regular(Z at) const { return at_opened(at)-edge_coefficient*at.real(); }
    double at_opened(Z at) const {
        double sum=0;
        for(const auto& p:pieces) sum+=p.strength*(mean_log(at-p.a,at-p.b)+mean_log(at-std::conj(p.a),at-std::conj(p.b)));
        return sum;
    }
public:
    // Coefficient of the singular mode Re(zeta) in that potential.
    double singular() const { return edge_coefficient; }

private:
    struct Piece { Z a,b; double strength; };
    std::vector<Piece> pieces;
    double edge_coefficient=0,te,h,k,wall;

    // From (r/h) exp(i a) to zeta. The angle is cut along the middle of the body, because a
    // curved wall can lie a little to either side of its first panel's direction.
    Z open(Z corner) const {
        const double r=std::abs(corner);
        if(r==0.) return 0.;
        double a=std::arg(corner);
        if(a<-(tau-pi/k)/2.) a+=tau; // pi/k is the angle of the fluid
        return std::polar(std::pow(r,k),k*a);
    }
    // Mean of log|u| on the straight segment from a to b.
    static double mean_log(Z a,Z b) {
        if(std::abs(b-a)<1e-14) return std::log(std::abs(a));
        auto term=[](Z u,Z l){return u==Z{} ? Z{} : u*l;};
        const Z la=a==Z{} ? Z{} : std::log(a);
        const Z lb=b==Z{} ? Z{} : (a==Z{} ? std::log(b) : la+std::log(b/a));
        return ((term(b,lb)-term(a,la))/(b-a)).real()-1.;
    }
    template<class Corner> void stretch(Corner corner,double length,double r0,double r1,double speed) {
        if(!(length>0) || speed==0.) return;
        // Equal steps of r^k resolve the edge, where zeta changes fastest.
        constexpr double step=.05;
        const double t0=std::pow(r0,k),t1=std::pow(r1,k);
        const int n=std::max(1,int(std::ceil(std::abs(t1-t0)/step)));
        double previous=0;
        Z a=open(corner(0));
        for(int i=1;i<=n;++i) {
            const double f=i==n ? 1. : std::abs(t1-t0)<1e-12 ? double(i)/n
                : (std::pow(std::lerp(t0,t1,double(i)/n),1/k)-r0)/(r1-r0);
            const Z b=open(corner(f));
            const double part=(f-previous)*length;
            pieces.push_back({a,b,speed*h*part/tau});
            // log|zeta-s| = log|s| - Re(zeta/s) + ...: the mean of 1/s, exact where s starts at the edge.
            const Z inverse=a==Z{} ? 1./(b*(1.-k)) : std::log(b/a)/(b-a);
            edge_coefficient-=2*pieces.back().strength*inverse.real();
            a=b; previous=f;
        }
    }
};

double edge_singularity(const Section& section,const Grid& g,const std::vector<double>& phi,
                        const std::vector<SolidInterval>& columns,double sheet,const EdgeSources* sources=nullptr) {
    constexpr int modes=6,terms=modes+1;
    constexpr double reach=5.5;
    const double k=pi/(tau-section.trailing_angle);
    const double wall=std::arg(section.panels.front().b-section.panels.front().a);
    double mat[terms][terms+1]{};
    for(int j=0;j<g.ny;++j) for(int i=0;i<g.nx;++i) {
        const Z z=(g.centre(i,j)-section.te)/g.h;
        const double r=std::abs(z);
        if(r>=reach || (g.centre(i,j).imag()>columns[i].lo && g.centre(i,j).imag()<columns[i].hi)) continue;
        double basis[terms]{1.};
        for(int m=1;m<=modes;++m) basis[m]=std::pow(r,m*k)*std::cos(m*k*(wall-std::arg(z)));
        const double weight=smoothstep(reach-r)/(1.+r*r),value=phi[j*g.nx+i]+(z.imag()<0 ? sheet : 0.)
                                                                -(sources ? sources->potential(z) : 0.);
        for(int a=0;a<terms;++a) {
            for(int b=0;b<terms;++b) mat[a][b]+=weight*basis[a]*basis[b];
            mat[a][terms]+=weight*basis[a]*value;
        }
    }
    eliminate(mat,terms);
    return (mat[1][terms]+(sources ? sources->singular() : 0.))/g.h;
}

// Wall speed near a trailing edge of finite angle. In zeta, where the corner is a straight
// wall, the flow without its sources is a harmonic polynomial. Its linear term is the singular
// flow. The Kutta condition makes it cancel the singular part of the sources, so both are left
// out. Fit the next three powers to the cells and to the impermeable walls around the panel,
// then add the speed that the sources make.
double trailing_velocity(const Section& section,std::size_t index,const Grid& g,const std::vector<double>& phi,
                         const std::vector<SolidInterval>& columns,double sheet,const EdgeSources& sources) {
    constexpr int powers=3,terms=2*powers+1;
    constexpr double reach=3.5,wall_weight=10.;
    const auto& panels=section.panels;
    auto scaled=[&](Z z) { return (z-section.te)/g.h; };
    auto length=[](const Segment& p) { return std::abs(p.b-p.a); };
    const Segment& panel=panels[index];
    const Z mid=(panel.a+panel.b)/2.;
    // Powers of zeta over its size here keep the matrix well scaled.
    const double size=std::abs(sources.opened(scaled(mid)));
    double mat[terms][terms+1]{};
    auto add=[&](const double (&basis)[terms],double weight,double value) {
        for(int a=0;a<terms;++a) {
            for(int b=0;b<terms;++b) mat[a][b]+=weight*basis[a]*basis[b];
            mat[a][terms]+=weight*basis[a]*value;
        }
    };
    // The derivatives of the basis for a step of one cell in the direction `way`.
    auto slopes=[&](Z z,Z way,double (&basis)[terms]) {
        const Z at=sources.opened(scaled(z))/size,step=sources.opened_step(scaled(z),way)/size;
        Z power=at;
        basis[0]=0.;
        for(int m=0;m<powers;++m,power*=at) {
            const Z change=double(m+2)*power*step;
            basis[2*m+1]=change.real(); basis[2*m+2]=change.imag();
        }
    };
    auto first=[&](const auto& faces,double v) {
        return std::max(0,int(std::lower_bound(faces.begin(),faces.end(),v-reach*g.h)-faces.begin())-1);
    };
    for(int j=first(g.y,mid.imag());j<g.ny && g.y[j]<mid.imag()+reach*g.h;++j)
        for(int i=first(g.x,mid.real());i<g.nx && g.x[i]<mid.real()+reach*g.h;++i) {
            const Z z=g.centre(i,j);
            const double r=std::abs(z-mid)/g.h;
            if(r>=reach || (z.imag()>columns[i].lo && z.imag()<columns[i].hi)) continue;
            const Z at=sources.opened(scaled(z))/size;
            double basis[terms]{1.};
            Z power=at*at;
            for(int m=0;m<powers;++m,power*=at) { basis[2*m+1]=power.real(); basis[2*m+2]=power.imag(); }
            add(basis,smoothstep(reach-r)/(1.+r*r),
                phi[j*g.nx+i]+(z.imag()<0 ? sheet : 0.)-sources.regular_potential(scaled(z)));
        }
    for(const auto& p:panels) {
        const Z z=(p.a+p.b)/2.;
        const double r=std::abs(z-mid)/g.h;
        if(r>=reach) continue;
        double basis[terms];
        slopes(z,(p.b-p.a)/length(p)*Z(0,-1),basis);
        add(basis,wall_weight*length(p)/g.h*smoothstep(reach-r),0.);
    }
    eliminate(mat,terms);
    double basis[terms],speed=0;
    slopes(mid,(panel.b-panel.a)/length(panel),basis);
    for(int a=0;a<terms;++a) speed+=basis[a]*mat[a][terms]/g.h;
    // Mean source speed along the panel, from its ends. Distances run from the trailing edge.
    const bool upper=index<section.nose;
    double from=0;
    for(std::size_t p=upper ? 0 : panels.size()-1;p!=index;p+=upper ? 1 : -1) from+=length(panels[p]);
    const double change=sources.regular_on_wall(upper,from+length(panel))-sources.regular_on_wall(upper,from);
    return speed+(upper ? 1. : -1.)*change/length(panel);
}

// Interpolate tangential velocity to the horizontal seam. Use the transpose
// weights to distribute a line source to the two adjacent volume rows.
double upper_weight(const Grid& g) {
    const double a=g.centre(0,g.seam-1).imag(), b=g.centre(0,g.seam).imag();
    return -a/(b-a);
}

double apply_wake_flux(const Airfoil& c,double te,const Grid& g,std::vector<detail::Row>& rows,
                       std::vector<double>& normal_jump) {
    if (c.wake_normal_speed.empty() && c.viscous_wake_length==0) return 0;
    const double w=upper_weight(g);
    if (c.wake_normal_speed.empty() || !(c.viscous_wake_length>0 &&
        te+c.viscous_wake_length<=g.x[g.nx-1]))
        throw std::invalid_argument("viscous wake must end inside the sampling grid");
    const double ds=c.viscous_wake_length/c.wake_normal_speed.size();
    if (ds<1.5*(g.x[1]-g.x[0]))
        throw std::invalid_argument("wake spacing must cover at least 1.5 Cartesian cells");
    double total=0;
    int i=int(std::upper_bound(g.x.begin(),g.x.end(),te)-g.x.begin())-1;
    for (std::size_t k=0;k<c.wake_normal_speed.size();++k) {
        const double v=c.wake_normal_speed[k];
        if (!std::isfinite(v)) throw std::invalid_argument("nonfinite wake normal speed");
        const double a=te+k*ds,b=te+(k+1)*ds;
        while (g.x[i+1]<=a) ++i;
        for (int col=i;g.x[col]<b;++col) {
            const double span=std::min(b,g.x[col+1])-std::max(a,g.x[col]);
            const double flux=-v*span;
            auto& upper=rows[g.seam*g.nx+col];
            auto& lower=rows[(g.seam-1)*g.nx+col];
            if (!(upper.diag>0 && lower.diag>0))
                throw std::domain_error("wake source in disconnected cell");
            upper.rhs+=w*flux;
            lower.rhs+=(1-w)*flux;
            normal_jump[col]-=flux/(g.x[col+1]-g.x[col]);
            total+=c.density*flux;
        }
    }
    return total;
}

void sample_wake(const Airfoil& c,double te,const Grid& g,const std::vector<double>& phi,
                 const std::vector<double>& normal_jump,LiftingResult& out) {
    if (c.wake_normal_speed.empty()) return;
    const double ds=c.viscous_wake_length/c.wake_normal_speed.size(), w=upper_weight(g);
    auto face=[&](int i) {
        auto slope=[&](int j) {
            const int k=j*g.nx+i;
            return (phi[k]-phi[k-1])/(g.centre(i,j).real()-g.centre(i-1,j).real());
        };
        // Interpolating potentials across a normal derivative jump J
        // adds h_n h_s J/(h_n+h_s) to the seam potential. Remove its
        // tangential difference. The constant circulation jump cancels.
        const double shift=w*g.centre(i,g.seam).imag();
        return std::lerp(slope(g.seam-1),slope(g.seam),w)
               -shift*(normal_jump[i]-normal_jump[i-1])/(g.centre(i,0).real()-g.centre(i-1,0).real());
    };
    for (std::size_t k=1;k<=c.wake_normal_speed.size();++k) {
        const double x=te+std::min(k*ds,c.viscous_wake_length);
        const int i=int(std::lower_bound(g.x.begin(),g.x.end(),x)-g.x.begin());
        out.wake_edge_speed.push_back(std::lerp(face(i-1),face(i),(x-g.x[i-1])/(g.x[i]-g.x[i-1])));
    }
}

// The lifting jump stays on the horizontal cut. Only the viscous source
// follows this polyline. All distances and velocities here are dimensional.
struct WakeLine {
    struct Source { int upper; double y, weight, jump; };
    std::vector<Z> nodes;
    std::vector<double> centers;
    std::vector<std::vector<Source>> sources;

    int above(double y) const {
        auto it=std::upper_bound(centers.begin(),centers.end(),y);
        if(it==centers.begin() || it==centers.end())
            throw std::domain_error("wake outside vertical sampling grid");
        return int(it-centers.begin());
    }

    void deposit(const Airfoil& c,double te,const Grid& g,std::vector<detail::Row>& rows,LiftingResult& out) {
        const double dx=g.x[1]-g.x[0];
        if(c.wake_y.size()!=c.wake_normal_speed.size() || !(c.viscous_wake_length>0))
            throw std::invalid_argument("invalid wake path dimensions");
        const double ds=c.viscous_wake_length/c.wake_y.size();
        for(int j=0;j<g.ny;++j) centers.push_back(g.centre(0,j).imag());
        sources.resize(g.nx);
        nodes.emplace_back(te,0.);
        for(int k=0;k<int(c.wake_y.size());++k) {
            const Z a=nodes.back();
            const double dy=c.wake_y[k]-a.imag(),speed=c.wake_normal_speed[k];
            if(!std::isfinite(speed) || !(std::abs(dy)<ds))
                throw std::invalid_argument("invalid wake interval height or speed");
            const double run=std::sqrt((ds-dy)*(ds+dy));
            if(run<1.5*dx) throw std::invalid_argument("projected wake spacing below 1.5 cells");
            const Z b(a.real()+run,c.wake_y[k]);
            if(b.real()>g.x[g.nx-1]) throw std::invalid_argument("wake outside sampling grid");
            above(b.imag());
            nodes.push_back(b);
            // Split at column faces and at every change of vertical interpolation
            // pair. Midpoint integration then preserves mass and its y moment.
            std::vector<double> cuts{0.,1.};
            for(auto it=std::upper_bound(g.x.begin(),g.x.end(),a.real());*it<b.real();++it)
                cuts.push_back((*it-a.real())/run);
            auto lo=std::upper_bound(centers.begin(),centers.end(),std::min(a.imag(),b.imag()));
            for(;lo!=centers.end() && *lo<std::max(a.imag(),b.imag());++lo)
                cuts.push_back((*lo-a.imag())/dy);
            std::sort(cuts.begin(),cuts.end());
            for(std::size_t r=1;r<cuts.size();++r) {
                const double dt=cuts[r]-cuts[r-1];
                if(dt<=0.) continue;
                const Z p=a+(b-a)*(.5*(cuts[r]+cuts[r-1]));
                const int i=int(std::upper_bound(g.x.begin(),g.x.end(),p.real())-g.x.begin())-1;
                const int j=above(p.imag());
                const double w=(p.imag()-centers[j-1])/(centers[j]-centers[j-1]);
                auto& upper=rows[j*g.nx+i];
                auto& lower=rows[(j-1)*g.nx+i];
                if(!(upper.diag>0 && lower.diag>0))
                    throw std::domain_error("wake source in disconnected cell");
                const double length=ds*dt,flux=-speed*length;
                upper.rhs+=w*flux;
                lower.rhs+=(1-w)*flux;
                out.viscous_wake_flux+=c.density*flux;
                out.wake_deposits.push_back({k,i,j,p.imag(),w,length,c.density*flux});
                // Vertical component of the normal jump, averaged over x.
                sources[i].push_back({j,p.imag(),w,speed*(run/ds)*(run*dt/dx)});
            }
        }
    }

    double mean_correction(int i,int j) const {
        double value=0;
        for(const auto& s:sources[i])
            value+=s.jump*(s.upper==j ? s.weight-.5 : (s.upper>j ? .5 : -.5));
        return value;
    }

    void sample(const Airfoil& c,const Grid& g,const std::vector<double>& phi,LiftingResult& out) const {
        const double ds=c.viscous_wake_length/c.wake_y.size(),dx=g.x[1]-g.x[0];
        // Remove the circulation step and the local piecewise-linear kink
        // J |y-y_source|/2 before interpolation. Its two normal slopes
        // have zero mean. For a horizontal path this is the seam correction.
        auto trace=[&](int i) {
            const double x=g.centre(i,0).real();
            auto end=std::upper_bound(nodes.begin()+1,nodes.end(),x,
                [](double t,Z p){return t<p.real();});
            if(end==nodes.end()) --end;
            const Z a=*(end-1),d=*end-a;
            const double y=a.imag()+(x-a.real())*d.imag()/d.real();
            const int j=above(y);
            auto smooth=[&](int row) {
                double value=phi[row*g.nx+i]-(row>=g.seam ? out.circulation : 0.);
                for(const auto& s:sources[i]) value-=.5*s.jump*std::abs(centers[row]-s.y);
                return value;
            };
            const double lower=smooth(j-1),upper=smooth(j);
            const double v=(upper-lower)/(centers[j]-centers[j-1]);
            return Z(lower+(y-centers[j-1])*v,v);
        };
        double target=0,previous_sin=0;
        for(std::size_t k=1;k<nodes.size();++k) {
            const Z p=nodes[k];
            const int i=int(std::lower_bound(g.x.begin(),g.x.end(),p.real())-g.x.begin());
            const double fraction=(p.real()-g.x[i-1])/dx;
            const Z left=trace(i-2),mid=trace(i-1),right=trace(i);
            const double derivative=std::lerp((mid-left).real(),(right-mid).real(),fraction)/dx;
            const double v=fraction<=.5 ? std::lerp(left.imag(),mid.imag(),fraction+.5)
                                          : std::lerp(mid.imag(),right.imag(),fraction-.5);
            Z tangent=p-nodes[k-1];
            if(k+1<nodes.size()) tangent+=nodes[k+1]-p;
            tangent/=std::abs(tangent);
            const double u=derivative-v*tangent.imag()/tangent.real();
            const double ut=u*tangent.real()+v*tangent.imag();
            if(!(u>0 && ut>0)) throw std::domain_error("reversed wake flow");
            const double sine=v/std::hypot(u,v);
            target+=.5*ds*(previous_sin+sine);
            previous_sin=sine;
            out.wake_stations.push_back({p.real()-nodes.front().real(),p.imag(),u,v,target});
            out.wake_edge_speed.push_back(ut);
        }
    }
};

// The panels and wake intervals within reach of the trailing edge. `path` is empty for a horizontal wake.
EdgeSources sources_at_edge(const Airfoil& c,const Section& section,const Grid& g,const std::vector<Z>& path) {
    EdgeSources sources(section,g.h);
    const double limit=EdgeSources::reach*g.h;
    const auto& panels=section.panels;
    if(!c.wall_normal_speed.empty()) {
        const int n=int(panels.size()),nose=int(section.nose);
        for(const bool upper:{true,false}) {
            double r=0;
            for(int i=0;i<(upper ? nose : n-nose) && r<limit;++i) {
                const int p=upper ? i : n-1-i;
                const double end=r+std::abs(panels[p].b-panels[p].a);
                sources.add_wall(upper,r,end,c.wall_normal_speed[p]);
                r=end;
            }
        }
    }
    const std::size_t count=c.wake_normal_speed.size();
    for(std::size_t i=0;i<count;++i) {
        const double ds=c.viscous_wake_length/count;
        const Z a=path.empty() ? Z(section.te+i*ds,0.) : path[i],b=path.empty() ? Z(section.te+(i+1)*ds,0.) : path[i+1];
        if(std::abs(a-section.te)>=limit) break;
        sources.add_wake(a,b,c.wake_normal_speed[i]);
    }
    return sources;
}

void apply_wall_flux(const Airfoil& c,const Grid& g,const std::vector<Segment>& panels,
                     std::vector<detail::Row>& rows,LiftingResult& result) {
    if(c.wall_normal_speed.empty()) return;
    if(c.wall_normal_speed.size()!=panels.size())
        throw std::invalid_argument("one wall-normal speed per airfoil panel is required");
    for(int p=0;p<int(panels.size());++p) {
        double speed=c.wall_normal_speed[p];
        if(!std::isfinite(speed)) throw std::invalid_argument("nonfinite wall-normal speed");
        const auto& panel=panels[p];
        Z edge=panel.b-panel.a;
        std::vector<double> cuts{0.,1.};
        auto split=[&](const std::vector<double>& faces,double a,double b) {
            auto it=std::upper_bound(faces.begin(),faces.end(),std::min(a,b));
            for(;it!=faces.end() && *it<std::max(a,b);++it) cuts.push_back((*it-a)/(b-a));
        };
        split(g.x,panel.a.real(),panel.b.real());
        split(g.y,panel.a.imag(),panel.b.imag());
        std::sort(cuts.begin(),cuts.end());
        for(std::size_t k=1;k<cuts.size();++k) {
            double dt=cuts[k]-cuts[k-1];
            if(dt<=0.) continue;
            Z mid=panel.a+edge*((cuts[k]+cuts[k-1])/2.);
            int i=int(std::upper_bound(g.x.begin(),g.x.end(),mid.real())-g.x.begin())-1;
            int j=int(std::upper_bound(g.y.begin(),g.y.end(),mid.imag())-g.y.begin())-1;
            double length=dt*std::abs(edge),flux=-c.density*speed*length;
            auto& row=rows.at(j*g.nx+i);
            if(row.diag==0 && flux!=0) throw std::domain_error("wall flux assigned to disconnected cell");
            row.rhs+=flux/c.density;
            result.wall_flux+=flux;
            result.wall_pieces.push_back({p,i,j,length,flux});
        }
    }
}
}

namespace {
// The refined cells as a case of their own, and the box around them.
Airfoil refined_case(const Airfoil& c,detail::NestedLayout& layout) {
    if(!(c.wall_normal_speed.empty() && c.wake_normal_speed.empty()))
        throw std::invalid_argument("displacement needs a uniform grid for now");
    Airfoil patch=c;
    layout.cells={c.nx,c.ny};
    // Multigrid coarsens by halving. An odd count stops it at once, and the flux
    // balance then fails. The fine patch is checked again in solve_airfoil.
    if(c.nx<16 || c.ny<16 || 1LL*c.nx*c.ny>2000000)
        throw std::invalid_argument("unsupported Joukowski case parameters");
    if(c.nx%2 || c.ny%2) throw std::invalid_argument("with a refined region the cell counts must be even");
    for(int d=0;d<2;++d) {
        const double h=(c.upper[d]-c.lower[d])/layout.cells[d];
        if(!(h>0)) throw std::invalid_argument("invalid box");
        const int lo=int(std::floor((c.refined->lower[d]-c.lower[d])/h+1e-9));
        const int hi=int(std::ceil((c.refined->upper[d]-c.lower[d])/h-1e-9));
        if(lo<2 || hi>layout.cells[d]-2 || hi-lo<8)
            throw std::invalid_argument("the refined region needs eight coarse cells and a margin of two inside the box");
        layout.lo[d]=lo; layout.hi[d]=hi;
        layout.lower[d]=c.lower[d]-c.center[d];
        layout.upper[d]=c.upper[d]-c.center[d];
        patch.lower[d]=c.lower[d]+lo*h;
        patch.upper[d]=c.lower[d]+hi*h;
        (d?patch.ny:patch.nx)=2*(hi-lo);
        const double row=-layout.lower[d]/h;
        if(d==1 && std::abs(row-std::round(row))>1e-9)
            throw std::invalid_argument("with a refined region the chord line must lie on a coarse grid line");
    }
    patch.wake_angle=0; // the carrier flow holds the jump, so no cut has to be placed
    return patch;
}
// Unit circulation spread over the chord line from the nose focus to the
// trailing edge, with strength (1-q^2)^(5/2) for q from -1 to 1. Its jump grows
// to one along the chord and continues along the wake, with the same trace as
// `potential_basis`. With q=(w+1/w)/2 the potential is a short series in 1/w^2.
// The strength has to vanish smoothly at the trailing edge: the Kutta condition
// divides two edge strengths, and the grid's relative error in both cancels only
// if the grid computes both. A point vortex is smooth there too, but it sits so
// close to the wall of a thin airfoil that it spoils the pressure beside it.
//
// The sheet may also be a chain of straight pieces from the nose to the trailing edge, for a section
// whose chord line leaves the body. Each piece carries part of the unit circulation, with the same
// strength (1-q^2)^(5/2) along it. A piece's own jump continues beyond its downstream end along the
// piece. `region` is bounded by that line and the path the cut must take instead: along the chain,
// inside the body, to the trailing edge and then along +x. Where the region winds once about a point,
// the potential there is shifted by one jump, which moves the jump onto that path. The winding number
// keeps this right where the piece's line crosses the cut behind the edge: beyond the crossing the
// region lies on the other side of the line and winds the other way. Where the line runs along the
// path, as through earlier pieces on the same line, the region has no area and shifts nothing.
struct Carrier {
    struct Piece {
        Z middle, along; // middle of the piece, unit vector from its front to its downstream end
        double half, weight;
        std::vector<Z> region; // closed polygon
    };
    std::vector<Piece> pieces;
    // `chain` runs from the trailing edge to the front of the sheet.
    explicit Carrier(const std::vector<Z>& chain) {
        const std::size_t m=chain.size()-1;
        double length=0.;
        for(std::size_t k=0;k<m;++k) length+=std::abs(chain[k+1]-chain[k]);
        // Each piece's share is the integral of (1-Q^2)^(5/2) over its part of the whole sheet,
        // with Q from 1 at the trailing edge to -1 at the front, as for a single straight sheet.
        auto cumulative=[](double Q) {
            const double t=std::asin(std::clamp(Q,-1.,1.));
            // integral of cos^6 t dt = 5t/16 + 15 sin2t/64 + 3 sin4t/64 + sin6t/192
            return 5*t/16+15*std::sin(2*t)/64+3*std::sin(4*t)/64+std::sin(6*t)/192;
        };
        const Z te=chain[0];
        const double far=1e6*length;
        double s=0.;
        for(std::size_t k=1;k<=m;++k) {
            const Z end=chain[k-1],front=chain[k];
            const double piece=std::abs(end-front);
            const double weight=m==1 ? 1. : (cumulative(1-2*s/length)-cumulative(1-2*(s+piece)/length))/(5*pi/16);
            s+=piece;
            Piece p{(front+end)/2.,(end-front)/piece,piece/2,weight};
            // The piece's own jump runs from `end` along `along`; the cut runs back along the chain to
            // the trailing edge, then along +x.
            p.region={end,end+far*p.along,te+far};
            for(std::size_t j=0;j+1<k;++j) p.region.push_back(chain[j]);
            pieces.push_back(std::move(p));
        }
    }
    // A single straight sheet from `front` to the trailing edge.
    Carrier(Z front,Z te) : Carrier(std::vector<Z>{te,front}) {}
    static int winding(const std::vector<Z>& polygon,Z z) {
        int turns=0;
        for(std::size_t i=0;i<polygon.size();++i) {
            const Z a=polygon[i]-z,b=polygon[(i+1)%polygon.size()]-z;
            const double side=a.real()*b.imag()-a.imag()*b.real();
            if(a.imag()<=0 && b.imag()>0 && side>0) ++turns;
            else if(a.imag()>0 && b.imag()<=0 && side<0) --turns;
        }
        return turns;
    }
    static Z log_map(const Piece& p,Z z) {
        const Z q=(z-p.middle)*std::conj(p.along)/p.half,w=q+std::sqrt(q-1.)*std::sqrt(q+1.),v=1./(w*w);
        double angle=std::arg(w);
        if(angle<0) angle+=tau;
        return Z(std::log(std::abs(w)),angle)+v*(.75+v*(-.15+v/60.));
    }
    static double bare(const Piece& p,Z z) { return .5-log_map(p,z).imag()/tau; }
    double potential(Z z) const {
        double sum=0.;
        // Across the piece's own line beyond its end, `bare` drops by one from its left to its right,
        // and the region's winding number, crossing that edge alone, drops by one too.
        for(const auto& p:pieces) sum+=p.weight*(bare(p,z)-winding(p.region,z));
        return sum;
    }
    double stream(Z z) const {
        double sum=0.;
        for(const auto& p:pieces) sum+=p.weight*log_map(p,z).real()/tau;
        return sum;
    }
};
}

namespace {
// A chain of `pieces` straight pieces along the middle of the section: from the trailing edge, through
// the middles of vertical slices of the body, to the point of the middle line at x = front. Each piece
// must lie inside the body.
Carrier mid_line_carrier(const std::vector<Segment>& panels,double front,double te,int pieces) {
    if(pieces<1) throw std::invalid_argument("the sheet needs at least one piece");
    auto middle=[&](double x) {
        const SolidInterval solid=intersect_line(panels,x,true);
        if(!(solid.hi>solid.lo)) throw std::domain_error("the refined region's sheet found no body at a slice");
        return Z(x,(solid.lo+solid.hi)/2);
    };
    // A piece that crosses a wall leaves the body; its ends may touch only at the trailing edge.
    auto crosses=[&](Z a,Z b) {
        const Z d=b-a;
        for(const auto& panel:panels) {
            const Z e=panel.b-panel.a,f=panel.a-a;
            const double den=d.real()*e.imag()-d.imag()*e.real();
            if(den==0.) continue;
            const double t=(f.real()*e.imag()-f.imag()*e.real())/den,u=(f.real()*d.imag()-f.imag()*d.real())/den;
            if(t>1e-9 && t<1-1e-9 && u>=0 && u<=1) return true;
        }
        return false;
    };
    // Even pieces from the trailing edge to the front; a piece that leaves the body is halved, as
    // often as it takes, so a curved or cusped mean line keeps its sheet inside.
    std::vector<Z> chain{Z(te,0.)};
    for(int k=1;k<=pieces;++k) chain.push_back(middle(te-(te-front)*k/pieces));
    for(std::size_t k=0;k+1<chain.size();) {
        if(!crosses(chain[k],chain[k+1])) { ++k; continue; }
        if(chain.size()>std::size_t(pieces)*64) throw std::domain_error(
            "the refined region's sheet along the middle of the section leaves the body; give more points "
            "near the trailing edge, or check that the sides do not cross");
        chain.insert(chain.begin()+std::ptrdiff_t(k)+1,middle((chain[k].real()+chain[k+1].real())/2));
    }
    return Carrier(chain);
}

LiftingResult solve_in_frame(const Airfoil& whole,bool check_reconstruction,AirfoilField* field) {
    detail::NestedLayout layout{};
    const bool nested=whole.refined.has_value();
    const Airfoil c=nested ? refined_case(whole,layout) : whole;
    if(c.nx<16 || c.ny<16 || 1LL*c.nx*(c.ny+1LL)>2000000 ||
       !((!c.points.empty() || (c.scale>0 && c.offset>0 && c.offset<=0.3)) && c.speed>0 && c.density>0 &&
         c.area>0 && c.length>0 && c.residual_tol>0 && c.balance_tol>0) ||
       c.panels<32 || c.panels>16384 || (c.points.empty() ? c.panels%2!=0 : c.points.size()!=std::size_t(c.panels)) || std::abs(c.wake_angle)>pi/3 ||
       c.max_iterations<1) throw std::invalid_argument("unsupported Joukowski case parameters");
    const bool mapped=c.points.empty();
    const Section section=mapped ? joukowski_section(c) : point_section(c.points,c.nose_index);
    // With sides by index the chord line need not lie inside the body, so the refined region's
    // carrier flow lies along the middle of the section instead (`mid_line_carrier`). Its grids are
    // AMReX's, which hold no extra line through the nose; the faces below are not solved there.
    Grid g=grid(c,section.by_index && !nested ? std::optional<double>(section.front_y) : std::nullopt);
    // A face that crosses the wall twice has two pieces of fluid, which the uniform grid cannot hold.
    // The refined grids do not use these faces to solve, only to sum the circulation and the field.
    auto open=[&](SolidInterval solid,double a,double b) {
        if(nested && solid.hi>solid.lo && a<solid.lo && solid.hi<b) return b-a-(solid.hi-solid.lo);
        return open_length(solid,a,b);
    };
    if(section.by_index) {
        // The Kutta fit reads the cells within 5.5 cells of the edge and puts those below y=0 on
        // the lower side, as do the seam and the cut. Near the edge each wall must keep to its side.
        constexpr double reach=6.5;
        const Z tip(section.te,0.);
        for(std::size_t k=1;k<c.points.size();++k) {
            const Z p(c.points[k][0],c.points[k][1]);
            if(k==section.nose || std::abs(p-tip)>=reach*g.h) continue;
            if(k<section.nose ? !(p.imag()>0.) : !(p.imag()<0.)) throw std::invalid_argument(
                "airfoil points given with nose_index must keep the upper side above y=0 and the lower side below "
                "it within 6.5 cells of the trailing edge; geometry.frame trailing_edge_bisector turns the section "
                "so that they do, and a finer grid shortens that stretch");
        }
    }
    // `grid` adds a line at the chord unless one is within 1e-9 fine cells. The
    // nested grid has none to add, so its rows would no longer match.
    if(nested && g.ny!=c.ny)
        throw std::invalid_argument("with a refined region the chord line must lie on a coarse grid line");
    const int nx=g.nx,ny=g.ny,size=nx*ny;
    const bool focal_edges=c.wall_fit==WallFit::focal_edges;
    const bool any_focal_edges=focal_edges ||
        std::ranges::find(c.extra_wall_fits,WallFit::focal_edges)!=c.extra_wall_fits.end();
    if(mapped && any_focal_edges) throw std::invalid_argument("focal_edges needs an airfoil given by points");
    if(!mapped && (c.analytic_farfield || check_reconstruction))
        throw std::invalid_argument("an airfoil given by points has no exact flow");
    const auto& panels=section.panels;
    const double te=section.te,le=section.le;
    // Far-field terms are centred on the chord. The Joukowski airfoil keeps
    // its own origin, so its outputs do not change.
    const Z far_centre=mapped ? 0. : Z((le+te)/2,0.);
    for(const auto& panel:panels) {
        const Z b=panel.b;
        if(b.real()-g.x.front()<5*g.h || g.x.back()-b.real()<5*g.h ||
           b.imag()-g.y.front()<5*g.h || g.y.back()-b.imag()<5*g.h)
            throw std::invalid_argument(nested ? "the refined region must reach five fine cells beyond the airfoil"
                                               : "insufficient clearance around airfoil");
    }
    std::vector<SolidInterval> xs(nx+1),ys(ny+1),columns(nx);
    for(int i=0;i<=nx;++i) xs[i]=intersect_line(panels,g.x[i],true);
    for(int j=0;j<=ny;++j) ys[j]=intersect_line(panels,g.y[j],false);
    for(int i=0;i<nx;++i) columns[i]=intersect_line(panels,g.centre(i,0).real(),true);
    std::vector<detail::Row> rows(size);
    std::vector<double> bc0(size),bc1(size),jump(size),phi(size),unit(size);
    std::vector<int> gauge(size);
    std::vector<std::array<int,2>> link_jumps(size); // west -> cell, south -> cell
    struct OuterFace { int cell; double weight; Z point; };
    std::vector<OuterFace> outer;
    for(int j=0;j<ny;++j) for(int i=0;i<nx;++i) {
        int k=j*nx+i;
        Z z=g.centre(i,j);
        gauge[k]=branch_offset(z,te,c.wake_angle);
        phi[k]=c.speed*(z*std::polar(1.,-c.alpha)).real();
    }
    for(int j=0;j<ny;++j) for(int i=0;i<nx;++i) {
        int k=j*nx+i;
        Z z=g.centre(i,j);
        double dx=g.x[i+1]-g.x[i],dy=g.y[j+1]-g.y[j];
        auto link=[&](int other,double weight,double& slot,int horizontal_jump) {
            slot=weight; rows[k].diag+=weight; rows[other].diag+=weight;
            int trace_jump=horizontal_jump+gauge[k]-gauge[other];
            link_jumps[k][other==k-1?0:1]=trace_jump;
            double correction=weight*trace_jump;
            jump[k]+=correction; jump[other]-=correction;
        };
        auto bc=[&](Z face,double weight){
            auto value=potential_basis(face,c,c.analytic_farfield,far_centre);
            if(c.free_air && !nested) outer.push_back({k,weight,face});
            rows[k].boundary+=weight; rows[k].diag+=weight;
            bc0[k]+=weight*value[0];
            // Continue boundary data to the adjacent cell's local trace.
            bc1[k]+=weight*(value[1]+gauge[k]);
        };
        if(i) link(k-1,open(xs[i],g.y[j],g.y[j+1])/
                   (z.real()-g.centre(i-1,j).real()),rows[k].west,0);
        else bc({g.x[i],z.imag()},2*dy/dx);
        if(j) link(k-nx,open(ys[j],g.x[i],g.x[i+1])/
                   (z.imag()-g.centre(i,j-1).imag()),rows[k].south,
                   j==g.seam && g.x[i+1]>te && g.x[i]>le);
        else bc({z.real(),g.y[j]},2*dx/dy);
        if(i+1==nx) bc({g.x[i+1],z.imag()},2*dy/dx);
        if(j+1==ny) bc({z.real(),g.y[j+1]},2*dx/dy);
        rows[k].rhs=bc0[k];
    }
    LiftingResult out;
    apply_wall_flux(c,g,panels,rows,out);
    std::vector<double> normal_jump(nx);
    WakeLine path;
    const bool aligned=!c.wake_y.empty();
    if(aligned) path.deposit(c,te,g,rows,out);
    else out.viscous_wake_flux=apply_wake_flux(c,te,g,rows,normal_jump);
    Multipoles far;
    far.length=te-le;
    far.centre=far_centre;
    auto set_far=[&](const Multipoles& next) {
        for(const auto& f:outer) {
            const double change=f.weight*(next(f.point)-far(f.point));
            bc0[f.cell]+=change; rows[f.cell].rhs+=change;
        }
        far=next;
    };
    if(c.free_air) {
        Multipoles start=far;
        start.source=-(out.wall_flux+out.viscous_wake_flux)/c.density;
        // The outer faces already hold the uniform flow. A zero source adds nothing.
        set_far(start);
    }
    std::unique_ptr<detail::NestedGrid> nest;
    if(nested) {
        for(const auto& panel:panels) layout.body.push_back({panel.a.real(),panel.a.imag()});
        nest=detail::make_nested_grid(layout);
        out.refined_cells=size;
        out.refined_box={Point{c.lower[0],c.lower[1]},Point{c.upper[0],c.upper[1]}};
    }
    double interface_base=0.,interface_unit=0.;
    auto balance=[&](const detail::NestedSolve& s,double limit,double& mismatch) {
        detail::LinearBalance b;
        b.iterations=s.iterations;
        b.residual=s.residual*c.density;
        b.farfield_flux=s.outflow*c.density;
        b.imbalance=std::abs(b.farfield_flux);
        b.converged=s.converged && b.imbalance<=limit;
        mismatch=s.mismatch*c.density;
        return b;
    };
    auto solve_base=[&](std::vector<double>& field) {
        if(nested) return balance(nest->solve([&](double x,double y) {
            return potential_basis({x,y},c,c.analytic_farfield,far_centre)[0]+(c.free_air ? far({x,y}) : 0.);
        },{},c.residual_tol/(4*c.density),c.max_iterations,field),c.balance_tol/4,interface_base);
        return detail::solve_graph(rows,nx,field,bc0,c.density,out.wall_flux+out.viscous_wake_flux,
                                   c.residual_tol/4,c.balance_tol/4,c.max_iterations);
    };
    auto base=solve_base(phi);
    const auto base_rows=c.free_air ? rows : std::vector<detail::Row>{};
    for(int k=0;k<size;++k) rows[k].rhs=bc1[k]+jump[k];
    double circulation_scale=c.speed*(te-le);
    detail::LinearBalance vortex;
    if(nested) {
        // The carrier flow holds the whole jump. The grids only see the rest,
        // which is continuous where the wake leaves the refined region.
        // With sides found from y=0, any point of the chord between nose and trailing edge is
        // inside the airfoil. With sides by index the chord may leave the body, so the sheet runs
        // along the middle of the section. A very blunt or flat nose puts the focus outside, or nowhere.
        double front=nose_focus(section).point.real();
        if(!(front>le && front<le+.25*(te-le))) front=le+.02*(te-le);
        const Carrier carrier=section.by_index ? mid_line_carrier(panels,front,te,8) : Carrier(Z(front,0.),Z(te,0.));
        vortex=balance(nest->solve([&](double x,double y) {
            return potential_basis({x,y},c,c.analytic_farfield,far_centre)[1]-carrier.potential({x,y});
        },[&](double x,double y) { return carrier.stream({x,y}); },
            c.residual_tol/(4*circulation_scale*c.density),c.max_iterations,unit),c.balance_tol/(4*circulation_scale),interface_unit);
        for(int j=0;j<ny;++j) for(int i=0;i<nx;++i) unit[j*nx+i]+=carrier.potential(g.centre(i,j));
    } else vortex=detail::solve_graph(rows,nx,unit,bc1,c.density,0,c.residual_tol/(4*circulation_scale),
                                    c.balance_tol/(4*circulation_scale),c.max_iterations);
    for(int k=0;k<size;++k) unit[k]-=gauge[k]; // horizontal trace for sampling

    // Behind a symmetric cusp a non-Kutta solution has v ~ A/sqrt(s). Extrapolate
    // sqrt(s)*v to s=0, eliminating its linear term.
    out.trailing_angle=section.trailing_angle;
    int i=int(std::upper_bound(g.x.begin(),g.x.end(),te)-g.x.begin());
    const bool sourced=!(c.wall_normal_speed.empty() && c.wake_normal_speed.empty());
    const auto edge_sources=mapped || !(sourced || any_focal_edges)
        ? std::optional<EdgeSources>{} : sources_at_edge(c,section,g,path.nodes);
    auto kutta=[&](const std::vector<double>& field,double sheet,bool forced) {
        if(!mapped) return edge_singularity(section,g,field,columns,sheet,
                                            forced && sourced ? &*edge_sources : nullptr);
        auto sample=[&](int col) {
            int north=g.seam*nx+col;
            const double slope=(field[north]-field[north-nx]-sheet)/
                               (g.centre(col,g.seam).imag()-g.centre(col,g.seam-1).imag());
            // The secant weights v+ and v- by the two center distances.
            // Kutta requires their mean. The unit vortex has no source.
            if(!forced) return slope;
            return slope+(aligned ? path.mean_correction(col,g.seam)
                                  : (upper_weight(g)-0.5)*normal_jump[col]);
        };
        double s1=g.centre(i,g.seam).real()-te,s2=g.centre(i+2,g.seam).real()-te;
        return (s2*std::sqrt(s1)*sample(i)-s1*std::sqrt(s2)*sample(i+2))/(s2-s1);
    };
    const double response=kutta(unit,1,false);
    if(std::abs(response)<1e-12) throw std::domain_error("singular Kutta response");
    out.circulation=-kutta(phi,0,true)/response;
    if(c.free_air) {
        // Green's identity with the harmonic function (z/L)^n picks the decaying
        // term c_n on any contour around the body and wake. Update the outer
        // boundary with it until both agree.
        auto measure=[&] {
            constexpr int margin=2;
            Multipoles next=far;
            next.c.fill(0.);
            auto trace=[&](int col,int j) {
                const int k=j*nx+col;
                const Z z=g.centre(col,j);
                const auto free=potential_basis(z,c,false,far_centre);
                return phi[k]+out.circulation*unit[k]-free[0]-out.circulation*free[1];
            };
            auto link=[&](int ic,int jc,int io,int jo,double weight) {
                const double in=trace(ic,jc),ex=trace(io,jo);
                const Z zi=(g.centre(ic,jc)-far.centre)/far.length,zo=(g.centre(io,jo)-far.centre)/far.length;
                Z pi_n=1.,po_n=1.;
                for(int n=1;n<=Multipoles::order;++n) {
                    pi_n*=zi; po_n*=zo;
                    next.c[n-1]+=weight*(in*po_n-ex*pi_n)/(tau*n);
                }
            };
            for(int j=margin;j<ny-margin;++j) {
                const double dy=g.y[j+1]-g.y[j],dx=g.x[1]-g.x[0];
                link(margin,j,margin-1,j,dy/dx);
                link(nx-1-margin,j,nx-margin,j,dy/dx);
            }
            for(int col=margin;col<nx-margin;++col) {
                const double dx=g.x[col+1]-g.x[col];
                link(col,margin,col,margin-1,dx/(g.centre(col,margin).imag()-g.centre(col,margin-1).imag()));
                link(col,ny-1-margin,col,ny-margin,
                     dx/(g.centre(col,ny-margin).imag()-g.centre(col,ny-1-margin).imag()));
            }
            return next;
        };
        rows=base_rows;
        std::vector<Z> far_points;
        for(const auto& f:outer) far_points.push_back(f.point);
        if(nested) for(const double x:{layout.lower[0],0.,layout.upper[0]}) for(const double y:{layout.lower[1],0.,layout.upper[1]})
            if(x!=0. || y!=0.) far_points.push_back({x,y});
        // Each update shrinks the change about tenfold, down to the noise left by
        // the linear solver's tolerance. Stop there, or once it is negligible.
        double previous=INFINITY;
        for(bool settled=false;!settled;) {
            if(++out.farfield_updates>40) throw std::domain_error("far field did not settle");
            const Multipoles next=measure();
            double change=0;
            for(const auto& z:far_points) change=std::max(change,std::abs(next(z)-far(z)));
            settled=change<=1e-8*circulation_scale || (change<=1e-6*circulation_scale && change>.5*previous);
            previous=change;
            out.farfield_change=change;
            set_far(next);
            const auto step=solve_base(phi);
            const int before=base.iterations;
            base=step; base.iterations+=before;
            out.circulation=-kutta(phi,0,true)/response;
        }
    }
    for(int k=0;k<size;++k) phi[k]+=out.circulation*unit[k];
    if(aligned) path.sample(c,g,phi,out);
    else sample_wake(c,te,g,phi,normal_jump,out);
    // Integrate the numerical velocity on a closed Cartesian contour. Recover
    // the oriented velocity increment from the actual jump on each stored link.
    auto increment=[&](int k,int axis) {
        int other=k-(axis?nx:1);
        return phi[k]-phi[other]+out.circulation*(gauge[k]-gauge[other]-link_jumps[k][axis]);
    };
    if(field) {
        field->x_faces=g.x;
        field->y_faces=g.y;
        for(auto& x:field->x_faces) x+=c.center[0];
        for(auto& y:field->y_faces) y+=c.center[1];
        field->body.clear();
        for(const auto& panel:panels) field->body.push_back({panel.a.real()+c.center[0],panel.a.imag()+c.center[1]});
        field->cells.assign(size,FieldCell{});
        // Recover gradients from the same open links and branch jumps as
        // the circulation integral. A covered face contributes no sample.
        auto outside=[&](Z face) {
            auto basis=potential_basis(face,c,c.analytic_farfield,far_centre);
            return basis[0]+out.circulation*basis[1]+(c.free_air ? far(face) : 0.);
        };
        const double w=upper_weight(g);
        for(int j=0;j<ny;++j) for(int col=0;col<nx;++col) {
            const int k=j*nx+col;
            auto& cell=field->cells[k];
            const Z z=g.centre(col,j);
            const double dx=g.x[col+1]-g.x[col],dy=g.y[j+1]-g.y[j];
            const double west=open(xs[col],g.y[j],g.y[j+1])/dy;
            const double east=open(xs[col+1],g.y[j],g.y[j+1])/dy;
            const double south=open(ys[j],g.x[col],g.x[col+1])/dx;
            const double north=open(ys[j+1],g.x[col],g.x[col+1])/dx;
            cell.open_west=west;
            cell.open_south=south;
            cell.active=west+east+south+north>0;
            cell.fluid_center=!(z.imag()>columns[col].lo && z.imag()<columns[col].hi);
            if(!cell.active) continue;
            cell.potential=phi[k];
            if(!cell.fluid_center || west+east==0 || south+north==0) continue;
            // The cells beyond a refined region are coarse and not stored here.
            if(nested && (col==0 || j==0 || col+1==nx || j+1==ny)) continue;
            const double uw=col ? increment(k,0)/dx : (phi[k]-outside({g.x[0],z.imag()}))/(.5*dx);
            const double ue=col+1<nx ? increment(k+1,0)/dx : (outside({g.x[nx],z.imag()})-phi[k])/(.5*dx);
            double vs=j ? increment(k,1)/(z.imag()-g.centre(col,j-1).imag())
                        : (phi[k]-outside({z.real(),g.y[0]}))/(.5*dy);
            double vn=j+1<ny ? increment(k+nx,1)/(g.centre(col,j+1).imag()-z.imag())
                             : (outside({z.real(),g.y[ny]})-phi[k])/(.5*dy);
            // The seam secant straddles the wake source. Recover its two
            // one-sided normal velocities before averaging to each center.
            if(j==g.seam) vs+=w*normal_jump[col];
            if(j+1==g.seam) vn-=(1-w)*normal_jump[col];
            if(aligned) for(const auto& s:path.sources[col]) {
                if(j==s.upper) vs+=s.weight*s.jump;
                if(j+1==s.upper) vn-=(1-s.weight)*s.jump;
            }
            cell.u=(west*uw+east*ue)/(west+east);
            cell.v=(south*vs+north*vn)/(south+north);
            cell.cp=1-(cell.u*cell.u+cell.v*cell.v)/(c.speed*c.speed);
            cell.has_velocity=true;
        }
    }
    for(int col=2;col<=nx-2;++col)
        out.contour_circulation+=increment((ny-2)*nx+col,0)-increment(nx+col,0);
    for(int row=2;row<=ny-2;++row)
        out.contour_circulation+=increment(row*nx+1,1)-increment(row*nx+nx-2,1);
    out.wake_jump_residual=std::abs(out.contour_circulation-out.circulation);
    out.kutta_residual=std::abs(kutta(phi,out.circulation,true));
    out.iterations=base.iterations+vortex.iterations;
    out.farfield_flux=base.farfield_flux+out.circulation*vortex.farfield_flux;
    out.imbalance=std::abs(out.farfield_flux+out.wall_flux+out.viscous_wake_flux);
    // Triangle bound on the coupled field residual, in integrated mass units.
    out.residual=base.residual+std::abs(out.circulation)*vortex.residual;
    out.interface_imbalance=interface_base+std::abs(out.circulation)*interface_unit;
    out.converged=base.converged && vortex.converged && out.imbalance<=c.balance_tol &&
                  out.interface_imbalance<=c.balance_tol &&
                  out.residual<=c.residual_tol &&
                  out.kutta_residual<=1e-10*c.speed*std::sqrt(te-le) &&
                  out.wake_jump_residual<=1e-10*circulation_scale;
    out.exact_circulation=mapped ? 2*tau*c.speed*c.scale*(1+c.offset)*std::sin(c.alpha) : std::nan("");
    std::vector<double> exact_phi;
    if(check_reconstruction) {
        exact_phi.resize(size);
        out.leading_samples.resize(panels.size());
        for(int j=0;j<ny;++j) for(int col=0;col<nx;++col) {
            Z z=g.centre(col,j);
            if(z.imag()>columns[col].lo && z.imag()<columns[col].hi) continue;
            auto basis=potential_basis(z,c,true);
            exact_phi[j*nx+col]=basis[0]+out.exact_circulation*basis[1];
        }
    }
    auto is_focal=[](WallFit fit) { return fit==WallFit::focal_nose || fit==WallFit::focal_edges; };
    const NoseFocus focus=is_focal(c.wall_fit) || std::ranges::any_of(c.extra_wall_fits,is_focal)
        ? nose_focus(section) : NoseFocus{};
    SightLine sight{panels,te,{}};
    // `speeds` is empty for the exact field, whose wall is impermeable.
    auto wall_speed=[&](std::size_t index,const std::vector<double>& field,double kappa,
                        const std::vector<double>& speeds,std::vector<NoseSample>* trace=nullptr,
                        std::optional<WallFit> other=std::nullopt) {
        const WallFit fit=other.value_or(c.wall_fit);
        const bool focal=is_focal(fit),edges=fit==WallFit::focal_edges;
        const auto& panel=panels[index];
        const double un=speeds.empty()?0.:speeds[index];
        const double aft=surface_velocity(panel,g,field,columns,kappa,
            focal?WallFit::tapered_shared_nose:fit,le,te-le,un,trace,section.by_index ? &sight : nullptr,index);
        const Z mid=(panel.a+panel.b)/2.;
        if(edges) {
            // Within three cells of the trailing edge, and fading out by six.
            const double tail=smoothstep((6.-std::abs(mid-te)/g.h)/3.);
            if(tail>0.) return std::lerp(aft,trailing_velocity(section,index,g,field,columns,out.circulation,*edge_sources),tail);
        }
        const double blend=focal ? nose_blend((mid.real()-le)/(te-le)) : 0.;
        if(blend==0.) return aft;
        return std::lerp(aft,focal_velocity(panels,index,g,field,columns,focus,speeds),blend);
    };
    double fx=0,fy=0,perimeter=0;
    for(std::size_t index=0;index<panels.size();++index) {
        const auto& panel=panels[index];
        Z mid=(panel.a+panel.b)/2., edge=panel.b-panel.a;
        double curvature=wall_curvature(panels,index);
        std::vector<NoseSample>* trace=nullptr;
        const auto half=section.nose;
        if(check_reconstruction && (mid.real()-le<.1*(te-le) || index==half-1 || index==half))
            trace=&out.leading_samples[index];
        const double un=c.wall_normal_speed.empty()?0.:c.wall_normal_speed[index];
        double ut=wall_speed(index,phi,curvature,c.wall_normal_speed,trace);
        out.extra_wall_speeds.resize(c.extra_wall_fits.size());
        for(std::size_t k=0;k<c.extra_wall_fits.size();++k)
            out.extra_wall_speeds[k].push_back(wall_speed(index,phi,curvature,c.wall_normal_speed,nullptr,c.extra_wall_fits[k]));
        if(trace) for(auto& sample:*trace) sample.exact_phi=exact_phi[sample.cell];
        if(trace && (index==half-1 || index==half))
            out.nose_samples[index-(half-1)]=*trace;
        double cp=1-std::pow(ut/c.speed,2)-std::pow(un/c.speed,2);
        if(check_reconstruction) {
            auto fit_cp=[&](const std::vector<double>& field,double kappa,const std::vector<double>& speeds) {
                const double vn=speeds.empty()?0.:speeds[index];
                return 1-std::pow(wall_speed(index,field,kappa,speeds)/c.speed,2)-std::pow(vn/c.speed,2);
            };
            out.reconstruction.push_back({fit_cp(phi,0.,c.wall_normal_speed),fit_cp(exact_phi,0.,{}),
                                          fit_cp(exact_phi,curvature,{})});
        }
        double exact_cp=std::nan("");
        if(mapped) {
            Z w=std::polar(1+c.offset,panel.theta), zeta=w-c.offset;
            Z derivative=c.speed*(std::polar(1.,-c.alpha)-std::polar(1.,c.alpha)*
                         std::pow(1+c.offset,2)/(w*w))+Z(0,out.exact_circulation)/(tau*c.scale*w);
            exact_cp=1-std::norm(derivative/(1.-1./(zeta*zeta)))/(c.speed*c.speed);
        }
        double dfx=-cp*edge.imag()/c.area,dfy=cp*edge.real()/c.area;
        fx+=dfx; fy+=dfy;
        double x=mid.real()+c.center[0],y=mid.imag()+c.center[1];
        out.moment+=((x-c.origin[0])*dfy-(y-c.origin[1])*dfx)/c.length;
        out.surface.push_back({{x,y},panel.theta,ut,cp,exact_cp,
                               {panel.a.real()+c.center[0],panel.a.imag()+c.center[1]}});
        out.cp_rms+=std::abs(edge)*std::pow(cp-exact_cp,2); perimeter+=std::abs(edge);
    }
    out.cp_rms=std::sqrt(out.cp_rms/perimeter);
    out.lift=fy*std::cos(c.alpha)-fx*std::sin(c.alpha);
    out.drag=fx*std::cos(c.alpha)+fy*std::sin(c.alpha);
    return out;
}
}

LiftingResult solve_airfoil(const Airfoil& c,bool check_reconstruction,AirfoilField* field) {
    if(c.frame==AirfoilFrame::chord) {
        if(c.nose_index<0) return solve_in_frame(c,check_reconstruction,field);
        try { return solve_in_frame(c,check_reconstruction,field); }
        catch(const std::domain_error& e) {
            const std::string what=e.what();
            if(what.find("airfoil slice")==std::string::npos && what.find("fluid intervals")==std::string::npos) throw;
            throw std::domain_error(what+". If both walls of a thin, drooped trailing edge cross one grid line here, "
                                    "geometry.frame trailing_edge_bisector keeps them apart");
        }
    }
    if(c.points.empty() || c.nose_index<0)
        throw std::invalid_argument("the trailing_edge_bisector frame needs points and nose_index");
    // Wall and wake speeds need no turn: each is a speed normal to its panel or wake interval.
    // The wake, straight or given by its heights, leaves the edge along the bisector.
    // The field stays on the grid of the solve, in the turned frame, with the turn given.
    const std::size_t n=c.points.size();
    if(n<16) throw std::invalid_argument("expected at least eight panels per side");
    auto at=[&](std::size_t k) { return Z(c.points[k][0],c.points[k][1]); };
    const Z te=at(0);
    if(!(std::abs(at(1)-te)>0) || !(std::abs(at(n-1)-te)>0)) throw std::invalid_argument("repeated airfoil point");
    // Both walls run from the trailing edge into the body; their mean direction is the bisector.
    const Z walls=(at(1)-te)/std::abs(at(1)-te)+(at(n-1)-te)/std::abs(at(n-1)-te);
    if(!(std::abs(walls)>0)) throw std::invalid_argument("the trailing-edge walls must not point apart");
    const double turn=-std::arg(-walls); // turns the bisector onto the -x axis
    if(std::abs(turn)>pi/4) throw std::invalid_argument("the trailing-edge bisector is more than 45 degrees off the chord");
    const Z spin=std::polar(1.,turn),pivot=te+Z(c.center[0],c.center[1]);
    Airfoil turned=c;
    turned.frame=AirfoilFrame::chord;
    for(std::size_t k=1;k<n;++k) {
        const Z p=te+(at(k)-te)*spin;
        turned.points[k]={p.real(),p.imag()};
    }
    turned.alpha=c.alpha+turn;
    // A refined region is a box of the case. Its cells must be lines of the turned grid, so it
    // becomes the smallest box of that grid that holds it turned with the section.
    if(c.refined) {
        Point lower{INFINITY,INFINITY},upper{-INFINITY,-INFINITY};
        for(const double x:{c.refined->lower[0],c.refined->upper[0]}) for(const double y:{c.refined->lower[1],c.refined->upper[1]}) {
            const Z corner=pivot+(Z(x,y)-pivot)*spin;
            lower={std::min(lower[0],corner.real()),std::min(lower[1],corner.imag())};
            upper={std::max(upper[0],corner.real()),std::max(upper[1],corner.imag())};
        }
        turned.refined=RefinedRegion{lower,upper};
    }
    const Z origin=pivot+(Z(c.origin[0],c.origin[1])-pivot)*spin;
    turned.origin={origin.real(),origin.imag()};
    LiftingResult out=solve_in_frame(turned,check_reconstruction,field);
    if(field) { field->frame_angle=turn; field->frame_pivot={pivot.real(),pivot.imag()}; }
    const Z back=std::conj(spin);
    auto undo=[&](Point& p) { const Z q=pivot+(Z(p[0],p[1])-pivot)*back; p={q.real(),q.imag()}; };
    for(auto& s:out.surface) { undo(s.position); undo(s.panel_start); }
    out.frame_angle=turn;
    out.frame_pivot={pivot.real(),pivot.imag()};
    return out;
}
}
