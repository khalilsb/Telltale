#include "nested_grid.hpp"
#include <AMReX.H>
#include <AMReX_EB2.H>
#include <AMReX_EBFabFactory.H>
#include <AMReX_EBMultiFabUtil.H>
#include <AMReX_MLEBABecLap.H>
#include <AMReX_MLMG.H>
#include <AMReX_ParmParse.H>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace aero::detail {
namespace {
using namespace amrex;

// AMReX keeps global state. Start it on first use and stop it at exit.
void start_amrex() {
    struct Session {
        Session() {
            int argc=1;
            char name[]="telltale";
            char* names[]={name,nullptr};
            char** argv=names;
            amrex::Initialize(argc,argv,false,MPI_COMM_WORLD,[] {
                ParmParse pp("amrex");
                pp.add("throw_exception",1);
                pp.add("signal_handling",0);
                pp.add("verbose",0);
                pp.add("the_arena_init_size",0);
            });
        }
        ~Session() { amrex::Finalize(); }
    };
    static Session session;
}

// Signed distance to the wall polygon, positive inside the body. Away from the
// body only the sign matters, so return the distance to a box around it. That
// keeps the geometry's cost from growing with panels times the whole grid.
struct Body {
    std::shared_ptr<const std::vector<Point>> points;
    double left,right,bottom,top;
    explicit Body(const std::vector<Point>& wall)
        : points(std::make_shared<const std::vector<Point>>(wall)),left(INFINITY),right(-INFINITY),bottom(INFINITY),top(-INFINITY) {
        for(const auto& p:wall) {
            left=std::min(left,p[0]); right=std::max(right,p[0]);
            bottom=std::min(bottom,p[1]); top=std::max(top,p[1]);
        }
        const double margin=.01*(right-left);
        left-=margin; right+=margin; bottom-=margin; top+=margin;
    }
    Real operator()(const RealArray& p) const {
        const double dx=std::max({left-p[0],0.,p[0]-right}),dy=std::max({bottom-p[1],0.,p[1]-top});
        if(dx>0 || dy>0) return -std::hypot(dx,dy);
        const auto& v=*points;
        double nearest=INFINITY;
        bool inside=false;
        for(std::size_t i=0,j=v.size()-1;i<v.size();j=i++) {
            const double ax=v[j][0],ay=v[j][1],ex=v[i][0]-ax,ey=v[i][1]-ay;
            const double t=std::clamp(((p[0]-ax)*ex+(p[1]-ay)*ey)/(ex*ex+ey*ey),0.,1.);
            nearest=std::min(nearest,std::hypot(p[0]-ax-t*ex,p[1]-ay-t*ey));
            if((v[i][1]>p[1])!=(ay>p[1]) && p[0]<ax+(p[1]-ay)/ey*ex) inside=!inside;
        }
        return inside ? nearest : -nearest;
    }
};

class AmrexGrid final : public NestedGrid {
    static constexpr int levels=2;
    Vector<Geometry> geom;
    Vector<BoxArray> grids;
    Vector<DistributionMapping> maps;
    Vector<std::unique_ptr<EBFArrayBoxFactory>> factory;
    Box region; // refined region in fine cells
    const EB2::IndexSpace* shapes{};

    void check_body(const std::vector<Point>& body) const {
        double polygon=0,left=INFINITY,right=-INFINITY;
        for(std::size_t i=0,j=body.size()-1;i<body.size();j=i++) {
            polygon+=(body[j][0]*body[i][1]-body[i][0]*body[j][1])/2;
            left=std::min(left,body[i][0]); right=std::max(right,body[i][0]);
        }
        for(int l=0;l<levels;++l) {
            const double h=geom[l].CellSize(0);
            double solid=0,first=INFINITY,last=-INFINITY;
            for(MFIter mfi(grids[l],maps[l]); mfi.isValid(); ++mfi) {
                const auto volume=factory[l]->getVolFrac().const_array(mfi);
                LoopOnCpu(mfi.validbox(),[&](int i,int j,int k) {
                    if(volume(i,j,k)>=1) return;
                    solid+=(1-volume(i,j,k))*h*geom[l].CellSize(1);
                    const double x=geom[l].ProbLo(0)+i*h;
                    first=std::min(first,x); last=std::max(last,x+h);
                });
            }
            // A thin edge between grid points disappears without a warning.
            if(std::abs(solid-std::abs(polygon))>.05*std::abs(polygon) || first>left+h || last<right-h)
                throw std::domain_error("the grid lost part of the airfoil: refine it or move the body");
        }
    }
public:
    explicit AmrexGrid(const NestedLayout& in) {
        start_amrex();
        const RealBox box({in.lower[0],in.lower[1]},{in.upper[0],in.upper[1]});
        Box domain(IntVect(0),IntVect(in.cells[0]-1,in.cells[1]-1));
        const Box inner(IntVect(in.lo[0],in.lo[1]),IntVect(in.hi[0]-1,in.hi[1]-1));
        region=refine(inner,2);
        for(int l=0;l<levels;++l) {
            geom.push_back(Geometry(domain,box,CoordSys::cartesian,{0,0}));
            BoxArray cells(l ? inner : domain);
            cells.maxSize(64);
            if(l) cells.refine(2);
            grids.push_back(cells);
            maps.emplace_back(cells);
            domain.refine(2);
        }
        // Each level takes its geometry from the shape. Deriving the coarse one
        // from the fine cells can fail even for smooth bodies.
        const Body body(in.body);
        try {
            EB2::Build(EB2::makeShop(body),geom.back(),levels-1,levels-1+30,4,false);
        } catch(const std::exception& e) {
            // AMReX holds one wall piece per face. Where a thin edge meets a face more than twice,
            // as on large cells at a cusped trailing edge, it stops; covering those cells instead
            // would change the body without a word.
            if(std::string(e.what()).find("more than 2 cuts")!=std::string::npos) throw std::domain_error(
                "the refined region's grid meets the wall more than twice on one face, as at a thin "
                "trailing edge on large cells; use more cells");
            throw;
        }
        for(int l=0;l<levels;++l)
            factory.push_back(makeEBFabFactory(geom[l],grids[l],maps[l],{2,2,2},EBSupport::full));
        shapes=&EB2::IndexSpace::top();
        check_body(in.body);
    }
    // The multigrid solver takes its own coarse geometry from `shapes`.
    ~AmrexGrid() override {
        factory.clear();
        EB2::IndexSpace::erase(const_cast<EB2::IndexSpace*>(shapes));
    }
    AmrexGrid(const AmrexGrid&)=delete;
    AmrexGrid& operator=(const AmrexGrid&)=delete;

    NestedSolve solve(const Function& boundary,const Function& stream,double residual_tol,
                      int max_iterations,std::vector<double>& refined) override {
        Vector<MultiFab> phi(levels),rhs(levels),zero(levels);
        Vector<Array<MultiFab,2>> one(levels),flux(levels);
        for(int l=0;l<levels;++l) {
            const auto dx=geom[l].CellSizeArray();
            const auto lo=geom[l].ProbLoArray(),hi=geom[l].ProbHiArray();
            const Box domain=geom[l].Domain();
            phi[l].define(grids[l],maps[l],1,1,MFInfo(),*factory[l]);
            rhs[l].define(grids[l],maps[l],1,0,MFInfo(),*factory[l]);
            zero[l].define(grids[l],maps[l],1,0,MFInfo(),*factory[l]);
            rhs[l].setVal(0.); zero[l].setVal(0.);
            for(int d=0;d<2;++d) {
                const auto faces=convert(grids[l],IntVect::TheDimensionVector(d));
                one[l][d].define(faces,maps[l],1,0,MFInfo(),*factory[l]);
                one[l][d].setVal(1.);
                flux[l][d].define(faces,maps[l],1,0,MFInfo(),*factory[l]);
            }
            const auto area=factory[l]->getAreaFrac();
            const auto centre=factory[l]->getFaceCent();
            for(MFIter mfi(phi[l]);mfi.isValid();++mfi) {
                const auto p=phi[l].array(mfi);
                LoopOnCpu(mfi.fabbox(),[&](int i,int j,int k) {
                    double x=lo[0]+(i+.5)*dx[0],y=lo[1]+(j+.5)*dx[1];
                    const bool outside=!domain.contains(IntVect(i,j));
                    // Ghost cells hold the value on the box face itself.
                    if(i<domain.smallEnd(0)) x=lo[0];
                    if(i>domain.bigEnd(0)) x=hi[0];
                    if(j<domain.smallEnd(1)) y=lo[1];
                    if(j>domain.bigEnd(1)) y=hi[1];
                    p(i,j,k)=outside ? boundary(x,y) : 0.;
                });
                if(!stream || !area[0]->ok(mfi)) continue;
                const auto ax=area[0]->const_array(mfi),ay=area[1]->const_array(mfi);
                const auto cx=centre[0]->const_array(mfi),cy=centre[1]->const_array(mfi);
                const auto volume=factory[l]->getVolFrac().const_array(mfi);
                const auto flag=factory[l]->getMultiEBCellFlagFab()[mfi].const_array();
                const auto b=rhs[l].array(mfi);
                // Volume flux of the given flow through the open part of a face.
                auto through_x=[&](int i,int j,int k) {
                    const double x=lo[0]+i*dx[0],y=lo[1]+(j+.5+cx(i,j,k))*dx[1],half=.5*ax(i,j,k)*dx[1];
                    return half>0 ? stream(x,y+half)-stream(x,y-half) : 0.;
                };
                auto through_y=[&](int i,int j,int k) {
                    const double x=lo[0]+(i+.5+cy(i,j,k))*dx[0],y=lo[1]+j*dx[1],half=.5*ay(i,j,k)*dx[0];
                    return half>0 ? stream(x-half,y)-stream(x+half,y) : 0.;
                };
                LoopOnCpu(mfi.validbox(),[&](int i,int j,int k) {
                    if(!flag(i,j,k).isSingleValued()) return;
                    const double out=through_x(i+1,j,k)-through_x(i,j,k)+through_y(i,j+1,k)-through_y(i,j,k);
                    b(i,j,k)=out/(volume(i,j,k)*dx[0]*dx[1]);
                });
            }
        }
        MLEBABecLap op(geom,grids,maps,LPInfo(),GetVecOfConstPtrs(factory));
        op.setDomainBC({LinOpBCType::Dirichlet,LinOpBCType::Dirichlet},
                       {LinOpBCType::Dirichlet,LinOpBCType::Dirichlet});
        op.setScalars(0.,1.);
        for(int l=0;l<levels;++l) {
            op.setLevelBC(l,&phi[l]);
            op.setACoeffs(l,zero[l]);
            op.setBCoeffs(l,GetArrOfConstPtrs(one[l]));
        }
        MLMG solver(op);
        solver.setMaxIter(max_iterations);
        solver.setVerbose(0);
        solver.setThrowException(true);
        const double cell=geom.back().CellSize(0)*geom.back().CellSize(1);
        NestedSolve out;
        // AMReX measures the residual per unit area. The coarse cells are four times larger.
        // It throws at the iteration limit and leaves its last field in `phi`.
        try {
            solver.solve(GetVecOfPtrs(phi),GetVecOfConstPtrs(rhs),0.,residual_tol/(4*cell));
            out.converged=true;
        } catch(const MLMG::error&) {}
        out.iterations=solver.getNumIters();
        out.residual=solver.getFinalResidual()*4*cell;
        solver.getFluxes(GetVecOfArrOfPtrs(flux),MLMG::Location::FaceCentroid);

        // AMReX leaves the coarse flux on the region's edge as it was. Use the
        // sum of the fine fluxes there, then balance the coarse cells outside.
        EB_average_down_faces(GetArrOfConstPtrs(flux[1]),GetArrOfPtrs(flux[0]),2,0);
        const Box domain=geom[0].Domain(),inner=coarsen(region,2);
        const double width=geom[0].CellSize(0),height=geom[0].CellSize(1);
        for(MFIter mfi(phi[0]);mfi.isValid();++mfi) {
            const auto u=flux[0][0].const_array(mfi),v=flux[0][1].const_array(mfi);
            LoopOnCpu(mfi.validbox(),[&](int i,int j,int k) {
                if(i==domain.smallEnd(0)) out.outflow-=u(i,j,k)*height;
                if(i==domain.bigEnd(0)) out.outflow+=u(i+1,j,k)*height;
                if(j==domain.smallEnd(1)) out.outflow-=v(i,j,k)*width;
                if(j==domain.bigEnd(1)) out.outflow+=v(i,j+1,k)*width;
                if(inner.contains(IntVect(i,j))) return;
                out.mismatch=std::max(out.mismatch,std::abs((u(i+1,j,k)-u(i,j,k))*height+(v(i,j+1,k)-v(i,j,k))*width));
            });
        }
        const int nx=region.length(0);
        refined.assign(region.numPts(),0.);
        for(MFIter mfi(phi[1]);mfi.isValid();++mfi) {
            const auto p=phi[1].const_array(mfi);
            LoopOnCpu(mfi.validbox(),[&](int i,int j,int k) {
                refined[std::size_t(j-region.smallEnd(1))*nx+(i-region.smallEnd(0))]=p(i,j,k);
            });
        }
        return out;
    }
};
}
std::unique_ptr<NestedGrid> make_nested_grid(const NestedLayout& layout) {
    return std::make_unique<AmrexGrid>(layout);
}
}
