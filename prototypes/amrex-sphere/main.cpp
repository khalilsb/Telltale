// Issue #19: does AMReX do what Telltale's refined grid and finite wing need?
//
// Potential flow past a sphere of radius R in a uniform stream U along x:
//     phi = x (1 + R^3 / (2 r^3)),  surface speed 1.5 U sin(theta).
// The box faces hold the exact potential (Dirichlet), the sphere has no normal
// flux (AMReX's default embedded-boundary condition), and an optional second
// level refines a box around the sphere by 2. The program reports the error of
// the cell-centred potential, the error of a surface speed reconstructed here
// (not by AMReX), mass through the coarse-fine boundary, solver iterations,
// time and peak memory, as one JSON object on stdout.
//
// geometry=cylinder is the circulation G about a circular cylinder along y,
//     phi = G theta / (2 pi),
// which jumps by G across the half plane z = 0, x > 0, as a wake does. The jump
// enters as a right-hand side on the cells either side of that plane, since
// AMReX has no jump condition of its own.
//
// geometry=plate and geometry=wedge build a body thinner than a cell, to see
// what AMReX does with cells that the wall cuts twice.
#include <AMReX.H>
#include <AMReX_EB2.H>
#include <AMReX_EB2_IF_Box.H>
#include <AMReX_EB2_IF_Cylinder.H>
#include <AMReX_EB2_IF_Plane.H>
#include <AMReX_EB2_IF_Sphere.H>
#include <AMReX_EB2_IF_Intersection.H>
#include <AMReX_EBFabFactory.H>
#include <AMReX_EBMultiFabUtil.H>
#include <AMReX_MLEBABecLap.H>
#include <AMReX_MLMG.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#include <psapi.h>
#endif

using namespace amrex;

namespace {
double peak_memory_mb() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pmc{};
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc)))
        return pmc.PeakWorkingSetSize/1048576.;
#endif
    return -1;
}

struct Settings {
    int n = 32;                 // coarse cells per side
    int levels = 2;             // 1: single level, 2: one refined level
    Real half = 1.;             // box is [-half, half]^3, shifted
    Real radius = .25;
    std::array<Real,3> shift{0., 0., 0.};  // grid shift, fraction of a coarse cell
    Real circulation = 1.;      // geometry=cylinder
    int fit_only = 0;           // 1: give the wall-speed fit the exact potential, to see its own error
    int fade = 0;               // 1: fade the jump out before the refined boundary
    int span = 1;               // cylinder refined along its whole length
    Real tol = 1e-10;
    int max_grid = 32;
    int coarsen = 1;            // 0 builds the coarse geometry from the shape, not from the fine cells
    std::string geometry = "sphere";
    Real thickness = .2;        // plate thickness in finest cells, or wedge half-angle tangent
};

Real exact_phi(Real x, Real y, Real z, Real R) {
    const Real r2 = x*x+y*y+z*z, r = std::sqrt(r2);
    return x*(1+R*R*R/(2*r2*r));
}

// Blend that fades the jump out before the refined box ends at x = 0.5 (option
// `fade`). The solver then works with psi = phi - G w(x) below the plane z = 0,
// which is continuous at the refined boundary. `slope` is dw/dx.
constexpr Real fade_from = .27, fade_to = .43;
Real blend(Real x) {
    const Real t = std::clamp((x-fade_from)/(fade_to-fade_from), 0., 1.);
    return t*t*t*(10+t*(-15+6*t));
}
Real blend_slope(Real x) {
    const Real t = std::clamp((x-fade_from)/(fade_to-fade_from), 0., 1.);
    return 30*t*t*(1-t)*(1-t)/(fade_to-fade_from);
}

// The angle runs from 0 just above the cut to 2 pi just below it.
Real vortex_phi(Real x, Real z, Real circulation) {
    const Real two_pi = 2*3.14159265358979323846;
    Real theta = std::atan2(z, x);
    if (theta < 0) theta += two_pi;
    return circulation*theta/two_pi;
}

// Least-squares fit of phi near a wall point with zero normal gradient there:
// phi = a + g1 d.t1 + g2 d.t2 + quadratic terms. Returns the tangential speed.
double wall_speed(Array4<Real const> const& phi, Array4<EBCellFlag const> const& flag,
                  int i, int j, int k, const std::array<Real,3>& xb, const std::array<Real,3>& n,
                  const std::array<Real,3>& lo, Real h) {
    std::array<Real,3> t1{}, t2{};
    // Tangent basis: t1 = normalize(e x n) for the axis e least aligned with n.
    int e = 0;
    for (int d = 1; d < 3; ++d) if (std::abs(n[d]) < std::abs(n[e])) e = d;
    std::array<Real,3> ax{}; ax[e] = 1;
    t1 = {ax[1]*n[2]-ax[2]*n[1], ax[2]*n[0]-ax[0]*n[2], ax[0]*n[1]-ax[1]*n[0]};
    Real m = std::sqrt(t1[0]*t1[0]+t1[1]*t1[1]+t1[2]*t1[2]);
    for (auto& v : t1) v /= m;
    t2 = {n[1]*t1[2]-n[2]*t1[1], n[2]*t1[0]-n[0]*t1[2], n[0]*t1[1]-n[1]*t1[0]};
    constexpr int N = 9;
    double A[N][N+1]{};
    int used = 0;
    for (int reach = 1; reach <= 2 && used < 14; ++reach) {
        for (auto& row : A) for (auto& v : row) v = 0;
        used = 0;
        for (int kk = k-reach; kk <= k+reach; ++kk)
        for (int jj = j-reach; jj <= j+reach; ++jj)
        for (int ii = i-reach; ii <= i+reach; ++ii) {
            if (!phi.contains(ii,jj,kk) || flag(ii,jj,kk).isCovered()) continue;
            const Real d[3] = {(lo[0]+(ii+.5)*h-xb[0])/h, (lo[1]+(jj+.5)*h-xb[1])/h, (lo[2]+(kk+.5)*h-xb[2])/h};
            const Real s1 = d[0]*t1[0]+d[1]*t1[1]+d[2]*t1[2];
            const Real s2 = d[0]*t2[0]+d[1]*t2[1]+d[2]*t2[2];
            const double basis[N] = {1, s1, s2, d[0]*d[0], d[1]*d[1], d[2]*d[2], d[0]*d[1], d[0]*d[2], d[1]*d[2]};
            const double w = 1/(1+d[0]*d[0]+d[1]*d[1]+d[2]*d[2]);
            for (int a = 0; a < N; ++a) {
                for (int b = 0; b < N; ++b) A[a][b] += w*basis[a]*basis[b];
                A[a][N] += w*basis[a]*phi(ii,jj,kk);
            }
            ++used;
        }
    }
    for (int c = 0; c < N; ++c) {  // Gaussian elimination with partial pivoting
        int p = c;
        for (int r = c+1; r < N; ++r) if (std::abs(A[r][c]) > std::abs(A[p][c])) p = r;
        for (int q = 0; q <= N; ++q) std::swap(A[c][q], A[p][q]);
        if (std::abs(A[c][c]) < 1e-14) return NAN;
        for (int r = 0; r < N; ++r) {
            if (r == c) continue;
            const double f = A[r][c]/A[c][c];
            for (int q = c; q <= N; ++q) A[r][q] -= f*A[c][q];
        }
    }
    const double g1 = A[1][N]/A[1][1]/h, g2 = A[2][N]/A[2][2]/h;
    return std::hypot(g1, g2);
}

// Net flux out of a cell box on one level, summed over its boundary faces.
Real net_flux(const Array<MultiFab,3>& flux, const EBFArrayBoxFactory& factory, const Box& region, Real h) {
    Real total = 0;
    const auto area = factory.getAreaFrac();
    for (int d = 0; d < 3; ++d) {
        for (MFIter mfi(flux[d]); mfi.isValid(); ++mfi) {
            const auto f = flux[d].const_array(mfi);
            const bool cut = area[d]->ok(mfi);
            const auto& flags = factory.getMultiEBCellFlagFab()[mfi];
            const bool covered = flags.getType(amrex::enclosedCells(mfi.validbox())) == FabType::covered;
            if (covered) continue;
            for (int side = 0; side < 2; ++side) {
                // Cells of this grid that lie in the region and touch its side;
                // taking the inside cell counts a face shared by two grids once.
                Box cells = amrex::enclosedCells(mfi.validbox()) & region;
                if (cells.isEmpty()) continue;
                const int at = side ? region.bigEnd(d) : region.smallEnd(d);
                if (cells.smallEnd(d) > at || cells.bigEnd(d) < at) continue;
                cells.setSmall(d, at); cells.setBig(d, at);
                const Box both = side ? amrex::bdryHi(cells, d) : amrex::bdryLo(cells, d);
                const Real sign = side ? 1. : -1.;
                const auto af = cut ? area[d]->const_array(mfi) : Array4<Real const>{};
                amrex::LoopOnCpu(both, [&](int i, int j, int k) {
                    const Real a = cut ? af(i,j,k) : 1.;
                    total += sign*f(i,j,k)*a*h*h;
                });
            }
        }
    }
    ParallelDescriptor::ReduceRealSum(total);
    return total;
}
}

int main(int argc, char* argv[]) {
    amrex::Initialize(argc, argv, true, MPI_COMM_WORLD, [] {
        ParmParse pp("amrex");
        pp.add("throw_exception", 1);
        pp.add("signal_handling", 0);
        pp.add("verbose", 0);
    });
    int status = 0;
    try {
        Settings s;
        ParmParse pp;
        pp.query("n", s.n); pp.query("levels", s.levels); pp.query("half", s.half);
        pp.query("radius", s.radius); pp.query("tol", s.tol);
        pp.query("circulation", s.circulation); pp.query("span", s.span); pp.query("fade", s.fade); pp.query("fit_only", s.fit_only); pp.query("coarsen", s.coarsen);
        pp.query("max_grid", s.max_grid); pp.query("geometry", s.geometry); pp.query("thickness", s.thickness);
        std::vector<Real> shift; if (pp.queryarr("shift", shift)) for (int d = 0; d < 3; ++d) s.shift[d] = shift[d];

        const Real h0 = 2*s.half/s.n;
        std::array<Real,3> lo, hi;
        for (int d = 0; d < 3; ++d) { lo[d] = -s.half+s.shift[d]*h0; hi[d] = s.half+s.shift[d]*h0; }
        RealBox rb(lo, hi);
        Array<int,3> periodic{0,0,0};
        Vector<Geometry> geom(s.levels);
        Vector<BoxArray> grids(s.levels);
        Vector<DistributionMapping> dmap(s.levels);
        Box domain(IntVect(0), IntVect(s.n-1));
        Box fine_region;  // in level-1 index space
        for (int l = 0; l < s.levels; ++l) {
            geom[l].define(domain, rb, CoordSys::cartesian, periodic);
            if (l == 0) {
                grids[l].define(domain);
                grids[l].maxSize(s.max_grid);
            } else {
                // The middle half of the box on each side, whatever the shift. Split
                // on the coarse grid so every fine grid keeps an even size.
                // The cylinder is refined along its whole length, so that only the
                // wake crosses the refined boundary (span=0 stops it halfway).
                Box middle(IntVect(s.n/4), IntVect(3*s.n/4-1));
                if (s.geometry == "cylinder" && s.span) { middle.setSmall(1, 0); middle.setBig(1, s.n-1); }
                grids[l].define(middle);
                grids[l].maxSize(s.max_grid/2);
                grids[l].refine(2);
                fine_region = amrex::refine(middle, 2);
            }
            dmap[l].define(grids[l]);
            domain.refine(2);
        }

        const bool vortex = s.geometry == "cylinder", has_exact = vortex || s.geometry == "sphere";
        const auto exact = [&](Real x, Real y, Real z) {
            return vortex ? vortex_phi(x, z, s.circulation)-(s.fade && z < 0 ? s.circulation*blend(x) : 0.) : has_exact ? exact_phi(x, y, z, s.radius) : x;
        };
        const Real t_eb0 = amrex::second();
        const Real hc = h0/std::pow(2., s.levels-1);
        if (s.geometry == "sphere") {
            EB2::SphereIF sphere(s.radius, {0., 0., 0.}, false);
            EB2::Build(EB2::makeShop(sphere), geom.back(), s.levels-1, s.levels-1+30, 4, s.coarsen != 0);
        } else if (s.geometry == "cylinder") {
            EB2::CylinderIF cylinder(s.radius, 1, {0., 0., 0.}, false);
            EB2::Build(EB2::makeShop(cylinder), geom.back(), s.levels-1, s.levels-1+30, 4, s.coarsen != 0);
        } else if (s.geometry == "plate") {
            const Real t = s.thickness*hc/2;
            EB2::BoxIF plate({-.5*s.half, -2*s.half, -t}, {.5*s.half, 2*s.half, t}, false);
            EB2::Build(EB2::makeShop(plate), geom.back(), s.levels-1, s.levels-1+30, 4, s.coarsen != 0);
        } else {  // wedge: a sharp trailing edge at x = 0.5 half-widths, spanning y
            const Real a = s.thickness, xte = .5*s.half, m = std::sqrt(1+a*a);
            EB2::PlaneIF upper({xte, 0., 0.}, {-a/m, 0., -1/m}), lower({xte, 0., 0.}, {-a/m, 0., 1/m}),
                         front({-.5*s.half, 0., 0.}, {1., 0., 0.});
            EB2::Build(EB2::makeShop(EB2::makeIntersection(upper, lower, front)), geom.back(), s.levels-1, s.levels-1+30, 4, s.coarsen != 0);
        }
        const Real t_eb = amrex::second()-t_eb0;
        double eb_memory = peak_memory_mb();
        ParallelDescriptor::ReduceRealSum(eb_memory);

        Vector<std::unique_ptr<EBFArrayBoxFactory>> factory(s.levels);
        Vector<MultiFab> phi(s.levels), rhs(s.levels), acoef(s.levels);
        Vector<Array<MultiFab,3>> bcoef(s.levels), flux(s.levels);
        long long cut_cells = 0, covered_cells = 0, cells = 0;
        Real body_end = -s.half;  // where the body ends on the finest grid
        for (int l = 0; l < s.levels; ++l) {
            const auto& level = EB2::IndexSpace::top().getLevel(geom[l]);
            factory[l] = std::make_unique<EBFArrayBoxFactory>(level, geom[l], grids[l], dmap[l],
                                                              Vector<int>{2,2,2}, EBSupport::full);
            phi[l].define(grids[l], dmap[l], 1, 2, MFInfo(), *factory[l]);
            rhs[l].define(grids[l], dmap[l], 1, 0, MFInfo(), *factory[l]);
            acoef[l].define(grids[l], dmap[l], 1, 0, MFInfo(), *factory[l]);
            rhs[l].setVal(0.); acoef[l].setVal(0.);
            for (int d = 0; d < 3; ++d) {
                const BoxArray faces = amrex::convert(grids[l], IntVect::TheDimensionVector(d));
                bcoef[l][d].define(faces, dmap[l], 1, 0, MFInfo(), *factory[l]);
                bcoef[l][d].setVal(1.);
                flux[l][d].define(faces, dmap[l], 1, 0, MFInfo(), *factory[l]);
            }
            // Dirichlet data: the exact potential on the box faces, held in ghost cells.
            const auto dx = geom[l].CellSizeArray();
            const Box dom = geom[l].Domain();
            for (MFIter mfi(phi[l]); mfi.isValid(); ++mfi) {
                const auto p = phi[l].array(mfi);
                amrex::LoopOnCpu(mfi.fabbox(), [&](int i, int j, int k) {
                    const int idx[3] = {i, j, k};
                    Real x[3];
                    bool ghost = false;
                    for (int d = 0; d < 3; ++d) {
                        x[d] = lo[d]+(idx[d]+.5)*dx[d];
                        if (idx[d] < dom.smallEnd(d)) { x[d] = lo[d]; ghost = true; }
                        if (idx[d] > dom.bigEnd(d)) { x[d] = hi[d]; ghost = true; }
                    }
                    p(i,j,k) = !ghost ? 0. : exact(x[0], x[1], x[2]);
                });
                const auto& flags = factory[l]->getMultiEBCellFlagFab()[mfi];
                const auto fl = flags.const_array();
                cells += mfi.validbox().numPts();
                amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                    if (l == s.levels-1 && !fl(i,j,k).isRegular()) body_end = std::max(body_end, lo[0]+(i+1)*dx[0]);
                });
                amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                    if (fl(i,j,k).isCovered()) ++covered_cells;
                    else if (!fl(i,j,k).isRegular()) ++cut_cells;
                });
                if (!vortex) continue;
                // Jump across z = 0, x > 0: the flux through those faces is
                // -(upper - lower + G)/h, so G/h moves to the right-hand side.
                const auto b = rhs[l].array(mfi);
                const bool cut = factory[l]->getAreaFrac()[2]->ok(mfi);
                const auto az = cut ? factory[l]->getAreaFrac()[2]->const_array(mfi) : Array4<Real const>{};
                const auto vf = factory[l]->getVolFrac().const_array(mfi);
                amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                    const Real xc = lo[0]+(i+.5)*dx[0], zc = lo[2]+(k+.5)*dx[2];
                    if (fl(i,j,k).isCovered() || xc < 0) return;
                    // Removing w below the plane leaves the source G w''(x), written
                    // as a difference of face slopes so that its sum is exact.
                    if (s.fade && zc < 0)
                        b(i,j,k) += s.circulation*(blend_slope(xc+.5*dx[0])-blend_slope(xc-.5*dx[0]))/dx[0];
                    for (int side = 0; side < 2; ++side) {
                        if (std::abs(lo[2]+(k+side)*dx[2]) > 1e-9*dx[2]) continue;
                        const Real a = cut ? az(i,j,k+side) : 1.;
                        b(i,j,k) += (side ? 1. : -1.)*a/vf(i,j,k)*s.circulation*(s.fade ? 1-blend(xc) : 1.)/(dx[2]*dx[2]);
                    }
                });
            }
        }

        LPInfo info;
        MLEBABecLap op(geom, grids, dmap, info, amrex::GetVecOfConstPtrs(factory));
        op.setDomainBC({LinOpBCType::Dirichlet, LinOpBCType::Dirichlet, LinOpBCType::Dirichlet},
                       {LinOpBCType::Dirichlet, LinOpBCType::Dirichlet, LinOpBCType::Dirichlet});
        op.setScalars(0., 1.);
        for (int l = 0; l < s.levels; ++l) {
            op.setLevelBC(l, &phi[l]);
            op.setACoeffs(l, acoef[l]);
            op.setBCoeffs(l, amrex::GetArrOfConstPtrs(bcoef[l]));
        }
        MLMG mlmg(op);
        mlmg.setMaxIter(200);
        mlmg.setVerbose(0);
        const Real t0 = amrex::second();
        mlmg.solve(amrex::GetVecOfPtrs(phi), amrex::GetVecOfConstPtrs(rhs), s.tol, 0.);
        const Real t_solve = amrex::second()-t0;
        mlmg.getFluxes(amrex::GetVecOfArrOfPtrs(flux), MLMG::Location::FaceCentroid);

        // Mass: net flux out of the outer box on the coarse level, and out of the
        // refined box measured with fine faces and with the coarse faces under it.
        const Real scale = 2*(2*s.half)*(2*s.half);  // inflow plus outflow of the stream
        Real outer = net_flux(flux[0], *factory[0], geom[0].Domain(), h0);
        Real fine_out = 0, coarse_out = 0;
        if (s.levels > 1) {
            fine_out = net_flux(flux[1], *factory[1], fine_region, h0/2);
            coarse_out = net_flux(flux[0], *factory[0], amrex::coarsen(fine_region, 2), h0);
        }

        // Mass, cell by cell: replace the coarse flux on the refined box's surface by
        // the sum of the fine fluxes, then balance every coarse cell outside the box.
        // `mismatch` is the largest change that replacement makes to one face.
        Real imbalance = 0, imbalance_sum = 0, mismatch = 0;
        if (s.levels > 1) {
            const Box under = amrex::coarsen(fine_region, 2);
            Array<MultiFab,3> joined;
            for (int d = 0; d < 3; ++d) {
                joined[d].define(flux[0][d].boxArray(), dmap[0], 1, 0, MFInfo(), *factory[0]);
                MultiFab::Copy(joined[d], flux[0][d], 0, 0, 1, 0);
            }
            EB_average_down_faces(amrex::GetArrOfConstPtrs(flux[1]), amrex::GetArrOfPtrs(joined), 2, 0);
            outer = net_flux(joined, *factory[0], geom[0].Domain(), h0);  // the cylinder's refined box reaches the sides
            for (MFIter mfi(phi[0]); mfi.isValid(); ++mfi) {
                const auto x = joined[0].const_array(mfi), y = joined[1].const_array(mfi), z = joined[2].const_array(mfi);
                const Array4<Real const> before[3] = {flux[0][0].const_array(mfi), flux[0][1].const_array(mfi), flux[0][2].const_array(mfi)};
                const auto b = rhs[0].const_array(mfi);
                amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                    if (under.contains(IntVect(i,j,k))) return;
                    const Real out = (x(i+1,j,k)-x(i,j,k)+y(i,j+1,k)-y(i,j,k)+z(i,j,k+1)-z(i,j,k))*h0*h0-b(i,j,k)*h0*h0*h0;
                    imbalance = std::max(imbalance, std::abs(out));
                    imbalance_sum += out;
                    for (int side = 0; side < 2; ++side) {
                        mismatch = std::max({mismatch, std::abs(x(i+side,j,k)-before[0](i+side,j,k)),
                                             std::abs(y(i,j+side,k)-before[1](i,j+side,k)),
                                             std::abs(z(i,j,k+side)-before[2](i,j,k+side))});
                    }
                });
            }
            ParallelDescriptor::ReduceRealMax(imbalance);
            ParallelDescriptor::ReduceRealSum(imbalance_sum);
            ParallelDescriptor::ReduceRealMax(mismatch);
        }

        if (s.fit_only && s.geometry == "sphere") {
            for (int l = 0; l < s.levels; ++l) for (MFIter mfi(phi[l]); mfi.isValid(); ++mfi) {
                const auto p = phi[l].array(mfi);
                const Real h = geom[l].CellSize(0);
                amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                    p(i,j,k) = exact_phi(lo[0]+(i+.5)*h, lo[1]+(j+.5)*h, lo[2]+(k+.5)*h, s.radius);
                });
            }
        }

        // Accuracy on the finest level that holds each cell.
        std::array<Real,3> where{};  // of the largest potential error on this rank
        double phi_max = 0, phi_max_interface = 0, phi_sum = 0, vol = 0, speed_max = 0, speed_sum = 0, wall_area = 0;
        long long speed_points = 0, speed_failed = 0;
        if (has_exact) {
            for (int l = 0; l < s.levels; ++l) {
                phi[l].FillBoundary(geom[l].periodicity());
                const Real h = geom[l].CellSize(0);
                const BoxArray finer = l+1 < s.levels ? amrex::coarsen(grids[l+1], 2) : BoxArray();
                const auto& vf = factory[l]->getVolFrac();
                const auto& bcent = factory[l]->getBndryCent();
                const auto& bnorm = factory[l]->getBndryNormal();
                const auto& barea = factory[l]->getBndryArea();
                for (MFIter mfi(phi[l]); mfi.isValid(); ++mfi) {
                    const auto p = phi[l].const_array(mfi);
                    const auto v = vf.const_array(mfi);
                    const auto fl = factory[l]->getMultiEBCellFlagFab()[mfi].const_array();
                    const bool has_cut = bcent.ok(mfi);
                    const auto bc = has_cut ? bcent.const_array(mfi) : Array4<Real const>{};
                    const auto bn = has_cut ? bnorm.const_array(mfi) : Array4<Real const>{};
                    const auto ba = has_cut ? barea.const_array(mfi) : Array4<Real const>{};
                    amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                        if (fl(i,j,k).isCovered() || (!finer.empty() && finer.contains(IntVect(i,j,k)))) return;
                        const Real x = lo[0]+(i+.5)*h, y = lo[1]+(j+.5)*h, z = lo[2]+(k+.5)*h;
                        const double e = std::abs(p(i,j,k)-exact(x, y, z));
                        if (e > phi_max) { phi_max = e; where = {x, y, z}; }
                        if (s.levels > 1) {  // within two coarse cells of the refined box's surface
                            const Box& inner = amrex::grow(fine_region, -4);
                            const Box outer_box = amrex::grow(amrex::coarsen(fine_region, 2), 2);
                            if (l == 0 ? outer_box.contains(IntVect(i,j,k)) : !inner.contains(IntVect(i,j,k)))
                                phi_max_interface = std::max(phi_max_interface, e);
                        }
                        phi_sum += e*v(i,j,k)*h*h*h; vol += v(i,j,k)*h*h*h;
                        if (vortex || fl(i,j,k).isRegular() || !has_cut) return;
                        const std::array<Real,3> xb{x+bc(i,j,k,0)*h, y+bc(i,j,k,1)*h, z+bc(i,j,k,2)*h};
                        const std::array<Real,3> nb{bn(i,j,k,0), bn(i,j,k,1), bn(i,j,k,2)};
                        const double speed = wall_speed(p, fl, i, j, k, xb, nb, {lo[0], lo[1], lo[2]}, h);
                        if (!std::isfinite(speed)) { ++speed_failed; return; }
                        const double rb_ = std::sqrt(xb[0]*xb[0]+xb[1]*xb[1]+xb[2]*xb[2]);
                        const double sin_theta = std::sqrt(xb[1]*xb[1]+xb[2]*xb[2])/rb_;
                        const double err = std::abs(speed-1.5*sin_theta);
                        speed_max = std::max(speed_max, err);
                        const double a = ba(i,j,k)*h*h;
                        speed_sum += err*err*a; wall_area += a; ++speed_points;
                    });
                }
            }
        }

        const double local_max = phi_max;
        ParallelDescriptor::ReduceRealMax(phi_max);
        for (Real& v : where) { if (local_max < phi_max) v = -1e9; ParallelDescriptor::ReduceRealMax(v); }
        ParallelDescriptor::ReduceRealMax(phi_max_interface);
        ParallelDescriptor::ReduceRealMax(speed_max);
        for (double* v : {&phi_sum, &vol, &speed_sum, &wall_area}) ParallelDescriptor::ReduceRealSum(*v);
        for (long long* v : {&cut_cells, &covered_cells, &cells, &speed_points, &speed_failed}) ParallelDescriptor::ReduceLongSum(*v);
        ParallelDescriptor::ReduceRealMax(body_end);
        double memory = peak_memory_mb();  // summed over ranks
        ParallelDescriptor::ReduceRealSum(memory);
        if (ParallelDescriptor::IOProcessor())
        std::printf("{\"geometry\": \"%s\", \"n\": %d, \"levels\": %d, \"shift\": [%g, %g, %g], "
                    "\"finest_h_over_R\": %.6g, \"ranks\": %d, \"max_grid\": %d, \"cells\": %lld, "
                    "\"cut_cells\": %lld, \"covered_cells\": %lld, "
                    "\"iterations\": %d, \"final_residual\": %.3e, \"tolerance\": %.1e, "
                    "\"eb_seconds\": %.4f, \"solve_seconds\": %.4f, \"geometry_memory_mb\": %.1f, \"peak_memory_mb\": %.1f, "
                    "\"phi_error_max\": %.6e, \"phi_error_max_at\": [%.5g, %.5g, %.5g], \"phi_error_max_interface\": %.6e, \"phi_error_mean\": %.6e, "
                    "\"speed_error_max\": %.6e, \"speed_error_rms\": %.6e, \"speed_points\": %lld, \"speed_failed\": %lld, "
                    "\"outer_net_flux\": %.6e, \"fine_net_flux\": %.6e, \"coarse_net_flux_under_fine\": %.6e, "
                    "\"cell_imbalance_max\": %.6e, \"cell_imbalance_sum\": %.6e, \"interface_flux_mismatch_max\": %.6e, "
                    "\"body_end_x\": %.6g, \"body_end_exact\": %.6g, \"flux_scale\": %.6e}\n",
                    s.geometry.c_str(), s.n, s.levels, s.shift[0], s.shift[1], s.shift[2],
                    hc/s.radius, ParallelDescriptor::NProcs(), s.max_grid, cells, cut_cells, covered_cells,
                    mlmg.getNumIters(), mlmg.getFinalResidual(), s.tol, t_eb, t_solve, eb_memory, memory,
                    phi_max, where[0], where[1], where[2], phi_max_interface, vol > 0 ? phi_sum/vol : 0., speed_max,
                    wall_area > 0 ? std::sqrt(speed_sum/wall_area) : 0., speed_points, speed_failed,
                    outer, fine_out, coarse_out, imbalance, imbalance_sum, mismatch,
                    body_end, s.geometry == "sphere" || vortex ? s.radius : .5*s.half, scale);
    } catch (const std::exception& e) {
        std::printf("{\"error\": \"%s\"}\n", e.what());
        status = 1;
    }
    amrex::Finalize();
    return status;
}
