// Issue #40, step 1: potential flow around a straight wing on nested grids of cut cells.
//
// The velocity is U + u_sheet + grad r. The sheet (sheet.hpp) lies in the plane z = 0 inside the wing and along the
// wake, and carries the whole jump in potential, so r is continuous and AMReX can solve it on grids of different
// size. Without flow through the wall,
//
//     div grad r = 0,   dr/dn = -(U + u_sheet).n on the wall,   r = 0 on the far box.
//
// Everything is linear in the stream and in the circulation: one solve for the stream along x, one for the stream
// along z and one for each spanwise shape of the sheet give the wing at every incidence. The circulation follows
// from the Kutta condition. Behind the edge, in the plane of the wake, the vertical speed of a flow around the edge
// goes as s^(k-1), with k = pi/(2 pi - edge angle), and the circulation takes that part away along the span.
//
// The chord is 1, the leading edge at x = 0, and the half wing at y > 0 has the plane of symmetry y = 0 on the box.
#include "sheet.hpp"
#include <AMReX.H>
#include <AMReX_EB2.H>
#include <AMReX_EBFabFactory.H>
#include <AMReX_EBMultiFabUtil.H>
#include <AMReX_MLEBABecLap.H>
#include <AMReX_MLMG.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <cstdio>
#include <exception>
#include <string>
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
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc))) return pmc.PeakWorkingSetSize/1048576.;
#endif
    return -1;
}

// Half thickness of a symmetric four-digit section with a closed edge, as in src/section.cpp.
double half_thickness(double x, double t) {
    return 5*t*(.2969*std::sqrt(x)+x*(-.126+x*(-.3516+x*(.2843-.1036*x))));
}

// Positive in the wing. Only the sign and the zero between two grid points matter.
struct Wing {
    double thickness, tip;                                  // the tip is cut off square
    Real operator()(const RealArray& p) const {
        const double z = std::abs(p[2]), side = tip-std::abs(p[1]);
        const double in = p[0] < 0 ? p[0]-z : p[0] > 1 ? 1-p[0]-z : half_thickness(p[0], thickness)-z;
        return std::min(in, side);
    }
};

// AMReX asks for the sign at every grid point of the box, billions of them on a fine grid. Far from the wing the answer is known.
struct Shop : EB2::GeometryShop<Wing> {
    Wing wing;
    explicit Shop(const Wing& w) : EB2::GeometryShop<Wing>(w), wing(w) {}
    int getBoxType(const Box& nodes, const Geometry& geom, RunOn where, const Box& bounding) const noexcept {
        const auto lo = geom.ProbLoArray();
        const auto h = geom.CellSizeArray();
        const double from[3] = {0, -wing.tip, -.5*wing.thickness}, to[3] = {1, wing.tip, .5*wing.thickness};
        for (int d = 0; d < 3; ++d)
            if (lo[d]+(nodes.smallEnd(d)-1)*h[d] > to[d]+1e-6 || lo[d]+(nodes.bigEnd(d)+1)*h[d] < from[d]-1e-6) return allregular;
        return EB2::GeometryShop<Wing>::getBoxType(nodes, geom, where, bounding);
    }
};

// The fit at the edge looks this far behind it. Its weight falls to zero from 7.5 to 8.5 cells.
constexpr int reach = 10;
double edge_weight(double cells) {
    const double t = std::clamp(8.5-cells, 0., 1.);
    return t*t*(3-2*t)/(1+cells*cells);
}

// Weighted least squares: the rows of the pseudo-inverse for the first `want` unknowns.
template<int N> bool invert(std::array<std::array<double,N>,N> m, std::array<std::array<double,N>,N>& out) {
    for (auto& r : out) r.fill(0);
    for (int i = 0; i < N; ++i) out[i][i] = 1;
    for (int c = 0; c < N; ++c) {
        int p = c;
        for (int r = c+1; r < N; ++r) if (std::abs(m[r][c]) > std::abs(m[p][c])) p = r;
        std::swap(m[c], m[p]); std::swap(out[c], out[p]);
        if (std::abs(m[c][c]) < 1e-12) return false;
        const double d = 1/m[c][c];
        for (int q = 0; q < N; ++q) { m[c][q] *= d; out[c][q] *= d; }
        for (int r = 0; r < N; ++r) if (r != c) {
            const double f = m[r][c];
            for (int q = 0; q < N; ++q) { m[r][q] -= f*m[c][q]; out[r][q] -= f*out[c][q]; }
        }
    }
    return true;
}

// Least squares for a small dense system, rows x columns.
std::vector<double> least_squares(const std::vector<std::vector<double>>& a, const std::vector<double>& b) {
    const int n = int(a[0].size());
    std::vector<std::vector<double>> m(n, std::vector<double>(n+1));
    for (std::size_t r = 0; r < a.size(); ++r)
        for (int i = 0; i < n; ++i) { for (int j = 0; j < n; ++j) m[i][j] += a[r][i]*a[r][j]; m[i][n] += a[r][i]*b[r]; }
    for (int c = 0; c < n; ++c) {
        int p = c;
        for (int r = c+1; r < n; ++r) if (std::abs(m[r][c]) > std::abs(m[p][c])) p = r;
        std::swap(m[c], m[p]);
        for (int r = 0; r < n; ++r) if (r != c) {
            const double f = m[r][c]/m[c][c];
            for (int q = c; q <= n; ++q) m[r][q] -= f*m[c][q];
        }
    }
    std::vector<double> x(n);
    for (int i = 0; i < n; ++i) x[i] = m[i][n]/m[i][i];
    return x;
}

struct Settings {
    int cells = 32;                 // finest cells per chord
    double base = .5;               // largest cell, in chords
    int half = 32;                  // the box reaches half*base chords from the wing, a multiple of 16
    double thickness = .12, aspect = 6;
    int section = 0;                // 1: the wing spans the box, for the flow of a section
    int chordwise = 16;             // pieces of the sheet along the chord
    int spanwise = 0;               // pieces along the half span at the sines of even angles; 0: graded towards the tip
    double last = 1, ratio = 1.6, most = .5; // graded: the last piece in cells, the growth inwards, the longest in chords
    int any_last = 0;               // 1 allows a last piece below half a cell, which the rows of cells no longer determine
    double offset = .3;            // of the leading edge from a grid plane, in largest cells
    int pad = 6;                    // cells around the wing on every level
    std::vector<double> alpha{4.};
    double tol = 1e-9;
    int threads = 4, max_grid = 32;
    std::string out;                // prefix of the files with the wall
};

struct Wall { int box; IntVect cell; double at[3], area[3]; };  // area: out of the fluid, over h^2
}

int main(int argc, char* argv[]) {
    amrex::Initialize(argc, argv, true, MPI_COMM_WORLD, [] {
        ParmParse pp("amrex");
        pp.add("throw_exception", 1); pp.add("signal_handling", 0); pp.add("verbose", 0); pp.add("the_arena_init_size", 0);
    });
    int status = 0;
    try {
        Settings s;
        ParmParse pp;
        pp.query("cells", s.cells); pp.query("base", s.base); pp.query("half", s.half); pp.query("thickness", s.thickness);
        pp.query("aspect", s.aspect); pp.query("section", s.section); pp.query("chordwise", s.chordwise);
        pp.query("spanwise", s.spanwise); pp.query("last", s.last); pp.query("any_last", s.any_last); pp.query("ratio", s.ratio); pp.query("most", s.most); pp.query("offset", s.offset);
        pp.query("pad", s.pad); pp.queryarr("alpha", s.alpha); pp.query("tol", s.tol); pp.query("threads", s.threads);
        pp.query("max_grid", s.max_grid); pp.query("out", s.out);
        const int levels = 1+int(std::lround(std::log2(s.cells*s.base)));
        if (std::abs(s.base*s.cells-std::pow(2., levels-1)) > 1e-9 || levels < 2) amrex::Abort("cells*base must be a power of two");
        if (s.last < .5 && !s.any_last) amrex::Abort("last must be at least 0.5: shorter pieces at the tip give a wrong load there");
        const double tip = s.section ? 1e30 : s.aspect/2, start = amrex::second();

        // Nested boxes. Each level but the first covers the wing and `pad` of its own cells around it.
        const int across = s.section ? 16 : s.half;         // a slab does not change along y
        const double h0 = s.base, width = across*h0;
        const std::array<Real,3> lo{(s.offset-s.half)*h0, s.section ? 0. : 0., -s.half*h0};
        const std::array<Real,3> hi{lo[0]+2*s.half*h0, width, s.half*h0};
        Vector<Geometry> geom(levels);
        Vector<BoxArray> grids(levels);
        Vector<DistributionMapping> maps(levels);
        Vector<Box> region(levels);
        Box domain(IntVect(0), IntVect(2*s.half-1, across-1, 2*s.half-1));
        for (int l = 0; l < levels; ++l) {
            geom[l].define(domain, RealBox(lo, hi), CoordSys::cartesian, Array<int,3>{0,0,0});
            region[l] = domain;
            if (l) {
                const double H = geom[l-1].CellSize(0), room = s.pad*H/2;
                const double from[3] = {-room, 0, -.5*s.thickness-room};
                double to[3] = {1+room, s.section ? width : tip+room, .5*s.thickness+room};
                Box b;
                if (l == levels-1) {                          // room for the fit at the edge
                    const double h = H/2;
                    const double first = std::ceil((1-lo[0])/h-1e-9);
                    int faces = 0;
                    while (faces < reach && edge_weight((lo[0]+(first+faces+.5)*h-1)/h) > 0) ++faces;
                    to[0] = std::max(to[0], lo[0]+(first+faces)*h);
                }
                for (int d = 0; d < 3; ++d) {                 // multiples of 4 cells of the level below
                    int a = 4*int(std::floor((from[d]-lo[d])/H/4+1e-9)), e = 4*int(std::ceil((to[d]-lo[d])/H/4-1e-9))-1;
                    b.setSmall(d, std::max(a, region[l-1].smallEnd(d)+(d == 1 && a <= 0 ? 0 : 2)));
                    b.setBig(d, std::min(e, region[l-1].bigEnd(d)-(d == 1 && s.section ? 0 : 2)));
                }
                region[l] = amrex::refine(b, 2);
                grids[l].define(b); grids[l].maxSize(s.max_grid/2); grids[l].refine(2);
            } else { grids[l].define(domain); grids[l].maxSize(s.max_grid); }
            maps[l].define(grids[l]);
            domain.refine(2);
        }
        EB2::Build(Shop(Wing{s.thickness, tip}), geom.back(), levels-1, levels-1+30, 4, false);
        Vector<std::unique_ptr<EBFArrayBoxFactory>> factory(levels);
        for (int l = 0; l < levels; ++l) factory[l] = makeEBFabFactory(geom[l], grids[l], maps[l], {2,2,2}, EBSupport::full);
        const double geometry_seconds = amrex::second()-start;

        // Every piece of wall, with its place and its area vector from the open parts of the faces.
        std::vector<std::vector<Wall>> walls(levels);
        long long cells = 0;
        double solid = 0, last = -1e9, first = 1e9, farthest = 0;
        for (int l = 0; l < levels; ++l) {
            const double h = geom[l].CellSize(0);
            const auto area = factory[l]->getAreaFrac();
            for (MFIter mfi(grids[l], maps[l]); mfi.isValid(); ++mfi) {
                cells += mfi.validbox().numPts();
                const auto fl = factory[l]->getMultiEBCellFlagFab()[mfi].const_array();
                const auto vf = factory[l]->getVolFrac().const_array(mfi);
                if (l == levels-1) LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                    if (vf(i,j,k) >= 1) return;
                    solid += (1-vf(i,j,k))*h*h*h;
                    first = std::min(first, lo[0]+i*h); last = std::max(last, lo[0]+(i+1)*h); farthest = std::max(farthest, (j+1)*h);
                });
                if (!area[0]->ok(mfi)) continue;
                const auto ax = area[0]->const_array(mfi), ay = area[1]->const_array(mfi), az = area[2]->const_array(mfi);
                const auto bc = factory[l]->getBndryCent().const_array(mfi);
                LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                    if (!fl(i,j,k).isSingleValued()) return;
                    Wall w{mfi.index(), IntVect(i,j,k), {lo[0]+(i+.5+bc(i,j,k,0))*h, (j+.5+bc(i,j,k,1))*h, lo[2]+(k+.5+bc(i,j,k,2))*h},
                           {ax(i,j,k)-ax(i+1,j,k), ay(i,j,k)-ay(i,j+1,k), az(i,j,k)-az(i,j,k+1)}};
                    walls[l].push_back(w);
                });
            }
        }
        ParallelDescriptor::ReduceLongSum(cells); ParallelDescriptor::ReduceRealSum(solid);
        ParallelDescriptor::ReduceRealMin(first); ParallelDescriptor::ReduceRealMax(last); ParallelDescriptor::ReduceRealMax(farthest);

        // The sheet starts at the focus of the nose, where the 2D solver starts it.
        Sheet sheet;
        const double nose = 1.1019*s.thickness*s.thickness/2;
        sheet.set_chord(nose, 1., s.chordwise, 1000.);
        if (s.section) sheet.set_section(1e4); else
            sheet.set_span(s.spanwise ? Sheet::sine_knots(tip, s.spanwise) : Sheet::graded_knots(tip, s.last*geom[levels-1].CellSize(0), s.ratio, s.most));
        const int shapes = sheet.count(), solves = 2+shapes;
        std::vector<std::vector<double>> known(levels);      // known velocity at the walls: 3*solves per piece
        const double before_sheet = amrex::second();
        const auto complete = [&](const std::vector<double>& points) {
            const auto from_sheet = sheet.velocities(points, s.threads);
            const std::size_t n = points.size()/3;
            std::vector<double> out(n*3*solves);
            for (std::size_t i = 0; i < n; ++i) {
                out[i*3*solves] = 1; out[i*3*solves+3+2] = 1;
                std::copy_n(&from_sheet[i*3*shapes], 3*shapes, &out[i*3*solves+6]);
            }
            return out;
        };
        for (int l = 0; l < levels; ++l) {
            std::vector<double> points;
            for (const auto& w : walls[l]) points.insert(points.end(), w.at, w.at+3);
            known[l] = complete(points);
        }
        // Faces in the plane of the wake behind the edge: rows along y, `reach` faces each.
        const int top = levels-1;
        const double h = geom[top].CellSize(0);
        const int row0 = int(std::ceil((1-lo[0])/h-1e-9)), plane = int(std::lround(-lo[2]/h));
        const int rows = s.section ? region[top].length(1) : int(std::floor(tip/h+1e-9));
        const auto along = [&](int i) { return lo[0]+(row0+i+.5)*h-1; };
        std::vector<double> behind;
        for (int j = 0; j < rows; ++j) for (int i = 0; i < reach; ++i) { behind.push_back(1+along(i)); behind.push_back((j+.5)*h); behind.push_back(0.); }
        const auto known_behind = complete(behind);
        const double sheet_seconds = amrex::second()-before_sheet;

        // The part s^(k-1) of the vertical speed, beside s^(3k-1) and s^(5k-1), the next flows in the open corner
        // that are odd in z. Cells near the edge count most, as in the 2D fit.
        const double slope = -5*s.thickness*(.14845-.126-.7032+.8529-.4144);
        const double corner = 3.14159265358979323846/(2*3.14159265358979323846-2*std::atan(slope));
        std::array<double,reach> kutta{};                    // weights that give the strength from the speeds
        {
            std::array<std::array<double,3>,3> m{}, inverse;
            std::array<std::array<double,3>,reach> basis;
            std::array<double,reach> weight;
            for (int i = 0; i < reach; ++i) {
                const double d = along(i)/h;
                basis[i] = {std::pow(d, corner-1), std::pow(d, 3*corner-1), std::pow(d, 5*corner-1)};
                weight[i] = edge_weight(d);
                if (weight[i] > 0 && row0+i > region[top].bigEnd(0)) amrex::Abort("the finest grid ends before the last face of the fit at the edge");
                for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) m[a][b] += weight[i]*basis[i][a]*basis[i][b];
            }
            if (!invert<3>(m, inverse)) amrex::Abort("the fit at the edge failed");
            for (int i = 0; i < reach; ++i) for (int a = 0; a < 3; ++a) kutta[i] += weight[i]*inverse[0][a]*basis[i][a];
        }

        // Fit of r beside each piece of the finest wall: a quadratic through the cells on its side of the wing,
        // with the known normal slope. `rows_of` keeps the three rows that give the gradient.
        struct Fit { std::vector<IntVect> cells; std::vector<double> row; double slope[3]; bool good; };
        std::vector<Fit> fits(walls[top].size());
        for (std::size_t n = 0; n < fits.size(); ++n) {
            const auto& w = walls[top][n];
            const auto fl = factory[top]->getMultiEBCellFlagFab()[w.box].const_array();
            const double size = std::sqrt(w.area[0]*w.area[0]+w.area[1]*w.area[1]+w.area[2]*w.area[2]);
            const double normal[3] = {w.area[0]/size, w.area[1]/size, w.area[2]/size};
            constexpr int N = 10;
            std::array<std::array<double,N>,N> m{}, inverse;
            std::vector<std::array<double,N>> basis; std::vector<double> weight;
            auto& f = fits[n];
            for (int k = -2; k <= 2; ++k) for (int j = -2; j <= 2; ++j) for (int i = -2; i <= 2; ++i) {
                IntVect c = w.cell+IntVect(i,j,k);
                double d[3];
                for (int a = 0; a < 3; ++a) d[a] = ((a == 1 ? 0. : lo[a])+(c[a]+.5)*h-w.at[a])/h;
                if (c[1] < 0) c[1] = -1-c[1];                 // mirror image behind the plane of symmetry
                if (c[1] >= geom[top].Domain().length(1)) continue;
                const double zc = lo[2]+(c[2]+.5)*h;
                if (zc*w.at[2] < 0 || !fl.contains(c[0],c[1],c[2]) || fl(c[0],c[1],c[2]).isCovered()) continue;
                const std::array<double,N> b{1, d[0], d[1], d[2], d[0]*d[0], d[1]*d[1], d[2]*d[2], d[0]*d[1], d[0]*d[2], d[1]*d[2]};
                const double q = 1/(1+d[0]*d[0]+d[1]*d[1]+d[2]*d[2]);
                for (int a = 0; a < N; ++a) for (int e = 0; e < N; ++e) m[a][e] += q*b[a]*b[e];
                f.cells.push_back(c); basis.push_back(b); weight.push_back(q);
            }
            constexpr double wall_weight = 100;
            for (int a = 0; a < 3; ++a) for (int e = 0; e < 3; ++e) m[1+a][1+e] += wall_weight*normal[a]*normal[e];
            f.good = f.cells.size() >= 14 && invert<N>(m, inverse);
            if (!f.good) continue;
            for (int g = 0; g < 3; ++g) {
                for (std::size_t c = 0; c < f.cells.size(); ++c) {
                    double sum = 0;
                    for (int a = 0; a < N; ++a) sum += inverse[1+g][a]*basis[c][a];
                    f.row.push_back(sum*weight[c]/h);
                }
                f.slope[g] = 0;
                for (int a = 0; a < 3; ++a) f.slope[g] += wall_weight*inverse[1+g][1+a]*normal[a];
            }
        }

        // One solve for each known flow.
        Vector<MultiFab> phi(levels), rhs(levels), zero(levels);
        Vector<Array<MultiFab,3>> one(levels), flux(levels);
        for (int l = 0; l < levels; ++l) {
            phi[l].define(grids[l], maps[l], 1, 2, MFInfo(), *factory[l]);
            rhs[l].define(grids[l], maps[l], 1, 0, MFInfo(), *factory[l]);
            zero[l].define(grids[l], maps[l], 1, 0, MFInfo(), *factory[l]); zero[l].setVal(0.);
            for (int d = 0; d < 3; ++d) {
                const auto faces = amrex::convert(grids[l], IntVect::TheDimensionVector(d));
                one[l][d].define(faces, maps[l], 1, 0, MFInfo(), *factory[l]); one[l][d].setVal(1.);
                flux[l][d].define(faces, maps[l], 1, 0, MFInfo(), *factory[l]);
            }
        }
        MLEBABecLap op(geom, grids, maps, LPInfo(), amrex::GetVecOfConstPtrs(factory));
        op.setDomainBC({LinOpBCType::Dirichlet, LinOpBCType::Neumann, LinOpBCType::Dirichlet},
                       {LinOpBCType::Dirichlet, s.section ? LinOpBCType::Neumann : LinOpBCType::Dirichlet, LinOpBCType::Dirichlet});
        op.setScalars(0., 1.);
        for (int l = 0; l < levels; ++l) { phi[l].setVal(0.); op.setLevelBC(l, &phi[l]); op.setACoeffs(l, zero[l]); op.setBCoeffs(l, amrex::GetArrOfConstPtrs(one[l])); }
        std::vector<double> strength(std::size_t(rows)*solves), wall_speed(walls[top].size()*3*solves);
        std::vector<int> iterations;
        double worst_residual = 0, imbalance = 0;
        const double before_solves = amrex::second();
        for (int n = 0; n < solves; ++n) {
            double largest = 0;
            for (int l = 0; l < levels; ++l) {
                phi[l].setVal(0.); rhs[l].setVal(0.);
                const double H = geom[l].CellSize(0);
                for (std::size_t p = 0; p < walls[l].size(); ++p) {
                    const auto& w = walls[l][p];
                    const double* q = &known[l][(p*solves+n)*3];
                    const double out = q[0]*w.area[0]+q[1]*w.area[1]+q[2]*w.area[2];
                    const double vf = factory[l]->getVolFrac()[w.box].const_array()(w.cell[0],w.cell[1],w.cell[2]);
                    rhs[l][w.box].array()(w.cell[0],w.cell[1],w.cell[2]) = -out/(vf*H);
                    largest = std::max(largest, std::abs(out/(vf*H)));
                }
            }
            MLMG mlmg(op);
            mlmg.setMaxIter(100); mlmg.setVerbose(0);
            mlmg.solve(amrex::GetVecOfPtrs(phi), amrex::GetVecOfConstPtrs(rhs), s.tol, 0.);
            iterations.push_back(mlmg.getNumIters());
            worst_residual = std::max(worst_residual, double(mlmg.getFinalResidual())/largest);

            // Mass: put the sum of the small fluxes on the edge of each finer grid, then balance the cells outside it.
            mlmg.getFluxes(amrex::GetVecOfArrOfPtrs(flux), MLMG::Location::FaceCentroid);
            for (int l = top; l > 0; --l) EB_average_down_faces(amrex::GetArrOfConstPtrs(flux[l]), amrex::GetArrOfPtrs(flux[l-1]), 2, 0);
            for (int l = 0; l < top; ++l) {
                const double H = geom[l].CellSize(0);
                const Box inner = amrex::coarsen(region[l+1], 2);
                for (MFIter mfi(phi[l]); mfi.isValid(); ++mfi) {
                    const auto u = flux[l][0].const_array(mfi), v = flux[l][1].const_array(mfi), w = flux[l][2].const_array(mfi);
                    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                        if (!inner.contains(IntVect(i,j,k)))
                            imbalance = std::max(imbalance, std::abs(u(i+1,j,k)-u(i,j,k)+v(i,j+1,k)-v(i,j,k)+w(i,j,k+1)-w(i,j,k))*H*H);
                    });
                }
            }

            phi[top].FillBoundary();
            for (MFIter mfi(phi[top]); mfi.isValid(); ++mfi) {
                const auto p = phi[top].const_array(mfi);
                const Box& b = mfi.validbox();
                if (b.smallEnd(2) > plane || b.bigEnd(2) < plane) continue;
                for (int j = std::max(0, b.smallEnd(1)); j <= std::min(rows-1, b.bigEnd(1)); ++j)
                    for (int i = 0; i < reach; ++i) {
                        const int c = row0+i;
                        if (c < b.smallEnd(0) || c > b.bigEnd(0)) continue;
                        const double w = (p(c,j,plane)-p(c,j,plane-1))/h+known_behind[((std::size_t(j)*reach+i)*solves+n)*3+2];
                        strength[std::size_t(j)*solves+n] += kutta[i]*w;
                    }
            }
            for (std::size_t q = 0; q < fits.size(); ++q) {
                if (!fits[q].good) continue;
                const auto& w = walls[top][q];
                const auto p = phi[top][w.box].const_array();
                const double* u = &known[top][(q*solves+n)*3];
                const double size = std::sqrt(w.area[0]*w.area[0]+w.area[1]*w.area[1]+w.area[2]*w.area[2]);
                const double wanted = -(u[0]*w.area[0]+u[1]*w.area[1]+u[2]*w.area[2])/size;
                const std::size_t m = fits[q].cells.size();
                for (int d = 0; d < 3; ++d) {
                    double sum = fits[q].slope[d]*wanted;
                    for (std::size_t c = 0; c < m; ++c) {
                        const auto& at = fits[q].cells[c];
                        sum += fits[q].row[d*m+c]*p(at[0],at[1],at[2]);
                    }
                    wall_speed[(q*solves+n)*3+d] = u[d]+sum;
                }
            }
        }
        const double solve_seconds = amrex::second()-before_solves;
        ParallelDescriptor::ReduceRealSum(strength.data(), int(strength.size()));
        ParallelDescriptor::ReduceRealMax(imbalance);
        long long pieces = (long long)walls[top].size(), failed = std::count_if(fits.begin(), fits.end(), [](const Fit& f) { return !f.good; });
        double memory = peak_memory_mb();
        ParallelDescriptor::ReduceLongSum(pieces); ParallelDescriptor::ReduceLongSum(failed); ParallelDescriptor::ReduceRealSum(memory);
        const bool speaks = ParallelDescriptor::IOProcessor();
        const auto print = [&](const char* format, auto... values) { if (speaks) std::printf(format, values...); };

        print("{\"cells_per_chord\": %d, \"processes\": %d, \"levels\": %d, \"section\": %d, \"aspect\": %g, \"thickness\": %g, \"box\": %g, \"offset\": %g, "
                    "\"chordwise\": %d, \"spanwise\": %d, \"cells\": %lld, \"finest_cells\": %lld, \"wall_pieces\": %lld, \"failed_fits\": %lld, ",
                    s.cells, ParallelDescriptor::NProcs(), levels, s.section, s.aspect, s.thickness, s.half*h0, s.offset, s.chordwise, (int(sheet.ys.size())-1)/2, cells,
                    (long long)grids[top].numPts(), pieces, failed);
        print("\"solid\": %.8g, \"solid_from\": %.6g, \"solid_to\": %.6g, \"solid_tip\": %.6g, \"imbalance\": %.3e, \"residual\": %.3e, "
                    "\"geometry_seconds\": %.2f, \"sheet_seconds\": %.2f, \"solve_seconds\": %.2f, \"solves\": %d, \"memory_mb\": %.0f, \"iterations\": [",
                    solid, first, last, farthest, imbalance, worst_residual, geometry_seconds, sheet_seconds, solve_seconds, solves, memory);
        for (std::size_t n = 0; n < iterations.size(); ++n) print("%s%d", n ? ", " : "", iterations[n]);
        print("], \"runs\": [");
        for (std::size_t a = 0; a < s.alpha.size(); ++a) {
            const double angle = s.alpha[a]*3.14159265358979323846/180, U[2] = {std::cos(angle), std::sin(angle)};
            const int used = s.section ? rows : rows-2;      // the last two rows feel the corner of the tip
            std::vector<std::vector<double>> m(used, std::vector<double>(shapes));
            std::vector<double> b(used), mix(solves);
            for (int j = 0; j < used; ++j) {
                const double* q = &strength[std::size_t(j)*solves];
                b[j] = -(U[0]*q[0]+U[1]*q[1]);
                for (int n = 0; n < shapes; ++n) m[j][n] = q[2+n];
            }
            const auto c = least_squares(m, b);
            mix[0] = U[0]; mix[1] = U[1];
            std::copy(c.begin(), c.end(), mix.begin()+2);
            double left = 0, whole = 0;                       // what the shapes cannot take away of the flow around the edge
            for (int j = 0; j < used; ++j) {
                double r = -b[j];
                for (int n = 0; n < shapes; ++n) r += m[j][n]*c[n];
                left += r*r; whole += b[j]*b[j];
            }
            const auto gamma = [&](double y) { double g = 0; for (int n = 0; n < shapes; ++n) g += c[n]*sheet.strength(n, y); return g; };
            double total = 0;                                 // integral of the circulation over the half span
            for (std::size_t j = 0; j+1 < sheet.ys.size() && !s.section; ++j) if (sheet.ys[j] >= 0) {
                const double d = sheet.ys[j+1]-sheet.ys[j], mid = sheet.ys[j]+.5*d;
                total += d/6*(gamma(sheet.ys[j])+4*gamma(mid)+gamma(sheet.ys[j+1]));
            }
            // Force from the pressure on the finest wall, 1 - |u|^2.
            double force[3]{}, area = 0;
            std::vector<double> speed(walls[top].size()*3);
            for (std::size_t p = 0; p < walls[top].size(); ++p) {
                for (int d = 0; d < 3; ++d) for (int n = 0; n < solves; ++n) speed[p*3+d] += mix[n]*wall_speed[(p*solves+n)*3+d];
                const double cp = 1-(speed[p*3]*speed[p*3]+speed[p*3+1]*speed[p*3+1]+speed[p*3+2]*speed[p*3+2]);
                for (int d = 0; d < 3; ++d) force[d] += cp*walls[top][p].area[d]*h*h;    // the area points into the wing
                area += std::hypot(walls[top][p].area[0], walls[top][p].area[1], walls[top][p].area[2])*h*h;
            }
            ParallelDescriptor::ReduceRealSum(force, 3); ParallelDescriptor::ReduceRealSum(area);
            const double reference = s.section ? width : tip;
            const double lift = (force[2]*U[0]-force[0]*U[1])/reference, drag = (force[0]*U[0]+force[2]*U[1])/reference;
            print("%s{\"alpha\": %g, \"cl_circulation\": %.8f, \"cl_pressure\": %.8f, \"cd_pressure\": %.8f, \"edge_left\": %.3e, \"wetted\": %.6f, \"y\": [",
                        a ? ", " : "", s.alpha[a], s.section ? 2*gamma(0) : 2*total/tip, lift, drag, std::sqrt(left/std::max(whole, 1e-300)), area);
            const int stations = s.section ? 1 : 60;
            for (int j = 0; j < stations; ++j) print("%s%.6f", j ? ", " : "", s.section ? 0. : tip*(j+.5)/stations);
            print("], \"circulation\": [");
            for (int j = 0; j < stations; ++j) print("%s%.8f", j ? ", " : "", gamma(s.section ? 0. : tip*(j+.5)/stations));
            print("]}");
            if (s.out.empty() || a) continue;
            if (std::FILE* f = std::fopen((s.out+"-wall-"+std::to_string(ParallelDescriptor::MyProc())+".csv").c_str(), "wb")) {
                std::fprintf(f, "x,y,z,area_x,area_y,area_z,u,v,w\n");
                for (std::size_t p = 0; p < walls[top].size(); ++p) if (fits[p].good) std::fprintf(f, "%.5f,%.5f,%.5f,%.4e,%.4e,%.4e,%.5f,%.5f,%.5f\n",
                    walls[top][p].at[0], walls[top][p].at[1], walls[top][p].at[2], walls[top][p].area[0]*h*h, walls[top][p].area[1]*h*h, walls[top][p].area[2]*h*h,
                    speed[p*3], speed[p*3+1], speed[p*3+2]);
                std::fclose(f);
            }
        }
        print("]}\n");
    } catch (const std::exception& e) {
        std::printf("{\"error\": \"%s\"}\n", e.what());
        status = 1;
    }
    amrex::Finalize();
    return status;
}
