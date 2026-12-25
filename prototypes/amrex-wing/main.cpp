// Issue #40: potential flow around a wing on nested grids of cut cells. The wing comes from formulas or from a surface mesh.
//
// The velocity is U + u_sheet + grad r. The sheet (sheet.hpp) lies inside the wing and along the wake, and carries
// the whole jump in potential, so r is continuous and AMReX can solve it on grids of different size. Without flow
// through the wall,
//
//     div grad r = 0,   dr/dn = -(U + u_sheet).n on the wall,   r = 0 on the far box.
//
// Everything is linear in the stream and in the circulation: one solve for the stream along x, one for the stream
// along z and one for each spanwise shape of the sheet give the wing at every incidence. The circulation follows
// from the Kutta condition. Behind the edge, in the plane of the wake, the speed across it of a flow around the edge
// goes as s^(k-1), with k = pi/(2 pi - edge angle), and the circulation takes that part away along the span.
//
// The sharp edge must lie on a grid plane. Straight lines join the root section to the tip section, so the edge is
// straight, and the grid is slanted: its coordinates are x, y and Z = z - s y, with s the climb of the edge. In them
//
//     div grad r = r_xx + r_yy + (1+s^2) r_ZZ - 2 s r_yZ .
//
// AMReX solves the first three terms. The last one is taken from the pass before and the solve repeated.
//
// The root chord is 1, the root's trailing edge at x = 1, z = 0, and the half wing at y > 0 has the plane of
// symmetry y = 0 on the box.
#include "field.hpp"
#include "mesh.hpp"
#include "sheet.hpp"
#include <AMReX.H>
#include <AMReX_EB2.H>
#include <AMReX_EBFabFactory.H>
#include <AMReX_EBMultiFabUtil.H>
#include <AMReX_MLEBABecLap.H>
#include <AMReX_MLMG.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_ParmParse.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_PhysBCFunct.H>
#include <complex>
#include <map>
#include <cstdio>
#include <exception>
#include <fstream>
#include <memory>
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

// The wing in the grid's coordinates. The quarter-chord line leans back by the sweep and climbs by the dihedral, the tip section is
// turned about its quarter chord, and straight lines join the two sections. A section between them is the same one, turned
// less and shorter by a hair. `turn` turns the whole wing nose up in the grid.
struct Wing {
    double thickness, tip;                                  // the tip is cut off along the stream
    double root[2]{1, 0}, end[2]{1, 0};                     // chord vectors (x, z) of the root and tip sections, nose to tail
    double lean = 0, rise = 0;                              // of the trailing edge, per unit of span
    std::shared_ptr<const WingMesh> mesh;                   // if there is one, the shape comes from it and not from the formulas

    explicit Wing(std::shared_ptr<const WingMesh> m) : thickness(0), tip(m->tip), lean(m->lean), rise(m->rise), mesh(std::move(m)) {}
    Wing(double t, double b, double sweep, double twist, double dihedral, double turn) : thickness(t), tip(b) {
        const double degree = 3.14159265358979323846/180, a = turn*degree, c = (turn+twist)*degree;
        root[0] = std::cos(a); root[1] = -std::sin(a); end[0] = std::cos(c); end[1] = -std::sin(c);
        if (sweep == 0 && twist == 0 && dihedral == 0) return;
        const double x = std::tan(sweep*degree), z = std::tan(dihedral*degree);
        lean = x*std::cos(a)+z*std::sin(a)+.75*(end[0]-root[0])/tip;
        rise = z*std::cos(a)-x*std::sin(a)+.75*(end[1]-root[1])/tip;
    }
    void chord(double y, double* e) const {
        if (mesh) { e[0] = mesh->at(y, 1); e[1] = mesh->at(y, 2); return; }
        const double f = std::min(1., std::abs(y)/tip);
        for (int d = 0; d < 2; ++d) e[d] = root[d]+f*(end[d]-root[d]);
    }
    double edge(double y) const { return 1+lean*std::abs(y); }
    // Focus of the round nose in space, (x, z), where the flow around it has its singularity.
    void nose(double y, double* focus) const {
        double e[2];
        chord(y, e);
        focus[0] = edge(y); focus[1] = rise*std::abs(y);
        if (mesh) {
            focus[0] += mesh->at(y, 5); focus[1] += mesh->at(y, 6);
            return;
        }
        const double half_radius = .5*1.1019*thickness*thickness;     // over the chord
        for (int d = 0; d < 2; ++d) focus[d] -= (1-half_radius)*e[d];
    }
    // Slopes of the upper and the lower side at the tail, against the chord line.
    std::array<double,2> tail_slopes(double y) const {
        if (mesh) return {mesh->at(y, 3), mesh->at(y, 4)};
        const double slope = -5*thickness*(.14845-.126-.7032+.8529-.4144);
        return {slope, slope};
    }
    // Along the chord from the nose, and across it, both over the chord.
    void local(double x, double y, double Z, double& along, double& across) const {
        double e[2];
        chord(y, e);
        const double q = e[0]*e[0]+e[1]*e[1], dx = x-edge(y);
        along = 1+(dx*e[0]+Z*e[1])/q; across = (Z*e[0]-dx*e[1])/q;
    }
    // Which side of the wing a point is on: of its chord line, and of the wake behind it.
    bool above(double x, double y, double Z) const {
        double a, b;
        local(x, y, Z, a, b);
        return (a < 1 ? b : Z) > 0;
    }
    // For the flow around it: 1 and -1 above and below the rear half of the chord line, 0 where open flow joins the two sides.
    int side(double x, double y, double Z) const {
        double a, b;
        local(x, y, Z, a, b);
        return a < .5 || a >= 1 || std::abs(y) >= tip ? 0 : b > 0 ? 1 : -1;
    }
    double depth(double x, double y, double Z) const { return (*this)(RealArray{x, y, Z}); }
    // Positive in the wing. Only the sign and the zero between two grid points matter.
    Real operator()(const RealArray& p) const {
        if (mesh) return mesh->sample({p[0], std::abs(p[1]), p[2]});
        double a, b;
        local(p[0], p[1], p[2], a, b);
        const double z = std::abs(b), in = a < 0 ? a-z : a > 1 ? 1-a-z : half_thickness(a, thickness)-z;
        return std::min(in, tip-std::abs(p[1]));
    }
    // Box around the part of the wing between two places along the span. False if there is none.
    bool around(double y0, double y1, double* lo, double* hi) const {
        if (mesh) return mesh->around(y0, y1, lo, hi);
        if (y0 > tip || y1 < 0) return false;
        lo[0] = lo[2] = 1e30; hi[0] = hi[2] = -1e30; lo[1] = std::max(y0, 0.); hi[1] = std::min(y1, tip);
        for (double y : {lo[1], hi[1]}) {
            double e[2];
            chord(y, e);
            lo[0] = std::min(lo[0], edge(y)-e[0]); hi[0] = std::max(hi[0], edge(y));
            lo[2] = std::min({lo[2], 0., -e[1]}); hi[2] = std::max({hi[2], 0., -e[1]});
        }
        const double nose = .5*thickness*std::max(std::abs(root[1]), std::abs(end[1]));    // a turned nose reaches further
        lo[0] -= nose; lo[2] -= .5*thickness; hi[2] += .5*thickness;
        return true;
    }
};

// AMReX asks for the sign at every grid point of the box, billions of them on a fine grid. Far from the wing the answer is known.
struct Shop : EB2::GeometryShop<Wing> {
    Wing wing;
    double largest;                                         // cell that still sees the wing; larger ones only speed up the solver
    Shop(const Wing& w, double base) : EB2::GeometryShop<Wing>(w), wing(w), largest(1.01*base) {}
    int getBoxType(const Box& nodes, const Geometry& geom, RunOn where, const Box& bounding) const noexcept {
        const auto lo = geom.ProbLoArray();
        const auto h = geom.CellSizeArray();
        if (h[0] > largest) return allregular;
        double a[3], b[3], from[3], to[3];
        for (int d = 0; d < 3; ++d) { a[d] = lo[d]+(nodes.smallEnd(d)-1)*h[d]; b[d] = lo[d]+(nodes.bigEnd(d)+1)*h[d]; }
        if (a[1] < 0) { b[1] = std::max(b[1], -a[1]); a[1] = 0; }
        if (!wing.around(a[1]-1e-6, b[1]+1e-6, from, to)) return allregular;
        for (int d : {0, 2}) if (a[d] > to[d]+1e-6 || b[d] < from[d]-1e-6) return allregular;
        return EB2::GeometryShop<Wing>::getBoxType(nodes, geom, where, bounding);
    }
};

// The fit at the edge looks this far behind it. Its weight falls to zero from 7.5 to 8.5 cells.
constexpr int reach = 12;
double edge_weight(double cells) {
    const double t = std::clamp(8.5-cells, 0., 1.);
    return t*t*(3-2*t)/(1+cells*cells);
}

// Coordinates across a round nose in which its wall is straight and the flow smooth: the square root of the distance from the focus, measured from `at` and
// scaled so that a step of one cell along the wall there is 1. With the place along y they take the place of x, y, z in the fits near the nose.
// The root jumps across a line that starts at the focus. For a piece of wall above the chord line it runs down from there, and else up, away from the
// cells of the fit. Its direction has no other effect.
struct Rooted {
    const Wing& wing;
    double h, at[3];
    std::complex<double> aside;                             // from the direction of the chord to that of the jump
    std::complex<double> root, turn;                        // the square root at `at`, and its slope along the wall per cell
    double slopes[3][3];                                    // of the three coordinates over x, y, z in cells, at `at`

    std::complex<double> jump(double y) const {
        double e[2];
        wing.chord(y, e);
        return aside*std::complex<double>(e[0], e[1])/std::hypot(e[0], e[1]);
    }
    std::complex<double> of(double x, double y, double z) const {
        double focus[2];
        wing.nose(y, focus);
        return std::sqrt(-std::complex<double>(x-focus[0], z-focus[1])/(jump(y)*h));
    }
    Rooted(const Wing& w, double cell, const double* p, const double* normal, bool over) : wing(w), h(cell), at{p[0], p[1], p[2]}, aside(0, over ? -1 : 1) {
        const std::complex<double> e = jump(at[1]), i(0, 1);
        root = of(at[0], at[1], at[2]);
        std::complex<double> tangent = i*std::complex<double>(normal[0], normal[2]);
        tangent /= std::abs(tangent);
        turn = -tangent/(2.*root*e);
        const double away = 1e-5*h;                         // the focus moves along the span, and the coordinates with it
        const auto along = (of(at[0], at[1]+away, at[2])-of(at[0], at[1]-away, at[2]))/turn*(h/(2*away)), one = std::conj(tangent);
        const double all[3][3] = {{one.real(), along.real(), -one.imag()}, {0, 1, 0}, {one.imag(), along.imag(), one.real()}};
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) slopes[a][b] = all[a][b];
    }
    void operator()(double x, double y, double z, double* out) const {
        const auto s = (of(x, y, z)-root)/turn;
        out[0] = s.real(); out[1] = (y-at[1])/h; out[2] = s.imag();
    }
};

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
    double sweep = 0, twist = 0, dihedral = 0; // degrees: of the quarter-chord line; of the tip against the root, nose up; of the quarter-chord line
    double turn = 0;                // degrees by which the wing is turned nose up in the grid; the stream turns with it
    int passes = 30, extra = 0;     // most passes of the cross terms, 1 leaves them out; and passes more than needed
    int verbose = 0;                // of AMReX's solver
    double bottom = 1e-4;           // relative tolerance on its coarsest grid
    int dipoles = 0;                // 1: the known flow of dipoles in the wing instead, as a check
    int section = 0;                // 1: the wing spans the box, for the flow of a section
    int slab = 16;                  // the width of that box in largest cells: nothing changes along it, so 8 gives the same flow for half the memory (4 is too few for multigrid)
    int chordwise = 16;             // pieces of the sheet along the chord
    int spanwise = 0;               // pieces along the half span at the sines of even angles; 0: graded towards the tip
    double last = 1, ratio = 1.6, most = .5; // graded: the last piece in cells, the growth inwards, the longest in chords
    double first = 0;               // the piece at the root in chords, growing outwards; 0: not graded there
    int any_last = 0;               // 1 allows a last piece below half a cell, which the rows of cells no longer determine
    double offset = .3;            // of the leading edge from a grid plane, in largest cells
    int pad = 6;                    // cells around the wing on every level
    std::vector<double> alpha{4.};
    double tol = 1e-10;
    int threads = 4, max_grid = 32;
    std::string out;                // prefix of the files with the wall
    std::string points, lines;      // files with places, three numbers each: where to give the velocity, and where streamlines start
    double until = 3;               // the streamlines end at this x
    int fit = 1;                    // of the speed on the wall: 1 follows the round nose, 0 is a quadratic in space everywhere
    int inside = 1;                 // 0: the fit at the nose leaves out the cut cells whose centre lies inside the wing; tried and not kept
    double nose = 0;                // over this part of the chord, write what the fits of the wall speed are made from to <out>-nose-<rank>.bin
    std::string mesh;               // file of a wing prepared from a surface mesh, instead of the shape settings above
};

struct Wall { int box; IntVect cell; double at[3], area[3]; };  // in space, not in the slanted grid; area: out of the fluid, over h^2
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
        pp.query("sweep", s.sweep); pp.query("twist", s.twist); pp.query("dihedral", s.dihedral); pp.query("turn", s.turn);
        pp.query("passes", s.passes); pp.query("extra", s.extra); pp.query("dipoles", s.dipoles); pp.query("verbose", s.verbose); pp.query("bottom", s.bottom);
        pp.query("aspect", s.aspect); pp.query("section", s.section); pp.query("slab", s.slab); pp.query("chordwise", s.chordwise);
        pp.query("spanwise", s.spanwise); pp.query("last", s.last); pp.query("any_last", s.any_last); pp.query("ratio", s.ratio); pp.query("most", s.most); pp.query("first", s.first); pp.query("offset", s.offset);
        pp.query("pad", s.pad); pp.queryarr("alpha", s.alpha); pp.query("tol", s.tol); pp.query("threads", s.threads);
        pp.query("max_grid", s.max_grid); pp.query("out", s.out); pp.query("mesh", s.mesh);
        pp.query("points", s.points); pp.query("lines", s.lines); pp.query("until", s.until); pp.query("nose", s.nose); pp.query("fit", s.fit); pp.query("inside", s.inside);
        if (s.verbose) std::setvbuf(stdout, nullptr, _IONBF, 0);
        const int levels = 1+int(std::lround(std::log2(s.cells*s.base)));
        if (std::abs(s.base*s.cells-std::pow(2., levels-1)) > 1e-9 || levels < 2) amrex::Abort("cells*base must be a power of two");
        if (s.last < .5 && !s.any_last) amrex::Abort("last must be at least 0.5: shorter pieces at the tip give a wrong load there");
        if (s.section && (s.sweep != 0 || s.twist != 0 || s.dihedral != 0)) amrex::Abort("a section has no sweep, twist or dihedral");
        if (!s.mesh.empty()) for (const char* name : {"aspect", "thickness", "sweep", "twist", "dihedral", "turn", "section"})
            if (pp.contains(name)) amrex::Abort(std::string("a wing from a mesh has its own shape; leave out ")+name);
        const auto places = [&](const std::string& path) {
            std::vector<std::array<double,3>> out;
            if (path.empty()) return out;
            if (s.out.empty()) amrex::Abort("points and lines need `out`, the prefix of the files to write");
            std::ifstream in(path);
            for (std::array<double,3> p; in >> p[0] >> p[1] >> p[2];) out.push_back(p);
            if (out.empty() || !in.eof()) amrex::Abort("no places, or something other than numbers, in "+path);
            return out;
        };
        const auto wanted_points = places(s.points), wanted_lines = places(s.lines);
        const bool wants_field = !wanted_points.empty() || !wanted_lines.empty();
        const double start = amrex::second();
        const Wing wing = s.mesh.empty() ? Wing(s.thickness, s.section ? 1e30 : s.aspect/2, s.sweep, s.twist, s.dihedral, s.turn)
                                         : Wing(std::make_shared<const WingMesh>(s.mesh));
        const double tip = wing.tip, plan = wing.mesh ? wing.mesh->area : tip;     // area of the half wing's plan
        if (wing.mesh) { s.aspect = 2*tip*tip/plan; s.thickness = 0; }
        const double rise = wing.rise;

        // Nested grids of blocks of 8 cells. Each level but the first covers the wing and `pad` of its own cells around it.
        const int across = s.section ? s.slab : s.half;
        const double h0 = s.base, width = across*h0;
        if (!s.section && width < tip+4) amrex::Abort("the tip is less than 4 chords from the end of the box; raise half");
        const std::array<Real,3> lo{(s.offset-s.half)*h0, 0., -s.half*h0};
        const std::array<Real,3> hi{lo[0]+2*s.half*h0, width, s.half*h0};
        Vector<Geometry> geom(levels);
        Vector<BoxArray> grids(levels);
        Vector<DistributionMapping> maps(levels);
        Box domain(IntVect(0), IntVect(2*s.half-1, across-1, 2*s.half-1));
        for (int l = 0; l < levels; ++l) { geom[l].define(domain, RealBox(lo, hi), CoordSys::cartesian, Array<int,3>{0,0,0}); domain.refine(2); }
        const int top = levels-1;
        const double h = geom[top].CellSize(0);
        // Behind the edge the fit uses the faces in the plane of the wake that are open from side to side.
        const double narrow = std::sqrt((1+rise*rise)/(1+wing.lean*wing.lean+rise*rise)); // distance from the edge over the distance along x
        const auto row_start = [&](int j) { return int(std::ceil((std::max(wing.edge(j*h), wing.edge((j+1)*h))-lo[0])/h-1e-9)); };
        const auto along = [&](int j, int i) { return (lo[0]+(row_start(j)+i+.5)*h-wing.edge((j+.5)*h))*narrow; };
        const int rows = s.section ? geom[top].Domain().length(1) : int(std::floor(tip/h+1e-9));
        // A row of blocks: from and to, along x, for a place across the span and in height.
        using Runs = std::map<std::pair<int,int>, std::pair<int,int>>;
        Runs finer;
        for (int l = top; l > 0; --l) {
            const double size = 8*geom[l].CellSize(0), room = s.pad*geom[l].CellSize(0);
            Runs runs;
            const auto cover = [&](int j, int k, int a, int b) {
                auto [at, fresh] = runs.try_emplace({j,k}, a, b);
                if (!fresh) at->second = {std::min(at->second.first, a), std::max(at->second.second, b)};
            };
            const int most = geom[l].Domain().length(1)/8;
            for (int j = 0; j < most; ++j) {
                double from[3], to[3];
                if (!wing.around(s.section ? 0 : j*size-room, s.section ? 0 : (j+1)*size+room, from, to)) continue;
                from[0] -= room; to[0] += room;
                if (l == top) for (int row = 8*j; row < std::min(rows, 8*(j+1)); ++row) {
                    int faces = 0;
                    while (faces < reach && edge_weight(along(row, faces)/h) > 0) ++faces;
                    to[0] = std::max(to[0], lo[0]+(row_start(row)+faces)*h);
                }
                const int a = int(std::floor((from[0]-lo[0])/size+1e-9)), b = int(std::ceil((to[0]-lo[0])/size-1e-9))-1;
                const int c = int(std::floor((from[2]-room-lo[2])/size+1e-9)), d = int(std::ceil((to[2]+room-lo[2])/size-1e-9))-1;
                for (int k = c; k <= d; ++k) cover(j, k, a, b);
            }
            const int blocks = geom[l].Domain().length(0)/8;
            // The finer level, with two cells of this one around it.
            for (const auto& [place, run] : finer) {
                const auto half = [](int cell) { return int(std::floor(cell/8.)); };
                for (int j = half(4*place.first-2); j <= half(4*place.first+5); ++j) for (int k = half(4*place.second-2); k <= half(4*place.second+5); ++k)
                    if (j >= 0 && j < most) cover(j, k, half(4*run.first-2), half(4*run.second+5));
            }
            for (const auto& [place, run] : runs)
                if (run.first < 0 || run.second >= blocks || place.second < 0 || place.second >= blocks) amrex::Abort("the box is too small for the wing");
            // Join equal rows in height, then across the span.
            struct Slab { int a, b, j0, j1, k0, k1; };
            std::vector<Slab> slabs;
            for (const auto& [place, run] : runs) {
                if (!slabs.empty()) {
                    auto& q = slabs.back();
                    if (q.j0 == place.first && q.k1+1 == place.second && q.a == run.first && q.b == run.second) { ++q.k1; continue; }
                }
                slabs.push_back({run.first, run.second, place.first, place.first, place.second, place.second});
            }
            std::vector<Slab> joined;
            for (const auto& q : slabs) {
                auto same = std::find_if(joined.begin(), joined.end(), [&](const Slab& r) { return r.j1+1 == q.j0 && r.a == q.a && r.b == q.b && r.k0 == q.k0 && r.k1 == q.k1; });
                if (same != joined.end()) same->j1 = q.j1; else joined.push_back(q);
            }
            BoxList list;
            for (const auto& q : joined) list.push_back(Box(IntVect(8*q.a, 8*q.j0, 8*q.k0), IntVect(8*q.b+7, 8*q.j1+7, 8*q.k1+7)));
            grids[l].define(list); grids[l].maxSize(s.max_grid);
            finer = runs;
        }
        grids[0].define(geom[0].Domain()); grids[0].maxSize(s.max_grid);
        for (int l = 0; l < levels; ++l) maps[l].define(grids[l]);
        // Two levels more than the grids need, for the multigrid solver. Only required levels are built from the shape. Others are
        // derived from finer cells, which fails on a thin wing, and the solver would iterate on the whole base grid instead.
        EB2::Build(Shop(wing, s.base), geom.back(), levels+1, levels+1, 1, false);
        Vector<std::unique_ptr<EBFArrayBoxFactory>> factory(levels);
        for (int l = 0; l < levels; ++l) factory[l] = makeEBFabFactory(geom[l], grids[l], maps[l], {2,2,2}, EBSupport::full);
        const double geometry_seconds = amrex::second()-start;
        if (s.verbose) amrex::Print() << "geometry " << geometry_seconds << " s\n";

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
                    const double y = (j+.5+bc(i,j,k,1))*h, up = az(i,j,k)-az(i,j,k+1);
                    Wall w{mfi.index(), IntVect(i,j,k), {lo[0]+(i+.5+bc(i,j,k,0))*h, y, lo[2]+(k+.5+bc(i,j,k,2))*h+rise*y},
                           {ax(i,j,k)-ax(i+1,j,k), ay(i,j,k)-ay(i,j+1,k)-rise*up, up}};
                    walls[l].push_back(w);
                });
            }
        }
        ParallelDescriptor::ReduceLongSum(cells); ParallelDescriptor::ReduceRealSum(solid);
        ParallelDescriptor::ReduceRealMin(first); ParallelDescriptor::ReduceRealMax(last); ParallelDescriptor::ReduceRealMax(farthest);

        // The sheet lies in the plane of the edge and the wake. It starts at the focus of the nose, where the 2D solver starts it, or
        // further back where a turned section would come too close to that plane.
        Sheet sheet;
        sheet.lean = wing.lean; sheet.rise = rise;
        double nose = wing.mesh ? wing.mesh->sheet : 1.1019*s.thickness*s.thickness/2;
        const double steepest = std::max(std::abs(wing.root[1]/wing.root[0]), std::abs(wing.end[1]/wing.end[0]));
        if (!wing.mesh) for (double a = .999; a > nose; a -= .001) if ((1-a)*steepest > .7*half_thickness(a, s.thickness)) { nose = a; break; }
        if (nose > .7) amrex::Abort("the sheet does not fit into the wing: the sections are turned too far, or the tip chord is too short");
        sheet.set_chord(nose, 1., s.chordwise, 1000.);
        if (s.section) sheet.set_section(1e4); else
            sheet.set_span(s.spanwise ? Sheet::sine_knots(tip, s.spanwise) : Sheet::graded_knots(tip, s.last*geom[levels-1].CellSize(0), s.ratio, s.most, s.first));
        const int shapes = s.dipoles ? 0 : sheet.count(), solves = s.dipoles ? 1 : 2+shapes;
        std::vector<std::vector<double>> known(levels);      // known velocity at the walls: 3*solves per piece
        const double before_sheet = amrex::second();
        // Dipoles along (1, 1, 1) on the chord plane, with their images: a flow known exactly.
        const auto dipoles = [&](const double* p, double* velocity) {
            double value = 0;
            velocity[0] = velocity[1] = velocity[2] = 0;
            for (double y : {.15*tip, .5*tip, .85*tip}) for (double mirror : {1., -1.}) {
                double e[2];
                wing.chord(y, e);
                const double m[3] = {1, mirror, 1}, r[3] = {p[0]-wing.edge(y)+.7*e[0], p[1]-mirror*y, p[2]-rise*y+.7*e[1]};
                const double q = r[0]*r[0]+r[1]*r[1]+r[2]*r[2], c = std::pow(q, -1.5), mr = m[0]*r[0]+m[1]*r[1]+m[2]*r[2];
                value += mr*c;
                for (int d = 0; d < 3; ++d) velocity[d] += m[d]*c-3*mr*r[d]*c/q;
            }
            return value;
        };
        const auto complete = [&](const std::vector<double>& points) {
            if (s.dipoles) {
                std::vector<double> out(points.size());
                for (std::size_t i = 0; i < points.size(); i += 3) { dipoles(&points[i], &out[i]); for (int d = 0; d < 3; ++d) out[i+d] *= -1; }
                return out;
            }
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
        // Faces in the plane of the wake behind the edge: rows along y, `reach` faces each. The sheet's speed along itself jumps
        // there, and the mean of the two sides counts.
        const int plane = int(std::lround(-lo[2]/h));
        const double across_wake[3] = {0, -rise/std::sqrt(1+rise*rise), 1/std::sqrt(1+rise*rise)};
        std::vector<double> behind[2], known_behind;
        for (int side : {0, 1}) {
            for (int j = 0; j < rows; ++j) for (int i = 0; i < reach; ++i) {
                const double at[3] = {lo[0]+(row_start(j)+i+.5)*h, (j+.5)*h, rise*(j+.5)*h};
                for (int d = 0; d < 3; ++d) behind[side].push_back(at[d]+(side ? 1e-9 : -1e-9)*across_wake[d]);
            }
            const auto found = complete(behind[side]);
            if (side) for (std::size_t n = 0; n < found.size(); ++n) known_behind[n] = .5*(known_behind[n]+found[n]); else known_behind = found;
        }
        const double sheet_seconds = amrex::second()-before_sheet;

        // The part s^(k-1) of the speed across the wake, beside s^(3k-1) and s^(5k-1), the next flows in the open corner that are odd
        // about its bisector. Cells near the edge count most, as in the 2D fit. The corner is seen along the edge. A turned section
        // has its bisector at an angle to the wake, and the speed across the bisector is fitted: the stream leaves along it.
        struct Row { int start; std::array<double,reach> kutta; double direction[3]; };  // weights that give the strength from the speeds along `direction`
        std::vector<Row> edge(rows);
        for (int j = 0; j < rows; ++j) {
            Row& row = edge[j];
            row.start = row_start(j); row.kutta.fill(0);
            const double length = std::sqrt(1+wing.lean*wing.lean+rise*rise), line[3] = {wing.lean/length, 1/length, rise/length};
            const auto unit_across = [&](double x, double z, double* out) {   // (x, 0, z) without its part along the edge
                const double part = x*line[0]+z*line[2];
                out[0] = x-part*line[0]; out[1] = -part*line[1]; out[2] = z-part*line[2];
                const double size = std::sqrt(out[0]*out[0]+out[1]*out[1]+out[2]*out[2]);
                for (int d = 0; d < 3; ++d) out[d] /= size;
            };
            double e[2], upper[3], lower[3], wake[3];
            wing.chord((j+.5)*h, e);
            const auto slope = wing.tail_slopes((j+.5)*h);
            unit_across(-e[0]-slope[0]*e[1], -e[1]+slope[0]*e[0], upper);      // up the two sides from the edge
            unit_across(-e[0]+slope[1]*e[1], -e[1]-slope[1]*e[0], lower);
            unit_across(1, 0, wake);
            double cosine = 0, u = 0, v = 0;
            for (int d = 0; d < 3; ++d) { cosine += upper[d]*lower[d]; u -= (upper[d]+lower[d])*wake[d]; v -= (upper[d]+lower[d])*across_wake[d]; }
            const double corner = 3.14159265358979323846/(2*3.14159265358979323846-std::acos(cosine)), size = std::hypot(u, v);
            for (int d = 0; d < 3; ++d) row.direction[d] = (u*across_wake[d]-v*wake[d])/size;
            std::array<std::array<double,3>,3> m{}, inverse;
            std::array<std::array<double,3>,reach> basis;
            std::array<double,reach> weight;
            for (int i = 0; i < reach; ++i) {
                const double d = along(j, i)/h;
                basis[i] = {std::pow(d, corner-1), std::pow(d, 3*corner-1), std::pow(d, 5*corner-1)};
                weight[i] = edge_weight(d);
                if (weight[i] > 0 && (i == reach-1 || !grids[top].contains(IntVect(row.start+i, j, plane)) || !grids[top].contains(IntVect(row.start+i, j, plane-1))))
                    amrex::Abort("the finest grid ends before the last face of the fit at the edge");
                for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) m[a][b] += weight[i]*basis[i][a]*basis[i][b];
            }
            if (!invert<3>(m, inverse)) amrex::Abort("the fit at the edge failed");
            for (int i = 0; i < reach; ++i) for (int a = 0; a < 3; ++a) row.kutta[i] += weight[i]*inverse[0][a]*basis[i][a];
        }

        // Fit of r beside each piece of the finest wall: a quadratic through the cells on its side of the wing,
        // with the known normal slope. `rows_of` keeps the three rows that give the gradient.
        // Near a round nose r is no polynomial of the place: the flow has a singularity at the nose's focus, often less than two cells inside the wing. There
        // the quadratic is one in `Rooted` coordinates, and the speed and the slope at the wall are those where the real wall is, along the normal of the flat
        // piece, whose middle lies a little inside it. `share` is the part of this fit in the speed: 1 over the first 30% of the chord, 0 behind 50%.
        struct Fit { std::vector<IntVect> cells; std::vector<double> row; double slope[3], nose_slope[3]{}; bool good; double share = 0; int real = -1; bool shown = false; std::vector<double> place, value; };
        std::vector<Fit> fits(walls[top].size());
        std::vector<double> real_wall;                      // places on it, for the known velocity there
        long long weak = 0;                                 // fits by a plane
        for (std::size_t n = 0; n < fits.size(); ++n) {
            const auto& w = walls[top][n];
            const auto fl = factory[top]->getMultiEBCellFlagFab()[w.box].const_array();
            const double size = std::sqrt(w.area[0]*w.area[0]+w.area[1]*w.area[1]+w.area[2]*w.area[2]);
            const double normal[3] = {w.area[0]/size, w.area[1]/size, w.area[2]/size};
            constexpr int N = 10;
            auto& f = fits[n];
            const bool over = wing.above(w.at[0], w.at[1], w.at[2]-rise*w.at[1]);
            double part, height;
            wing.local(w.at[0], w.at[1], w.at[2]-rise*w.at[1], part, height);
            f.shown = s.nose > 0 && part < s.nose && (!s.section || w.cell[1] == rows/2);     // of a section one row is enough
            std::vector<std::array<double,3>> places;       // of the cells, in space
            std::vector<char> buried;                       // centre inside the wing: r there belongs to the open part of the cell, not to the centre
            for (int k = -2; k <= 2; ++k) for (int j = -2; j <= 2; ++j) for (int i = -2; i <= 2; ++i) {
                IntVect c = w.cell+IntVect(i,j,k);
                const double y = (c[1]+.5)*h, Z = lo[2]+(c[2]+.5)*h, x = lo[0]+(c[0]+.5)*h;
                if (c[1] < 0) c[1] = -1-c[1];                 // mirror image behind the plane of symmetry
                if (c[1] >= geom[top].Domain().length(1)) continue;
                if (wing.above(x, y, Z) != over || !fl.contains(c[0],c[1],c[2]) || fl(c[0],c[1],c[2]).isCovered()) continue;
                f.cells.push_back(c); places.push_back({x, y, Z+rise*std::abs(y)});
                buried.push_back(!s.inside && wing(RealArray{x, y, Z}) > 0);
                if (f.shown) f.place.insert(f.place.end(), {(x-w.at[0])/h, (y-w.at[1])/h, (Z+rise*std::abs(y)-w.at[2])/h});
            }
            // The weights of r in the cells, and of its slope across the wall, for the three slopes of r at a place. False if the cells do not determine them.
            const auto fit = [&](const double* at, const Rooted* rooted, std::vector<double>& row, double* slope, bool& plane) {
                std::array<std::array<double,N>,N> m{}, inverse;
                std::vector<std::array<double,N>> basis; std::vector<double> weight;
                std::size_t used = 0;
                for (std::size_t c = 0; c < places.size(); ++c) {
                    const auto& p = places[c];
                    double d[3] = {(p[0]-at[0])/h, (p[1]-at[1])/h, (p[2]-at[2])/h};
                    const double q = rooted && buried[c] ? 0 : 1/(1+d[0]*d[0]+d[1]*d[1]+d[2]*d[2]);
                    used += q > 0;
                    if (rooted) (*rooted)(p[0], p[1], p[2], d);
                    const std::array<double,N> b{1, d[0], d[1], d[2], d[0]*d[0], d[1]*d[1], d[2]*d[2], d[0]*d[1], d[0]*d[2], d[1]*d[2]};
                    for (int a = 0; a < N; ++a) for (int e = 0; e < N; ++e) m[a][e] += q*b[a]*b[e];
                    basis.push_back(b); weight.push_back(q);
                }
                double across[3] = {normal[0], normal[1], normal[2]};    // slopes of the three coordinates along the normal
                if (rooted) for (int a = 0; a < 3; ++a) { across[a] = 0; for (int d = 0; d < 3; ++d) across[a] += rooted->slopes[a][d]*normal[d]; }
                constexpr double wall_weight = 100;
                for (int a = 0; a < 3; ++a) for (int e = 0; e < 3; ++e) m[1+a][1+e] += wall_weight*across[a]*across[e];
                // The weights of the three slopes, from the first `terms` functions. Their size says how much the fit amplifies: 1 to 3 as a rule,
                // thousands where the cells hardly determine it.
                const auto slopes = [&](int terms) {
                    std::array<std::array<double,N>,3> to;       // slope in space from the sums over the functions
                    for (int g = 0; g < 3; ++g) for (int a = 0; a < N; ++a) {
                        to[g][a] = rooted ? 0 : inverse[1+g][a];
                        if (rooted) for (int k = 0; k < 3; ++k) to[g][a] += rooted->slopes[k][g]*inverse[1+k][a];
                    }
                    row.clear();
                    double most = 0;
                    for (int g = 0; g < 3; ++g) {
                        double size = 0;
                        for (std::size_t c = 0; c < places.size(); ++c) {
                            double sum = 0;
                            for (int a = 0; a < terms; ++a) sum += to[g][a]*basis[c][a];
                            row.push_back(sum*weight[c]/h);
                            size += std::abs(sum*weight[c]);
                        }
                        slope[g] = 0;
                        for (int a = 0; a < 3; ++a) slope[g] += wall_weight*to[g][1+a]*across[a];
                        most = std::max(most, size);
                    }
                    return most;
                };
                constexpr double strongest = 10;
                plane = false;
                if (used >= 14 && invert<N>(m, inverse) && slopes(N) < strongest) return true;
                plane = true;                                // a plane instead
                for (int a = 4; a < N; ++a) for (int e = 0; e < N; ++e) m[a][e] = m[e][a] = a == e;
                return invert<N>(m, inverse) && slopes(4) < strongest;
            };
            bool plane;
            f.good = fit(w.at, nullptr, f.row, f.slope, plane);
            if (s.fit && part < .5 && std::abs(normal[1]) < .5) {    // not on the flat tip
                // The real wall along the normal, which points into the wing.
                const auto inside = [&](double depth) {
                    const double x = w.at[0]+depth*normal[0], y = w.at[1]+depth*normal[1], z = w.at[2]+depth*normal[2];
                    return wing(RealArray{x, y, z-rise*std::abs(y)}) > 0;
                };
                double out = -.5*h, in = .5*h;
                if (!inside(out) && inside(in)) {
                    for (int step = 0; step < 40; ++step) { const double mid = .5*(out+in); (inside(mid) ? in : out) = mid; }
                    const double at[3] = {w.at[0]+out*normal[0], w.at[1]+out*normal[1], w.at[2]+out*normal[2]};
                    const Rooted rooted(wing, h, at, normal, over);
                    std::vector<double> row;
                    double slope[3];
                    bool flat;
                    if (fit(at, &rooted, row, slope, flat)) {
                        const double back = std::clamp((part-.3)/.2, 0., 1.);
                        f.share = f.good ? 1-back*back*(3-2*back) : 1;
                        if (!f.good) { f.row.assign(row.size(), 0.); std::fill_n(f.slope, 3, 0.); }
                        for (std::size_t c = 0; c < row.size(); ++c) f.row[c] += f.share*(row[c]-f.row[c]);
                        for (int d = 0; d < 3; ++d) { f.slope[d] *= 1-f.share; f.nose_slope[d] = f.share*slope[d]; }
                        f.real = int(real_wall.size()/3);
                        real_wall.insert(real_wall.end(), at, at+3);
                        f.good = true;
                        plane = flat || (plane && f.share < 1);
                    }
                }
            }
            weak += plane;
        }
        const std::vector<double> known_real = complete(real_wall);

        // One solve for each known flow.
        Vector<MultiFab> phi(levels), rhs(levels), zero(levels);
        Vector<Array<MultiFab,3>> one(levels), flux(levels);
        for (int l = 0; l < levels; ++l) {
            phi[l].define(grids[l], maps[l], 1, 2, MFInfo(), *factory[l]);
            rhs[l].define(grids[l], maps[l], 1, 0, MFInfo(), *factory[l]);
            zero[l].define(grids[l], maps[l], 1, 0, MFInfo(), *factory[l]); zero[l].setVal(0.);
            for (int d = 0; d < 3; ++d) {
                const auto faces = amrex::convert(grids[l], IntVect::TheDimensionVector(d));
                one[l][d].define(faces, maps[l], 1, 0, MFInfo(), *factory[l]); one[l][d].setVal(d == 2 ? 1+rise*rise : 1.);
                flux[l][d].define(faces, maps[l], 1, 0, MFInfo(), *factory[l]);
            }
        }
        MLEBABecLap op(geom, grids, maps, LPInfo(), amrex::GetVecOfConstPtrs(factory));
        op.setDomainBC({LinOpBCType::Dirichlet, LinOpBCType::Neumann, LinOpBCType::Dirichlet},
                       {LinOpBCType::Dirichlet, s.section ? LinOpBCType::Neumann : LinOpBCType::Dirichlet, LinOpBCType::Dirichlet});
        op.setScalars(0., 1.);
        for (int l = 0; l < levels; ++l) { phi[l].setVal(0.); op.setLevelBC(l, &phi[l]); op.setACoeffs(l, zero[l]); op.setBCoeffs(l, amrex::GetArrOfConstPtrs(one[l])); }
        // r beyond the edge of each grid: from the coarser one, and by its values on the box and on the plane of symmetry.
        Vector<BCRec> sides(1);
        for (int d = 0; d < 3; ++d) { sides[0].setLo(d, d == 1 ? BCType::reflect_even : BCType::reflect_odd); sides[0].setHi(d, d == 1 && s.section ? BCType::reflect_even : BCType::reflect_odd); }
        const auto fill = [&] {
            for (int l = 0; l < levels; ++l) {
                PhysBCFunct<CpuBndryFuncFab> here(geom[l], sides, CpuBndryFuncFab{});
                if (l == 0) { phi[0].FillBoundary(); here(phi[0], 0, 1, phi[0].nGrowVect(), 0., 0); continue; }
                PhysBCFunct<CpuBndryFuncFab> below(geom[l-1], sides, CpuBndryFuncFab{});
                MultiFab filled(grids[l], maps[l], 1, 2);
                amrex::FillPatchTwoLevels(filled, 0., {&phi[l-1]}, {0.}, {&phi[l]}, {0.}, 0, 0, 1, geom[l-1], geom[l], below, 0, here, 0,
                                          IntVect(2), &cell_cons_interp, sides, 0);
                MultiFab::Copy(phi[l], filled, 0, 0, 1, 2);
            }
        };
        // The cross terms of the flux, -s r_Z through the faces across y and -s r_y through those across Z.
        Vector<Array<MultiFab,3>> cross(levels);
        Vector<MultiFab> gradient(levels);
        if (rise != 0) for (int l = 0; l < levels; ++l) {
            gradient[l].define(grids[l], maps[l], 2, 1, MFInfo(), *factory[l]);
            for (int d = 0; d < 3; ++d) { cross[l][d].define(amrex::convert(grids[l], IntVect::TheDimensionVector(d)), maps[l], 1, 0, MFInfo(), *factory[l]); cross[l][d].setVal(0.); }
        }
        const auto cross_flux = [&] {
            fill();
            for (int l = 0; l < levels; ++l) {
                const double H = geom[l].CellSize(0);
                const Box whole = geom[l].Domain();
                for (MFIter mfi(phi[l]); mfi.isValid(); ++mfi) {
                    const auto p = phi[l].const_array(mfi);
                    const auto g = gradient[l].array(mfi);
                    const auto fl = factory[l]->getMultiEBCellFlagFab()[mfi].const_array();
                    LoopOnCpu(amrex::grow(mfi.validbox(), 1), [&](int i, int j, int k) {
                        g(i,j,k,0) = g(i,j,k,1) = 0;
                        if (j < 0 || fl(i,j,k).isCovered()) return;
                        const auto open = [&](int b, int c) { return fl(i,j,k).isConnected(0, b, c); };
                        if (fl(i,j,k).isRegular() && open(1,0) && open(0,1) && open(0,-1) && (j == 0 || open(-1,0))) {
                            g(i,j,k,0) = j == 0 ? (-3*p(i,j,k)+4*p(i,j+1,k)-p(i,j+2,k))/(2*H) : (p(i,j+1,k)-p(i,j-1,k))/(2*H);
                            g(i,j,k,1) = (p(i,j,k+1)-p(i,j,k-1))/(2*H);
                            return;
                        }
                        std::array<std::array<double,3>,3> m{}, inverse;    // a plane through this cell and those it is joined to
                        double b[3]{};
                        for (int c = -1; c <= 1; ++c) for (int e = -1; e <= 1; ++e) for (int f = -1; f <= 1; ++f) {
                            if ((c == 0 && e == 0 && f == 0) || j+e < 0 || !fl(i,j,k).isConnected(c, e, f)) continue;
                            const double v[3] = {double(c), double(e), double(f)}, weight = 1./(c*c+e*e+f*f), jump = p(i+c,j+e,k+f)-p(i,j,k);
                            for (int q = 0; q < 3; ++q) { b[q] += weight*v[q]*jump; for (int r = 0; r < 3; ++r) m[q][r] += weight*v[q]*v[r]; }
                        }
                        if (!invert<3>(m, inverse)) return;
                        for (int q = 0; q < 3; ++q) { g(i,j,k,0) += inverse[1][q]*b[q]/H; g(i,j,k,1) += inverse[2][q]*b[q]/H; }
                    });
                    const auto y = cross[l][1].array(mfi), z = cross[l][2].array(mfi);
                    const auto shut = [&](int i, int j, int k) { return fl(i,j,k).isCovered(); };
                    LoopOnCpu(amrex::surroundingNodes(mfi.validbox(), 1), [&](int i, int j, int k) {
                        const bool wall = j == 0 || (s.section && j == whole.length(1)) || shut(i,j,k) || shut(i,j-1,k);
                        y(i,j,k) = wall ? 0. : -rise*.5*(g(i,j,k,1)+g(i,j-1,k,1));
                    });
                    LoopOnCpu(amrex::surroundingNodes(mfi.validbox(), 2), [&](int i, int j, int k) {
                        z(i,j,k) = shut(i,j,k) || shut(i,j,k-1) ? 0. : -rise*.5*(g(i,j,k,0)+g(i,j,k-1,0));
                    });
                }
            }
            for (int l = top; l > 0; --l) EB_average_down_faces(amrex::GetArrOfConstPtrs(cross[l]), amrex::GetArrOfPtrs(cross[l-1]), 2, 0);
        };
        // What leaves each cell through its faces, over its volume.
        const auto add_cross = [&](Vector<MultiFab>& to) {
            for (int l = 0; l < levels; ++l) {
                const double H = geom[l].CellSize(0);
                const auto area = factory[l]->getAreaFrac();
                for (MFIter mfi(to[l]); mfi.isValid(); ++mfi) {
                    const auto r = to[l].array(mfi);
                    const auto y = cross[l][1].const_array(mfi), z = cross[l][2].const_array(mfi);
                    const auto fl = factory[l]->getMultiEBCellFlagFab()[mfi].const_array();
                    const auto vf = factory[l]->getVolFrac().const_array(mfi);
                    const bool cuts = area[1]->ok(mfi);
                    const auto ay = cuts ? area[1]->const_array(mfi) : Array4<Real const>{}, az = cuts ? area[2]->const_array(mfi) : Array4<Real const>{};
                    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                        if (fl(i,j,k).isCovered()) return;
                        const auto part = [&](const Array4<Real const>& a, int J, int K) { return cuts ? a(i,J,K) : 1.; };
                        r(i,j,k) += (part(ay,j+1,k)*y(i,j+1,k)-part(ay,j,k)*y(i,j,k)+part(az,j,k+1)*z(i,j,k+1)-part(az,j,k)*z(i,j,k))/(vf(i,j,k)*H);
                    });
                }
            }
        };
        std::vector<double> strength(std::size_t(rows)*solves), wall_speed(walls[top].size()*3*solves);
        std::vector<int> iterations, repeats;
        double worst_residual = 0, worst_change = 0, imbalance = 0, dipole_error = 0;
        const double before_solves = amrex::second();
        std::vector<std::vector<double>> kept(wants_field ? levels : 0);     // r of every solve in the cells of this process, for the flow at the end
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
            ParallelDescriptor::ReduceRealMax(largest);
            MLMG mlmg(op);
            mlmg.setMaxIter(100); mlmg.setVerbose(s.verbose); mlmg.setBottomTolerance(s.bottom);
            if (s.verbose > 1) { mlmg.setBottomVerbose(2); amrex::Print() << "multigrid levels " << op.NMGLevels(0) << "\n"; }
            int pass = 0, cycles = 0, spare = s.extra;
            Vector<MultiFab> source(levels), before(levels);
            if (rise != 0) for (int l = 0; l < levels; ++l) {
                source[l].define(grids[l], maps[l], 1, 0, MFInfo(), *factory[l]);
                before[l].define(grids[l], maps[l], 1, 0, MFInfo(), *factory[l]);
            }
            for (double change = 1;; ) {
                const double aim = std::max(s.tol, 1e-4*std::pow(.1, pass));   // a pass gains about a digit, so the first ones need not be exact
                if (rise == 0) mlmg.solve(amrex::GetVecOfPtrs(phi), amrex::GetVecOfConstPtrs(rhs), s.tol, 0.);
                else {
                    for (int l = 0; l < levels; ++l) { MultiFab::Copy(source[l], rhs[l], 0, 0, 1, 0); MultiFab::Copy(before[l], phi[l], 0, 0, 1, 0); }
                    const double t0 = amrex::second();
                    if (pass) { cross_flux(); add_cross(source); }
                    if (s.verbose) amrex::Print() << "cross terms " << amrex::second()-t0 << " s\n";
                    mlmg.solve(amrex::GetVecOfPtrs(phi), amrex::GetVecOfConstPtrs(source), 0., aim*largest);
                }
                ++pass; cycles += mlmg.getNumIters();
                if (rise == 0) break;
                double size = 0;
                change = 0;
                for (int l = 0; l < levels; ++l) {
                    MultiFab::Subtract(before[l], phi[l], 0, 0, 1, 0);
                    size = std::max(size, double(phi[l].norm0(0, 0))); change = std::max(change, double(before[l].norm0(0, 0)));
                }
                change /= size;
                if ((change < 1e-6 && aim <= s.tol && spare-- <= 0) || pass >= s.passes) { worst_change = std::max(worst_change, change); break; }
            }
            if (rise != 0 && s.passes > 1 && worst_change >= 1e-6) amrex::Abort("the cross terms have not settled; allow more passes");
            iterations.push_back(cycles); repeats.push_back(pass);
            worst_residual = std::max(worst_residual, double(mlmg.getFinalResidual())/largest);
            if (rise != 0) cross_flux(); else fill();

            // Mass: put the sum of the small fluxes on the edge of each finer grid, then balance the cells outside it.
            mlmg.getFluxes(amrex::GetVecOfArrOfPtrs(flux), MLMG::Location::FaceCentroid);
            if (rise != 0) for (int l = 0; l < levels; ++l) for (int d : {1, 2}) MultiFab::Subtract(flux[l][d], cross[l][d], 0, 0, 1, 0);   // AMReX gives minus the slope
            for (int l = top; l > 0; --l) EB_average_down_faces(amrex::GetArrOfConstPtrs(flux[l]), amrex::GetArrOfPtrs(flux[l-1]), 2, 0);
            for (int l = 0; l < top; ++l) {
                const double H = geom[l].CellSize(0);
                const auto finer_here = amrex::makeFineMask(grids[l], maps[l], grids[l+1], IntVect(2), 0, 1);
                for (MFIter mfi(phi[l]); mfi.isValid(); ++mfi) {
                    const auto u = flux[l][0].const_array(mfi), v = flux[l][1].const_array(mfi), w = flux[l][2].const_array(mfi);
                    const auto inner = finer_here.const_array(mfi);
                    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                        if (!inner(i,j,k))
                            imbalance = std::max(imbalance, std::abs(u(i+1,j,k)-u(i,j,k)+v(i,j+1,k)-v(i,j,k)+w(i,j,k+1)-w(i,j,k))*H*H);
                    });
                }
            }

            if (s.dipoles) {                                  // r in the open cells of the finest grid against the exact potential
                double wrong = 0, exact = 0;
                for (MFIter mfi(phi[top]); mfi.isValid(); ++mfi) {
                    const auto p = phi[top].const_array(mfi);
                    const auto fl = factory[top]->getMultiEBCellFlagFab()[mfi].const_array();
                    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                        const double x = lo[0]+(i+.5)*h, y = (j+.5)*h, Z = lo[2]+(k+.5)*h, at[3] = {x, y, Z+rise*y};
                        double velocity[3];
                        if (fl(i,j,k).isCovered() || wing(RealArray{x, y, Z}) > 0) return;
                        const double value = dipoles(at, velocity), e = p(i,j,k)-value;
                        wrong += e*e; exact += value*value;
                    });
                }
                ParallelDescriptor::ReduceRealSum(wrong); ParallelDescriptor::ReduceRealSum(exact);
                dipole_error = std::sqrt(wrong/exact);
            }
            if (!s.dipoles) for (MFIter mfi(phi[top]); mfi.isValid(); ++mfi) {
                const auto p = phi[top].const_array(mfi);
                const Box& b = mfi.validbox();
                if (b.smallEnd(2) > plane || b.bigEnd(2) < plane) continue;
                for (int j = std::max(0, b.smallEnd(1)); j <= std::min(rows-1, b.bigEnd(1)); ++j)
                    for (int i = 0; i < reach; ++i) {
                        const Row& row = edge[j];
                        const int c = row.start+i;
                        if (c < b.smallEnd(0) || c > b.bigEnd(0) || row.kutta[i] == 0) continue;
                        // The slope of r at the face, along the grid and then in space.
                        const auto mean = [&](int a, int e) { return .5*(p(a,e,plane)+p(a,e,plane-1)); };
                        const auto open = [&](int e) { return e >= 0 && e < rows && c >= edge[e].start; };
                        const double Z = (p(c,j,plane)-p(c,j,plane-1))/h;
                        const double x = i ? (mean(c+1,j)-mean(c-1,j))/(2*h) : (-3*mean(c,j)+4*mean(c+1,j)-mean(c+2,j))/(2*h);
                        const double y = open(j-1) && open(j+1) ? (mean(c,j+1)-mean(c,j-1))/(2*h) : open(j-1) ? (mean(c,j)-mean(c,j-1))/h
                                       : open(j+1) ? (mean(c,j+1)-mean(c,j))/h : 0;
                        const double slopes[3] = {x, y-rise*Z, Z};
                        const double* u = &known_behind[((std::size_t(j)*reach+i)*solves+n)*3];
                        for (int d = 0; d < 3; ++d) strength[std::size_t(j)*solves+n] += row.kutta[i]*row.direction[d]*(slopes[d]+u[d]);
                    }
            }
            for (std::size_t l = 0; l < kept.size(); ++l) for (MFIter mfi(phi[l]); mfi.isValid(); ++mfi) {
                const auto p = phi[l].const_array(mfi);
                LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) { kept[l].push_back(p(i,j,k)); });
            }
            for (std::size_t q = 0; q < fits.size(); ++q) {
                const auto& w = walls[top][q];
                const auto p = phi[top][w.box].const_array();
                if (fits[q].shown) for (const auto& at : fits[q].cells) fits[q].value.push_back(p(at[0],at[1],at[2]));
                if (!fits[q].good) continue;
                const double* u = &known[top][(q*solves+n)*3];
                const double size = std::sqrt(w.area[0]*w.area[0]+w.area[1]*w.area[1]+w.area[2]*w.area[2]);
                const double wanted = -(u[0]*w.area[0]+u[1]*w.area[1]+u[2]*w.area[2])/size;
                const double* v = fits[q].real < 0 ? u : &known_real[(std::size_t(fits[q].real)*solves+n)*3];     // where the real wall is
                const double wanted_there = -(v[0]*w.area[0]+v[1]*w.area[1]+v[2]*w.area[2])/size;
                const std::size_t m = fits[q].cells.size();
                for (int d = 0; d < 3; ++d) {
                    double sum = fits[q].slope[d]*wanted;
                    if (fits[q].real >= 0) sum += fits[q].nose_slope[d]*wanted_there+fits[q].share*(v[d]-u[d]);
                    for (std::size_t c = 0; c < m; ++c) {
                        const auto& at = fits[q].cells[c];
                        sum += fits[q].row[d*m+c]*p(at[0],at[1],at[2]);
                    }
                    wall_speed[(q*solves+n)*3+d] = u[d]+sum;
                }
            }
        }
        const double solve_seconds = amrex::second()-before_solves;
        double wall_error = 0;                              // the dipoles' speed at the wall: known plus found must be nothing
        if (s.dipoles) {
            double wrong = 0, exact = 0;
            for (std::size_t p = 0; p < walls[top].size(); ++p) if (fits[p].good) {
                const double size = std::hypot(walls[top][p].area[0], walls[top][p].area[1], walls[top][p].area[2]);
                for (int d = 0; d < 3; ++d) { wrong += size*wall_speed[p*3+d]*wall_speed[p*3+d]; exact += size*known[top][p*3+d]*known[top][p*3+d]; }
            }
            ParallelDescriptor::ReduceRealSum(wrong); ParallelDescriptor::ReduceRealSum(exact);
            wall_error = std::sqrt(wrong/exact);
        }
        ParallelDescriptor::ReduceRealSum(strength.data(), int(strength.size()));
        ParallelDescriptor::ReduceRealMax(imbalance);
        long long pieces = (long long)walls[top].size(), failed = std::count_if(fits.begin(), fits.end(), [](const Fit& f) { return !f.good; });
        double memory = peak_memory_mb();
        ParallelDescriptor::ReduceLongSum(pieces); ParallelDescriptor::ReduceLongSum(failed); ParallelDescriptor::ReduceLongSum(weak); ParallelDescriptor::ReduceRealSum(memory);
        const bool speaks = ParallelDescriptor::IOProcessor();
        const auto print = [&](const char* format, auto... values) { if (speaks) std::printf(format, values...); };
        // The flow away from the wall, for solve n taken mix[n] times: files with the velocity at the points and along the streamlines.
        const auto write_field = [&](const std::vector<double>& mix, std::array<double,3> stream) {
            Field<Wing> field(wing, {lo[0], lo[1], lo[2]}, rise, levels);
            field.stream = stream;
            for (int l = 0; l < levels; ++l) {
                std::size_t at = 0;
                const std::size_t count = kept[l].size()/solves;
                for (MFIter mfi(phi[l]); mfi.isValid(); ++mfi) {
                    const auto p = phi[l].array(mfi);
                    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                        double sum = 0;
                        for (int n = 0; n < solves; ++n) sum += mix[n]*kept[l][n*count+at];
                        p(i,j,k) = sum; ++at;
                    });
                }
            }
            fill();
            for (int l = 0; l < levels; ++l) {
                auto& level = field.levels[l];
                const double H = level.h = geom[l].CellSize(0);
                for (int b = 0; b < int(grids[l].size()); ++b)
                    LoopOnCpu(amrex::coarsen(grids[l][b], 8), [&](int i, int j, int k) { level.add(i, j, k); });
                level.slope.assign(level.place.size()*4*8*8*8, 0.f);
                std::map<std::array<int,3>, std::size_t> wall_of;   // the piece of wall of a cut cell
                for (std::size_t q = 0; q < walls[l].size(); ++q) { const auto& c = walls[l][q].cell; wall_of[{c[0], c[1], c[2]}] = q; }
                for (MFIter mfi(phi[l]); mfi.isValid(); ++mfi) {
                    const auto p = phi[l].const_array(mfi);
                    const auto fl = factory[l]->getMultiEBCellFlagFab()[mfi].const_array();
                    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
                        const auto flag = fl(i,j,k);
                        if (flag.isCovered()) return;
                        double g[3]{};
                        const bool joined = flag.isRegular() && flag.isConnected(1,0,0) && flag.isConnected(-1,0,0) && flag.isConnected(0,1,0)
                                            && (j == 0 ? !fl(i,j+2,k).isCovered() : flag.isConnected(0,-1,0)) && flag.isConnected(0,0,1) && flag.isConnected(0,0,-1);
                        if (joined) {
                            g[0] = (p(i+1,j,k)-p(i-1,j,k))/(2*H);
                            g[2] = (p(i,j,k+1)-p(i,j,k-1))/(2*H);
                            g[1] = (j == 0 ? -3*p(i,j,k)+4*p(i,j+1,k)-p(i,j+2,k) : p(i,j+1,k)-p(i,j-1,k))/(2*H)-rise*g[2];   // in space
                        } else {
                            // Beside the wall: a quadratic through the open cells around, with the known slope across this cell's piece of wall.
                            constexpr int N = 10;
                            std::array<std::array<double,N>,N> m{}, inverse;
                            std::array<double,N> right{};
                            const double y0 = (j+.5)*H;
                            const int here = wing.side(lo[0]+(i+.5)*H, y0, lo[2]+(k+.5)*H);
                            const auto add = [&](const std::array<double,N>& b, double value, double weight) {
                                for (int a = 0; a < N; ++a) { right[a] += weight*b[a]*value; for (int e = 0; e < N; ++e) m[a][e] += weight*b[a]*b[e]; }
                            };
                            for (int c = -2; c <= 2; ++c) for (int b = -2; b <= 2; ++b) for (int a = -2; a <= 2; ++a) {
                                const int row = j+b < 0 ? -1-j-b : j+b;
                                const double y = (j+b+.5)*H;
                                if (!fl.contains(i+a,row,k+c) || fl(i+a,row,k+c).isCovered() || apart(here, wing.side(lo[0]+(i+a+.5)*H, y, lo[2]+(k+c+.5)*H))) continue;
                                const double d[3] = {double(a), double(b), c+rise*(std::abs(y)-y0)/H};
                                add({1, d[0], d[1], d[2], d[0]*d[0], d[1]*d[1], d[2]*d[2], d[0]*d[1], d[0]*d[2], d[1]*d[2]}, p(i+a,row,k+c), 1/(1+d[0]*d[0]+d[1]*d[1]+d[2]*d[2]));
                            }
                            if (const auto found = wall_of.find({i,j,k}); found != wall_of.end()) {
                                const auto& w = walls[l][found->second];
                                const double size = std::sqrt(w.area[0]*w.area[0]+w.area[1]*w.area[1]+w.area[2]*w.area[2]);
                                const double z0 = lo[2]+(k+.5)*H+rise*y0, d[3] = {(w.at[0]-lo[0])/H-i-.5, (w.at[1]-y0)/H, (w.at[2]-z0)/H};
                                double n[3], wanted = 0;
                                for (int a = 0; a < 3; ++a) n[a] = w.area[a]/size;
                                for (int q = 0; q < solves; ++q) for (int a = 0; a < 3; ++a) wanted -= mix[q]*known[l][(found->second*solves+q)*3+a]*n[a];
                                add({0, n[0], n[1], n[2], 2*d[0]*n[0], 2*d[1]*n[1], 2*d[2]*n[2], d[0]*n[1]+d[1]*n[0], d[0]*n[2]+d[2]*n[0], d[1]*n[2]+d[2]*n[1]}, wanted*H, 10);
                            }
                            for (int terms : {N, 4}) {       // a plane where a quadratic is not determined
                                if (terms == 4) for (int a = 4; a < N; ++a) for (int e = 0; e < N; ++e) m[a][e] = m[e][a] = a == e;
                                if (!invert<N>(m, inverse)) { if (terms == 4) return; continue; }
                                if (terms == N && std::max({inverse[1][1], inverse[2][2], inverse[3][3]}) > 1) continue;
                                for (int a = 0; a < 3; ++a) { g[a] = 0; for (int e = 0; e < terms; ++e) g[a] += inverse[1+a][e]*right[e]/H; }
                                break;
                            }
                        }
                        float* out = level.at(i, j, k);
                        for (int d = 0; d < 3; ++d) out[d] = float(g[d]);
                        out[3] = 1;
                    });
                }
                ParallelAllReduce::Sum(level.slope.data(), int(level.slope.size()), ParallelContext::CommunicatorSub());
            }
            if (!s.dipoles) {                                 // the wing's own circulation as the only shape along the span
                field.sheet = sheet;
                std::vector<Sheet::Quadratic> own(sheet.span[0].size(), Sheet::Quadratic{});
                for (int b = 0; b < shapes; ++b) for (std::size_t j = 0; j < own.size(); ++j) for (int d = 0; d < 3; ++d) own[j][d] += mix[2+b]*sheet.span[b][j][d];
                field.sheet.span = {own};
            }
            const int mine = ParallelDescriptor::MyProc(), all = ParallelDescriptor::NProcs();
            if (!wanted_points.empty()) {
                // u, v, w and the size of the cells used, -1 inside the wing. With the dipoles also their exact velocity, which the slope of r must be.
                const int width = s.dipoles ? 7 : 4;
                std::vector<double> found(wanted_points.size()*width);
                for (std::size_t i = mine; i < wanted_points.size(); i += all) {
                    const double* p = wanted_points[i].data();
                    double* row = &found[i*width];
                    if (field.inside(p)) row[3] = -1; else row[3] = field.velocity(p, row);
                    if (s.dipoles) dipoles(p, row+4);
                }
                ParallelDescriptor::ReduceRealSum(found.data(), int(found.size()), ParallelDescriptor::IOProcessorNumber());
                if (ParallelDescriptor::IOProcessor()) if (std::FILE* f = std::fopen((s.out+"-points.csv").c_str(), "wb")) {
                    std::fprintf(f, s.dipoles ? "x,y,z,u,v,w,cell,exact_u,exact_v,exact_w\n" : "x,y,z,u,v,w,cell\n");
                    for (std::size_t i = 0; i < wanted_points.size(); ++i) {
                        std::fprintf(f, "%.7g,%.7g,%.7g", wanted_points[i][0], wanted_points[i][1], wanted_points[i][2]);
                        for (int c = 0; c < width; ++c) std::fprintf(f, ",%.7g", found[i*width+c]);
                        std::fprintf(f, "\n");
                    }
                    std::fclose(f);
                }
            }
            if (!wanted_lines.empty()) if (std::FILE* f = std::fopen((s.out+"-lines-"+std::to_string(mine)+".csv").c_str(), "wb")) {
                std::fprintf(f, "line,end,led,x,y,z,u,v,w\n");
                for (std::size_t i = mine; i < wanted_lines.size(); i += all) {
                    int end = 0, led = 0;
                    for (const auto& r : field.follow(wanted_lines[i], s.until, .05, end, led))
                        std::fprintf(f, "%zu,%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n", i, end, led, r[0], r[1], r[2], r[3], r[4], r[5]);
                }
                std::fclose(f);
            }
        };
        if (s.dipoles) { if (wants_field) write_field({1.}, {0., 0., 0.}); s.alpha.clear(); }

        print("{\"cells_per_chord\": %d, \"processes\": %d, \"levels\": %d, \"section\": %d, \"aspect\": %g, \"thickness\": %g, \"box\": %g, \"fit\": %d, \"offset\": %g, "
                    "\"chordwise\": %d, \"spanwise\": %d, \"cells\": %lld, \"finest_cells\": %lld, \"wall_pieces\": %lld, \"failed_fits\": %lld, \"plane_fits\": %lld, ",
                    s.cells, ParallelDescriptor::NProcs(), levels, s.section, s.aspect, s.thickness, s.half*h0, s.fit, s.offset, s.chordwise, (int(sheet.ys.size())-1)/2, cells,
                    (long long)grids[top].numPts(), pieces, failed, weak);
        print("\"sweep\": %g, \"twist\": %g, \"dihedral\": %g, \"turn\": %g, \"lean\": %.8g, \"rise\": %.8g, \"sheet_from\": %.4g, \"passes\": %d, \"change\": %.3e, \"dipole_error\": %.4e, \"wall_error\": %.4e, ",
                    s.sweep, s.twist, s.dihedral, s.turn, wing.lean, rise, nose, *std::max_element(repeats.begin(), repeats.end()), worst_change, dipole_error, wall_error);
        print("\"triangles\": %zu, \"mesh_volume\": %.8g, \"area\": %.8g, ", wing.mesh ? wing.mesh->own : 0, wing.mesh ? wing.mesh->volume : 0., plan);
        print("\"solid\": %.8g, \"solid_from\": %.6g, \"solid_to\": %.6g, \"solid_tip\": %.6g, \"imbalance\": %.3e, \"residual\": %.3e, "
                    "\"geometry_seconds\": %.2f, \"sheet_seconds\": %.2f, \"solve_seconds\": %.2f, \"solves\": %d, \"memory_mb\": %.0f, \"iterations\": [",
                    solid, first, last, farthest, imbalance, worst_residual, geometry_seconds, sheet_seconds, solve_seconds, solves, memory);
        for (std::size_t n = 0; n < iterations.size(); ++n) print("%s%d", n ? ", " : "", iterations[n]);
        print("], \"runs\": [");
        for (std::size_t a = 0; a < s.alpha.size(); ++a) {
            const double angle = (s.alpha[a]-s.turn)*3.14159265358979323846/180, U[2] = {std::cos(angle), std::sin(angle)};
            const int used = s.section ? rows : rows-2;      // the last two rows feel the corner of the tip
            std::vector<std::vector<double>> m(used, std::vector<double>(shapes));
            std::vector<double> b(used), mix(solves);
            for (int j = 0; j < used; ++j) {
                const double* q = &strength[std::size_t(j)*solves];
                b[j] = -(U[0]*q[0]+U[1]*q[1]);
                for (int n = 0; n < shapes; ++n) m[j][n] = q[2+n];
            }
            const auto c = least_squares(m, b);
            for (const double v : c) if (!std::isfinite(v)) amrex::Abort("the circulation has no solution; the wing may be too short for this grid");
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
            const double reference = s.section ? width : plan;
            const double lift = (force[2]*U[0]-force[0]*U[1])/reference, drag = (force[0]*U[0]+force[2]*U[1])/reference;
            print("%s{\"alpha\": %g, \"cl_circulation\": %.8f, \"cl_pressure\": %.8f, \"cd_pressure\": %.8f, \"edge_left\": %.3e, \"wetted\": %.6f, \"y\": [",
                        a ? ", " : "", s.alpha[a], s.section ? 2*gamma(0) : 2*total/plan, lift, drag, std::sqrt(left/std::max(whole, 1e-300)), area);
            const int stations = s.section ? 1 : 60;
            for (int j = 0; j < stations; ++j) print("%s%.6f", j ? ", " : "", s.section ? 0. : tip*(j+.5)/stations);
            print("], \"circulation\": [");
            for (int j = 0; j < stations; ++j) print("%s%.8f", j ? ", " : "", gamma(s.section ? 0. : tip*(j+.5)/stations));
            print("]}");
            if (s.out.empty() || a) continue;
            // Doubles. For each piece of wall: place, area, whether the fit is good, number of cells; three times the known and the found velocity, for
            // the stream along x, along z, and the whole flow; and for each cell its place from the piece in cells, and r three times.
            if (s.nose > 0) if (std::FILE* f = std::fopen((s.out+"-nose-"+std::to_string(ParallelDescriptor::MyProc())+".bin").c_str(), "wb")) {
                for (std::size_t p = 0; p < fits.size(); ++p) if (fits[p].shown) {
                    const auto& w = walls[top][p];
                    const std::size_t m = fits[p].cells.size();
                    std::vector<double> line{w.at[0], w.at[1], w.at[2], w.area[0], w.area[1], w.area[2], double(fits[p].good), double(m)};
                    const auto add = [&](const double* from, std::size_t step) {
                        double all = 0;
                        for (int n = 0; n < solves; ++n) all += mix[n]*from[n*step];
                        line.insert(line.end(), {from[0], from[step], all});
                    };
                    for (int d = 0; d < 3; ++d) add(&known[top][p*solves*3+d], 3);
                    for (int d = 0; d < 3; ++d) add(&wall_speed[p*solves*3+d], 3);
                    for (std::size_t c = 0; c < m; ++c) {
                        line.insert(line.end(), &fits[p].place[3*c], &fits[p].place[3*c]+3);
                        add(&fits[p].value[c], m);
                    }
                    std::fwrite(line.data(), sizeof(double), line.size(), f);
                }
                std::fclose(f);
            }
            if (wants_field) write_field(mix, {U[0], 0., U[1]});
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
        std::fflush(stdout);
        if (ParallelDescriptor::NProcs() > 1) ParallelDescriptor::Abort(1, false);   // the others would wait for this one
        status = 1;
    }
    amrex::Finalize();
    return status;
}
