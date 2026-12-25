// The wing of a surface mesh, as `aeroflow.surface_mesh.write_wing` prepares it: triangles in the slanted grid's coordinates, the
// line of the trailing edge, and at stations along the span the chord, the slopes of the two sides at the tail, and the focus of the nose.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

struct WingMesh {
    using Point = std::array<double,3>;
    double tip = 0, lean = 0, rise = 0, area = 0, sheet = 0;
    std::vector<std::array<double,8>> stations;             // y, chord vector x and z, slopes of the upper and the lower side, focus x and z from the tail, angle of the nose's axis
    std::vector<Point> points;                              // of both halves: the file has the right one
    std::vector<std::array<int,3>> faces;
    std::size_t own = 0;                                    // faces of the right half come first
    double volume = 0;                                      // of the right half

    explicit WingMesh(const std::string& path) {
        std::ifstream in(path);
        std::string name;
        int version = 0;
        std::size_t n = 0;
        if (!(in >> name >> version) || name != "telltale-wing" || (version != 1 && version != 2)) throw std::runtime_error("not a prepared wing: "+path);
        if (version == 1) throw std::runtime_error("this wing was prepared by an older version; prepare it again: "+path);
        in >> tip >> lean >> rise >> area >> sheet >> n;
        if (!in || n < 2) throw std::runtime_error("no stations in "+path);
        stations.resize(n);
        for (auto& row : stations) for (double& v : row) in >> v;
        in >> n; if (!in) throw std::runtime_error("bad stations in "+path);
        points.resize(n);
        for (auto& p : points) in >> p[0] >> p[1] >> p[2];
        in >> n; if (!in) throw std::runtime_error("bad points in "+path);
        faces.resize(n);
        for (auto& f : faces) { in >> f[0] >> f[1] >> f[2]; for (int v : f) if (v < 0 || v >= int(points.size())) throw std::runtime_error("bad triangle in "+path); }
        if (!in || faces.empty()) throw std::runtime_error("the file ends too early: "+path);
        for (const auto& f : faces) volume += dot(points[f[0]], cross(points[f[1]], points[f[2]]))/6;
        own = faces.size();
        // The left half is the mirror image. Points on the plane of symmetry belong to both.
        std::vector<int> image(points.size());
        const std::size_t half = points.size();
        for (std::size_t i = 0; i < half; ++i) {
            image[i] = int(i);
            if (points[i][1] != 0) { image[i] = int(points.size()); points.push_back({points[i][0], -points[i][1], points[i][2]}); }
        }
        for (std::size_t i = 0; i < own; ++i) { const auto f = faces[i]; faces.push_back({image[f[0]], image[f[2]], image[f[1]]}); }
        prepare_normals();
        order.resize(faces.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = int(i);
        build(0, int(order.size()));
        bins.resize(1024);
        for (std::size_t i = 0; i < own; ++i) sort_into_bins(i);
    }

    // Value of column c between the stations.
    double at(double y, int c) const {
        y = std::clamp(std::abs(y), stations.front()[0], stations.back()[0]);
        const auto next = std::lower_bound(stations.begin()+1, stations.end()-1, y, [](const auto& row, double v) { return row[0] < v; });
        const std::size_t i = next-stations.begin();
        const double f = (y-stations[i-1][0])/(stations[i][0]-stations[i-1][0]);
        return stations[i-1][c]+f*(stations[i][c]-stations[i-1][c]);
    }

    // Distance to the surface, positive inside. The side follows from the normal of the nearest place: of its triangle, or, on an edge or a
    // corner, the mean over the triangles that meet there, weighted by their angle (Baerentzen and Aanaes, 2005).
    double inside(const Point& p) const {
        double best = 1e300, side = -1;
        int stack[64], depth = 0;
        stack[depth++] = 0;
        while (depth) {
            const Node& node = nodes[stack[--depth]];
            if (distance2(node, p) >= best) continue;
            if (node.count) {
                for (int i = node.first; i < node.first+node.count; ++i) {
                    int place;
                    const Point q = nearest(order[i], p, place), d = minus(p, q);
                    const double here = dot(d, d);
                    if (here < best) { best = here; side = dot(d, normal_at[7*std::size_t(order[i])+place]) < 0 ? 1 : -1; }
                }
                continue;
            }
            const double a = distance2(nodes[node.first], p), b = distance2(nodes[node.second], p);
            stack[depth++] = a < b ? node.second : node.first;
            stack[depth++] = a < b ? node.first : node.second;
        }
        return side*std::sqrt(best);
    }

    // What AMReX samples: `inside`, or away from the wing only a number below 0. AMReX asks at millions of points there and needs just the sign.
    double sample(const Point& p) const {
        const auto& q = bins[bin(p[1])];
        const double gap = std::max({q[0]-p[0], p[0]-q[1], q[2]-p[2], p[2]-q[3], p[1]-tip});
        return gap > .01 ? -gap : inside(p);
    }

    // Box around the part of the right half between two places along the span, a little larger than it must be. False if there is none.
    bool around(double y0, double y1, double* lo, double* hi) const {
        if (y0 > tip || y1 < 0) return false;
        lo[0] = lo[2] = 1e30; hi[0] = hi[2] = -1e30; lo[1] = std::max(y0, 0.); hi[1] = std::min(y1, tip);
        for (int b = bin(lo[1]); b <= bin(hi[1]); ++b) {
            lo[0] = std::min(lo[0], bins[b][0]); hi[0] = std::max(hi[0], bins[b][1]);
            lo[2] = std::min({lo[2], 0., bins[b][2]}); hi[2] = std::max({hi[2], 0., bins[b][3]});
        }
        return true;
    }

private:
    struct Node { double lo[3], hi[3]; int first, second, count; };     // count 0: `first` and `second` are nodes
    struct Bin : std::array<double,4> { Bin() : std::array<double,4>{1e30, -1e30, 1e30, -1e30} {} };
    std::vector<Node> nodes;
    std::vector<int> order;
    std::vector<Point> normal_at;                           // seven for each triangle: its inside, its three edges, its three corners
    std::vector<Bin> bins;                                  // lowest and highest x and z

    static Point minus(const Point& a, const Point& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
    static double dot(const Point& a, const Point& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
    static Point cross(const Point& a, const Point& b) { return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]}; }
    int bin(double y) const { return std::clamp(int(y/tip*double(bins.size())), 0, int(bins.size())-1); }

    void prepare_normals() {
        std::map<std::pair<int,int>, Point> edge;
        std::vector<Point> corner(points.size(), Point{0, 0, 0});
        std::vector<Point> flat(faces.size());
        const auto key = [](int a, int b) { return std::pair(std::min(a, b), std::max(a, b)); };
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const auto& f = faces[i];
            Point n = cross(minus(points[f[1]], points[f[0]]), minus(points[f[2]], points[f[0]]));
            const double size = std::sqrt(dot(n, n));
            if (!(size > 0)) throw std::runtime_error("a triangle has no area");
            for (double& v : n) v /= size;
            flat[i] = n;
            for (int k = 0; k < 3; ++k) {
                const Point a = minus(points[f[(k+1)%3]], points[f[k]]), b = minus(points[f[(k+2)%3]], points[f[k]]);
                const double angle = std::acos(std::clamp(dot(a, b)/std::sqrt(dot(a, a)*dot(b, b)), -1., 1.));
                auto& sum = edge.try_emplace(key(f[k], f[(k+1)%3]), Point{0, 0, 0}).first->second;
                for (int d = 0; d < 3; ++d) { sum[d] += n[d]; corner[f[k]][d] += angle*n[d]; }
            }
        }
        normal_at.resize(7*faces.size());
        for (std::size_t i = 0; i < faces.size(); ++i) {
            normal_at[7*i] = flat[i];
            for (int k = 0; k < 3; ++k) {
                normal_at[7*i+1+k] = edge.at(key(faces[i][k], faces[i][(k+1)%3]));
                normal_at[7*i+4+k] = corner[faces[i][k]];
            }
        }
    }

    // The place of triangle t nearest to p. `place`: 0 inside, 1 to 3 on the edge from corner place-1, 4 to 6 at a corner.
    Point nearest(int t, const Point& p, int& place) const {
        const Point &a = points[faces[t][0]], &b = points[faces[t][1]], &c = points[faces[t][2]];
        const Point ab = minus(b, a), ac = minus(c, a), ap = minus(p, a);
        const double d1 = dot(ab, ap), d2 = dot(ac, ap);
        if (d1 <= 0 && d2 <= 0) { place = 4; return a; }
        const Point bp = minus(p, b);
        const double d3 = dot(ab, bp), d4 = dot(ac, bp);
        if (d3 >= 0 && d4 <= d3) { place = 5; return b; }
        const auto along = [](const Point& from, const Point& way, double f) { return Point{from[0]+f*way[0], from[1]+f*way[1], from[2]+f*way[2]}; };
        const double vc = d1*d4-d3*d2;
        if (vc <= 0 && d1 >= 0 && d3 <= 0) { place = 1; return along(a, ab, d1/(d1-d3)); }
        const Point cp = minus(p, c);
        const double d5 = dot(ab, cp), d6 = dot(ac, cp);
        if (d6 >= 0 && d5 <= d6) { place = 6; return c; }
        const double vb = d5*d2-d1*d6;
        if (vb <= 0 && d2 >= 0 && d6 <= 0) { place = 3; return along(a, ac, d2/(d2-d6)); }
        const double va = d3*d6-d5*d4;
        if (va <= 0 && d4-d3 >= 0 && d5-d6 >= 0) { place = 2; return along(b, minus(c, b), (d4-d3)/((d4-d3)+(d5-d6))); }
        place = 0;
        const Point& n = normal_at[7*std::size_t(t)];       // more exact than the weights where the triangle is thin
        return along(p, n, -dot(ap, n));
    }

    static double distance2(const Node& node, const Point& p) {
        double sum = 0;
        for (int d = 0; d < 3; ++d) { const double e = std::max({node.lo[d]-p[d], 0., p[d]-node.hi[d]}); sum += e*e; }
        return sum;
    }

    int build(int from, int to) {
        const int here = int(nodes.size());
        nodes.emplace_back();
        Node node{{1e300, 1e300, 1e300}, {-1e300, -1e300, -1e300}, from, 0, 0};
        for (int i = from; i < to; ++i) for (int v : faces[order[i]]) for (int d = 0; d < 3; ++d) {
            node.lo[d] = std::min(node.lo[d], points[v][d]); node.hi[d] = std::max(node.hi[d], points[v][d]);
        }
        if (to-from <= 4) { node.count = to-from; nodes[here] = node; return here; }
        int axis = 0;
        for (int d = 1; d < 3; ++d) if (node.hi[d]-node.lo[d] > node.hi[axis]-node.lo[axis]) axis = d;
        const auto middle = [&](int t) { return points[faces[t][0]][axis]+points[faces[t][1]][axis]+points[faces[t][2]][axis]; };
        const int half = (from+to)/2;
        std::nth_element(order.begin()+from, order.begin()+half, order.begin()+to, [&](int a, int b) { return middle(a) < middle(b); });
        node.first = build(from, half); node.second = build(half, to);
        nodes[here] = node;
        return here;
    }

    // The part of a triangle between two places along y is spanned by its corners and by where its sides cross these places.
    void sort_into_bins(std::size_t i) {
        const auto& f = faces[i];
        const double y[3] = {points[f[0]][1], points[f[1]][1], points[f[2]][1]};
        const auto add = [&](int b, double x, double z) {
            auto& q = bins[b];
            q[0] = std::min(q[0], x); q[1] = std::max(q[1], x); q[2] = std::min(q[2], z); q[3] = std::max(q[3], z);
        };
        for (int b = bin(std::min({y[0], y[1], y[2]})), last = bin(std::max({y[0], y[1], y[2]})); b <= last; ++b) {
            const double ends[2] = {tip*b/double(bins.size()), tip*(b+1)/double(bins.size())};
            for (int k = 0; k < 3; ++k) {
                const Point &p = points[f[k]], &q = points[f[(k+1)%3]];
                if (p[1] >= ends[0]-1e-12 && p[1] <= ends[1]+1e-12) add(b, p[0], p[2]);
                for (double e : ends) if ((p[1]-e)*(q[1]-e) < 0) { const double t = (e-p[1])/(q[1]-p[1]); add(b, p[0]+t*(q[0]-p[0]), p[2]+t*(q[2]-p[2])); }
            }
        }
    }
};
