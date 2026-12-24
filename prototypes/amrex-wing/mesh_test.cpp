// Checks WingMesh on a prepared wing: the distance against every triangle in turn, the side against the solid angle of the whole surface, and the
// box around a slice against points on the triangles.
//
//     mesh-test wing.txt [points]
#include "mesh.hpp"
#include <cstdio>
#include <random>

using Point = WingMesh::Point;
static Point minus(const Point& a, const Point& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
static double dot(const Point& a, const Point& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
static Point cross(const Point& a, const Point& b) { return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]}; }

// Distance to a triangle: to its plane if the foot is inside, else to the nearest of its sides.
static double distance(const Point& p, const Point& a, const Point& b, const Point& c) {
    const Point corners[3] = {a, b, c}, n = cross(minus(b, a), minus(c, a));
    bool in = true;
    double best = 1e300;
    for (int k = 0; k < 3; ++k) {
        const Point u = corners[k], e = minus(corners[(k+1)%3], u), d = minus(p, u);
        in &= dot(cross(e, d), n) >= 0;
        const double t = std::clamp(dot(d, e)/dot(e, e), 0., 1.);
        const Point off = {d[0]-t*e[0], d[1]-t*e[1], d[2]-t*e[2]};
        best = std::min(best, std::sqrt(dot(off, off)));
    }
    return in ? std::abs(dot(minus(p, a), n))/std::sqrt(dot(n, n)) : best;
}

int main(int argc, char* argv[]) {
    try {
        if (argc < 2) throw std::runtime_error("needs the file of a prepared wing");
        const WingMesh mesh(argv[1]);
        const int count = argc > 2 ? std::stoi(argv[2]) : 2000;
        std::mt19937 random(1);
        std::uniform_real_distribution<double> one(0, 1);
        double worst = 0;
        int sides = 0, boxes = 0, inner = 0;
        for (int i = 0; i < count; ++i) {
            // A place on a triangle, moved by up to a tenth of a chord, most of them by much less.
            const auto& f = mesh.faces[std::size_t(one(random)*double(mesh.faces.size()))];
            double u = one(random), v = one(random);
            if (u+v > 1) { u = 1-u; v = 1-v; }
            if (i%5 == 0) v = 0;                            // on an edge
            if (i%25 == 0) u = 0;                           // at a corner
            Point on, p;
            const double move = std::pow(10., -1-5*one(random));
            for (int d = 0; d < 3; ++d) {
                on[d] = mesh.points[f[0]][d]+u*(mesh.points[f[1]][d]-mesh.points[f[0]][d])+v*(mesh.points[f[2]][d]-mesh.points[f[0]][d]);
                p[d] = on[d]+move*(2*one(random)-1);
            }
            double lo[3], hi[3];
            const double y = std::abs(on[1]);
            if (!mesh.around(y, y, lo, hi) || on[0] < lo[0]-1e-9 || on[0] > hi[0]+1e-9 || on[2] < lo[2]-1e-9 || on[2] > hi[2]+1e-9) ++boxes;
            double least = 1e300, angle = 0;
            for (const auto& g : mesh.faces) {
                const Point &a = mesh.points[g[0]], &b = mesh.points[g[1]], &c = mesh.points[g[2]];
                least = std::min(least, distance(p, a, b, c));
                const Point q = minus(a, p), r = minus(b, p), s = minus(c, p);
                const double x = std::sqrt(dot(q, q)), z = std::sqrt(dot(r, r)), w = std::sqrt(dot(s, s));
                angle += 2*std::atan2(dot(q, cross(r, s)), x*z*w+dot(q, r)*w+dot(r, s)*x+dot(s, q)*z);
            }
            const double found = mesh.inside(p);
            const bool in = angle > 2*3.14159265358979323846;   // 4 pi inside, 0 outside
            inner += in;
            worst = std::max(worst, std::abs(std::abs(found)-least));
            const double sampled = mesh.sample({p[0], std::abs(p[1]), p[2]});
            if (least > 1e-9 && ((found > 0) != in || (sampled > 0) != in)) ++sides;
        }
        std::printf("%d points, %d of them inside: largest error of the distance %.2e, wrong side %d, outside the box %d\n", count, inner, worst, sides, boxes);
        return worst > 1e-9 || sides || boxes || !inner;
    } catch (const std::exception& e) {
        std::printf("%s\n", e.what());
        return 1;
    }
}
