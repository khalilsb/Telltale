// The velocity at any point of the flow, from the slopes of r in the cells of all grids and the sheet, and streamlines through it.
//
// Every process holds the whole field, so points and lines can be shared out freely. `Shape` answers two questions in the slanted
// grid's coordinates: depth(x, y, Z), the distance into the wing or something negative outside, and side(x, y, Z), which is 1 and -1 above and below the rear half of the chord line, where the
// wing can be thinner than a cell, and 0 elsewhere. Values from the other side are never used.
#pragma once
#include "sheet.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>

inline bool apart(int a, int b) { return a*b < 0; }

template<class Shape> struct Field {
    static constexpr int side = 8;                          // cells along a block; the grids are made of whole blocks
    struct Level {
        double h = 0;
        std::unordered_map<std::int64_t, int> place;        // of a block in `slope`
        std::vector<float> slope;                           // per cell: r_x, r_y and r_z in space, and 1 if the cell is open
        static std::int64_t key(int i, int j, int k) { return (((std::int64_t(i)<<20)|j)<<20)|k; }
        // Four numbers of a cell, or null if this level does not have it.
        float* at(int i, int j, int k) {
            if (i < 0 || j < 0 || k < 0) return nullptr;
            const auto found = place.find(key(i/side, j/side, k/side));
            return found == place.end() ? nullptr : &slope[4*(std::size_t(found->second)*side*side*side+((k%side)*side+j%side)*side+i%side)];
        }
        void add(int i, int j, int k) { place.emplace(key(i, j, k), int(place.size())); }
    };
    const Shape& shape;
    std::array<double,3> low;                               // corner of the box
    double rise;                                            // Z = z - rise |y|
    std::vector<Level> levels;
    std::array<double,3> stream{};
    Sheet sheet;                                            // with one shape along the span, the wing's own; none for a flow without sheet

    Field(const Shape& s, std::array<double,3> corner, double climb, int n) : shape(s), low(corner), rise(climb), levels(n) {}

    // Slope of r between the cells around a point, on the finest grid that has all eight. Returns the size of the cells used, or 0 where there are
    // none, far away or in a gap too narrow for them.
    double slope(double x, double y, double Z, double* out) {
        const double p[3] = {x, y, Z};
        const int here = shape.side(x, y, Z);
        out[0] = out[1] = out[2] = 0;
        for (std::size_t l = levels.size(); l-- > 0;) {
            Level& level = levels[l];
            int cell[3];
            double part[3];
            for (int d = 0; d < 3; ++d) { const double c = (p[d]-low[d])/level.h-.5; cell[d] = int(std::floor(c)); part[d] = c-cell[d]; }
            double sum[3]{}, weight = 0;
            bool whole = true;
            for (int n = 0; n < 8 && whole; ++n) {
                const int i = cell[0]+(n&1), j = cell[1]+(n>>1&1), k = cell[2]+(n>>2);
                const int row = j < 0 ? -1-j : j;           // the mirror image behind the plane of symmetry
                const float* v = level.at(i, row, k);
                if (!v) { whole = false; break; }
                if (v[3] == 0 || apart(here, shape.side(low[0]+(i+.5)*level.h, (row+.5)*level.h, low[2]+(k+.5)*level.h))) continue;
                const double w = (n&1 ? part[0] : 1-part[0])*(n>>1&1 ? part[1] : 1-part[1])*(n>>2 ? part[2] : 1-part[2]);
                sum[0] += w*v[0]; sum[1] += (j < 0 ? -w : w)*v[1]; sum[2] += w*v[2]; weight += w;
            }
            if (!whole || weight < .02) continue;
            for (int d = 0; d < 3; ++d) out[d] = sum[d]/weight;
            return level.h;
        }
        return 0;
    }
    double depth(const double* p) const { const double y = std::abs(p[1]); return shape.depth(p[0], y, p[2]-rise*y); }
    bool inside(const double* p) const { return depth(p) > 0; }
    // Velocity at a point outside the wing, on either half. Returns the size of the cells it comes from.
    double velocity(const double* p, double* u) {
        const double mirror = p[1] < 0 ? -1 : 1, q[3] = {p[0], std::abs(p[1]), p[2]};
        const double h = slope(q[0], q[1], q[2]-rise*q[1], u);
        if (sheet.count()) { double v[3]; sheet.velocity(q, v); for (int d = 0; d < 3; ++d) u[d] += v[d]; }
        for (int d = 0; d < 3; ++d) u[d] += stream[d];
        u[1] *= mirror;
        return h;
    }
    // Follow the flow from `p` with Runge-Kutta steps of half a cell, at most `longest`, until x passes `until`. Rows of place and velocity.
    // Beside the wall the velocity between the cells is not quite along it, so a step that would enter the wing goes along the wall instead,
    // and `led` counts these. `end`: 0 passed, 1 too many steps, 2 stopped at the wall, 3 came to rest.
    std::vector<std::array<double,6>> follow(std::array<double,3> p, double until, double longest, int& end, int& led) {
        std::vector<std::array<double,6>> line;
        double u[3];
        led = 0;
        if (inside(p.data())) { end = 2; return line; }
        double h = velocity(p.data(), u);
        for (int n = 0; n < 20000; ++n) {
            line.push_back({p[0], p[1], p[2], u[0], u[1], u[2]});
            if (p[0] >= until) { end = 0; return line; }
            const double whole = h > 0 ? std::min(longest, .5*h) : longest;
            double step = whole;
            bool moved = false;
            for (int tries = 0; tries < 4 && !moved; ++tries, step *= .5) {
                double k[4][3], q[3];
                bool still = false;
                const auto stage = [&](int s, const double* from, double by) {   // direction of the flow a part of the step further on
                    for (int d = 0; d < 3; ++d) q[d] = p[d]+(from ? by*step*from[d] : 0);
                    if (inside(q)) return false;
                    double v[3];
                    velocity(q, v);
                    const double size = std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
                    for (int d = 0; d < 3; ++d) k[s][d] = v[d]/std::max(size, 1e-12);
                    still = size < 1e-4;
                    return !still;
                };
                if (!stage(0, nullptr, 0)) { end = still ? 3 : 2; return line; }
                if (!stage(1, k[0], .5) || !stage(2, k[1], .5) || !stage(3, k[2], 1)) continue;
                double next[3];
                for (int d = 0; d < 3; ++d) next[d] = p[d]+step/6*(k[0][d]+2*k[1][d]+2*k[2][d]+k[3][d]);
                if (inside(next)) continue;
                std::copy_n(next, 3, p.begin());
                moved = true;
            }
            if (!moved) {
                double out[3], size = 0, across = 0, along[3], left = 0;
                for (int d = 0; d < 3; ++d) {                // the way out of the wing, from the distances around
                    double a[3] = {p[0], p[1], p[2]}, b[3] = {p[0], p[1], p[2]};
                    a[d] += 1e-4; b[d] -= 1e-4;
                    out[d] = depth(b)-depth(a); size += out[d]*out[d];
                }
                for (int d = 0; d < 3; ++d) { out[d] /= std::sqrt(std::max(size, 1e-300)); across += u[d]*out[d]; }
                for (int d = 0; d < 3; ++d) { along[d] = u[d]-across*out[d]; left += along[d]*along[d]; }
                if (left < 1e-8) { end = 3; return line; }
                step = whole;
                for (int tries = 0; tries < 8 && !moved; ++tries, step *= .5) {
                    double next[3];
                    for (int d = 0; d < 3; ++d) next[d] = p[d]+step*along[d]/std::sqrt(left);
                    for (int again = 0; again < 3 && depth(next) > -1e-5; ++again) { const double in = depth(next); for (int d = 0; d < 3; ++d) next[d] += (in+1e-4)*out[d]; }
                    if (inside(next)) continue;
                    std::copy_n(next, 3, p.begin());
                    moved = true;
                }
                if (!moved) { end = 2; return line; }
                ++led;
            }
            h = velocity(p.data(), u);
        }
        end = 1;
        return line;
    }
};
