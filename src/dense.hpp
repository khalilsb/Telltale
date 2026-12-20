#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace aero::detail {
// Dense LU with partial pivoting; a is row-major. a is destroyed and b is
// overwritten by the solution.
inline void solve_dense(std::vector<double>& a, std::vector<double>& b, const char* singular) {
    const std::size_t n = b.size();
    double largest = 0;
    for (double v : a) largest = std::max(largest, std::abs(v));
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t pivot = k;
        for (std::size_t r = k+1; r < n; ++r) if (std::abs(a[r*n+k]) > std::abs(a[pivot*n+k])) pivot = r;
        if (!(std::abs(a[pivot*n+k]) > 1e-12*largest)) throw std::runtime_error(singular);
        if (pivot != k) {
            for (std::size_t c = 0; c < n; ++c) std::swap(a[k*n+c], a[pivot*n+c]);
            std::swap(b[k], b[pivot]);
        }
        const double inv = 1/a[k*n+k];
        for (std::size_t r = k+1; r < n; ++r) {
            const double f = a[r*n+k]*inv;
            if (f == 0) continue;
            for (std::size_t c = k+1; c < n; ++c) a[r*n+c] -= f*a[k*n+c];
            b[r] -= f*b[k];
        }
    }
    for (std::size_t k = n; k-- > 0;) {
        double s = b[k];
        for (std::size_t c = k+1; c < n; ++c) s -= a[k*n+c]*b[c];
        b[k] = s/a[k*n+k];
    }
}

// The same for several right-hand sides: b holds n rows of `columns` values.
inline void solve_dense(std::vector<double>& a, std::vector<double>& b, std::size_t columns, const char* singular) {
    const std::size_t n = b.size()/columns;
    double largest = 0;
    for (double v : a) largest = std::max(largest, std::abs(v));
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t pivot = k;
        for (std::size_t r = k+1; r < n; ++r) if (std::abs(a[r*n+k]) > std::abs(a[pivot*n+k])) pivot = r;
        if (!(std::abs(a[pivot*n+k]) > 1e-12*largest)) throw std::runtime_error(singular);
        if (pivot != k) {
            std::swap_ranges(a.begin()+k*n, a.begin()+(k+1)*n, a.begin()+pivot*n);
            std::swap_ranges(b.begin()+k*columns, b.begin()+(k+1)*columns, b.begin()+pivot*columns);
        }
        for (std::size_t r = k+1; r < n; ++r) {
            const double f = a[r*n+k]/a[k*n+k];
            if (f == 0) continue;
            for (std::size_t c = k+1; c < n; ++c) a[r*n+c] -= f*a[k*n+c];
            for (std::size_t c = 0; c < columns; ++c) b[r*columns+c] -= f*b[k*columns+c];
        }
    }
    for (std::size_t k = n; k-- > 0;) {
        for (std::size_t r = k+1; r < n; ++r)
            for (std::size_t c = 0; c < columns; ++c) b[k*columns+c] -= a[k*n+r]*b[r*columns+c];
        for (std::size_t c = 0; c < columns; ++c) b[k*columns+c] /= a[k*n+k];
    }
}
}  // namespace aero::detail
