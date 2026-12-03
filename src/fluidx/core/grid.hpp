// Uniform Cartesian grids. A Field stores one scalar per sample point; the
// sample points sit at origin + index * h. Staggered (MAC) velocity components
// are simply Fields whose origin is shifted by half a cell.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "fluidx/core/vec.hpp"

namespace fx {

template <int D>
using IVec = std::array<int, D>;

// Hard cap on grid samples per field: protects against configs that would allocate tens of GB.
inline constexpr std::size_t kMaxGridSamples = std::size_t(1) << 28;  // 268M floats = 1 GiB

template <int D>
struct Field {
    IVec<D> n{};      // samples per axis
    Real h = 1;       // spacing (m)
    Vec<D> origin{};  // world position of sample 0
    std::vector<Real> data;

    Field() = default;
    Field(const IVec<D>& dims, Real spacing, const Vec<D>& org, Real value = 0) { resize(dims, spacing, org, value); }

    void resize(const IVec<D>& dims, Real spacing, const Vec<D>& org, Real value = 0) {
        std::size_t total = 1;
        for (int d = 0; d < D; ++d) {
            if (dims[d] <= 0) throw std::invalid_argument("grid dimensions must be positive");
            total *= static_cast<std::size_t>(dims[d]);
            if (total > kMaxGridSamples)
                throw std::length_error("grid too large (exceeds " + std::to_string(kMaxGridSamples) + " samples)");
        }
        if (!(spacing > 0)) throw std::invalid_argument("grid spacing must be positive");
        n = dims;
        h = spacing;
        origin = org;
        data.assign(total, value);
    }

    std::size_t size() const { return data.size(); }
    std::size_t index(const IVec<D>& c) const {
        std::size_t i = static_cast<std::size_t>(c[D - 1]);
        for (int d = D - 2; d >= 0; --d) i = i * static_cast<std::size_t>(n[d]) + static_cast<std::size_t>(c[d]);
        return i;
    }
    IVec<D> coord(std::size_t i) const {
        IVec<D> c{};
        for (int d = 0; d < D; ++d) {
            c[d] = static_cast<int>(i % static_cast<std::size_t>(n[d]));
            i /= static_cast<std::size_t>(n[d]);
        }
        return c;
    }
    std::size_t stride(int axis) const {
        std::size_t s = 1;
        for (int d = 0; d < axis; ++d) s *= static_cast<std::size_t>(n[d]);
        return s;
    }
    bool inside(const IVec<D>& c) const {
        for (int d = 0; d < D; ++d)
            if (c[d] < 0 || c[d] >= n[d]) return false;
        return true;
    }
    Real& operator[](std::size_t i) { return data[i]; }
    Real operator[](std::size_t i) const { return data[i]; }
    Real& at(const IVec<D>& c) { return data[index(c)]; }
    Real at(const IVec<D>& c) const { return data[index(c)]; }
    Real at_clamped(IVec<D> c) const {
        for (int d = 0; d < D; ++d) c[d] = std::clamp(c[d], 0, n[d] - 1);
        return data[index(c)];
    }
    Vec<D> position(const IVec<D>& c) const {
        Vec<D> p = origin;
        for (int d = 0; d < D; ++d) p[d] += static_cast<Real>(c[d]) * h;
        return p;
    }

    // Multilinear interpolation; positions outside the grid are clamped to the border.
    Real sample(const Vec<D>& p) const {
        IVec<D> base{};
        Vec<D> f;
        for (int d = 0; d < D; ++d) {
            Real x = (p[d] - origin[d]) / h;
            x = std::clamp(x, Real(0), static_cast<Real>(n[d] - 1));
            int i = std::min(static_cast<int>(x), std::max(0, n[d] - 2));
            base[d] = i;
            f[d] = n[d] > 1 ? x - static_cast<Real>(i) : Real(0);
        }
        Real result = 0;
        for (int corner = 0; corner < (1 << D); ++corner) {
            Real w = 1;
            IVec<D> c = base;
            for (int d = 0; d < D; ++d) {
                bool hi = (corner >> d) & 1;
                if (hi) c[d] = std::min(c[d] + 1, n[d] - 1);
                w *= hi ? f[d] : (1 - f[d]);
            }
            if (w != 0) result += w * data[index(c)];
        }
        return result;
    }

    Real max_abs() const {
        Real m = 0;
        for (Real x : data) m = std::max(m, std::abs(x));
        return m;
    }
};

// Calls fn(IVec) for every cell of an n-box in index order (x fastest).
template <int D, class F>
void for_each_cell(const IVec<D>& n, F&& fn) {
    IVec<D> c{};
    std::size_t total = 1;
    for (int d = 0; d < D; ++d) total *= static_cast<std::size_t>(n[d]);
    for (std::size_t i = 0; i < total; ++i) {
        fn(c);
        for (int d = 0; d < D; ++d) {
            if (++c[d] < n[d]) break;
            c[d] = 0;
        }
    }
}

}  // namespace fx
