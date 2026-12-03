// Small fixed-size vector used by every solver. Templated on dimension so one
// solver implementation serves both 2D and 3D scenes.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>

namespace fx {

using Real = float;

template <int D>
struct Vec {
    static_assert(D == 2 || D == 3, "FluidX supports 2D and 3D");
    std::array<Real, D> v{};

    constexpr Vec() = default;
    constexpr explicit Vec(Real s) { v.fill(s); }
    constexpr Vec(Real x, Real y)
        requires(D == 2)
        : v{x, y} {}
    constexpr Vec(Real x, Real y, Real z)
        requires(D == 3)
        : v{x, y, z} {}

    constexpr Real& operator[](int i) { return v[static_cast<std::size_t>(i)]; }
    constexpr Real operator[](int i) const { return v[static_cast<std::size_t>(i)]; }

    constexpr Vec& operator+=(const Vec& o) {
        for (int i = 0; i < D; ++i) (*this)[i] += o[i];
        return *this;
    }
    constexpr Vec& operator-=(const Vec& o) {
        for (int i = 0; i < D; ++i) (*this)[i] -= o[i];
        return *this;
    }
    constexpr Vec& operator*=(Real s) {
        for (int i = 0; i < D; ++i) (*this)[i] *= s;
        return *this;
    }
    constexpr Vec& operator/=(Real s) { return *this *= (Real(1) / s); }

    friend constexpr Vec operator+(Vec a, const Vec& b) { return a += b; }
    friend constexpr Vec operator-(Vec a, const Vec& b) { return a -= b; }
    friend constexpr Vec operator-(Vec a) {
        for (int i = 0; i < D; ++i) a[i] = -a[i];
        return a;
    }
    friend constexpr Vec operator*(Vec a, Real s) { return a *= s; }
    friend constexpr Vec operator*(Real s, Vec a) { return a *= s; }
    friend constexpr Vec operator/(Vec a, Real s) { return a /= s; }
    friend constexpr bool operator==(const Vec&, const Vec&) = default;
};

template <int D>
constexpr Real dot(const Vec<D>& a, const Vec<D>& b) {
    Real s = 0;
    for (int i = 0; i < D; ++i) s += a[i] * b[i];
    return s;
}
template <int D>
inline Real length(const Vec<D>& a) {
    return std::sqrt(dot(a, a));
}
template <int D>
constexpr Real length2(const Vec<D>& a) {
    return dot(a, a);
}
template <int D>
constexpr Vec<D> cmin(Vec<D> a, const Vec<D>& b) {
    for (int i = 0; i < D; ++i) a[i] = a[i] < b[i] ? a[i] : b[i];
    return a;
}
template <int D>
constexpr Vec<D> cmax(Vec<D> a, const Vec<D>& b) {
    for (int i = 0; i < D; ++i) a[i] = a[i] > b[i] ? a[i] : b[i];
    return a;
}
template <int D>
constexpr Vec<D> cmul(Vec<D> a, const Vec<D>& b) {
    for (int i = 0; i < D; ++i) a[i] *= b[i];
    return a;
}

inline Vec<3> cross(const Vec<3>& a, const Vec<3>& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
// 2D "cross product" of a scalar angular velocity with a vector (w x r).
inline Vec<2> perp(Real w, const Vec<2>& r) { return {-w * r[1], w * r[0]}; }
inline Real cross2(const Vec<2>& a, const Vec<2>& b) { return a[0] * b[1] - a[1] * b[0]; }

// Dense DxD matrix, row-major. Used by APIC/MPM affine momentum and deformation gradients.
template <int D>
struct Mat {
    std::array<Real, D * D> m{};
    constexpr Real& operator()(int r, int c) { return m[static_cast<std::size_t>(r * D + c)]; }
    constexpr Real operator()(int r, int c) const { return m[static_cast<std::size_t>(r * D + c)]; }
    static constexpr Mat identity() {
        Mat I;
        for (int i = 0; i < D; ++i) I(i, i) = 1;
        return I;
    }

    friend constexpr Mat operator+(Mat a, const Mat& b) {
        for (std::size_t i = 0; i < a.m.size(); ++i) a.m[i] += b.m[i];
        return a;
    }
    friend constexpr Mat operator-(Mat a, const Mat& b) {
        for (std::size_t i = 0; i < a.m.size(); ++i) a.m[i] -= b.m[i];
        return a;
    }
    friend constexpr Mat operator*(Mat a, Real s) {
        for (auto& x : a.m) x *= s;
        return a;
    }
    friend constexpr Mat operator*(Real s, Mat a) { return a * s; }
    friend constexpr Mat operator*(const Mat& a, const Mat& b) {
        Mat r;
        for (int i = 0; i < D; ++i)
            for (int j = 0; j < D; ++j) {
                Real s = 0;
                for (int k = 0; k < D; ++k) s += a(i, k) * b(k, j);
                r(i, j) = s;
            }
        return r;
    }
    friend constexpr Vec<D> operator*(const Mat& a, const Vec<D>& x) {
        Vec<D> r;
        for (int i = 0; i < D; ++i) {
            Real s = 0;
            for (int k = 0; k < D; ++k) s += a(i, k) * x[k];
            r[i] = s;
        }
        return r;
    }
    constexpr Mat transposed() const {
        Mat r;
        for (int i = 0; i < D; ++i)
            for (int j = 0; j < D; ++j) r(i, j) = (*this)(j, i);
        return r;
    }
    constexpr Real trace() const {
        Real t = 0;
        for (int i = 0; i < D; ++i) t += (*this)(i, i);
        return t;
    }
};

template <int D>
constexpr Mat<D> outer(const Vec<D>& a, const Vec<D>& b) {
    Mat<D> r;
    for (int i = 0; i < D; ++i)
        for (int j = 0; j < D; ++j) r(i, j) = a[i] * b[j];
    return r;
}

inline Real determinant(const Mat<2>& a) { return a(0, 0) * a(1, 1) - a(0, 1) * a(1, 0); }
inline Real determinant(const Mat<3>& a) {
    return a(0, 0) * (a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)) - a(0, 1) * (a(1, 0) * a(2, 2) - a(1, 2) * a(2, 0)) +
           a(0, 2) * (a(1, 0) * a(2, 1) - a(1, 1) * a(2, 0));
}

inline Mat<2> inverse(const Mat<2>& a) {
    Real d = determinant(a);
    Real s = d != 0 ? 1 / d : 0;
    Mat<2> r;
    r(0, 0) = a(1, 1) * s;
    r(0, 1) = -a(0, 1) * s;
    r(1, 0) = -a(1, 0) * s;
    r(1, 1) = a(0, 0) * s;
    return r;
}
inline Mat<3> inverse(const Mat<3>& a) {
    Real d = determinant(a);
    Real s = d != 0 ? 1 / d : 0;
    Mat<3> r;
    r(0, 0) = (a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)) * s;
    r(0, 1) = (a(0, 2) * a(2, 1) - a(0, 1) * a(2, 2)) * s;
    r(0, 2) = (a(0, 1) * a(1, 2) - a(0, 2) * a(1, 1)) * s;
    r(1, 0) = (a(1, 2) * a(2, 0) - a(1, 0) * a(2, 2)) * s;
    r(1, 1) = (a(0, 0) * a(2, 2) - a(0, 2) * a(2, 0)) * s;
    r(1, 2) = (a(0, 2) * a(1, 0) - a(0, 0) * a(1, 2)) * s;
    r(2, 0) = (a(1, 0) * a(2, 1) - a(1, 1) * a(2, 0)) * s;
    r(2, 1) = (a(0, 1) * a(2, 0) - a(0, 0) * a(2, 1)) * s;
    r(2, 2) = (a(0, 0) * a(1, 1) - a(0, 1) * a(1, 0)) * s;
    return r;
}

using Vec2 = Vec<2>;
using Vec3 = Vec<3>;

// Dimension conversions: 2D quantities live in the z = 0 plane.
template <int D>
Vec<D> to_d(const Vec3& v) {
    Vec<D> r;
    for (int d = 0; d < D; ++d) r[d] = v[d];
    return r;
}
template <int D>
Vec3 to3(const Vec<D>& v) {
    Vec3 r{};
    for (int d = 0; d < D; ++d) r[d] = v[d];
    return r;
}

}  // namespace fx
