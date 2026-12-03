// SPH smoothing kernels. Support radius is 2h for the cubic spline.
#pragma once

#include <cmath>
#include <numbers>

#include "fluidx/core/vec.hpp"

namespace fx {

// Cubic B-spline (Monaghan 1992), normalized in 2D and 3D.
template <int D>
struct CubicSpline {
    Real h, inv_h, sigma;
    explicit CubicSpline(Real smoothing)
        : h(smoothing),
          inv_h(1 / smoothing),
          sigma(D == 2 ? Real(10.0 / (7.0 * std::numbers::pi)) / (smoothing * smoothing)
                       : Real(1.0 / std::numbers::pi) / (smoothing * smoothing * smoothing)) {}
    Real support() const { return 2 * h; }
    Real W(Real r) const {
        Real q = r * inv_h;
        if (q >= 2) return 0;
        if (q < 1) return sigma * (1 - Real(1.5) * q * q + Real(0.75) * q * q * q);
        Real t = 2 - q;
        return sigma * Real(0.25) * t * t * t;
    }
    // dW/dr
    Real dW(Real r) const {
        Real q = r * inv_h;
        if (q >= 2) return 0;
        if (q < 1) return sigma * inv_h * (-3 * q + Real(2.25) * q * q);
        Real t = 2 - q;
        return -sigma * inv_h * Real(0.75) * t * t;
    }
    Vec<D> gradW(const Vec<D>& rij, Real r) const { return r > 1e-9f ? rij * (dW(r) / r) : Vec<D>{}; }
};

// Poly6 / Spiky pair (Müller et al. 2003) with support radius hs, used by PBF.
template <int D>
struct PolySpiky {
    Real hs, poly, spiky;
    explicit PolySpiky(Real support)
        : hs(support),
          poly(D == 2 ? Real(4.0 / (std::numbers::pi * std::pow(support, 8)))
                      : Real(315.0 / (64.0 * std::numbers::pi * std::pow(support, 9)))),
          spiky(D == 2 ? Real(-30.0 / (std::numbers::pi * std::pow(support, 5)))
                       : Real(-45.0 / (std::numbers::pi * std::pow(support, 6)))) {}
    Real W(Real r) const {
        if (r >= hs) return 0;
        Real t = hs * hs - r * r;
        return poly * t * t * t;
    }
    Vec<D> gradW(const Vec<D>& rij, Real r) const {
        if (r >= hs || r < 1e-9f) return {};
        Real t = hs - r;
        return rij * (spiky * t * t / r);
    }
};

// Akinci et al. 2013 cohesion spline with support c, normalized so that C(c/2) = 1.
struct Cohesion {
    Real c, c6_64, norm;
    explicit Cohesion(Real support) : c(support), c6_64(std::pow(support, 6) / 64), norm(1) { norm = 1 / raw(support / 2); }
    Real raw(Real r) const {
        if (r >= c || r <= 0) return 0;
        Real a = (c - r) * (c - r) * (c - r) * r * r * r;
        return 2 * r > c ? a : 2 * a - c6_64;
    }
    Real operator()(Real r) const { return raw(r) * norm; }
};

}  // namespace fx
