#include "fluidx/geometry/shape.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "fluidx/core/rng.hpp"

namespace fx {

Quat Quat::from_axis_angle(const Vec3& axis, Real angle) {
    Real l = length(axis);
    if (l == 0) return {};
    Real s = std::sin(angle / 2) / l;
    return {std::cos(angle / 2), axis[0] * s, axis[1] * s, axis[2] * s};
}

Vec3 Quat::rotate(const Vec3& v) const {
    Vec3 u{x, y, z};
    Vec3 t = cross(u, v) * Real(2);
    return v + t * w + cross(u, t);
}

Vec3 Quat::inverse_rotate(const Vec3& v) const { return Quat{w, -x, -y, -z}.rotate(v); }

Quat Quat::operator*(const Quat& o) const {
    return {w * o.w - x * o.x - y * o.y - z * o.z, w * o.x + x * o.w + y * o.z - z * o.y, w * o.y - x * o.z + y * o.w + z * o.x,
            w * o.z + x * o.y - y * o.x + z * o.w};
}

void Quat::normalize() {
    Real l = std::sqrt(w * w + x * x + y * y + z * z);
    if (l > 0) {
        w /= l;
        x /= l;
        y /= l;
        z /= l;
    } else {
        *this = Quat{};
    }
}

namespace {

Real box_sdf(const Vec3& q_abs_minus_half) {
    const Vec3& q = q_abs_minus_half;
    Vec3 pos = cmax(q, Vec3(0));
    return length(pos) + std::min(std::max({q[0], q[1], q[2]}), Real(0));
}

Real polygon_sdf(const std::vector<Vec2>& v, const Vec2& p) {
    const std::size_t n = v.size();
    if (n < 3) return 1e9f;
    Real d = length2(p - v[0]);
    Real s = 1;
    for (std::size_t i = 0, j = n - 1; i < n; j = i, ++i) {
        Vec2 e = v[j] - v[i];
        Vec2 w = p - v[i];
        Real ee = dot(e, e);
        Vec2 b = w - e * std::clamp(ee > 0 ? dot(w, e) / ee : Real(0), Real(0), Real(1));
        d = std::min(d, dot(b, b));
        bool c0 = p[1] >= v[i][1], c1 = p[1]<v[j][1], c2 = e[0] * w[1]> e[1] * w[0];
        if ((c0 && c1 && c2) || (!c0 && !c1 && !c2)) s = -s;
    }
    return s * std::sqrt(d);
}

Real heightfield_height(const Heightfield& hf, Real x, Real z) { return hf.height.sample(Vec2{x, z}); }

}  // namespace

Real Shape::sdf(const Vec3& pw) const {
    if (kind == ShapeKind::Heightfield) {
        const Heightfield& hf = *heightfield;
        Real h = heightfield_height(hf, pw[0], pw[2]);
        Real e = hf.height.h;
        Real gx = (heightfield_height(hf, pw[0] + e, pw[2]) - heightfield_height(hf, pw[0] - e, pw[2])) / (2 * e);
        Real gz = (heightfield_height(hf, pw[0], pw[2] + e) - heightfield_height(hf, pw[0], pw[2] - e)) / (2 * e);
        return (pw[1] - h) / std::sqrt(1 + gx * gx + gz * gz);
    }
    Vec3 p = rotation.inverse_rotate(pw - position);
    switch (kind) {
        case ShapeKind::Box: {
            Vec3 q{std::abs(p[0]) - half_extents[0], std::abs(p[1]) - half_extents[1], std::abs(p[2]) - half_extents[2]};
            return box_sdf(q);
        }
        case ShapeKind::Sphere:
            return length(p) - radius;
        case ShapeKind::Polygon: {
            Real d2 = polygon_sdf(polygon, Vec2{p[0], p[1]});
            Real dz = std::abs(p[2]) - half_extents[2];
            return std::min(std::max(d2, dz), Real(0)) + length(Vec2{std::max(d2, Real(0)), std::max(dz, Real(0))});
        }
        case ShapeKind::Mesh: {
            const Field<3>& phi = mesh_sdf->phi;
            // Outside the sampled block: distance to the block plus the border value.
            Vec3 lo = phi.origin, hi = phi.origin;
            for (int d = 0; d < 3; ++d) hi[d] += static_cast<Real>(phi.n[d] - 1) * phi.h;
            Vec3 c = cmin(cmax(p, lo), hi);
            return phi.sample(c) + length(p - c);
        }
        case ShapeKind::Heightfield:
            break;
    }
    return 1e9f;
}

Real Shape::sdf2(const Vec2& p2) const {
    switch (kind) {
        case ShapeKind::Box: {
            Vec3 p = rotation.inverse_rotate(Vec3{p2[0], p2[1], 0} - position);
            Vec2 q{std::abs(p[0]) - half_extents[0], std::abs(p[1]) - half_extents[1]};
            return length(cmax(q, Vec2(0))) + std::min(std::max(q[0], q[1]), Real(0));
        }
        case ShapeKind::Sphere:
            return length(Vec2{p2[0] - position[0], p2[1] - position[1]}) - radius;
        case ShapeKind::Polygon: {
            Vec3 p = rotation.inverse_rotate(Vec3{p2[0], p2[1], 0} - position);
            return polygon_sdf(polygon, Vec2{p[0], p[1]});
        }
        case ShapeKind::Heightfield:
            return p2[1] - heightfield_height(*heightfield, p2[0], 0);
        case ShapeKind::Mesh:
            return sdf(Vec3{p2[0], p2[1], 0});
    }
    return 1e9f;
}

Vec3 Shape::normal(const Vec3& p) const {
    const Real e = 1e-3f * std::max(Real(1e-3), kind == ShapeKind::Sphere ? radius : length(half_extents));
    Vec3 g{sdf(p + Vec3{e, 0, 0}) - sdf(p - Vec3{e, 0, 0}), sdf(p + Vec3{0, e, 0}) - sdf(p - Vec3{0, e, 0}),
           sdf(p + Vec3{0, 0, e}) - sdf(p - Vec3{0, 0, e})};
    Real l = length(g);
    return l > 0 ? g / l : Vec3{0, 1, 0};
}

Vec2 Shape::normal2(const Vec2& p) const {
    const Real e = 1e-4f;
    Vec2 g{sdf2(p + Vec2{e, 0}) - sdf2(p - Vec2{e, 0}), sdf2(p + Vec2{0, e}) - sdf2(p - Vec2{0, e})};
    Real l = length(g);
    return l > 0 ? g / l : Vec2{0, 1};
}

void Shape::bounds(Vec3& lo, Vec3& hi) const {
    if (kind == ShapeKind::Heightfield) {
        const Field<2>& f = heightfield->height;
        Real top = *std::max_element(f.data.begin(), f.data.end());
        Real bottom = *std::min_element(f.data.begin(), f.data.end());
        lo = {f.origin[0], bottom - 1e3f, f.origin[1]};
        hi = {f.origin[0] + static_cast<Real>(f.n[0] - 1) * f.h, top, f.origin[1] + static_cast<Real>(f.n[1] - 1) * f.h};
        return;
    }
    Vec3 ext;
    switch (kind) {
        case ShapeKind::Sphere:
            ext = Vec3(radius);
            break;
        case ShapeKind::Mesh: {
            Vec3 a = mesh->bounds_min(), b = mesh->bounds_max();
            ext = cmax(cmax(a, -a), cmax(b, -b));
            break;
        }
        case ShapeKind::Polygon: {
            Real r = 0;
            for (const Vec2& v : polygon) r = std::max(r, length(v));
            ext = Vec3{r, r, half_extents[2]};
            break;
        }
        default:
            ext = half_extents;
            break;
    }
    // Rotated extents bound: |R| * ext.
    Vec3 ax = rotation.rotate({1, 0, 0}), ay = rotation.rotate({0, 1, 0}), az = rotation.rotate({0, 0, 1});
    Vec3 r;
    for (int d = 0; d < 3; ++d) r[d] = std::abs(ax[d]) * ext[0] + std::abs(ay[d]) * ext[1] + std::abs(az[d]) * ext[2];
    if (kind == ShapeKind::Sphere) r = Vec3(radius);
    lo = position - r;
    hi = position + r;
}

double Shape::measure(int dim) const {
    constexpr double pi = std::numbers::pi;
    switch (kind) {
        case ShapeKind::Box:
            return dim == 2 ? 4.0 * half_extents[0] * half_extents[1] : 8.0 * half_extents[0] * half_extents[1] * half_extents[2];
        case ShapeKind::Sphere:
            return dim == 2 ? pi * radius * radius : 4.0 / 3.0 * pi * radius * radius * radius;
        case ShapeKind::Polygon: {
            double a = 0;
            for (std::size_t i = 0, j = polygon.size() - 1; i < polygon.size(); j = i++) a += cross2(polygon[j], polygon[i]);
            a = std::abs(a) / 2;
            return dim == 2 ? a : a * 2.0 * half_extents[2];
        }
        case ShapeKind::Mesh: {
            if (dim == 3) return std::abs(mesh->signed_volume());
            // 2D: area of the z = 0 section estimated on a 256x256 lattice.
            Vec3 lo, hi;
            bounds(lo, hi);
            const int n = 256;
            double dx = (hi[0] - lo[0]) / n, dy = (hi[1] - lo[1]) / n;
            long inside = 0;
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    if (sdf2(Vec2{lo[0] + Real((i + 0.5) * dx), lo[1] + Real((j + 0.5) * dy)}) < 0) ++inside;
            return static_cast<double>(inside) * dx * dy;
        }
        case ShapeKind::Heightfield:
            return 0;
    }
    return 0;
}

Shape make_box(const Vec3& center, const Vec3& half, const Quat& rot) {
    Shape s;
    s.kind = ShapeKind::Box;
    s.position = center;
    s.half_extents = half;
    s.rotation = rot;
    return s;
}

Shape make_sphere(const Vec3& center, Real radius) {
    Shape s;
    s.kind = ShapeKind::Sphere;
    s.position = center;
    s.radius = radius;
    return s;
}

Shape make_polygon(const Vec3& center, std::vector<Vec2> pts, Real half_depth, const Quat& rot) {
    if (pts.size() < 3) throw std::invalid_argument("polygon needs at least 3 points");
    Shape s;
    s.kind = ShapeKind::Polygon;
    s.position = center;
    s.rotation = rot;
    s.polygon = std::move(pts);
    s.half_extents = {0, 0, half_depth};
    return s;
}

std::vector<Vec2> naca4(const std::string& digits, Real chord, int samples) {
    if (digits.size() != 4 || !std::all_of(digits.begin(), digits.end(), ::isdigit))
        throw std::invalid_argument("NACA designation must be 4 digits, e.g. 2412");
    const double m = (digits[0] - '0') / 100.0, p = (digits[1] - '0') / 10.0, t = std::stoi(digits.substr(2)) / 100.0;
    if (t <= 0) throw std::invalid_argument("NACA thickness must be positive");
    samples = std::clamp(samples, 8, 2000);
    std::vector<Vec2> upper, lower;
    for (int i = 0; i <= samples; ++i) {
        double beta = std::numbers::pi * i / samples;
        double x = (1 - std::cos(beta)) / 2;  // cosine spacing clusters points at the edges
        double yt = 5 * t * (0.2969 * std::sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * x * x * x - 0.1036 * x * x * x * x);
        double yc = 0, dyc = 0;
        if (m > 0 && p > 0) {
            if (x < p) {
                yc = m / (p * p) * (2 * p * x - x * x);
                dyc = 2 * m / (p * p) * (p - x);
            } else {
                yc = m / ((1 - p) * (1 - p)) * (1 - 2 * p + 2 * p * x - x * x);
                dyc = 2 * m / ((1 - p) * (1 - p)) * (p - x);
            }
        }
        double th = std::atan(dyc);
        auto pt = [&](double sgn) {
            return Vec2{Real((x - yt * std::sin(th) * sgn - 0.25) * chord), Real((yc + sgn * yt * std::cos(th)) * chord)};
        };
        upper.push_back(pt(1));
        lower.push_back(pt(-1));
    }
    std::vector<Vec2> poly;
    for (int i = samples; i >= 0; --i) poly.push_back(upper[static_cast<std::size_t>(i)]);  // TE -> LE along the top
    for (int i = 1; i < samples; ++i) poly.push_back(lower[static_cast<std::size_t>(i)]);   // LE -> TE along the bottom
    return poly;
}

std::shared_ptr<Heightfield> make_terrain(const Vec3& lo, const Vec3& hi, int resolution, Real base, Real amplitude, unsigned seed,
                                          Real cone_height, Real cone_radius, Real crater_radius) {
    resolution = std::clamp(resolution, 2, 2048);
    auto hf = std::make_shared<Heightfield>();
    Real h = std::max(hi[0] - lo[0], hi[2] - lo[2]) / static_cast<Real>(resolution - 1);
    if (!(h > 0)) h = (hi[0] - lo[0]) / static_cast<Real>(resolution - 1);
    int nx = std::max(2, static_cast<int>(std::ceil((hi[0] - lo[0]) / h)) + 1);
    int nz = std::max(2, static_cast<int>(std::ceil((hi[2] - lo[2]) / h)) + 1);
    hf->height.resize({nx, nz}, h, Vec2{lo[0], lo[2]});
    Rng rng(seed);
    const int L = 64;  // lattice of random values, tiled
    std::vector<Real> lattice(L * L);
    for (Real& v : lattice) v = static_cast<Real>(rng.uniform());
    auto value_noise = [&](Real x, Real z) {
        Real fx = std::floor(x), fz = std::floor(z);
        int ix = static_cast<int>(fx), iz = static_cast<int>(fz);
        Real tx = x - fx, tz = z - fz;
        tx = tx * tx * (3 - 2 * tx);
        tz = tz * tz * (3 - 2 * tz);
        auto at = [&](int a, int b) { return lattice[static_cast<std::size_t>(((a % L + L) % L) + ((b % L + L) % L) * L)]; };
        return (at(ix, iz) * (1 - tx) + at(ix + 1, iz) * tx) * (1 - tz) + (at(ix, iz + 1) * (1 - tx) + at(ix + 1, iz + 1) * tx) * tz;
    };
    Vec3 c = (lo + hi) * Real(0.5);
    Real size = std::max(hi[0] - lo[0], Real(1e-6));
    for (int k = 0; k < nz; ++k)
        for (int i = 0; i < nx; ++i) {
            Real x = lo[0] + static_cast<Real>(i) * h, z = lo[2] + static_cast<Real>(k) * h;
            Real n = 0, amp = 1, freq = 4 / size, norm = 0;
            for (int o = 0; o < 5; ++o) {
                n += amp * value_noise(x * freq, z * freq);
                norm += amp;
                amp *= 0.5f;
                freq *= 2;
            }
            Real y = base + amplitude * (n / norm - 0.5f);
            if (cone_height > 0 && cone_radius > 0) {
                Real r = std::sqrt((x - c[0]) * (x - c[0]) + (z - c[2]) * (z - c[2]));
                y += cone_height * std::max(Real(0), 1 - r / cone_radius);
                if (r < crater_radius) y -= cone_height * Real(0.35) * (1 - r / crater_radius);
            }
            hf->height.at({i, k}) = y;
        }
    return hf;
}

}  // namespace fx
