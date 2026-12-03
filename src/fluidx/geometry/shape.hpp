// Solid shapes described by signed distance functions (negative inside).
// Shapes are always stored in 3D; 2D solvers evaluate them on the z = 0 plane,
// so a sphere becomes a circle, a box a rectangle and a mesh its cross-section.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "fluidx/core/grid.hpp"
#include "fluidx/core/vec.hpp"
#include "fluidx/geometry/mesh.hpp"

namespace fx {

struct Quat {
    Real w = 1, x = 0, y = 0, z = 0;
    static Quat from_axis_angle(const Vec3& axis, Real angle);
    Vec3 rotate(const Vec3& v) const;
    Vec3 inverse_rotate(const Vec3& v) const;
    Quat operator*(const Quat& o) const;
    void normalize();
};

enum class ShapeKind { Box, Sphere, Mesh, Heightfield, Polygon };

struct Heightfield {
    Field<2> height;  // samples over (x, z); in 2D only z = 0 is used
};

struct Shape {
    ShapeKind kind = ShapeKind::Box;
    Vec3 position{};  // centre (world)
    Quat rotation{};
    Vec3 half_extents{0.5f, 0.5f, 0.5f};  // Box; Polygon uses z as half-depth of the extrusion
    Real radius = 0.5f;                   // Sphere
    std::shared_ptr<const TriMesh> mesh;  // Mesh (local coordinates)
    std::shared_ptr<const MeshSDF> mesh_sdf;
    std::shared_ptr<const Heightfield> heightfield;  // world coordinates, ignores position/rotation
    std::vector<Vec2> polygon;                       // Polygon, local xy, counter-clockwise

    Real sdf(const Vec3& p) const;
    Vec3 normal(const Vec3& p) const;  // gradient of the SDF (unit)
    // Conservative world-space bounds.
    void bounds(Vec3& lo, Vec3& hi) const;
    // Volume (3D) or area of the z = 0 cross-section (2D), estimated analytically where possible.
    double measure(int dim) const;

    // Exact 2D distance in the z = 0 plane (a 3D evaluation would mix in the z extent).
    Real sdf2(const Vec2& p) const;
    Vec2 normal2(const Vec2& p) const;

    template <int D>
    Real sdf(const Vec<D>& p) const {
        if constexpr (D == 3)
            return sdf(p);
        else
            return sdf2(p);
    }
    template <int D>
    Vec<D> normal(const Vec<D>& p) const {
        if constexpr (D == 3)
            return normal(p);
        else
            return normal2(p);
    }
};

Shape make_box(const Vec3& center, const Vec3& half, const Quat& rot = {});
Shape make_sphere(const Vec3& center, Real radius);
Shape make_polygon(const Vec3& center, std::vector<Vec2> pts, Real half_depth = 1, const Quat& rot = {});
// NACA 4-digit airfoil (e.g. "2412") with given chord, as a closed counter-clockwise polygon.
std::vector<Vec2> naca4(const std::string& digits, Real chord, int samples = 80);
// Procedural terrain: fractal value noise (deterministic for a seed) plus an optional cone (volcano).
std::shared_ptr<Heightfield> make_terrain(const Vec3& lo, const Vec3& hi, int resolution, Real base, Real amplitude, unsigned seed,
                                          Real cone_height = 0, Real cone_radius = 0, Real crater_radius = 0);

}  // namespace fx
