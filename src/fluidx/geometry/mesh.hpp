// Triangle meshes: validated import (OBJ, STL ASCII/binary, glTF/GLB) and a
// signed-distance grid used for collisions and voxelization.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "fluidx/core/grid.hpp"
#include "fluidx/core/vec.hpp"

namespace fx {

struct TriMesh {
    std::vector<Vec3> vertices;
    std::vector<std::array<std::uint32_t, 3>> triangles;

    Vec3 bounds_min() const;
    Vec3 bounds_max() const;
    // Uniformly rescales and recenters so the mesh fits in a box of size `extent` centred at the origin.
    void normalize(Real extent);
    double signed_volume() const;  // > 0 for outward-oriented closed meshes
};

// Limits that keep a malformed or hostile file from exhausting memory.
struct MeshLimits {
    std::size_t max_file_bytes = 256u << 20;  // 256 MiB
    std::size_t max_vertices = 5'000'000;
    std::size_t max_triangles = 10'000'000;
};

// Loads OBJ, STL or glTF/GLB by extension. Throws std::runtime_error with a readable
// message on unsupported, malformed or oversized input; never returns a partial mesh.
TriMesh load_mesh(const std::string& path, const MeshLimits& limits = {});
TriMesh parse_obj(const std::string& text, const MeshLimits& limits = {});
TriMesh parse_stl(const std::string& bytes, const MeshLimits& limits = {});

// Signed distance sampled on a grid around the mesh (negative inside). Inside/outside is
// decided by ray parity, so meshes should be closed; open meshes are treated as thin shells.
struct MeshSDF {
    Field<3> phi;
    Real sample(const Vec3& p) const { return phi.sample(p); }
};
std::shared_ptr<const MeshSDF> build_mesh_sdf(const TriMesh& mesh, int resolution);

// Closest point on triangle (Ericson, Real-Time Collision Detection 5.1.5).
Vec3 closest_point_on_triangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c);

}  // namespace fx
