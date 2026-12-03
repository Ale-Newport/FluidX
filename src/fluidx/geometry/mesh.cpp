#include "fluidx/geometry/mesh.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

#define CGLTF_IMPLEMENTATION
#include <cgltf.h>

namespace fx {

Vec3 TriMesh::bounds_min() const {
    Vec3 m(std::numeric_limits<Real>::max());
    for (const Vec3& v : vertices) m = cmin(m, v);
    return vertices.empty() ? Vec3(0) : m;
}

Vec3 TriMesh::bounds_max() const {
    Vec3 m(std::numeric_limits<Real>::lowest());
    for (const Vec3& v : vertices) m = cmax(m, v);
    return vertices.empty() ? Vec3(0) : m;
}

void TriMesh::normalize(Real extent) {
    if (vertices.empty()) return;
    Vec3 lo = bounds_min(), hi = bounds_max();
    Vec3 c = (lo + hi) * Real(0.5);
    Real size = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
    Real s = size > 0 ? extent / size : 1;
    for (Vec3& v : vertices) v = (v - c) * s;
}

double TriMesh::signed_volume() const {
    double vol = 0;
    for (const auto& t : triangles) {
        const Vec3 &a = vertices[t[0]], &b = vertices[t[1]], &c = vertices[t[2]];
        vol += dot(a, cross(b, c));
    }
    return vol / 6.0;
}

namespace {

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("mesh import: " + msg); }

void validate(const TriMesh& m, const MeshLimits& limits) {
    if (m.triangles.empty()) fail("file contains no triangles");
    if (m.vertices.size() > limits.max_vertices) fail("too many vertices");
    if (m.triangles.size() > limits.max_triangles) fail("too many triangles");
    for (const Vec3& v : m.vertices)
        for (int d = 0; d < 3; ++d)
            if (!std::isfinite(v[d]) || std::abs(v[d]) > 1e7f) fail("vertex coordinate is not finite or absurdly large");
    for (const auto& t : m.triangles)
        for (auto i : t)
            if (i >= m.vertices.size()) fail("triangle references a missing vertex");
}

std::string read_file(const std::string& path, const MeshLimits& limits) {
    std::error_code ec;
    auto size = std::filesystem::file_size(path, ec);
    if (ec) fail("cannot open '" + std::filesystem::path(path).filename().string() + "'");
    if (size > limits.max_file_bytes) fail("file is larger than the " + std::to_string(limits.max_file_bytes >> 20) + " MiB import limit");
    std::ifstream in(path, std::ios::binary);
    if (!in) fail("cannot open '" + std::filesystem::path(path).filename().string() + "'");
    std::string s(size, '\0');
    in.read(s.data(), static_cast<std::streamsize>(size));
    return s;
}

TriMesh parse_gltf(const std::string& path, const MeshLimits& limits) {
    std::string bytes = read_file(path, limits);
    cgltf_options opt{};
    cgltf_data* data = nullptr;
    if (cgltf_parse(&opt, bytes.data(), bytes.size(), &data) != cgltf_result_success) fail("invalid glTF/GLB file");
    struct Guard {
        cgltf_data* d;
        ~Guard() { cgltf_free(d); }
    } guard{data};
    // Only embedded (data:) or sibling-file buffers; refuse paths that escape the model's folder.
    std::uint64_t buffer_bytes = 0;  // declared sizes drive the allocations: hold them to the file size limit
    for (cgltf_size i = 0; i < data->buffers_count; ++i) {
        buffer_bytes += data->buffers[i].size;
        if (buffer_bytes > limits.max_file_bytes) fail("glTF buffers are larger than the import limit");
        const char* uri = data->buffers[i].uri;
        if (!uri || std::strncmp(uri, "data:", 5) == 0) continue;
        std::string u(uri);
        // cgltf percent-decodes the URI after this check, so "%2e%2e/" would pass it: refuse escapes outright.
        if (u.empty() || u.find("..") != std::string::npos || u.find(':') != std::string::npos || u.find('%') != std::string::npos ||
            u.front() == '/' || u.front() == '\\')
            fail("glTF buffer URI points outside the model folder");
    }
    if (cgltf_load_buffers(&opt, data, path.c_str()) != cgltf_result_success) fail("glTF buffers could not be loaded");
    if (cgltf_validate(data) != cgltf_result_success) fail("glTF validation failed");

    TriMesh m;
    for (cgltf_size n = 0; n < data->nodes_count; ++n) {
        const cgltf_node& node = data->nodes[n];
        if (!node.mesh) continue;
        float world[16];
        cgltf_node_transform_world(&node, world);
        for (cgltf_size p = 0; p < node.mesh->primitives_count; ++p) {
            const cgltf_primitive& prim = node.mesh->primitives[p];
            if (prim.type != cgltf_primitive_type_triangles) continue;
            const cgltf_accessor* pos = nullptr;
            for (cgltf_size a = 0; a < prim.attributes_count; ++a)
                if (prim.attributes[a].type == cgltf_attribute_type_position) pos = prim.attributes[a].data;
            if (!pos) continue;
            if (m.vertices.size() + pos->count > limits.max_vertices) fail("too many vertices");
            const auto base = static_cast<std::uint32_t>(m.vertices.size());
            for (cgltf_size v = 0; v < pos->count; ++v) {
                float x[3] = {0, 0, 0};
                cgltf_accessor_read_float(pos, v, x, 3);
                m.vertices.push_back({world[0] * x[0] + world[4] * x[1] + world[8] * x[2] + world[12],
                                      world[1] * x[0] + world[5] * x[1] + world[9] * x[2] + world[13],
                                      world[2] * x[0] + world[6] * x[1] + world[10] * x[2] + world[14]});
            }
            cgltf_size count = prim.indices ? prim.indices->count : pos->count;
            if (m.triangles.size() + count / 3 > limits.max_triangles) fail("too many triangles");
            for (cgltf_size i = 0; i + 2 < count; i += 3) {
                std::array<std::uint32_t, 3> t{};
                for (int k = 0; k < 3; ++k) {
                    cgltf_size idx = prim.indices ? cgltf_accessor_read_index(prim.indices, i + static_cast<cgltf_size>(k))
                                                  : i + static_cast<cgltf_size>(k);
                    if (idx >= pos->count) fail("glTF index out of range");
                    t[static_cast<std::size_t>(k)] = base + static_cast<std::uint32_t>(idx);
                }
                m.triangles.push_back(t);
            }
        }
    }
    validate(m, limits);
    return m;
}

}  // namespace

TriMesh parse_obj(const std::string& text, const MeshLimits& limits) {
    TriMesh m;
    std::istringstream in(text);
    std::string line;
    std::size_t line_no = 0;
    std::vector<long> face;
    while (std::getline(in, line)) {
        ++line_no;
        if (line.size() < 2) continue;
        if (line[0] == 'v' && line[1] == ' ') {
            std::istringstream ls(line.substr(2));
            Vec3 v;
            if (!(ls >> v[0] >> v[1] >> v[2])) fail("bad vertex on line " + std::to_string(line_no));
            if (m.vertices.size() >= limits.max_vertices) fail("too many vertices");
            m.vertices.push_back(v);
        } else if (line[0] == 'f' && line[1] == ' ') {
            std::istringstream ls(line.substr(2));
            std::string tok;
            face.clear();
            while (ls >> tok) {
                long idx = 0;
                try {
                    idx = std::stol(tok.substr(0, tok.find('/')));
                } catch (...) {
                    fail("bad face index on line " + std::to_string(line_no));
                }
                long n = static_cast<long>(m.vertices.size());
                if (idx < 0)
                    idx = n + idx;
                else
                    idx -= 1;  // OBJ is 1-based; negatives are relative
                if (idx < 0 || idx >= n) fail("face index out of range on line " + std::to_string(line_no));
                face.push_back(idx);
            }
            if (face.size() < 3) fail("face with fewer than 3 vertices on line " + std::to_string(line_no));
            for (std::size_t k = 1; k + 1 < face.size(); ++k) {
                if (m.triangles.size() >= limits.max_triangles) fail("too many triangles");
                m.triangles.push_back(
                    {static_cast<std::uint32_t>(face[0]), static_cast<std::uint32_t>(face[k]), static_cast<std::uint32_t>(face[k + 1])});
            }
        }
    }
    validate(m, limits);
    return m;
}

TriMesh parse_stl(const std::string& bytes, const MeshLimits& limits) {
    TriMesh m;
    if (bytes.size() >= 84) {
        std::uint32_t n = 0;
        std::memcpy(&n, bytes.data() + 80, 4);
        if (84 + std::uint64_t(n) * 50 == bytes.size()) {  // binary STL
            if (n > limits.max_triangles || std::size_t(n) * 3 > limits.max_vertices) fail("too many triangles");
            m.vertices.reserve(std::size_t(n) * 3);
            for (std::uint32_t t = 0; t < n; ++t) {
                const char* rec = bytes.data() + 84 + std::size_t(t) * 50 + 12;  // skip normal
                for (int k = 0; k < 3; ++k) {
                    float xyz[3];
                    std::memcpy(xyz, rec + k * 12, 12);
                    m.vertices.push_back({xyz[0], xyz[1], xyz[2]});
                }
                m.triangles.push_back({3 * t, 3 * t + 1, 3 * t + 2});
            }
            validate(m, limits);
            return m;
        }
    }
    std::istringstream in(bytes);
    std::string word;
    if (!(in >> word) || word != "solid") fail("not a valid STL file (neither binary nor ASCII)");
    while (in >> word) {
        if (word != "vertex") continue;
        Vec3 v;
        if (!(in >> v[0] >> v[1] >> v[2])) fail("bad STL vertex");
        if (m.vertices.size() >= limits.max_vertices) fail("too many vertices");
        m.vertices.push_back(v);
        if (m.vertices.size() % 3 == 0) {
            auto b = static_cast<std::uint32_t>(m.vertices.size() - 3);
            m.triangles.push_back({b, b + 1, b + 2});
        }
    }
    validate(m, limits);
    return m;
}

TriMesh load_mesh(const std::string& path, const MeshLimits& limits) {
    std::string ext = std::filesystem::path(path).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (ext == ".obj") return parse_obj(read_file(path, limits), limits);
    if (ext == ".stl") return parse_stl(read_file(path, limits), limits);
    if (ext == ".gltf" || ext == ".glb") return parse_gltf(path, limits);
    fail("unsupported format '" + ext + "' (use .obj, .stl, .gltf or .glb)");
}

Vec3 closest_point_on_triangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    Vec3 ab = b - a, ac = c - a, ap = p - a;
    Real d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    Vec3 bp = p - b;
    Real d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    Real vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + ab * (d1 / (d1 - d3));
    Vec3 cp = p - c;
    Real d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    Real vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + ac * (d2 / (d2 - d6));
    Real va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    Real denom = 1 / (va + vb + vc);
    return a + ab * (vb * denom) + ac * (vc * denom);
}

std::shared_ptr<const MeshSDF> build_mesh_sdf(const TriMesh& mesh, int resolution) {
    if (mesh.triangles.empty()) throw std::invalid_argument("cannot build an SDF from an empty mesh");
    resolution = std::clamp(resolution, 8, 256);
    Vec3 lo = mesh.bounds_min(), hi = mesh.bounds_max();
    Real size = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2], Real(1e-6)});
    Real h = size / static_cast<Real>(resolution);
    const int pad = 3;
    lo -= Vec3(h * pad);
    hi += Vec3(h * pad);
    IVec<3> n{};
    for (int d = 0; d < 3; ++d) n[d] = static_cast<int>(std::ceil((hi[d] - lo[d]) / h)) + 1;
    auto sdf = std::make_shared<MeshSDF>();
    Field<3>& phi = sdf->phi;
    phi.resize(n, h, lo, std::numeric_limits<Real>::max());
    std::vector<int> closest(phi.size(), -1);

    auto tri = [&](int t) -> std::array<Vec3, 3> {
        const auto& f = mesh.triangles[static_cast<std::size_t>(t)];
        return {mesh.vertices[f[0]], mesh.vertices[f[1]], mesh.vertices[f[2]]};
    };
    auto dist = [&](const IVec<3>& c, int t) {
        auto v = tri(t);
        return length(phi.position(c) - closest_point_on_triangle(phi.position(c), v[0], v[1], v[2]));
    };

    // 1) Exact distances in a narrow band around each triangle.
    for (int t = 0; t < static_cast<int>(mesh.triangles.size()); ++t) {
        auto v = tri(t);
        Vec3 tlo = cmin(cmin(v[0], v[1]), v[2]), thi = cmax(cmax(v[0], v[1]), v[2]);
        IVec<3> a{}, b{};
        for (int d = 0; d < 3; ++d) {
            a[d] = std::clamp(static_cast<int>(std::floor((tlo[d] - lo[d]) / h)) - 1, 0, n[d] - 1);
            b[d] = std::clamp(static_cast<int>(std::ceil((thi[d] - lo[d]) / h)) + 1, 0, n[d] - 1);
        }
        for (int k = a[2]; k <= b[2]; ++k)
            for (int j = a[1]; j <= b[1]; ++j)
                for (int i = a[0]; i <= b[0]; ++i) {
                    IVec<3> c{i, j, k};
                    Real dd = dist(c, t);
                    std::size_t id = phi.index(c);
                    if (dd < phi[id]) {
                        phi[id] = dd;
                        closest[id] = t;
                    }
                }
    }
    // 2) Propagate closest-triangle candidates with sweeps in all 8 diagonal orders.
    for (int pass = 0; pass < 2; ++pass)
        for (int s = 0; s < 8; ++s) {
            int di = (s & 1) ? -1 : 1, dj = (s & 2) ? -1 : 1, dk = (s & 4) ? -1 : 1;
            for (int k = dk > 0 ? 1 : n[2] - 2; k >= 0 && k < n[2]; k += dk)
                for (int j = dj > 0 ? 1 : n[1] - 2; j >= 0 && j < n[1]; j += dj)
                    for (int i = di > 0 ? 1 : n[0] - 2; i >= 0 && i < n[0]; i += di) {
                        IVec<3> c{i, j, k};
                        std::size_t id = phi.index(c);
                        const IVec<3> nb[3] = {{i - di, j, k}, {i, j - dj, k}, {i, j, k - dk}};
                        for (const auto& o : nb) {
                            if (!phi.inside(o)) continue;
                            int t = closest[phi.index(o)];
                            if (t < 0) continue;
                            Real dd = dist(c, t);
                            if (dd < phi[id]) {
                                phi[id] = dd;
                                closest[id] = t;
                            }
                        }
                    }
        }
    // 3) Sign from ray parity along +x for every (y, z) row.
    std::vector<std::vector<Real>> hits(static_cast<std::size_t>(n[1] * n[2]));
    for (int t = 0; t < static_cast<int>(mesh.triangles.size()); ++t) {
        auto v = tri(t);
        Real ylo = std::min({v[0][1], v[1][1], v[2][1]}), yhi = std::max({v[0][1], v[1][1], v[2][1]});
        Real zlo = std::min({v[0][2], v[1][2], v[2][2]}), zhi = std::max({v[0][2], v[1][2], v[2][2]});
        int j0 = std::max(0, static_cast<int>(std::ceil((ylo - lo[1]) / h))),
            j1 = std::min(n[1] - 1, static_cast<int>(std::floor((yhi - lo[1]) / h)));
        int k0 = std::max(0, static_cast<int>(std::ceil((zlo - lo[2]) / h))),
            k1 = std::min(n[2] - 1, static_cast<int>(std::floor((zhi - lo[2]) / h)));
        for (int k = k0; k <= k1; ++k)
            for (int j = j0; j <= j1; ++j) {
                // Barycentric test in the yz plane; a tiny offset avoids double-counting shared edges.
                double py = lo[1] + j * h + 1e-7 * h, pz = lo[2] + k * h + 2e-7 * h;
                double ay = v[0][1] - py, az = v[0][2] - pz, by = v[1][1] - py, bz = v[1][2] - pz, cy = v[2][1] - py, cz = v[2][2] - pz;
                double w0 = by * cz - bz * cy, w1 = cy * az - cz * ay, w2 = ay * bz - az * by;
                if ((w0 < 0 || w1 < 0 || w2 < 0) && (w0 > 0 || w1 > 0 || w2 > 0)) continue;
                double s = w0 + w1 + w2;
                if (s == 0) continue;
                hits[static_cast<std::size_t>(j + k * n[1])].push_back(static_cast<Real>((w0 * v[0][0] + w1 * v[1][0] + w2 * v[2][0]) / s));
            }
    }
    for (int k = 0; k < n[2]; ++k)
        for (int j = 0; j < n[1]; ++j) {
            auto& xs = hits[static_cast<std::size_t>(j + k * n[1])];
            std::sort(xs.begin(), xs.end());
            std::size_t crossed = 0;
            for (int i = 0; i < n[0]; ++i) {
                Real x = lo[0] + static_cast<Real>(i) * h;
                while (crossed < xs.size() && xs[crossed] < x) ++crossed;
                if (crossed % 2 == 1) phi.at({i, j, k}) = -phi.at({i, j, k});
            }
        }
    return sdf;
}

}  // namespace fx
