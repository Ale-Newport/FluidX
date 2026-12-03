#include "fluidx/scene/scene.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <mutex>
#include <numbers>
#include <sstream>

#include "fluidx/solvers/solvers.hpp"

namespace fx {
namespace {

using json = nlohmann::json;

[[noreturn]] void fail(const std::string& where, const std::string& msg) { throw std::runtime_error("scene: " + where + ": " + msg); }

double num(const json& j, const std::string& key, double fallback, const std::string& where, double lo = -1e12, double hi = 1e12) {
    if (!j.contains(key)) return fallback;
    const json& v = j.at(key);
    if (!v.is_number()) fail(where + "." + key, "expected a number");
    double x = v.get<double>();
    if (!std::isfinite(x) || x < lo || x > hi) {
        std::ostringstream os;
        os << "value " << x << " outside the allowed range [" << lo << ", " << hi << "]";
        fail(where + "." + key, os.str());
    }
    return x;
}

std::string str(const json& j, const std::string& key, const std::string& fallback, const std::string& where) {
    if (!j.contains(key)) return fallback;
    if (!j.at(key).is_string()) fail(where + "." + key, "expected a string");
    return j.at(key).get<std::string>();
}

Vec3 vec(const json& j, const std::string& key, const Vec3& fallback, const std::string& where) {
    if (!j.contains(key)) return fallback;
    const json& v = j.at(key);
    if (!v.is_array() || v.size() < 2 || v.size() > 3) fail(where + "." + key, "expected [x, y] or [x, y, z]");
    Vec3 r = fallback;
    r[2] = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
        // 1e30 keeps the value finite once it is converted to single precision.
        if (!v[i].is_number() || !(std::abs(v[i].get<double>()) <= 1e30)) fail(where + "." + key, "components must be finite numbers");
        r[static_cast<int>(i)] = v[i].get<Real>();
    }
    return r;
}

std::vector<std::string> strings(const json& j, const std::string& key, const std::string& where) {
    std::vector<std::string> out;
    if (!j.contains(key)) return out;
    if (!j.at(key).is_array()) fail(where + "." + key, "expected a list of strings");
    for (const auto& s : j.at(key)) {
        if (!s.is_string()) fail(where + "." + key, "expected a list of strings");
        out.push_back(s.get<std::string>());
    }
    return out;
}

Quat rotation(const json& j, const std::string& where) {
    // Euler angles in degrees, applied x then y then z (2D scenes use only z).
    Vec3 e = vec(j, "rotation", Vec3{}, where);
    const Real k = static_cast<Real>(std::numbers::pi / 180);
    Quat q = Quat::from_axis_angle({0, 0, 1}, e[2] * k) * Quat::from_axis_angle({0, 1, 0}, e[1] * k) *
             Quat::from_axis_angle({1, 0, 0}, e[0] * k);
    q.normalize();
    return q;
}

Role parse_role(const std::string& r, const std::string& where) {
    static const std::map<std::string, Role> roles = {{"fluid", Role::Fluid},   {"obstacle", Role::Obstacle}, {"rigid", Role::Rigid},
                                                      {"soft", Role::Soft},     {"emitter", Role::Emitter},   {"sink", Role::Sink},
                                                      {"heater", Role::Heater}, {"fuel", Role::Fuel}};
    auto it = roles.find(r);
    if (it == roles.end()) fail(where + ".role", "unknown role '" + r + "' (fluid, obstacle, rigid, soft, emitter, sink, heater, fuel)");
    return it->second;
}

// Imported meshes and their distance fields, shared across parses: the editor re-parses the scene on every edit,
// and reloading a large mesh each time would make dragging an object stutter. Keyed by path, file size and time,
// scale and SDF resolution, so an edited file is reloaded.
// shortcut: entries are never evicted; add an LRU bound if sessions that import many large meshes run out of memory.
struct MeshEntry {
    std::shared_ptr<const TriMesh> mesh;
    std::shared_ptr<const MeshSDF> sdf;
};
struct MeshCache {
    std::mutex mu;
    std::map<std::string, MeshEntry> entries;
};
MeshCache& mesh_cache() {
    static MeshCache cache;
    return cache;
}

Shape parse_shape(const json& o, const std::string& where, const std::string& base_dir, int dim) {
    std::string kind = str(o, "shape", "box", where);
    Vec3 center = vec(o, "center", Vec3{}, where);
    if (kind == "box") {
        Vec3 size = vec(o, "size", Vec3(1), where);
        if (dim == 2 && size[2] == 0) size[2] = 1;
        for (int d = 0; d < 3; ++d)
            if (!(size[d] > 0)) fail(where + ".size", "box size must be positive");
        return make_box(center, size * Real(0.5), rotation(o, where));
    }
    if (kind == "sphere") {
        double r = num(o, "radius", 0.5, where, 1e-6, 1e6);
        return make_sphere(center, static_cast<Real>(r));
    }
    if (kind == "polygon") {
        if (!o.contains("points") || !o["points"].is_array()) fail(where + ".points", "polygon needs a list of [x, y] points");
        std::vector<Vec2> pts;
        for (const auto& p : o["points"]) {
            if (!p.is_array() || p.size() != 2 || !p[0].is_number() || !p[1].is_number())
                fail(where + ".points", "each point must be [x, y]");
            pts.push_back({p[0].get<Real>(), p[1].get<Real>()});
        }
        if (pts.size() < 3 || pts.size() > 100000) fail(where + ".points", "polygon needs 3 to 100000 points");
        return make_polygon(center, std::move(pts), static_cast<Real>(num(o, "depth", 1, where, 1e-6, 1e6) / 2), rotation(o, where));
    }
    if (kind == "naca") {
        std::string code = str(o, "code", "0012", where);
        double chord = num(o, "chord", 1, where, 1e-4, 1e4);
        double aoa = num(o, "angle_of_attack", 0, where, -90, 90);
        std::vector<Vec2> pts;
        try {
            pts = naca4(code, static_cast<Real>(chord), 100);
        } catch (const std::exception& e) {
            fail(where + ".code", e.what());
        }
        // Positive angle of attack pitches the nose up (clockwise rotation about z).
        Quat q = Quat::from_axis_angle({0, 0, 1}, static_cast<Real>(-aoa * std::numbers::pi / 180));
        return make_polygon(center, std::move(pts), static_cast<Real>(num(o, "depth", 1, where, 1e-6, 1e6) / 2), q);
    }
    if (kind == "mesh") {
        std::string path = str(o, "path", "", where);
        if (path.empty()) fail(where + ".path", "mesh needs a file path");
        std::filesystem::path p(path);
        if (p.is_relative()) p = std::filesystem::path(base_dir) / p;
        const std::string file = p.lexically_normal().string();
        const double size = num(o, "size", 1, where, 1e-6, 1e6);
        const int sdf_res = static_cast<int>(num(o, "sdf_resolution", 64, where, 8, 256));
        std::error_code ec;
        const auto bytes = std::filesystem::file_size(file, ec);
        const auto mtime = static_cast<long long>(std::filesystem::last_write_time(file, ec).time_since_epoch().count());
        const std::string key =
            file + "#" + std::to_string(bytes) + "#" + std::to_string(mtime) + "#" + std::to_string(size) + "#" + std::to_string(sdf_res);
        MeshEntry entry;
        {
            std::lock_guard lock(mesh_cache().mu);
            if (auto it = mesh_cache().entries.find(key); it != mesh_cache().entries.end()) entry = it->second;
        }
        if (!entry.mesh) {
            TriMesh m;
            try {
                m = load_mesh(file);
            } catch (const std::exception& e) {
                fail(where + ".path", e.what());
            }
            m.normalize(static_cast<Real>(size));
            entry.mesh = std::make_shared<TriMesh>(std::move(m));
            entry.sdf = build_mesh_sdf(*entry.mesh, sdf_res);
            std::lock_guard lock(mesh_cache().mu);
            mesh_cache().entries[key] = entry;
        }
        Shape s;
        s.kind = ShapeKind::Mesh;
        s.position = center;
        s.rotation = rotation(o, where);
        s.mesh = entry.mesh;
        s.mesh_sdf = entry.sdf;
        return s;
    }
    if (kind == "terrain") {
        Vec3 lo = vec(o, "min", Vec3{}, where), hi = vec(o, "max", Vec3(1), where);
        if (dim == 2) {
            lo[2] = 0;
            hi[2] = 0;
        }
        if (!(hi[0] > lo[0]) || (dim == 3 && !(hi[2] > lo[2]))) fail(where, "terrain max must exceed min in x (and z in 3D)");
        Shape s;
        s.kind = ShapeKind::Heightfield;
        s.heightfield = make_terrain(
            lo, hi, static_cast<int>(num(o, "resolution", 128, where, 2, 2048)), static_cast<Real>(num(o, "base", 0, where)),
            static_cast<Real>(num(o, "amplitude", 0.1, where, 0, 1e5)), static_cast<unsigned>(num(o, "seed", 1, where, 0, 4e9)),
            static_cast<Real>(num(o, "cone_height", 0, where, 0, 1e5)), static_cast<Real>(num(o, "cone_radius", 0, where, 0, 1e5)),
            static_cast<Real>(num(o, "crater_radius", 0, where, 0, 1e5)));
        return s;
    }
    fail(where + ".shape", "unknown shape '" + kind + "' (box, sphere, polygon, naca, mesh, terrain)");
}

}  // namespace

Scene parse_scene(const json& j, const std::string& base_dir) {
    if (!j.is_object()) fail("root", "expected a JSON object");
    if (j.value("format", std::string()) != "fluidx-scene") fail("format", "not a FluidX scene (missing \"format\": \"fluidx-scene\")");
    int version = static_cast<int>(num(j, "version", 0, "root", 0, 1e6));
    if (version < 1 || version > kSceneFormatVersion)
        fail("version", "unsupported scene version " + std::to_string(version) + " (this build reads up to " +
                            std::to_string(kSceneFormatVersion) + ")");

    Scene s;
    s.base_dir = base_dir;
    s.info.name = str(j, "name", "Untitled", "root");
    s.info.category = str(j, "category", "Liquids", "root");
    s.info.complexity = str(j, "complexity", "basic", "root");
    s.info.hardware = str(j, "hardware", "laptop", "root");
    s.info.description = str(j, "description", "", "root");
    s.info.instructions = str(j, "instructions", "", "root");
    s.info.expected = str(j, "expected", "", "root");
    s.info.assumptions = strings(j, "assumptions", "root");
    s.info.references = strings(j, "references", "root");
    s.frame_dt = num(j, "frame_dt", 1.0 / 60.0, "root", 1e-6, 10);
    s.duration = num(j, "duration", 10, "root", 0, 1e7);

    if (!j.contains("solver") || !j["solver"].is_object()) fail("solver", "missing solver section");
    const json& sv = j["solver"];
    s.solver = str(sv, "type", "sph", "solver");
    s.backend = str(sv, "backend", "cpu", "solver");
    SceneSetup& st = s.setup;
    st.dim = static_cast<int>(num(sv, "dim", 2, "solver", 2, 3));
    {  // Reject unknown methods and unsupported dimensions here, with the field name, not later in make_solver.
        const MethodInfo* m = nullptr;
        std::string valid;
        for (const MethodInfo& mi : methods()) {
            if (mi.id == s.solver) m = &mi;
            valid += (valid.empty() ? "" : ", ") + mi.id;
        }
        if (!m) fail("solver.type", "unknown method '" + s.solver + "' (available: " + valid + ")");
        if (std::find(m->dims.begin(), m->dims.end(), st.dim) == m->dims.end())
            fail("solver.dim", m->name + " does not support " + std::to_string(st.dim) + "D");
    }
    st.resolution = static_cast<Real>(num(sv, "resolution", 0.02, "solver", 1e-5, 1e4));
    st.seed = static_cast<std::uint64_t>(num(sv, "seed", 1, "solver", 0, 9e15));
    st.gravity = vec(sv, "gravity", Vec3{0, -9.81f, 0}, "solver");
    if (sv.contains("params")) {
        if (!sv["params"].is_object()) fail("solver.params", "expected an object of numbers");
        for (auto it = sv["params"].begin(); it != sv["params"].end(); ++it) {
            if (it.value().is_boolean())
                st.params[it.key()] = it.value().get<bool>() ? 1 : 0;
            else
                st.params[it.key()] = num(sv["params"], it.key(), 0, "solver.params");
        }
    }
    if (sv.contains("transfer")) {  // FLIP family: "pic" | "flip" | "apic"
        std::string t = str(sv, "transfer", "flip", "solver");
        if (t == "pic")
            st.params["transfer"] = 0;
        else if (t == "flip")
            st.params["transfer"] = 1;
        else if (t == "apic")
            st.params["transfer"] = 2;
        else
            fail("solver.transfer", "expected pic, flip or apic");
    }

    if (!j.contains("domain") || !j["domain"].is_object()) fail("domain", "missing domain section");
    st.domain_min = vec(j["domain"], "min", Vec3{}, "domain");
    st.domain_max = vec(j["domain"], "max", Vec3(1), "domain");
    if (st.dim == 2) {
        st.domain_min[2] = 0;
        st.domain_max[2] = 0;
    }
    for (int d = 0; d < st.dim; ++d) {
        if (!(st.domain_max[d] > st.domain_min[d])) fail("domain", "max must exceed min on every axis");
        if ((st.domain_max[d] - st.domain_min[d]) / st.resolution > 20000)
            fail("solver.resolution", "too fine for the domain size (over 20000 cells per axis)");
    }

    if (j.contains("objects")) {
        if (!j["objects"].is_array()) fail("objects", "expected a list");
        if (j["objects"].size() > 10000) fail("objects", "more than 10000 objects");
        std::size_t idx = 0;
        for (const auto& o : j["objects"]) {
            std::string where = "objects[" + std::to_string(idx++) + "]";
            if (!o.is_object()) fail(where, "expected an object");
            SceneObject so;
            so.name = str(o, "name", where, where);
            so.role = parse_role(str(o, "role", "fluid", where), where);
            so.material = str(o, "material", so.role == Role::Obstacle ? "concrete" : "water", where);
            try {
                (void)find_material(so.material);
            } catch (const std::exception& e) {
                fail(where + ".material", e.what());
            }
            so.shape = parse_shape(o, where, base_dir, st.dim);
            if (o.contains("shape") && o["shape"] == "mesh") so.mesh_path = str(o, "path", "", where);
            so.velocity = vec(o, "velocity", Vec3{}, where);
            so.angular_velocity = vec(o, "angular_velocity", Vec3{}, where);
            so.temperature = static_cast<Real>(num(o, "temperature", find_material(so.material).temperature, where, 0, 1e5));
            so.rate = static_cast<Real>(num(o, "rate", 1, where, 0, 1e6));
            so.density = static_cast<Real>(num(o, "density", 0, where, 0, 1e6));
            so.kinematic = o.value("kinematic", false);
            st.objects.push_back(std::move(so));
        }
    }
    return s;
}

json read_scene_json(const std::string& path) {
    std::error_code ec;
    auto size = std::filesystem::file_size(path, ec);
    if (ec) throw std::runtime_error("scene: cannot open " + std::filesystem::path(path).filename().string());
    if (size > (64u << 20)) throw std::runtime_error("scene: file larger than 64 MiB");
    std::ifstream in(path, std::ios::binary);
    std::string text(static_cast<std::size_t>(size), '\0');
    if (!in.read(text.data(), static_cast<std::streamsize>(size)))
        throw std::runtime_error("scene: cannot read " + std::filesystem::path(path).filename().string());
    return parse_json_limited(text, "scene");
}

json parse_json_limited(const std::string& text, const std::string& what) {
    constexpr int kMaxDepth = 64;
    try {
        return json::parse(text, [](int depth, json::parse_event_t, json&) {
            if (depth > kMaxDepth) throw std::runtime_error("nested more than 64 levels deep");
            return true;
        });
    } catch (const json::parse_error& e) {
        throw std::runtime_error(what + ": invalid JSON: " + e.what());
    } catch (const std::runtime_error& e) {
        throw std::runtime_error(what + ": invalid JSON: " + e.what());
    }
}

Scene load_scene(const std::string& path) { return parse_scene(read_scene_json(path), std::filesystem::path(path).parent_path().string()); }

void write_scene_json(const json& j, const std::string& path) {
    std::filesystem::path target(path), tmp = target;
    tmp += ".tmp";
    {
        std::ofstream out(tmp);
        if (!out) throw std::runtime_error("cannot write " + target.filename().string());
        out << j.dump(2) << '\n';
        out.close();  // the final flush can fail (disk full): check after it, before replacing the good file
        if (out.fail()) {
            std::error_code ec;
            std::filesystem::remove(tmp, ec);
            throw std::runtime_error("write failed for " + target.filename().string());
        }
    }
    std::filesystem::rename(tmp, target);
}

}  // namespace fx
