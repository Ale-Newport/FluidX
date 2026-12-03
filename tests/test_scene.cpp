#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <filesystem>
#include <fstream>

#include "fluidx/scene/scene.hpp"
#include "fluidx/solvers/solvers.hpp"

using namespace fx;
using Catch::Matchers::ContainsSubstring;
using json = nlohmann::json;

static json minimal() {
    return json::parse(R"({"format":"fluidx-scene","version":1,"solver":{"type":"sph","dim":2,"resolution":0.05},
        "domain":{"min":[0,0],"max":[1,1]},"objects":[{"role":"fluid","shape":"box","center":[0.25,0.25],"size":[0.4,0.4]}]})");
}

TEST_CASE("Scene parsing reports the offending field") {
    json j = minimal();
    j["objects"][0]["center"] = "nope";
    REQUIRE_THROWS_WITH(parse_scene(j), ContainsSubstring("objects[0].center"));
    j = minimal();
    j["objects"][0]["material"] = "unobtainium";
    REQUIRE_THROWS_WITH(parse_scene(j), ContainsSubstring("unknown material"));
    j = minimal();
    j["version"] = 99;
    REQUIRE_THROWS_WITH(parse_scene(j), ContainsSubstring("unsupported scene version"));
    j = minimal();
    j["solver"]["resolution"] = 1e-6;
    REQUIRE_THROWS(parse_scene(j));
    j = minimal();
    j["format"] = "other";
    REQUIRE_THROWS(parse_scene(j));
    j = minimal();
    j["solver"]["type"] = "warp_drive";
    REQUIRE_THROWS_WITH(parse_scene(j), ContainsSubstring("solver.type: unknown method 'warp_drive'"));
}

TEST_CASE("Building a solver rejects parameters it does not know") {
    json j = minimal();
    j["solver"]["params"] = {{"viscosity_temperature_coefficient", 0.002}};  // the real key ends in _coeff
    Scene s = parse_scene(j);
    REQUIRE_THROWS_WITH(make_solver(s.solver, s.setup, "cpu"),
                        ContainsSubstring("solver.params.viscosity_temperature_coefficient: unknown parameter") &&
                            ContainsSubstring("viscosity_temperature_coeff"));
    j["solver"]["params"] = {{"viscosity_temperature_coeff", 0.002}};
    s = parse_scene(j);
    REQUIRE(make_solver(s.solver, s.setup, "cpu") != nullptr);
}

TEST_CASE("Deeply nested JSON is refused before it can overflow the stack") {
    std::string deep(100000, '[');
    deep += std::string(100000, ']');
    REQUIRE_THROWS_WITH(parse_json_limited(R"({"format": "fluidx-scene", "x": )" + deep + "}", "scene"),
                        Catch::Matchers::ContainsSubstring("nested more than 64 levels"));
    REQUIRE(parse_json_limited(R"({"a": [[1, 2], {"b": 3}]})", "scene")["a"][1]["b"] == 3);
}

TEST_CASE("A checkpoint that does not match the scene is refused and changes nothing") {
    // The two-fluid checkpoint names material 1, which the one-fluid scene does not have.
    auto setup = [](bool two_fluids) {
        SceneSetup s;
        s.dim = 2;
        s.resolution = 0.02f;
        s.domain_min = {0, 0, 0};
        s.domain_max = {0.6f, 0.6f, 0};
        SceneObject w;
        w.name = "water";
        w.shape = make_box(Vec3{0.15f, 0.15f, 0}, Vec3{0.1f, 0.1f, 1});
        s.objects.push_back(w);
        if (two_fluids) {
            SceneObject o = w;
            o.name = "oil";
            o.material = "oil";
            o.shape = make_box(Vec3{0.45f, 0.15f, 0}, Vec3{0.1f, 0.1f, 1});
            s.objects.push_back(o);
        }
        return s;
    };
    for (const char* method : {"sph", "pbf"}) {
        INFO(method);
        auto two = make_solver(method, setup(true));
        StateIO w = StateIO::writer();
        two->serialize(w);
        auto one = make_solver(method, setup(false));
        const std::uint64_t before = one->state_hash();
        StateIO r = StateIO::reader(w.bytes());
        REQUIRE_THROWS_WITH(one->serialize(r), Catch::Matchers::ContainsSubstring("does not match the scene"));
        CHECK(one->state_hash() == before);
        one->advance(1.0 / 60);  // still a working simulation
    }
}

TEST_CASE("Imported meshes are cached, and reloaded when the file changes") {
    const auto dir = std::filesystem::temp_directory_path() / "fluidx_mesh_cache";
    std::filesystem::create_directories(dir);
    const auto obj = dir / "shape.obj";
    auto write = [&](bool quad) {
        std::ofstream f(obj);
        f << "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\n" << (quad ? "f 1 2 3 4\n" : "f 1 2 3\n");
    };
    nlohmann::json j = {{"format", "fluidx-scene"},
                        {"version", 1},
                        {"solver", {{"type", "sph"}, {"dim", 3}, {"resolution", 0.1}}},
                        {"domain", {{"min", {0, 0, 0}}, {"max", {1, 1, 1}}}},
                        {"objects", {{{"role", "obstacle"}, {"shape", "mesh"}, {"path", "shape.obj"}, {"size", 0.5}}}}};
    write(false);
    Scene a = parse_scene(j, dir.string()), b = parse_scene(j, dir.string());
    REQUIRE(a.setup.objects[0].shape.mesh->triangles.size() == 1);
    CHECK(a.setup.objects[0].shape.mesh == b.setup.objects[0].shape.mesh);  // same file: loaded once
    write(true);
    Scene c = parse_scene(j, dir.string());
    CHECK(c.setup.objects[0].shape.mesh->triangles.size() == 2);
    std::filesystem::remove_all(dir);
}

TEST_CASE("Every bundled scene parses and builds its solver") {
    const std::filesystem::path dir = std::filesystem::path(FLUIDX_SOURCE_DIR) / "scenes";
    int count = 0;
    for (const auto& e : std::filesystem::directory_iterator(dir)) {
        if (e.path().extension() != ".json") continue;
        INFO(e.path().filename().string());
        Scene s = load_scene(e.path().string());
        REQUIRE(!s.info.description.empty());
        REQUIRE(!s.info.expected.empty());
        auto solver = make_solver(s.solver, s.setup, "cpu");
        REQUIRE(solver != nullptr);
        ++count;
    }
    REQUIRE(count > 0);
}

TEST_CASE("Scene save is atomic and round-trips") {
    auto path = std::filesystem::temp_directory_path() / "fluidx_roundtrip.json";
    write_scene_json(minimal(), path.string());
    REQUIRE(read_scene_json(path.string()) == minimal());
    REQUIRE_FALSE(std::filesystem::exists(path.string() + ".tmp"));
    std::filesystem::remove(path);
}
