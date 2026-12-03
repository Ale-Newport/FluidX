#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <filesystem>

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
