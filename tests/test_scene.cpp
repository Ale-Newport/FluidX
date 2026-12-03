#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <filesystem>

#include "fluidx/scene/scene.hpp"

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
}

TEST_CASE("Scene save is atomic and round-trips") {
    auto path = std::filesystem::temp_directory_path() / "fluidx_roundtrip.json";
    write_scene_json(minimal(), path.string());
    REQUIRE(read_scene_json(path.string()) == minimal());
    REQUIRE_FALSE(std::filesystem::exists(path.string() + ".tmp"));
    std::filesystem::remove(path);
}
