#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <filesystem>
#include <fstream>
#include <numbers>

#include "fluidx/geometry/mesh.hpp"
#include "fluidx/geometry/shape.hpp"

using namespace fx;

TEST_CASE("Box and sphere SDFs") {
    Shape b = make_box(Vec3{1, 1, 0}, Vec3{0.5f, 0.25f, 0.5f});
    REQUIRE(b.sdf(Vec3{1, 1, 0}) == Catch::Approx(-0.25));
    REQUIRE(b.sdf(Vec3{2, 1, 0}) == Catch::Approx(0.5));
    REQUIRE(b.sdf2(Vec2{1, 1.75f}) == Catch::Approx(0.5));
    Shape s = make_sphere(Vec3{0, 0, 0}, 1);
    REQUIRE(s.sdf(Vec3{2, 0, 0}) == Catch::Approx(1));
    REQUIRE(s.measure(3) == Catch::Approx(4.0 / 3.0 * std::numbers::pi));
    Vec3 n = s.normal(Vec3{0, 3, 0});
    REQUIRE(n[1] == Catch::Approx(1).margin(1e-3));
}

TEST_CASE("Rotated box") {
    Shape b = make_box(Vec3{0, 0, 0}, Vec3{1, 0.1f, 1}, Quat::from_axis_angle({0, 0, 1}, std::numbers::pi_v<float> / 2));
    REQUIRE(b.sdf2(Vec2{0, 0.9f}) < 0);  // long axis now vertical
    REQUIRE(b.sdf2(Vec2{0.9f, 0}) > 0);
}

TEST_CASE("NACA airfoil polygon is closed, oriented and has the right thickness") {
    auto pts = naca4("0012", 1.0f, 100);
    Shape a = make_polygon(Vec3{}, pts, 0.5f);
    double area = a.measure(2);
    REQUIRE(area == Catch::Approx(0.0821).epsilon(0.02));  // 0.685 * t * c for NACA 00xx
    REQUIRE(a.sdf2(Vec2{0, 0}) < 0);
    REQUIRE(a.sdf2(Vec2{0, 0.2f}) > 0);
    REQUIRE_THROWS(naca4("12", 1));
}

TEST_CASE("OBJ parser validates input") {
    REQUIRE_THROWS(parse_obj("v 0 0 0\nf 1 2 3\n"));  // missing vertices
    REQUIRE_THROWS(parse_obj("v 0 0 nan\nv 1 0 0\nv 0 1 0\nf 1 2 3\n"));
    REQUIRE_THROWS(parse_obj(""));
    TriMesh m = parse_obj("v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nf 1 2 3 4\n");
    REQUIRE(m.triangles.size() == 2);
    REQUIRE_THROWS(parse_stl("garbage"));
}

TEST_CASE("glTF buffers may not point outside the model folder") {
    // cgltf percent-decodes buffer URIs, so an encoded "../" must be refused like a plain one.
    const auto dir = std::filesystem::temp_directory_path() / "fluidx_gltf_uri";
    std::filesystem::create_directories(dir);
    for (const char* uri : {"../secret.bin", "%2e%2e/secret.bin", "%2fetc%2fpasswd"}) {
        const auto path = dir / "model.gltf";
        {
            std::ofstream f(path);
            f << R"({"asset": {"version": "2.0"}, "buffers": [{"uri": ")" << uri << R"(", "byteLength": 36}]})";
        }
        INFO(uri);
        REQUIRE_THROWS_WITH(load_mesh(path.string()), Catch::Matchers::ContainsSubstring("outside the model folder"));
    }
    std::filesystem::remove_all(dir);
}

TEST_CASE("Mesh SDF of a closed cube matches the analytic box") {
    const char* cube =
        "v -1 -1 -1\nv 1 -1 -1\nv 1 1 -1\nv -1 1 -1\nv -1 -1 1\nv 1 -1 1\nv 1 1 1\nv -1 1 1\n"
        "f 1 3 2\nf 1 4 3\nf 5 6 7\nf 5 7 8\nf 1 2 6\nf 1 6 5\nf 2 3 7\nf 2 7 6\nf 3 4 8\nf 3 8 7\nf 4 1 5\nf 4 5 8\n";
    TriMesh m = parse_obj(cube);
    REQUIRE(m.signed_volume() == Catch::Approx(8));
    Shape s;
    s.kind = ShapeKind::Mesh;
    s.mesh = std::make_shared<TriMesh>(m);
    s.mesh_sdf = build_mesh_sdf(m, 32);
    Shape box = make_box(Vec3{}, Vec3(1));
    for (Vec3 p : {Vec3{0, 0, 0}, Vec3{0.5f, 0.2f, -0.3f}, Vec3{1.5f, 0, 0}, Vec3{0.9f, 0.9f, 0.9f}, Vec3{-1.3f, 0.4f, 0.1f}})
        REQUIRE(s.sdf(p) == Catch::Approx(box.sdf(p)).margin(0.08));
}

TEST_CASE("Terrain is deterministic for a seed") {
    auto a = make_terrain(Vec3{0, 0, 0}, Vec3{4, 0, 4}, 32, 0.5f, 0.3f, 9);
    auto b = make_terrain(Vec3{0, 0, 0}, Vec3{4, 0, 4}, 32, 0.5f, 0.3f, 9);
    REQUIRE(a->height.data == b->height.data);
}
