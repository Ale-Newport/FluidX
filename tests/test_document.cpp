// Editor model: validated edits, undo/redo, save/load, prefabs and mesh import.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <filesystem>
#include <fstream>

#include "app/core/document.hpp"

using namespace fx;
using namespace fx::app;
using Catch::Approx;

TEST_CASE("Document edits are validated and undoable") {
    Document doc;
    REQUIRE(doc.doc()["objects"].size() == 1);
    CHECK_FALSE(doc.dirty());

    std::uint64_t r0 = doc.revision();
    CHECK(doc.add_object({{"name", "rock"}, {"role", "obstacle"}, {"shape", "sphere"}, {"center", {1.0, 0.2}}, {"radius", 0.1}}) == "");
    CHECK(doc.doc()["objects"].size() == 2);
    CHECK(doc.dirty());
    CHECK(doc.revision() != r0);
    CHECK(doc.undo_label() == "Add rock");

    // An invalid edit is rejected with the field name and leaves the document and history alone.
    std::string err = doc.edit("Break", [](json& d) { d["objects"][1]["radius"] = -1; });
    CHECK_THAT(err, Catch::Matchers::ContainsSubstring("objects[1].radius"));
    CHECK(doc.doc()["objects"][1]["radius"] == 0.1);
    CHECK(doc.undo_label() == "Add rock");

    // A drag is one undo step however many moves it has.
    for (int k = 0; k < 10; ++k) CHECK(doc.move_object(1, Vec3{0.01f, 0, 0}, "drag-1") == "");
    CHECK(doc.doc()["objects"][1]["center"][0].get<double>() == Approx(1.1));
    REQUIRE(doc.undo());
    CHECK(doc.doc()["objects"][1]["center"][0].get<double>() == Approx(1.0));
    REQUIRE(doc.undo());
    CHECK(doc.doc()["objects"].size() == 1);
    CHECK_FALSE(doc.dirty());  // back at the saved state
    CHECK_FALSE(doc.undo());
    REQUIRE(doc.redo());
    REQUIRE(doc.redo());
    CHECK(doc.doc()["objects"][1]["center"][0].get<double>() == Approx(1.1));
    CHECK_FALSE(doc.redo());

    CHECK(doc.duplicate_object(1, Vec3{0, 0.3f, 0}) == "");
    CHECK(doc.doc()["objects"][2]["name"] == "rock copy");
    CHECK(doc.doc()["objects"][2]["center"][1].get<double>() == Approx(0.5));
    CHECK(doc.remove_object(0) == "");
    CHECK(doc.doc()["objects"].size() == 2);
    CHECK(doc.remove_object(7) == "no such object");
    CHECK(doc.scene().setup.objects.size() == 2);
}

TEST_CASE("Document save, reopen, prefabs and mesh import") {
    namespace fs = std::filesystem;
    fs::path dir = fs::temp_directory_path() / "fluidx_doc_test";
    fs::remove_all(dir);
    fs::create_directories(dir);

    Document doc;
    CHECK_THROWS(doc.save());  // no path yet
    doc.save_as((dir / "tank.json").string());
    CHECK_FALSE(doc.dirty());
    Document again = Document::open((dir / "tank.json").string());
    CHECK(again.doc() == doc.doc());

    // Prefab: objects stored around their mean centre, re-inserted anywhere.
    json prefab = make_prefab(doc.doc(), {0}, "water block");
    CHECK(prefab["format"] == "fluidx-prefab");
    CHECK(prefab["objects"][0]["center"][0].get<double>() == Approx(0).margin(1e-6));
    CHECK(again.insert_prefab(prefab, Vec3{1.5f, 0.6f, 0}) == "");
    CHECK(again.doc()["objects"][1]["center"][0].get<double>() == Approx(1.5));
    CHECK(again.undo_label() == "Insert water block");
    {
        std::ofstream(dir / "block.fxprefab.json") << prefab.dump();
    }
    CHECK(read_prefab((dir / "block.fxprefab.json").string())["name"] == "water block");
    CHECK_THROWS(read_prefab((dir / "tank.json").string()));

    // Mesh import keeps the path relative to the scene and validates the file first.
    {
        std::ofstream(dir / "tri.obj") << "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 3 2\nf 1 2 4\nf 1 4 3\nf 2 3 4\n";
    }
    CHECK(again.import_mesh((dir / "tri.obj").string(), "obstacle", 0.3) == "");
    CHECK(again.doc()["objects"].back()["path"] == "tri.obj");
    CHECK(again.doc()["objects"].back()["center"][0].get<double>() == Approx(1.0));
    CHECK_FALSE(again.import_mesh((dir / "missing.obj").string(), "obstacle", 0.3).empty());
    fs::remove_all(dir);
}

TEST_CASE("Every bundled prefab inserts into a 2D scene") {
    const std::filesystem::path dir = std::filesystem::path(FLUIDX_SOURCE_DIR) / "prefabs";
    int count = 0;
    for (const auto& e : std::filesystem::directory_iterator(dir)) {
        if (e.path().extension() != ".json") continue;
        INFO(e.path().filename().string());
        Document d;
        const std::size_t before = d.doc()["objects"].size();
        json p = read_prefab(e.path().string());
        REQUIRE(d.insert_prefab(p, Vec3{0.5f, 0.1f, 0}).empty());
        CHECK(d.doc()["objects"].size() == before + p["objects"].size());
        ++count;
    }
    CHECK(count >= 4);
}
