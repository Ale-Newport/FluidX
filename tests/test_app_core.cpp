// Desktop-lab core without a window: the simulation thread and its snapshots.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <thread>

#include "app/core/sim_runner.hpp"
#include "fluidx/scene/scene.hpp"
#include "fluidx/solvers/solvers.hpp"

using namespace fx;
using namespace fx::app;
using Catch::Approx;

namespace {
Scene scene_file(const std::string& name) { return load_scene(std::string(FLUIDX_SOURCE_DIR) + "/scenes/" + name); }
}  // namespace

TEST_CASE("SimRunner steps a scene on its thread and publishes snapshots", "[threads]") {
    SimRunner r;
    Scene s = scene_file("dam_break_2d.json");
    r.load(s);
    REQUIRE(r.wait_idle());
    REQUIRE(r.error().empty());
    auto f0 = r.latest();
    REQUIRE(f0);
    CHECK(f0->index == 0);
    REQUIRE(f0->particles.size() == 1);
    std::size_t n = f0->particles[0].count();
    CHECK(n > 100);

    r.step(3);
    REQUIRE(r.wait_idle());
    auto f3 = r.latest();
    CHECK(f3->index == 3);
    CHECK(f3->diagnostics.time == Approx(3 * s.frame_dt).epsilon(1e-6));
    CHECK(f3->particles[0].count() == n);
    CHECK(f0->diagnostics.time == 0);  // old snapshots stay valid and unchanged
    CHECK(r.history().rows().size() == 3);

    r.reset();
    REQUIRE(r.wait_idle());
    CHECK(r.latest()->index == 0);
    CHECK(r.history().rows().empty());
}

TEST_CASE("SimRunner play and pause, parameters and probes", "[threads]") {
    SimRunner r;
    Scene s = scene_file("smoke_plume_2d.json");
    r.load(s);
    r.set_probes({{"centre", Vec3{0.5f, 0.5f, 0}}});
    r.play();
    while (r.latest() == nullptr || r.latest()->index < 2) std::this_thread::yield();
    r.pause();
    REQUIRE(r.wait_idle());
    std::uint64_t at = r.latest()->index;
    CHECK(at >= 2);
    CHECK(r.probe_history().rows().size() >= 1);
    CHECK(r.probe_history().columns().size() > 3);

    r.set_param("no_such_key", 1);
    REQUIRE(r.wait_idle());
    auto msgs = r.take_messages();
    REQUIRE(msgs.size() == 1);
    CHECK_THAT(msgs[0], Catch::Matchers::ContainsSubstring("unknown parameter"));
    CHECK(r.latest()->index == at);  // commands do not advance time
}

TEST_CASE("SimRunner reports a solver that cannot be built and recovers", "[threads]") {
    SimRunner r;
    Scene s = scene_file("dam_break_2d.json");
    r.load(s, "no-such-backend");
    REQUIRE(r.wait_idle());
    CHECK_THAT(r.error(), Catch::Matchers::ContainsSubstring("backend"));
    CHECK(r.latest() == nullptr);
    r.step();  // harmless without a solver
    REQUIRE(r.wait_idle());
    r.load(s);
    REQUIRE(r.wait_idle());
    CHECK(r.error().empty());
    CHECK(r.latest() != nullptr);
}

TEST_CASE("Streamlines follow a uniform channel flow", "[threads]") {
    SimRunner r;
    Scene s = scene_file("cylinder_vortex_street_2d.json");
    r.load(s);
    r.set_streamline_seeds({Vec3{0.1f, 0.05f, 0}});
    r.step(20);
    REQUIRE(r.wait_idle(600));  // generous: sanitizer builds run the solver many times slower
    auto f = r.latest();
    REQUIRE(f->streamlines.size() == 1);
    const auto& line = f->streamlines[0];
    REQUIRE(line.size() > 10);
    // Near the wall-side inflow the flow is along +x: the line runs downstream and stays near its height.
    CHECK(line.back()[0] > line.front()[0] + 0.3f);
    CHECK(std::abs(line.front()[1] - 0.05f) < 0.05f);
}

TEST_CASE("New streamline seeds are traced at once while paused", "[threads]") {
    SimRunner r;
    r.load(scene_file("cylinder_vortex_street_2d.json"));
    r.step(5);
    REQUIRE(r.wait_idle(600));
    const auto before = r.latest();
    REQUIRE(before->streamlines.empty());
    r.set_streamline_seeds({Vec3{0.1f, 0.05f, 0}, Vec3{0.1f, 0.35f, 0}});
    REQUIRE(r.wait_idle(600));
    auto f = r.latest();
    CHECK(f->index == before->index);  // same state, no extra step
    CHECK(f->streamlines.size() == 2);
    r.set_streamline_seeds({});
    REQUIRE(r.wait_idle(600));
    CHECK(r.latest()->streamlines.empty());
}

TEST_CASE("Particle sets carry a colour for every material index") {
    for (const char* name : {"dam_break_2d.json", "floating_crates_2d.json", "sand_pile_pbf_2d.json"}) {
        Scene s = scene_file(name);
        auto solver = make_solver(s.solver, s.setup);
        for (const ParticleView& p : solver->particles()) {
            if (!p.material) continue;
            INFO(name << " / " << p.name);
            REQUIRE_FALSE(p.palette.empty());
            for (std::size_t i = 0; i < p.count; ++i) REQUIRE(p.material[i] < p.palette.size());
        }
    }
}

#include <filesystem>
#include <fstream>

#include "app/core/image_io.hpp"

TEST_CASE("Screenshots and video frames encode") {
    const int w = 64, h = 32;
    std::vector<std::uint8_t> px(static_cast<std::size_t>(w) * h * 4);
    for (std::size_t i = 0; i < px.size(); ++i) px[i] = static_cast<std::uint8_t>(i * 7);
    auto jpg = encode_jpeg(px, w, h, 85);
    REQUIRE(jpg.size() > 100);
    CHECK(jpg[0] == 0xFF);
    CHECK(jpg[1] == 0xD8);  // JPEG start-of-image marker
    auto path = std::filesystem::temp_directory_path() / "fluidx_shot_test.png";
    write_png(path.string(), px, w, h);
    std::ifstream in(path, std::ios::binary);
    char sig[8] = {};
    in.read(sig, 8);
    CHECK(std::string(sig + 1, 3) == "PNG");
    std::filesystem::remove(path);
    CHECK_THROWS(encode_jpeg(px, w, h + 1));
}
