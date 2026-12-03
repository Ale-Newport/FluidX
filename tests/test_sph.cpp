// Validation of the SPH solver against analytical results.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <string>

#include "fluidx/core/parallel.hpp"
#include "fluidx/scene/scene.hpp"
#include "fluidx/solvers/solvers.hpp"

using namespace fx;

namespace {

SceneSetup tank(Real width, Real height, Real water, Real h) {
    SceneSetup s;
    s.dim = 2;
    s.resolution = h;
    s.domain_min = {0, 0, 0};
    s.domain_max = {width, height, 0};
    SceneObject w;
    w.name = "water";
    w.role = Role::Fluid;
    w.shape = make_box(Vec3{width / 2, water / 2, 0}, Vec3{width / 2, water / 2, 1});
    s.objects.push_back(w);
    return s;
}

struct Snapshot {
    std::vector<Real> x, y, p;
};
Snapshot snapshot(const Solver& s) {
    Snapshot out;
    auto pv = s.particles().front();
    const Channel* pressure = nullptr;
    for (const auto& c : pv.scalars)
        if (c.name == "pressure") pressure = &c;
    for (std::size_t i = 0; i < pv.count; ++i) {
        out.x.push_back(pv.positions[2 * i]);
        out.y.push_back(pv.positions[2 * i + 1]);
        out.p.push_back(pressure->data[i]);
    }
    return out;
}

}  // namespace

TEST_CASE("SPH hydrostatic pressure matches rho g depth", "[sph][validation]") {
    const Real H = 0.3f, h = 0.01f;
    auto solver = make_sph(tank(0.3f, 0.5f, H, h));
    for (int f = 0; f < 120; ++f) solver->advance(1.0 / 60);  // 2 s to settle
    Snapshot s = snapshot(*solver);
    Real surface = *std::max_element(s.y.begin(), s.y.end()) + h / 2;
    // Compare mean pressure in horizontal bands away from the side walls.
    for (Real depth : {0.08f, 0.15f, 0.22f}) {
        double sum = 0;
        int n = 0;
        for (std::size_t i = 0; i < s.y.size(); ++i)
            if (std::abs(surface - s.y[i] - depth) < h && s.x[i] > 0.05f && s.x[i] < 0.25f) {
                sum += s.p[i];
                ++n;
            }
        REQUIRE(n > 5);
        double expected = 1000.0 * 9.81 * depth;
        INFO("depth " << depth << " expected " << expected << " got " << sum / n);
        REQUIRE(sum / n == Catch::Approx(expected).epsilon(0.10));
    }
    auto d = solver->diagnostics();
    REQUIRE(d.value("mean density error [%]") < 1.5);
    REQUIRE(d.value("max speed [m/s]") < 0.1);  // at rest (weakly compressible SPH keeps ~0.05 m/s of acoustic jitter)
}

TEST_CASE("SPH conserves mass and is deterministic across thread counts", "[sph][determinism]") {
    SceneSetup s = tank(0.6f, 0.4f, 0.2f, 0.02f);
    s.objects[0].shape = make_box(Vec3{0.1f, 0.1f, 0}, Vec3{0.1f, 0.1f, 1});
    set_thread_count(1);
    auto a = make_sph(s);
    double m0 = a->diagnostics().value("mass [kg]");
    for (int f = 0; f < 30; ++f) a->advance(1.0 / 60);
    set_thread_count(8);
    auto b = make_sph(s);
    for (int f = 0; f < 30; ++f) b->advance(1.0 / 60);
    set_thread_count(0);
    REQUIRE(a->state_hash() == b->state_hash());
    REQUIRE(a->diagnostics().value("mass [kg]") == m0);

    // Checkpoint round trip continues identically.
    StateIO w = StateIO::writer();
    a->serialize(w);
    auto c = make_sph(s);
    StateIO r = StateIO::reader(w.bytes());
    c->serialize(r);
    a->advance(1.0 / 60);
    c->advance(1.0 / 60);
    REQUIRE(a->state_hash() == c->state_hash());
}

TEST_CASE("SPH dam break surge front follows Martin & Moyce", "[sph][validation]") {
    // The bundled scene: a 0.3 m x 0.6 m column (n^2 = 2). Z = front / a against T = t sqrt(2 g / a), read from
    // Martin & Moyce's (1952) plot. Simulations run a little ahead of the experiment, whose gate took time to open.
    Scene sc = load_scene(std::string(FLUIDX_SOURCE_DIR) + "/scenes/dam_break_2d.json");
    auto solver = make_solver(sc.solver, sc.setup, "cpu");
    const double a = 0.3, g = 9.81;
    const std::pair<double, double> reference[] = {{1.83, 2.11}, {2.51, 3.00}};
    for (auto [T, Z] : reference) {
        const double t = T * std::sqrt(a / (2 * g));
        while (solver->time() + 1e-9 < t) solver->advance(std::min(sc.frame_dt, t - solver->time()));
        auto pv = solver->particles().front();
        std::vector<Real> xs;
        for (std::size_t i = 0; i < pv.count; ++i)
            if (pv.positions[2 * i + 1] < 0.1 * a) xs.push_back(pv.positions[2 * i]);
        REQUIRE(xs.size() > 20);
        std::sort(xs.begin(), xs.end());
        const double front = xs[xs.size() * 995 / 1000] / a;  // 99.5th percentile: ignores the odd splashed particle
        CHECK(front > Z * 0.95);
        CHECK(front < Z * 1.15);
    }
}

TEST_CASE("Rigid body free fall follows y0 - g t^2 / 2", "[rigid][validation]") {
    SceneSetup s;
    s.dim = 2;
    s.resolution = 0.02f;
    s.domain_min = {0, 0, 0};
    s.domain_max = {1, 4, 0};
    SceneObject b;
    b.name = "ball";
    b.role = Role::Rigid;
    b.material = "steel";
    b.shape = make_sphere(Vec3{0.5f, 3.5f, 0}, 0.1f);
    s.objects.push_back(b);
    auto solver = make_sph(s);
    for (int f = 0; f < 30; ++f) solver->advance(1.0 / 60);
    double t = solver->time();
    double y = solver->diagnostics().value("body 0 height [m]");
    REQUIRE(y == Catch::Approx(3.5 - 0.5 * 9.81 * t * t).epsilon(0.01));
}

TEST_CASE("SPH buoyancy: light box floats half submerged, dense box sinks", "[sph][rigid][validation]") {
    for (Real density : {500.0f, 3000.0f}) {
        SceneSetup s = tank(0.6f, 0.6f, 0.3f, 0.01f);
        SceneObject b;
        b.name = "box";
        b.role = Role::Rigid;
        b.material = "wood";
        b.density = density;
        b.shape = make_box(Vec3{0.3f, 0.42f, 0}, Vec3{0.05f, 0.05f, 1});
        s.objects.push_back(b);
        auto solver = make_sph(s);
        for (int f = 0; f < 240; ++f) solver->advance(1.0 / 60);
        Snapshot snap = snapshot(*solver);
        // Water level away from the body.
        Real level = 0;
        for (std::size_t i = 0; i < snap.x.size(); ++i)
            if (snap.x[i] < 0.12f) level = std::max(level, snap.y[i]);
        level += 0.005f;
        double y = solver->diagnostics().value("body 0 height [m]");
        INFO("density " << density << " body centre " << y << " water level " << level);
        if (density < 1000)
            REQUIRE(y == Catch::Approx(level).margin(0.02));  // centre at the waterline
        else
            REQUIRE(y < 0.08);  // resting on the floor
    }
}

TEST_CASE("Seeding keeps particles off the walls when the seed lattice lands on one", "[sph]") {
    // The Kleefsman tank: 3.22 m = 80.5 spacings, so the domain-aligned seed lattice has a layer on the right wall.
    SceneSetup s;
    s.dim = 3;
    s.resolution = 0.04f;
    s.domain_min = {0, 0, 0};
    s.domain_max = {3.22f, 0.6f, 0.2f};
    SceneObject w;
    w.name = "water";
    w.role = Role::Fluid;
    w.shape = make_box(Vec3{3.1f, 0.15f, 0.1f}, Vec3{0.3f, 0.15f, 0.1f});  // reaches past the wall, as boxes drawn to it often do
    s.objects.push_back(w);
    auto solver = make_sph(s);
    auto pv = solver->particles().front();
    for (std::size_t i = 0; i < pv.count; ++i)
        for (int d = 0; d < 3; ++d) {
            REQUIRE(pv.positions[3 * i + d] >= s.domain_min[d] + 0.45f * s.resolution);
            REQUIRE(pv.positions[3 * i + d] <= s.domain_max[d] - 0.45f * s.resolution);
        }
    solver->advance(0.02);
    double mass = solver->diagnostics().value("mass [kg]");
    // Free fall for 0.02 s gives (g t)^2 / 2 = 0.019 J/kg; a wall overlap used to explode to ~2.5 J/kg.
    CHECK(solver->diagnostics().value("kinetic energy [J]") < 0.1 * mass);
}

TEST_CASE("Fluid drawn over an obstacle is not seeded inside it, whatever the object order", "[sph]") {
    for (bool obstacle_first : {false, true}) {
        SceneSetup s;
        s.dim = 2;
        s.resolution = 0.02f;
        s.domain_min = {0, 0, 0};
        s.domain_max = {1, 1, 0};
        SceneObject w;
        w.name = "water";
        w.role = Role::Fluid;
        w.shape = make_box(Vec3{0.3f, 0.3f, 0}, Vec3{0.5f, 0.5f, 0});
        SceneObject b;
        b.name = "block";
        b.role = Role::Obstacle;
        b.shape = make_box(Vec3{0.45f, 0.3f, 0}, Vec3{0.2f, 0.2f, 0});  // overlaps the right half of the water
        s.objects = obstacle_first ? std::vector<SceneObject>{b, w} : std::vector<SceneObject>{w, b};
        auto solver = make_sph(s);
        auto pv = solver->particles().front();
        REQUIRE(pv.count > 0);
        for (std::size_t i = 0; i < pv.count; ++i)
            REQUIRE(b.shape.sdf(Vec2{pv.positions[2 * i], pv.positions[2 * i + 1]}) > 0);  // 2D: stride 2
    }
}
