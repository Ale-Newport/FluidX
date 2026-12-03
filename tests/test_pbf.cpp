// Checks for the Position Based Fluids solver and its solid coupling.
#include <catch2/catch_test_macros.hpp>

#include "fluidx/core/parallel.hpp"
#include "fluidx/solvers/solvers.hpp"

using namespace fx;

namespace {

SceneSetup tank(Real h) {
    SceneSetup s;
    s.dim = 2;
    s.resolution = h;
    s.domain_min = {0, 0, 0};
    s.domain_max = {0.6f, 0.6f, 0};
    SceneObject w;
    w.name = "water";
    w.role = Role::Fluid;
    w.shape = make_box(Vec3{0.3f, 0.15f, 0}, Vec3{0.3f, 0.15f, 1});
    s.objects.push_back(w);
    return s;
}

}  // namespace

TEST_CASE("PBF water at rest stays incompressible and still", "[pbf][validation]") {
    auto solver = make_pbf(tank(0.01f));
    for (int f = 0; f < 90; ++f) solver->advance(1.0 / 60);
    auto d = solver->diagnostics();
    // Four Jacobi iterations leave a few percent of compression at 30 particles depth (Macklin & Mueller
    // report the same); more iterations or substeps reduce it.
    REQUIRE(d.value("mean density error [%]") < 4);
    REQUIRE(d.value("kinetic energy [J]") < 0.5);  // 177 kg of water: RMS speed below 0.08 m/s
}

TEST_CASE("PBF light rigid box floats at the waterline", "[pbf][rigid][validation]") {
    SceneSetup s = tank(0.01f);
    SceneObject b;
    b.name = "box";
    b.role = Role::Rigid;
    b.material = "wood";
    b.density = 500;
    b.shape = make_box(Vec3{0.3f, 0.45f, 0}, Vec3{0.05f, 0.05f, 1});
    s.objects.push_back(b);
    auto solver = make_pbf(s);
    double peak = 0;
    for (int f = 0; f < 180; ++f) {
        solver->advance(1.0 / 60);
        peak = std::max(peak, solver->diagnostics().value("kinetic energy [J]"));
    }
    double y = solver->diagnostics().value("body 0 height [m]");
    INFO("body centre " << y << " peak kinetic energy " << peak);
    // Half submerged: centre near the raised water level (0.3 m plus the displaced volume).
    REQUIRE(y > 0.27);
    REQUIRE(y < 0.36);
    // Dropping 0.1 m of water-free fall gives the box ~2.5 J; the splash must not add energy.
    REQUIRE(peak < 25);
    REQUIRE(solver->diagnostics().value("kinetic energy [J]") < 1);
}

TEST_CASE("PBF is deterministic across thread counts", "[pbf][determinism]") {
    SceneSetup s = tank(0.02f);
    s.objects[0].shape = make_box(Vec3{0.1f, 0.15f, 0}, Vec3{0.1f, 0.15f, 1});
    set_thread_count(1);
    auto a = make_pbf(s);
    for (int f = 0; f < 20; ++f) a->advance(1.0 / 60);
    set_thread_count(8);
    auto b = make_pbf(s);
    for (int f = 0; f < 20; ++f) b->advance(1.0 / 60);
    set_thread_count(0);
    REQUIRE(a->state_hash() == b->state_hash());
}
