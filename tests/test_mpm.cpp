// Material Point Method: free fall, elastic rebound, granular piles, buoyancy of coupled rigid bodies.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>

#include "fluidx/core/parallel.hpp"
#include "fluidx/solvers/solvers.hpp"

using namespace fx;

namespace {

SceneSetup box(Real w, Real h, Real dx) {
    SceneSetup s;
    s.dim = 2;
    s.resolution = dx;
    s.domain_min = {0, 0, 0};
    s.domain_max = {w, h, 0};
    return s;
}

SceneObject block(const char* material, Role role, Vec3 center, Vec3 half) {
    SceneObject o;
    o.name = material;
    o.role = role;
    o.material = material;
    o.shape = make_box(center, half);
    return o;
}

// Centre of mass height and top of the material points.
std::pair<double, double> heights(const Solver& s) {
    auto pv = s.particles().at(0);
    double sum = 0, top = 0;
    for (std::size_t i = 0; i < pv.count; ++i) {
        double y = pv.positions[i * 2 + 1];
        sum += y;
        top = std::max(top, y);
    }
    return {sum / static_cast<double>(pv.count), top};
}

}  // namespace

TEST_CASE("MPM elastic block falls freely, then rebounds", "[mpm][validation]") {
    SceneSetup s = box(1, 2, 0.02f);
    s.objects.push_back(block("jelly", Role::Soft, {0.5f, 1.5f, 0}, {0.1f, 0.1f, 1}));
    auto solver = make_mpm(s);
    const double y0 = heights(*solver).first, t = 0.3;
    for (int f = 0; f < 18; ++f) solver->advance(1.0 / 60);
    double expected = y0 - 0.5 * 9.81 * t * t;
    INFO("centre of mass " << heights(*solver).first << " m, analytic " << expected << " m");
    REQUIRE(std::abs(heights(*solver).first - expected) < 0.005);  // free fall before contact

    // Contact with the floor at ~0.6 s; an elastic body bounces back up.
    double lowest = 10, after = 0;
    for (int f = 0; f < 60; ++f) {
        solver->advance(1.0 / 60);
        double y = heights(*solver).first;
        if (f < 30)
            lowest = std::min(lowest, y);
        else
            after = std::max(after, y);
    }
    INFO("lowest " << lowest << " m, highest after impact " << after << " m");
    REQUIRE(lowest < 0.15);
    REQUIRE(after > lowest + 0.05);
    REQUIRE(solver->diagnostics().value("max speed [m/s]") < 10);
}

TEST_CASE("MPM sand column collapses into a pile, water spreads", "[mpm][validation]") {
    // Granular column collapse on a rough floor (friction = tan 32 deg) after Lube et al. (2005):
    // for aspect ratio a = H0/L0 = 1.33 the runout is (L - L0)/L0 ~ 1.2 a, so L ~ 0.78 m for L0 = 0.3 m.
    auto collapse = [](const char* material) {
        SceneSetup s = box(2, 0.6f, 0.01f);
        s.params["wall_friction"] = 0.62;
        s.objects.push_back(block(material, Role::Fluid, {0.15f, 0.2f, 0}, {0.15f, 0.2f, 1}));
        auto solver = make_mpm(s);
        for (int f = 0; f < 90; ++f) solver->advance(1.0 / 60);
        auto pv = solver->particles().at(0);
        std::vector<Real> x(pv.count);
        for (std::size_t i = 0; i < pv.count; ++i) x[i] = pv.positions[i * 2];
        std::sort(x.begin(), x.end());
        return std::tuple{heights(*solver).second, x[x.size() / 2], x[x.size() * 95 / 100],
                          solver->diagnostics().value("kinetic energy [J]")};
    };
    auto [sand_top, sand_median, sand_front, sand_ke] = collapse("sand");
    auto [water_top, water_median, water_front, water_ke] = collapse("water");
    INFO("sand: top " << sand_top << " m, median x " << sand_median << " m, front " << sand_front << " m, KE " << sand_ke << " J");
    INFO("water: median x " << water_median << " m, front " << water_front << " m");
    REQUIRE(sand_top > 0.2);  // the upper part of the column stays standing
    REQUIRE(sand_front > 0.55);
    REQUIRE(sand_front < 1.0);
    REQUIRE(sand_ke < 0.01);  // at rest after 1.5 s
    REQUIRE(water_median > 0.8);
    REQUIRE(water_front > 1.8);
}

TEST_CASE("MPM rigid bodies float or sink by density (two-way coupling)", "[mpm][validation]") {
    auto final_height = [](Real density) {
        SceneSetup s = box(1, 1, 0.02f);
        s.objects.push_back(block("water", Role::Fluid, {0.5f, 0.25f, 0}, {0.48f, 0.23f, 1}));
        SceneObject b = block("wood", Role::Rigid, {0.5f, 0.7f, 0}, {0.08f, 0.05f, 1});
        b.density = density;
        s.objects.push_back(b);
        auto solver = make_mpm(s);
        for (int f = 0; f < 120; ++f) solver->advance(1.0 / 60);
        return solver->diagnostics().value("body 0 height [m]");
    };
    double light = final_height(500), heavy = final_height(3000);
    INFO("wood (500 kg/m^3) at " << light << " m, stone (3000 kg/m^3) at " << heavy << " m; free surface at 0.48 m");
    // Archimedes: a 500 kg/m^3 body floats half-submerged, its centre near the free surface.
    REQUIRE(std::abs(light - 0.48) < 0.06);
    REQUIRE(heavy < 0.15);
}

TEST_CASE("MPM snow compacts plastically", "[mpm]") {
    SceneSetup s = box(1, 1, 0.02f);
    s.objects.push_back(block("snow", Role::Fluid, {0.5f, 0.3f, 0}, {0.15f, 0.1f, 1}));
    SceneObject ball = block("steel", Role::Rigid, {0.5f, 0.6f, 0}, {0.06f, 0.06f, 1});
    ball.shape = make_sphere(Vec3{0.5f, 0.6f, 0}, 0.06f);
    ball.velocity = {0, -4, 0};
    s.objects.push_back(ball);
    auto solver = make_mpm(s);
    for (int f = 0; f < 45; ++f) solver->advance(1.0 / 60);
    auto pv = solver->particles().at(0);
    const Real* jp = nullptr;
    for (const auto& c : pv.scalars)
        if (c.name == "plastic J") jp = c.data;
    REQUIRE(jp);
    Real least = 1;
    for (std::size_t i = 0; i < pv.count; ++i) least = std::min(least, jp[i]);
    INFO("smallest plastic volume ratio " << least);
    REQUIRE(least < 0.9);  // the impact left a permanently compacted crater
}

TEST_CASE("MPM is deterministic and resumes from checkpoints", "[mpm][determinism]") {
    SceneSetup s = box(1, 1, 0.04f);
    s.objects.push_back(block("sand", Role::Fluid, {0.3f, 0.3f, 0}, {0.15f, 0.2f, 1}));
    s.objects.push_back(block("jelly", Role::Soft, {0.7f, 0.5f, 0}, {0.1f, 0.1f, 1}));
    s.objects.push_back(block("wood", Role::Rigid, {0.7f, 0.8f, 0}, {0.05f, 0.05f, 1}));
    set_thread_count(1);
    auto a = make_mpm(s);
    for (int f = 0; f < 20; ++f) a->advance(1.0 / 60);
    set_thread_count(8);
    auto b = make_mpm(s);
    for (int f = 0; f < 20; ++f) b->advance(1.0 / 60);
    set_thread_count(0);
    REQUIRE(a->state_hash() == b->state_hash());

    StateIO w = StateIO::writer();
    a->serialize(w);
    auto c = make_mpm(s);
    StateIO r = StateIO::reader(w.bytes());
    c->serialize(r);
    a->advance(1.0 / 60);
    c->advance(1.0 / 60);
    REQUIRE(a->state_hash() == c->state_hash());
}
