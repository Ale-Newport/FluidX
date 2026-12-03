// Lattice Boltzmann: channel flows against analytic profiles and the Schafer-Turek cylinder benchmark.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <numbers>

#include "fluidx/core/parallel.hpp"
#include "fluidx/solvers/solvers.hpp"

using namespace fx;

namespace {

// Schafer & Turek (1996) 2D-1 / 2D-2: channel 2.2 x 0.41 m, cylinder D = 0.1 m at (0.2, 0.2), nu = 1e-3 m^2/s,
// parabolic inflow with mean velocity U (Re = U D / nu).
SceneSetup cylinder(double mean_velocity, Real dx) {
    SceneSetup s;
    s.dim = 2;
    s.resolution = dx;
    s.domain_min = {0, 0, 0};
    s.domain_max = {2.2f, 0.41f, 0};
    s.gravity = {0, 0, 0};
    s.params = {{"inflow", mean_velocity}, {"viscosity", 1e-3},       {"inflow_profile", 1},     {"walls", 1},
                {"smagorinsky", 0},        {"reference_length", 0.1}, {"lattice_velocity", 0.05}};  // Mach 0.09
    SceneObject c;
    c.name = "cylinder";
    c.role = Role::Obstacle;
    c.shape = make_sphere(Vec3{0.2f, 0.2f, 0}, 0.05f);
    s.objects.push_back(c);
    return s;
}

// Periodic channel of height H with no-slip walls; nu chosen so tau ~ 0.8 at 0.4 m/s (bounce-back walls sit
// exactly halfway only for moderate tau).
SceneSetup channel(Real H, Real dx) {
    SceneSetup s;
    s.dim = 2;
    s.resolution = dx;
    s.domain_min = {0, 0, 0};
    s.domain_max = {4 * dx, H, 0};
    s.params = {{"inflow", 0}, {"viscosity", 1e-3}, {"boundary_x", 1}, {"walls", 1}, {"smagorinsky", 0}};
    return s;
}

}  // namespace

TEST_CASE("LBM Poiseuille flow matches the parabolic profile", "[lbm][validation]") {
    // Body force g drives u(y) = g / (2 nu) y (H - y).
    const double H = 0.1, nu = 1e-3, g = 0.32, umax = g * H * H / (8 * nu);
    SceneSetup s = channel(static_cast<Real>(H), 0.0025f);
    s.gravity = {static_cast<Real>(g), 0, 0};
    s.params["reference_velocity"] = umax;
    auto solver = make_lbm(s);
    solver->advance(1.5 * H * H / nu);  // transient decays as exp(-pi^2 nu t / H^2): below 1e-6
    double worst = 0;
    for (int j = 0; j < 40; ++j) {
        double y = (j + 0.5) * 0.0025, exact = g / (2 * nu) * y * (H - y);
        double u = solver->velocity_at({0.005f, static_cast<Real>(y), 0})[0];
        worst = std::max(worst, std::abs(u - exact));
    }
    INFO("largest error " << worst / umax * 100 << "% of the centreline velocity " << umax << " m/s");
    REQUIRE(worst < 0.01 * umax);
}

TEST_CASE("LBM D3Q19 square-duct flow matches the analytic series", "[lbm][validation]") {
    // Fully developed laminar flow in a square duct of side 2a driven by body force g (White, Viscous Fluid Flow, eq. 3-48):
    // u = 16 g a^2 / (nu pi^3) sum_{n odd} (-1)^((n-1)/2) [1 - cosh(n pi z / 2a) / cosh(n pi / 2)] cos(n pi y / 2a) / n^3.
    const double a = 0.03, nu = 1e-3, g = 1.5, dx = 0.0025;
    SceneSetup s;
    s.dim = 3;
    s.resolution = static_cast<Real>(dx);
    s.domain_min = {0, 0, 0};
    s.domain_max = {static_cast<Real>(4 * dx), static_cast<Real>(2 * a), static_cast<Real>(2 * a)};
    s.gravity = {static_cast<Real>(g), 0, 0};
    s.params = {{"inflow", 0}, {"viscosity", nu}, {"boundary_x", 1}, {"walls", 1}, {"smagorinsky", 0}, {"reference_velocity", 0.4}};
    auto exact = [&](double y, double z) {
        double u = 0;
        for (int n = 1; n < 60; n += 2)
            u += ((n / 2) % 2 ? -1 : 1) * (1 - std::cosh(n * std::numbers::pi * z / (2 * a)) / std::cosh(n * std::numbers::pi / 2)) *
                 std::cos(n * std::numbers::pi * y / (2 * a)) / (n * n * n);
        return 16 * g * a * a / (nu * std::pow(std::numbers::pi, 3)) * u;
    };
    auto solver = make_lbm(s);
    solver->advance(1.5 * 4 * a * a / nu);
    double worst = 0, peak = exact(0, 0);
    for (int j = 0; j < 24; ++j)
        for (int k = 0; k < 24; ++k) {
            double y = (j + 0.5) * dx, z = (k + 0.5) * dx;
            double u = solver->velocity_at({static_cast<Real>(dx), static_cast<Real>(y), static_cast<Real>(z)})[0];
            worst = std::max(worst, std::abs(u - exact(y - a, z - a)));
        }
    INFO("largest error " << worst / peak * 100 << "% of the centre velocity " << peak << " m/s");
    REQUIRE(worst < 0.01 * peak);
}

TEST_CASE("LBM Couette flow is linear between a moving and a fixed wall", "[lbm][validation]") {
    const double H = 0.1, U = 0.4;
    SceneSetup s = channel(static_cast<Real>(H + 0.01), 0.0025f);
    s.gravity = {0, 0, 0};
    SceneObject lid;
    lid.name = "moving wall";
    lid.role = Role::Obstacle;
    lid.kinematic = true;
    lid.velocity = {static_cast<Real>(U), 0, 0};
    lid.shape = make_box(Vec3{0, static_cast<Real>(H + 0.05), 0}, Vec3{1, 0.05f, 1});  // wall surface at y = H
    s.objects.push_back(lid);
    auto solver = make_lbm(s);
    solver->advance(1.5 * H * H / 1e-3);
    double worst = 0;
    for (int j = 0; j < 40; ++j) {
        double y = (j + 0.5) * 0.0025;
        double u = solver->velocity_at({0.005f, static_cast<Real>(y), 0})[0];
        worst = std::max(worst, std::abs(u - U * y / H));
    }
    INFO("largest error " << worst / U * 100 << "% of the wall speed");
    REQUIRE(worst < 0.01 * U);
}

TEST_CASE("LBM cylinder at Re = 20 matches the Schafer-Turek drag", "[lbm][validation]") {
    auto solver = make_lbm(cylinder(0.2, 0.41f / 82));  // D = 20 cells
    for (int f = 0; f < 60; ++f) solver->advance(0.25);
    auto d = solver->diagnostics();
    INFO("Cd " << d.value("drag coefficient") << " (reference 5.5795), Cl " << d.value("lift coefficient") << " (0.0106), Re "
               << d.value("Reynolds number"));
    REQUIRE(std::abs(d.value("Reynolds number") - 20) < 1e-6);
    REQUIRE(std::abs(d.value("drag coefficient") / 5.5795 - 1) < 0.03);
    REQUIRE(std::abs(d.value("lift coefficient")) < 0.05);
}

TEST_CASE("LBM cylinder at Re = 100 sheds vortices at the Schafer-Turek Strouhal number", "[lbm][validation]") {
    auto solver = make_lbm(cylinder(1.0, 0.41f / 82));
    double cd_max = 0;
    for (int f = 0; f < 240; ++f) {
        solver->advance(0.05);
        if (f >= 160) cd_max = std::max(cd_max, solver->diagnostics().value("drag coefficient"));
    }
    auto d = solver->diagnostics();
    INFO("St " << d.value("Strouhal number") << " (reference 0.295-0.305), max Cd " << cd_max << " (3.22-3.24)");
    REQUIRE(std::abs(d.value("Strouhal number") - 0.30) < 0.015);
    REQUIRE(std::abs(cd_max / 3.23 - 1) < 0.05);
}

TEST_CASE("LBM is deterministic and resumes from checkpoints", "[lbm][determinism]") {
    SceneSetup s = cylinder(1.0, 0.02f);
    set_thread_count(1);
    auto a = make_lbm(s);
    a->advance(0.2);
    set_thread_count(8);
    auto b = make_lbm(s);
    b->advance(0.2);
    set_thread_count(0);
    REQUIRE(a->state_hash() == b->state_hash());
    StateIO w = StateIO::writer();
    a->serialize(w);
    auto c = make_lbm(s);
    StateIO r = StateIO::reader(w.bytes());
    c->serialize(r);
    a->advance(0.05);
    c->advance(0.05);
    REQUIRE(a->state_hash() == c->state_hash());
}

TEST_CASE("LBM Metal backend matches the CPU reference", "[lbm][metal]") {
    for (int dim : {2, 3}) {
        SceneSetup s = cylinder(1.0, 0.02f);
        if (dim == 3) {
            s.dim = 3;
            s.domain_max = {1.0f, 0.4f, 0.2f};
            s.objects[0].shape = make_sphere(Vec3{0.2f, 0.2f, 0.1f}, 0.05f);
            s.params["walls"] = 0;  // also exercises the free-slip mirror
        }
        std::unique_ptr<Solver> gpu;
        try {
            gpu = make_lbm(s, "metal");
        } catch (const std::runtime_error& e) {
            SKIP("Metal unavailable: " << e.what());
        }
        auto cpu = make_lbm(s, "cpu");
        for (int f = 0; f < 10; ++f) {
            cpu->advance(0.02);
            gpu->advance(0.02);
        }
        auto fc = cpu->fields(), fg = gpu->fields();
        const FieldView *uc = nullptr, *ug = nullptr;
        for (std::size_t k = 0; k < fc.size(); ++k)
            if (fc[k].name == "speed") uc = &fc[k], ug = &fg[k];
        REQUIRE(uc);
        std::size_t n = static_cast<std::size_t>(uc->n[0]) * uc->n[1] * uc->n[2];
        double worst = 0;
        for (std::size_t i = 0; i < n; ++i) worst = std::max(worst, static_cast<double>(std::abs(uc->data[i] - ug->data[i])));
        double cd_cpu = cpu->diagnostics().value("drag coefficient"), cd_gpu = gpu->diagnostics().value("drag coefficient");
        INFO(dim << "D: largest speed difference " << worst << " m/s; Cd " << cd_cpu << " (CPU) vs " << cd_gpu << " (Metal)");
        REQUIRE(worst < 1e-3);  // single-precision arithmetic on the GPU vs double-precision collision on the CPU
        REQUIRE(std::abs(cd_gpu / cd_cpu - 1) < 1e-3);
        REQUIRE(gpu->method().find("Metal") != std::string::npos);
    }
}
