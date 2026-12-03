// Smoke, heat and fire on the MAC grid.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <numbers>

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

SceneObject region(const char* name, Role role, Vec3 center, Vec3 half, Real temperature = 293.15f) {
    SceneObject o;
    o.name = name;
    o.role = role;
    o.material = "air";
    o.shape = make_box(center, half);
    o.temperature = temperature;
    return o;
}

const FieldView& field(const std::vector<FieldView>& f, const char* name) {
    for (const auto& v : f)
        if (v.name == name) return v;
    throw std::runtime_error("no field");
}

}  // namespace

TEST_CASE("Heat diffusion matches the analytic Fourier series", "[smoke][validation]") {
    // A temperature step relaxes in a closed 1 m box: T = T0 + sum b_n cos(n pi x) exp(-k (n pi)^2 t).
    const double kappa = 1e-3, A = 10, T0 = 300;
    SceneSetup s = box(1, 0.05f, 0.01f);
    s.gravity = {0, 0, 0};
    s.params = {{"thermal_diffusivity", kappa}, {"cooling", 0}, {"buoyancy", 0}, {"open_top", 0}, {"vorticity_confinement", 0}};
    s.objects.push_back(region("hot", Role::Fluid, {0.25f, 0.025f, 0}, {0.25f, 0.025f, 1}, Real(T0 + A)));
    s.objects.push_back(region("cold", Role::Fluid, {0.75f, 0.025f, 0}, {0.25f, 0.025f, 1}, Real(T0 - A)));
    auto solver = make_smoke(s);
    const double t = 20;
    for (int f = 0; f < 20; ++f) solver->advance(1.0);
    REQUIRE(solver->time() == Catch::Approx(t));
    auto fields = solver->fields();
    const FieldView& T = field(fields, "temperature");
    double worst = 0;
    for (int i = 0; i < T.n[0]; ++i) {
        double x = T.origin[0] + i * T.h, exact = T0;
        for (int n = 1; n < 400; n += 2) {
            double k = n * std::numbers::pi;
            exact += 4 * A / k * std::sin(k / 2) * std::cos(k * x) * std::exp(-kappa * k * k * t);
        }
        worst = std::max(worst, std::abs(T.data[static_cast<std::size_t>(i) + T.n[0] * 2] - exact));
    }
    INFO("largest error " << worst << " K");
    REQUIRE(worst < 0.03 * A);
}

TEST_CASE("Hot gas rises and leaves through the open top", "[smoke]") {
    SceneSetup s = box(0.5f, 1, 0.02f);
    SceneObject vent = region("vent", Role::Emitter, {0.25f, 0.05f, 0}, {0.05f, 0.03f, 1}, 500);
    vent.rate = 1;
    s.objects.push_back(vent);
    auto solver = make_smoke(s);
    for (int f = 0; f < 90; ++f) solver->advance(1.0 / 60);
    Vec3 u = solver->velocity_at({0.25f, 0.4f, 0});
    INFO("velocity above the vent " << u[1]);
    REQUIRE(u[1] > 0.2);
    auto d = solver->diagnostics();
    REQUIRE(d.value("divergence residual [1/s]") < 1e-2);
}

TEST_CASE("Fuel ignites and burns out; mist-soaked fuel does not", "[smoke][fire]") {
    auto run = [](bool soaked) {
        SceneSetup s = box(1, 1, 0.04f);
        s.objects.push_back(region("log", Role::Fuel, {0.5f, 0.15f, 0}, {0.15f, 0.08f, 1}));
        s.objects.push_back(region("kindling", Role::Fuel, {0.5f, 0.04f, 0}, {0.06f, 0.03f, 1}, 900));  // lit
        if (soaked) {
            SceneObject m = region("mist", Role::Emitter, {0.5f, 0.32f, 0}, {0.2f, 0.06f, 1}, 290);
            m.material = "water";
            m.velocity = {0, -1, 0};
            s.objects.push_back(m);
        }
        auto solver = make_smoke(s);
        double peak = 0;
        for (int f = 0; f < 600; ++f) {
            solver->advance(1.0 / 60);
            peak = std::max(peak, solver->diagnostics().value("max temperature [K]"));
        }
        return std::pair{solver->diagnostics().value("fuel left [%]"), peak};
    };
    auto [dry_fuel, dry_peak] = run(false);
    auto [wet_fuel, wet_peak] = run(true);
    INFO("dry: fuel " << dry_fuel << "% peak " << dry_peak << " K; soaked: fuel " << wet_fuel << "% peak " << wet_peak << " K");
    REQUIRE(dry_fuel < 20);    // the fire spread through the whole log
    REQUIRE(dry_peak > 1200);  // combustion heats beyond the ember
    REQUIRE(wet_fuel > 80);    // wet wood does not sustain a fire
}
