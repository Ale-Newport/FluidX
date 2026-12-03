// Pressure projection and the grid-based liquids (PIC/FLIP/APIC, Eulerian level set).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "fluidx/core/parallel.hpp"
#include "fluidx/solvers/solvers.hpp"

using namespace fx;

namespace {

SceneSetup column(Real width, Real depth, Real h) {
    SceneSetup s;
    s.dim = 2;
    s.resolution = h;
    s.domain_min = {0, 0, 0};
    s.domain_max = {1.6f, 0.8f, 0};
    SceneObject w;
    w.name = "water";
    w.role = Role::Fluid;
    w.shape = make_box(Vec3{width / 2, depth / 2, 0}, Vec3{width / 2, depth / 2, 1});
    s.objects.push_back(w);
    return s;
}

const FieldView& find_field(const std::vector<FieldView>& f, const char* name) {
    for (const auto& v : f)
        if (v.name == name) return v;
    throw std::runtime_error("no field");
}

}  // namespace

TEST_CASE("Grid liquids reproduce hydrostatic pressure", "[flip][eulerian][validation]") {
    for (const char* type : {"flip", "eulerian"}) {
        SceneSetup s = column(1.6f, 0.3f, 0.02f);
        auto solver = make_solver(type, s);
        for (int f = 0; f < 30; ++f) solver->advance(1.0 / 60);
        auto fields = solver->fields();
        const FieldView& p = find_field(fields, "pressure");
        for (int j : {3, 7, 11}) {  // rows below the 0.3 m surface
            Real y = p.origin[1] + static_cast<Real>(j) * p.h;
            double got = p.data[static_cast<std::size_t>(j) * p.n[0] + p.n[0] / 2];
            double expected = 1000 * 9.81 * (0.3 - y);
            INFO(type << " depth " << 0.3 - y << " expected " << expected << " got " << got);
            REQUIRE(got == Catch::Approx(expected).epsilon(0.05));
        }
        REQUIRE(solver->diagnostics().value("kinetic energy [J]") < 0.05);  // 480 kg of water nearly still
    }
}

TEST_CASE("Dam break keeps the liquid's volume", "[flip][eulerian][validation]") {
    for (const char* type : {"flip", "eulerian"}) {
        SceneSetup s = column(0.3f, 0.6f, 0.02f);
        auto solver = make_solver(type, s);
        // The area counts liquid cells, so splashes make it flicker: average over the last second. Whole-cell counting
        // also misplaces the free surface by up to half a cell across the 1.6 m tank (+-0.016 m^2), which bounds the
        // tolerance; without FLIP's drift correction the area drops to ~0.13 m^2, far outside it.
        double area = 0;
        for (int f = 0; f < 240; ++f) {
            solver->advance(1.0 / 60);
            if (f >= 180) area += solver->diagnostics().value("liquid area [m^2]") / 60;
        }
        auto d = solver->diagnostics();
        INFO(type << " mean area over the last second " << area);
        REQUIRE(area == Catch::Approx(0.18).margin(0.5 * 0.02 * 1.6 + 0.005));
        REQUIRE(d.value("divergence residual [1/s]") < 1e-3);
    }
}

TEST_CASE("FLIP and Eulerian are deterministic and resume from checkpoints", "[flip][eulerian][determinism]") {
    for (const char* type : {"flip", "eulerian"}) {
        SceneSetup s = column(0.3f, 0.6f, 0.04f);
        set_thread_count(1);
        auto a = make_solver(type, s);
        for (int f = 0; f < 20; ++f) a->advance(1.0 / 60);
        set_thread_count(8);
        auto b = make_solver(type, s);
        for (int f = 0; f < 20; ++f) b->advance(1.0 / 60);
        set_thread_count(0);
        REQUIRE(a->state_hash() == b->state_hash());

        StateIO w = StateIO::writer();
        a->serialize(w);
        auto c = make_solver(type, s);
        StateIO r = StateIO::reader(w.bytes());
        c->serialize(r);
        a->advance(1.0 / 60);
        c->advance(1.0 / 60);
        REQUIRE(a->state_hash() == c->state_hash());
    }
}
