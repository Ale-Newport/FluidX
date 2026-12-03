// Pressure projection on the shared MAC grid.
#include <catch2/catch_test_macros.hpp>

#include "fluidx/core/rng.hpp"
#include "fluidx/solvers/mac_grid.hpp"

using namespace fx;

TEST_CASE("Projection removes divergence in a closed 3D box with an obstacle", "[grid]") {
    MacGrid<3> g;
    g.init({0, 0, 0}, {1, 1, 1}, Real(1) / 16);
    g.set_solids({make_sphere(Vec3{0.5f, 0.5f, 0.5f}, 0.2f)}, {Vec3{}});
    Rng rng(7);
    for (auto& f : g.u)
        for (Real& v : f.data) v = static_cast<Real>(rng.uniform(-1, 1));
    ProjectionStats st = g.project(0.01f, 1000, nullptr);
    INFO("iterations " << st.iterations);
    REQUIRE(st.residual < 1e-3);
    REQUIRE(st.iterations < 200);
}

TEST_CASE("Projection with a free surface stops a column on the floor", "[grid]") {
    MacGrid<2> g;
    g.init({0, 0}, {1, 1}, Real(1) / 32);
    g.set_solids({}, {});
    Field<2> phi = g.cell_field();
    for (std::size_t i = 0; i < phi.size(); ++i) phi[i] = g.center(i)[1] - Real(0.5);  // liquid below y = 0.5
    for (Real& v : g.u[1].data) v = -1;                                                // uniform downward flow into the floor
    ProjectionStats st = g.project(0.01f, 1000, &phi);
    REQUIRE(st.residual < 1e-3);
    REQUIRE(std::abs(g.velocity(Vec2{0.5f, 0.25f})[1]) < 1e-3);  // stopped, not compressed
    // The impulse that stops the column grows with depth and vanishes in the air.
    REQUIRE(g.pressure.at({16, 2}) > g.pressure.at({16, 12}));
    REQUIRE(g.pressure.at({16, 20}) == 0);
}
