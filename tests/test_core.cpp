#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "fluidx/core/grid.hpp"
#include "fluidx/core/neighbor.hpp"
#include "fluidx/core/parallel.hpp"
#include "fluidx/core/rng.hpp"

using namespace fx;

TEST_CASE("parallel_sum is deterministic across thread counts", "[threads]") {
    auto f = [](std::size_t i) { return 1.0 / static_cast<double>(i + 1); };
    set_thread_count(1);
    double a = parallel_sum<double>(0, 1'000'000, f);
    set_thread_count(8);
    double b = parallel_sum<double>(0, 1'000'000, f);
    set_thread_count(0);
    REQUIRE(a == b);  // bit-identical, not approximately equal
}

TEST_CASE("nested parallel_for does not deadlock", "[threads]") {
    std::vector<int> hits(64 * 64, 0);
    parallel_for(0, 64, [&](std::size_t i) { parallel_for(0, 64, [&](std::size_t j) { hits[i * 64 + j]++; }, 8); }, 4);
    for (int h : hits) REQUIRE(h == 1);
}

TEST_CASE("Field sampling is exact for linear functions") {
    Field<2> f({8, 6}, 0.5f, Vec2{1, -1});
    for_each_cell<2>(f.n, [&](const IVec<2>& c) {
        Vec2 p = f.position(c);
        f.at(c) = 2 * p[0] - 3 * p[1] + 1;
    });
    for (Vec2 p : {Vec2{1.3f, 0.2f}, Vec2{3.9f, 1.4f}, Vec2{2.25f, -0.75f}})
        REQUIRE(f.sample(p) == Catch::Approx(2 * p[0] - 3 * p[1] + 1).margin(1e-5));
}

TEST_CASE("Field rejects oversized allocations") {
    Field<3> f;
    REQUIRE_THROWS_AS(f.resize({100000, 100000, 100000}, 1, Vec3{}), std::length_error);
    REQUIRE_THROWS_AS(f.resize({0, 4, 4}, 1, Vec3{}), std::invalid_argument);
}

TEST_CASE("NeighborGrid finds exactly the brute-force neighbours") {
    Rng rng(7);
    std::vector<Vec3> pts(3000);
    for (auto& p : pts) p = Vec3{Real(rng.uniform()), Real(rng.uniform()), Real(rng.uniform())};
    NeighborGrid<3> g;
    const Real r = 0.08f;
    g.build(pts, r, Vec3(0), Vec3(1));
    for (std::size_t i = 0; i < pts.size(); i += 37) {
        std::size_t brute = 0, grid = 0;
        for (const auto& q : pts)
            if (length(pts[i] - q) < r) ++brute;
        g.for_each_candidate(pts[i], [&](std::uint32_t j) {
            if (length(pts[i] - pts[j]) < r) ++grid;
        });
        REQUIRE(brute == grid);
    }
}

TEST_CASE("Rng is reproducible") {
    Rng a(42), b(42);
    for (int i = 0; i < 100; ++i) REQUIRE(a.next() == b.next());
    Rng c(1);
    for (int i = 0; i < 1000; ++i) {
        double u = c.uniform();
        REQUIRE(u >= 0);
        REQUIRE(u < 1);
    }
}
