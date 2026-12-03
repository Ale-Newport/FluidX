// Compressible Euler: Sod's shock tube against the exact Riemann solution, and conservation.
#include <catch2/catch_test_macros.hpp>

#include <cmath>

#include "fluidx/solvers/solvers.hpp"

using namespace fx;

namespace {

// Exact solution of the 1D Riemann problem for an ideal gas (Toro 2009, ch. 4).
struct Exact {
    double g, rl, ul, pl, rr, ur, pr, cl, cr, ps, us;

    Exact(double gamma, double rl_, double ul_, double pl_, double rr_, double ur_, double pr_)
        : g(gamma), rl(rl_), ul(ul_), pl(pl_), rr(rr_), ur(ur_), pr(pr_) {
        cl = std::sqrt(g * pl / rl);
        cr = std::sqrt(g * pr / rr);
        ps = 0.5 * (pl + pr);
        for (int it = 0; it < 100; ++it) {  // Newton on f(p) = fL + fR + du
            auto [fl, dfl] = f(ps, rl, pl, cl);
            auto [fr, dfr] = f(ps, rr, pr, cr);
            double next = std::max(1e-12, ps - (fl + fr + ur - ul) / (dfl + dfr));
            if (std::abs(next - ps) < 1e-12 * ps) break;
            ps = next;
        }
        us = 0.5 * (ul + ur) + 0.5 * (f(ps, rr, pr, cr).first - f(ps, rl, pl, cl).first);
    }
    std::pair<double, double> f(double p, double rk, double pk, double ck) const {
        if (p > pk) {  // shock
            double A = 2 / ((g + 1) * rk), B = (g - 1) / (g + 1) * pk, q = std::sqrt(A / (p + B));
            return {(p - pk) * q, q * (1 - 0.5 * (p - pk) / (p + B))};
        }
        double r = std::pow(p / pk, (g - 1) / (2 * g));  // rarefaction
        return {2 * ck / (g - 1) * (r - 1), 1 / (rk * ck) * std::pow(p / pk, -(g + 1) / (2 * g))};
    }
    // Density at x/t = s.
    double density(double s) const {
        if (s <= us) {
            if (ps > pl) {
                double sl = ul - cl * std::sqrt((g + 1) / (2 * g) * ps / pl + (g - 1) / (2 * g));
                return s < sl ? rl : rl * (ps / pl + (g - 1) / (g + 1)) / ((g - 1) / (g + 1) * ps / pl + 1);
            }
            double head = ul - cl, cs = cl * std::pow(ps / pl, (g - 1) / (2 * g)), tail = us - cs;
            if (s < head) return rl;
            if (s > tail) return rl * std::pow(ps / pl, 1 / g);
            return rl * std::pow(2 / (g + 1) + (g - 1) / ((g + 1) * cl) * (ul - s), 2 / (g - 1));
        }
        if (ps > pr) {
            double sr = ur + cr * std::sqrt((g + 1) / (2 * g) * ps / pr + (g - 1) / (2 * g));
            return s > sr ? rr : rr * (ps / pr + (g - 1) / (g + 1)) / ((g - 1) / (g + 1) * ps / pr + 1);
        }
        double head = ur + cr, cs = cr * std::pow(ps / pr, (g - 1) / (2 * g)), tail = us + cs;
        if (s > head) return rr;
        if (s < tail) return rr * std::pow(ps / pr, 1 / g);
        return rr * std::pow(2 / (g + 1) - (g - 1) / ((g + 1) * cr) * (ur - s), 2 / (g - 1));
    }
};

SceneSetup sod(Real dx) {
    // Non-dimensional Sod problem: gas constant 1 so temperature = p / rho.
    SceneSetup s;
    s.dim = 2;
    s.resolution = dx;
    s.domain_min = {0, 0, 0};
    s.domain_max = {1, 4 * dx, 0};
    s.gravity = {0, 0, 0};
    s.params = {{"gas_constant", 1.0}, {"ambient_density", 0.125}, {"ambient_temperature", 0.8}, {"boundary_x", 1}};
    SceneObject left;
    left.name = "high pressure";
    left.role = Role::Fluid;
    left.material = "air";
    left.density = 1;
    left.temperature = 1;
    left.shape = make_box(Vec3{0.25f, 0.5f, 0}, Vec3{0.25f, 1, 1});
    s.objects.push_back(left);
    return s;
}

}  // namespace

TEST_CASE("Sod shock tube matches the exact Riemann solution", "[euler][validation]") {
    const Real dx = 1.0f / 400;
    auto solver = make_euler(sod(dx));
    const double t = 0.2;
    solver->advance(t);
    REQUIRE(std::abs(solver->time() - t) < 1e-9);
    Exact ex(1.4, 1, 0, 1, 0.125, 0, 0.1);
    INFO("p* = " << ex.ps << ", u* = " << ex.us);
    REQUIRE(std::abs(ex.ps - 0.30313) < 1e-4);  // textbook star state
    REQUIRE(std::abs(ex.us - 0.92745) < 1e-4);
    auto fields = solver->fields();
    const FieldView* rho = nullptr;
    for (const auto& f : fields)
        if (f.name == "density") rho = &f;
    REQUIRE(rho);
    double l1 = 0;
    for (int i = 0; i < rho->n[0]; ++i) {
        double x = rho->origin[0] + i * rho->h;
        l1 += std::abs(rho->data[static_cast<std::size_t>(i) + rho->n[0]] - ex.density((x - 0.5) / t)) * rho->h;
    }
    INFO("L1 density error " << l1);
    REQUIRE(l1 < 0.004);  // second-order MUSCL with HLLC at 400 cells: ~0.002-0.003
}

TEST_CASE("Euler conserves mass and energy in a closed box", "[euler]") {
    SceneSetup s = sod(1.0f / 64);
    s.domain_max = {1, 0.5f, 0};
    s.params["boundary_x"] = 0;
    s.objects.push_back(s.objects[0]);
    s.objects.back().shape = make_sphere(Vec3{0.7f, 0.25f, 0}, 0.1f);
    s.objects.back().role = Role::Obstacle;
    auto solver = make_euler(s);
    double m0 = solver->diagnostics().value("mass [kg]"), e0 = solver->diagnostics().value("total energy [J]");
    solver->advance(0.5);
    auto d = solver->diagnostics();
    REQUIRE(std::abs(d.value("mass [kg]") / m0 - 1) < 1e-10);
    REQUIRE(std::abs(d.value("total energy [J]") / e0 - 1) < 1e-10);
}
