// Compressible Euler equations for an ideal gas, finite-volume on a uniform grid:
//  - MUSCL-Hancock reconstruction (van Leer 1979; Toro 2009 ch. 14) of primitive variables with a
//    monotonized-central slope limiter, dimensionally unsplit,
//  - HLLC approximate Riemann solver (Toro, Spruce & Speares 1994) for the face fluxes,
//  - reflective walls, outflow or periodic sides, staircase solid obstacles, gravity source.
// Shocks, contact discontinuities and shear-layer instabilities (Kelvin-Helmholtz, Rayleigh-Taylor).
// Equations: docs/SOLVERS.md#compressible-euler.
#include <chrono>

#include "fluidx/core/rng.hpp"
#include "fluidx/solvers/mac_grid.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace fx {
namespace {

using Clock = std::chrono::steady_clock;
double ms_since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

template <int D>
class EulerSolver final : public Solver {
    static constexpr int NV = D + 2;  // rho, rho u_a..., E
    using State = std::array<double, NV>;

public:
    enum Boundary { Wall = 0, Outflow = 1, Periodic = 2 };

    explicit EulerSolver(const SceneSetup& s) : objs_(s, "Compressible Euler") {
        gamma_ = s.param("gamma", 1.4);
        R_ = s.param("gas_constant", 287.05);
        cfl_ = std::clamp(s.param("cfl", 0.4), 0.05, 0.9);
        for (int a = 0; a < D; ++a) bc_[a] = static_cast<int>(std::clamp(s.param(std::string("boundary_") + "xyz"[a], 0.0), 0.0, 2.0));
        gravity_ = s.g<D>();
        g_.init(s.lo<D>(), s.hi<D>(), s.resolution);  // geometry and solid mask only
        dx_ = g_.dx;
        g_.set_solids(objs_.solids, objs_.solid_velocity);
        const std::size_t N = g_.cells();
        solid_.assign(N, 0);
        for (std::size_t i = 0; i < N; ++i) {
            Vec<D> c = g_.center(i);
            for (const Shape& sh : objs_.solids) solid_[i] |= sh.sdf(c) < 0;
        }
        warnings_ = objs_.warnings;
        const Material& air = find_material("air");
        const double rho0 = s.param("ambient_density", air.density), T0 = s.param("ambient_temperature", 293.15);
        U_.assign(N, conserved(rho0, Vec<D>{}, rho0 * R_ * T0));
        Rng rng(s.seed);
        const double noise = s.param("velocity_noise", 0);
        for (std::size_t i = 0; i < N; ++i) {
            Vec<D> c = g_.center(i);
            double rho = rho0, T = T0;
            Vec<D> u{};
            for (const auto& o : objs_.fluids)
                if (o.shape.sdf(c) < 0) {
                    rho = o.density > 0 ? o.density : find_material(o.material).density;
                    T = o.temperature;
                    u = to_d<D>(o.velocity);
                }
            // Deterministic white noise seeds instabilities (Kelvin-Helmholtz, Rayleigh-Taylor) without a preferred mode.
            for (int a = 0; a < D; ++a) u[a] += static_cast<Real>(noise * rng.uniform(-1, 1));
            // Gravity: start from hydrostatic balance of each column (see hydrostatic_init).
            U_[i] = conserved(rho, u, rho * R_ * T);
        }
        if (s.param("hydrostatic", 0) != 0) hydrostatic_init();
        for (const auto& e : objs_.emitters)
            emitter_states_.push_back(conserved(e.density > 0 ? e.density : find_material(e.material).density, to_d<D>(e.velocity),
                                                (e.density > 0 ? e.density : find_material(e.material).density) * R_ * e.temperature));
        apply_emitters();
        totals0_ = totals();
    }

    std::string method() const override { return "Compressible Euler (MUSCL-Hancock + HLLC)"; }
    int dim() const override { return D; }
    double time() const override { return t_; }

    void advance(double frame_dt) override {
        auto t0 = Clock::now();
        timings_.assign(2, {"", 0.0});
        substeps_ = run_substeps(frame_dt, [&] { return stable_dt(); }, [&](double dt) { step(dt); }, cancel_, last_dt_, &warnings_);
        timings_.push_back({"total", ms_since(t0)});
    }

    Diagnostics diagnostics() const override {
        Diagnostics d;
        d.time = t_;
        d.dt = last_dt_;
        d.substeps = substeps_;
        auto [mass, energy] = totals();
        double rmin = 1e300, rmax = 0, pmax = 0, mach = 0;
        for (std::size_t i = 0; i < U_.size(); ++i) {
            if (solid_[i]) continue;
            auto [rho, u, p] = primitive(U_[i]);
            rmin = std::min(rmin, rho);
            rmax = std::max(rmax, rho);
            pmax = std::max(pmax, p);
            mach = std::max(mach, std::sqrt(length2(u)) / std::sqrt(gamma_ * p / rho));
        }
        const double cell = std::pow(dx_, D);
        d.values = {
            {"mass [kg]", mass * cell},     {"total energy [J]", energy * cell}, {"mass change [%]", 100 * (mass / totals0_.first - 1)},
            {"min density [kg/m^3]", rmin}, {"max density [kg/m^3]", rmax},      {"max pressure [Pa]", pmax},
            {"max Mach number", mach}};
        for (const auto& t : timings_)
            if (!t.first.empty()) d.timings_ms.push_back(t);
        d.warnings = warnings_;
        return d;
    }

    std::vector<FieldView> fields() const override {
        const std::size_t N = U_.size();
        for (auto* f : {&f_rho_, &f_p_, &f_T_, &f_speed_, &f_mach_, &f_schlieren_}) *f = g_.cell_field();
        for (std::size_t i = 0; i < N; ++i) {
            if (solid_[i]) continue;
            auto [rho, u, p] = primitive(U_[i]);
            f_rho_[i] = static_cast<Real>(rho);
            f_p_[i] = static_cast<Real>(p);
            f_T_[i] = static_cast<Real>(p / (rho * R_));
            f_speed_[i] = static_cast<Real>(std::sqrt(length2(u)));
            f_mach_[i] = static_cast<Real>(std::sqrt(length2(u)) / std::sqrt(gamma_ * p / rho));
        }
        // Numerical schlieren: |grad rho|, the classic way to see shocks and contact surfaces.
        for (std::size_t i = 0; i < N; ++i) {
            IVec<D> c = g_.pressure.coord(i);
            double g2 = 0;
            for (int a = 0; a < D; ++a) {
                IVec<D> p = c, m = c;
                p[a] = std::min(p[a] + 1, g_.n[a] - 1);
                m[a] = std::max(m[a] - 1, 0);
                double dr = (f_rho_[g_.pressure.index(p)] - f_rho_[g_.pressure.index(m)]) / (2 * dx_);
                g2 += dr * dr;
            }
            f_schlieren_[i] = static_cast<Real>(std::sqrt(g2));
        }
        return {view("density", "kg/m^3", f_rho_), view("pressure", "Pa", f_p_),     view("temperature", "K", f_T_),
                view("speed", "m/s", f_speed_),    view("Mach number", "", f_mach_), view("schlieren", "kg/m^4", f_schlieren_)};
    }
    std::vector<Shape> solids() const override { return objs_.solids; }
    Vec3 velocity_at(const Vec3& p3) const override {
        Vec<D> p = to_d<D>(p3);
        IVec<D> c;
        for (int a = 0; a < D; ++a) c[a] = std::clamp(static_cast<int>((p[a] - g_.lo[a]) / dx_), 0, g_.n[a] - 1);
        std::size_t i = g_.pressure.index(c);
        if (solid_[i]) return {};
        return to3(std::get<1>(primitive(U_[i])));
    }

    std::vector<ParamSpec> param_specs() const override {
        return {{"cfl", "CFL number", "", "Fraction of the stable time step (unsplit scheme: keep below 0.5)", cfl_, 0.05, 0.9, true},
                {"gamma", "Heat capacity ratio", "", "1.4 for air", gamma_, 1.01, 3, false},
                {"boundary_x", "x boundaries", "", "0 wall, 1 outflow, 2 periodic", double(bc_[0]), 0, 2, false}};
    }
    ParamResult set_param(const std::string& key, double value) override {
        for (const ParamSpec& p : param_specs()) {
            if (p.key != key) continue;
            if (!(value >= p.min && value <= p.max)) return ParamResult::OutOfRange;
            if (!p.live) return ParamResult::NeedsRestart;
            cfl_ = value;
            return ParamResult::Applied;
        }
        return ParamResult::Unknown;
    }

    void serialize(StateIO& io) override {
        io.io(t_);
        io.io(U_);
        if (io.loading() && U_.size() != g_.cells()) throw std::runtime_error("checkpoint does not match the scene");
    }

private:
    GridObjects<D> objs_;
    MacGrid<D> g_;
    std::vector<State> U_, Unew_;
    std::vector<std::array<double, NV>> W_, Wh_;  // primitives, half-step primitives
    std::array<std::vector<std::array<double, NV>>, D> slope_;
    std::array<std::vector<State>, D> flux_;  // flux through the low face of each cell along each axis
    std::vector<char> solid_;
    std::vector<State> emitter_states_;
    mutable Field<D> f_rho_, f_p_, f_T_, f_speed_, f_mach_, f_schlieren_;
    std::array<int, D> bc_{};
    Vec<D> gravity_{};
    double gamma_ = 1.4, R_ = 287.05, cfl_ = 0.4, dx_ = 0, t_ = 0, last_dt_ = 0;
    std::pair<double, double> totals0_{1, 1};
    int substeps_ = 0;
    std::vector<std::pair<std::string, double>> timings_;
    std::vector<std::string> warnings_;

    FieldView view(const char* name, const char* unit, const Field<D>& f) const {
        FieldView v;
        v.name = name;
        v.unit = unit;
        v.dim = D;
        for (int d = 0; d < D; ++d) {
            v.n[d] = f.n[d];
            v.origin[d] = f.origin[d];
        }
        v.h = f.h;
        v.data = f.data.data();
        return v;
    }

    State conserved(double rho, const Vec<D>& u, double p) const {
        State s{};
        s[0] = rho;
        double ke = 0;
        for (int a = 0; a < D; ++a) {
            s[1 + a] = rho * u[a];
            ke += 0.5 * rho * u[a] * u[a];
        }
        s[D + 1] = p / (gamma_ - 1) + ke;
        return s;
    }
    std::tuple<double, Vec<D>, double> primitive(const State& s) const {
        double rho = s[0];
        Vec<D> u;
        double ke = 0;
        for (int a = 0; a < D; ++a) {
            u[a] = static_cast<Real>(s[1 + a] / rho);
            ke += 0.5 * s[1 + a] * s[1 + a] / rho;
        }
        return {rho, u, (gamma_ - 1) * (s[D + 1] - ke)};
    }
    // Primitive vector (rho, u..., p) in double precision for the reconstruction.
    std::array<double, NV> prim(const State& s) const {
        std::array<double, NV> w;
        w[0] = s[0];
        double ke = 0;
        for (int a = 0; a < D; ++a) {
            w[1 + a] = s[1 + a] / s[0];
            ke += 0.5 * s[1 + a] * w[1 + a];
        }
        w[D + 1] = (gamma_ - 1) * (s[D + 1] - ke);
        return w;
    }
    State cons(const std::array<double, NV>& w) const {
        State s;
        s[0] = w[0];
        double ke = 0;
        for (int a = 0; a < D; ++a) {
            s[1 + a] = w[0] * w[1 + a];
            ke += 0.5 * w[0] * w[1 + a] * w[1 + a];
        }
        s[D + 1] = w[D + 1] / (gamma_ - 1) + ke;
        return s;
    }

    std::pair<double, double> totals() const {
        double m = 0, e = 0;
        for (std::size_t i = 0; i < U_.size(); ++i)
            if (!solid_[i]) {
                m += U_[i][0];
                e += U_[i][D + 1];
            }
        return {m, e};
    }

    // Column-wise hydrostatic pressure for gravity scenes: integrate dp/dy = rho g from the top down so the
    // initial state does not slosh (needed for Rayleigh-Taylor). Keeps each cell's temperature-derived pressure
    // at the top row.
    void hydrostatic_init() {
        const int up = 1;
        IVec<D> n = g_.n;
        for_each_cell<D>(n, [&](const IVec<D>& c) {
            if (c[up] != n[up] - 1) return;
            double p = std::get<2>(primitive(U_[g_.pressure.index(c)]));
            for (int j = n[up] - 1; j >= 0; --j) {
                IVec<D> k = c;
                k[up] = j;
                std::size_t i = g_.pressure.index(k);
                auto [rho, u, p_old] = primitive(U_[i]);
                (void)p_old;
                if (j < n[up] - 1) {
                    IVec<D> above = k;
                    above[up] += 1;
                    double rho_above = U_[g_.pressure.index(above)][0];
                    p += 0.5 * (rho + rho_above) * -gravity_[up] * dx_;
                }
                U_[i] = conserved(rho, u, p);
            }
        });
    }

    void apply_emitters() {
        for (std::size_t e = 0; e < objs_.emitters.size(); ++e)
            for (std::size_t i = 0; i < U_.size(); ++i)
                if (!solid_[i] && objs_.emitters[e].shape.sdf(g_.center(i)) < 0) U_[i] = emitter_states_[e];
    }

    double stable_dt() const {
        double smax = 1e-12;
        for (std::size_t i = 0; i < U_.size(); ++i) {
            if (solid_[i]) continue;
            auto w = prim(U_[i]);
            double c = std::sqrt(gamma_ * std::max(w[D + 1], 1e-12) / w[0]), s = 0;
            for (int a = 0; a < D; ++a) s += std::abs(w[1 + a]) + c;  // unsplit: the sum of the directional rates
            smax = std::max(smax, s);
        }
        return cfl_ * dx_ / smax;
    }

    // Neighbour along axis a (s = +-1) as a primitive state, applying boundary and solid ghost rules.
    std::array<double, NV> neighbour(const std::vector<std::array<double, NV>>& W, std::size_t i, IVec<D> c, int a, int s) const {
        c[a] += s;
        bool outside = c[a] < 0 || c[a] >= g_.n[a];
        if (outside && bc_[a] == Periodic) {
            c[a] = (c[a] + g_.n[a]) % g_.n[a];
            outside = false;
        }
        if (!outside) {
            std::size_t j = g_.pressure.index(c);
            if (!solid_[j]) return W[j];
        } else if (bc_[a] == Outflow) {
            return W[i];
        }
        std::array<double, NV> m = W[i];  // wall or solid: mirror the normal velocity
        m[1 + a] = -m[1 + a];
        return m;
    }

    static double limited(double dl, double dr) {  // monotonized central
        if (dl * dr <= 0) return 0;
        double s = dl > 0 ? 1 : -1;
        return s * std::min({0.5 * std::abs(dl + dr), 2 * std::abs(dl), 2 * std::abs(dr)});
    }

    // Physical flux along axis a of primitive state w.
    State flux(const std::array<double, NV>& w, int a) const {
        State f;
        double rho = w[0], un = w[1 + a], p = w[D + 1], ke = 0;
        for (int b = 0; b < D; ++b) ke += 0.5 * rho * w[1 + b] * w[1 + b];
        double E = p / (gamma_ - 1) + ke;
        f[0] = rho * un;
        for (int b = 0; b < D; ++b) f[1 + b] = rho * un * w[1 + b] + (b == a ? p : 0);
        f[D + 1] = (E + p) * un;
        return f;
    }

    // HLLC flux (Toro, Spruce & Speares 1994) with Davis wave-speed estimates.
    State hllc(const std::array<double, NV>& L, const std::array<double, NV>& R, int a) const {
        double rl = L[0], rr = R[0], ul = L[1 + a], ur = R[1 + a], pl = L[D + 1], pr = R[D + 1];
        double cl = std::sqrt(gamma_ * pl / rl), cr = std::sqrt(gamma_ * pr / rr);
        double sl = std::min(ul - cl, ur - cr), sr = std::max(ul + cl, ur + cr);
        if (sl >= 0) return flux(L, a);
        if (sr <= 0) return flux(R, a);
        double ss = (pr - pl + rl * ul * (sl - ul) - rr * ur * (sr - ur)) / (rl * (sl - ul) - rr * (sr - ur));
        auto star = [&](const std::array<double, NV>& w, double sk) {
            double rho = w[0], un = w[1 + a], p = w[D + 1], ke = 0;
            for (int b = 0; b < D; ++b) ke += 0.5 * rho * w[1 + b] * w[1 + b];
            double E = p / (gamma_ - 1) + ke, k = rho * (sk - un) / (sk - ss);
            State u;
            u[0] = k;
            for (int b = 0; b < D; ++b) u[1 + b] = k * (b == a ? ss : w[1 + b]);
            u[D + 1] = k * (E / rho + (ss - un) * (ss + p / (rho * (sk - un))));
            return u;
        };
        const auto& W = ss >= 0 ? L : R;
        double sk = ss >= 0 ? sl : sr;
        State f = flux(W, a), us = star(W, sk), u = cons(W);
        for (int v = 0; v < NV; ++v) f[v] += sk * (us[v] - u[v]);
        return f;
    }

    void step(double dt) {
        auto t0 = Clock::now();
        const std::size_t N = U_.size();
        W_.resize(N);
        Wh_.resize(N);
        parallel_for(0, N, [&](std::size_t i) { W_[i] = prim(U_[i]); });
        // 1) Limited slopes and the Hancock half-step predictor in primitive variables.
        for (int a = 0; a < D; ++a) slope_[a].resize(N);
        parallel_for(0, N, [&](std::size_t i) {
            if (solid_[i]) return;
            IVec<D> c = g_.pressure.coord(i);
            const auto& w = W_[i];
            std::array<double, NV> dw{};
            for (int a = 0; a < D; ++a) {
                auto wm = neighbour(W_, i, c, a, -1), wp = neighbour(W_, i, c, a, +1);
                for (int v = 0; v < NV; ++v) slope_[a][i][v] = limited(w[v] - wm[v], wp[v] - w[v]);
                const auto& s = slope_[a][i];
                double rho = w[0], un = w[1 + a], p = w[D + 1];
                dw[0] += un * s[0] + rho * s[1 + a];
                for (int b = 0; b < D; ++b) dw[1 + b] += un * s[1 + b] + (b == a ? s[D + 1] / rho : 0);
                dw[D + 1] += un * s[D + 1] + gamma_ * p * s[1 + a];
            }
            for (int v = 0; v < NV; ++v) Wh_[i][v] = w[v] - 0.5 * dt / dx_ * dw[v];
            Wh_[i][0] = std::max(Wh_[i][0], 1e-10);
            Wh_[i][D + 1] = std::max(Wh_[i][D + 1], 1e-10);
        });
        // 2) Fluxes through every cell's low face (and the domain's high faces via the ghost rules).
        for (int a = 0; a < D; ++a) {
            flux_[a].resize(N);
            parallel_for(0, N, [&](std::size_t i) {
                IVec<D> c = g_.pressure.coord(i);
                flux_[a][i] = face_flux(i, c, a);
            });
        }
        timings_[0] = {"fluxes", timings_[0].second + ms_since(t0)};
        t0 = Clock::now();
        // 3) Conservative update, gravity source, floors.
        Unew_ = U_;
        parallel_for(0, N, [&](std::size_t i) {
            if (solid_[i]) return;
            IVec<D> c = g_.pressure.coord(i);
            State& u = Unew_[i];
            for (int a = 0; a < D; ++a) {
                const State& fl = flux_[a][i];
                State fr = high_flux(i, c, a);
                for (int v = 0; v < NV; ++v) u[v] -= dt / dx_ * (fr[v] - fl[v]);
            }
            for (int a = 0; a < D; ++a) {
                u[1 + a] += dt * U_[i][0] * gravity_[a];
                u[D + 1] += dt * U_[i][1 + a] * gravity_[a];
            }
            u[0] = std::max(u[0], 1e-10);
            auto w = prim(u);
            if (w[D + 1] < 1e-10) {
                w[D + 1] = 1e-10;
                u = cons(w);
            }
        });
        U_.swap(Unew_);
        apply_emitters();
        timings_[1] = {"update", timings_[1].second + ms_since(t0)};
        t_ += dt;
    }

    // Reconstructed face states from the half-step primitives: left cell's high side, right cell's low side.
    std::array<double, NV> face_state(std::size_t i, int a, double side) const {
        std::array<double, NV> w = Wh_[i];
        for (int v = 0; v < NV; ++v) w[v] += side * 0.5 * slope_[a][i][v];
        w[0] = std::max(w[0], 1e-10);
        w[D + 1] = std::max(w[D + 1], 1e-10);
        return w;
    }
    // Flux between (c - e_a) and c. A missing or solid side uses the mirror/outflow ghost of the other.
    State face_flux(std::size_t i, IVec<D> c, int a) const {
        IVec<D> l = c;
        l[a] -= 1;
        bool lo_out = l[a] < 0;
        if (lo_out && bc_[a] == Periodic) {
            l[a] += g_.n[a];
            lo_out = false;
        }
        bool has_l = !lo_out && !solid_[g_.pressure.index(l)], has_r = !solid_[i];
        if (!has_l && !has_r) return State{};
        std::array<double, NV> L, R;
        if (has_r) R = face_state(i, a, -1);
        if (has_l) L = face_state(g_.pressure.index(l), a, +1);
        if (!has_l) L = ghost(R, a, lo_out);
        if (!has_r) R = ghost(L, a, false);
        return hllc(L, R, a);
    }
    State high_flux(std::size_t i, IVec<D> c, int a) const {
        IVec<D> r = c;
        r[a] += 1;
        if (r[a] < g_.n[a]) return flux_[a][g_.pressure.index(r)];
        if (bc_[a] == Periodic) {
            r[a] = 0;
            return flux_[a][g_.pressure.index(r)];
        }
        std::array<double, NV> L = face_state(i, a, +1);
        return hllc(L, ghost(L, a, true), a);
    }
    std::array<double, NV> ghost(const std::array<double, NV>& w, int a, bool domain_side) const {
        if (domain_side && bc_[a] == Outflow) return w;
        std::array<double, NV> m = w;
        m[1 + a] = -m[1 + a];
        return m;
    }
};

}  // namespace

std::unique_ptr<Solver> make_euler(const SceneSetup& s) {
    if (s.dim == 2) return std::make_unique<EulerSolver<2>>(s);
    if (s.dim == 3) return std::make_unique<EulerSolver<3>>(s);
    throw std::invalid_argument("dim must be 2 or 3");
}

}  // namespace fx
