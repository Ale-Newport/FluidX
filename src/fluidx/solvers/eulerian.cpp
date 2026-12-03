// Eulerian liquid on a MAC grid: the free surface is the zero level set of a signed distance field
// (Osher & Sethian 1988; Foster & Fedkiw 2001 without marker particles).
//  - semi-Lagrangian (RK2 backtrace) advection of velocity and level set,
//  - ghost-fluid pressure projection shared with the other grid solvers,
//  - fast-sweeping redistancing (Zhao 2005),
//  - a global volume correction that offsets the level set to cancel the volume advection loses.
// Equations: docs/SOLVERS.md#eulerian-level-set-liquid.
#include <chrono>
#include <numbers>

#include "fluidx/solvers/mac_grid.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace fx {
namespace {

using Clock = std::chrono::steady_clock;
double ms_since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

template <int D>
class EulerianSolver final : public Solver {
public:
    explicit EulerianSolver(const SceneSetup& s) : objs_(s, "Eulerian liquid") {
        g_.init(s.lo<D>(), s.hi<D>(), s.resolution);
        dx_ = g_.dx;
        eps_ = Real(1.5) * dx_;
        gravity_ = s.g<D>();
        cfl_ = static_cast<Real>(std::clamp(s.param("cfl", 1.0), 0.05, 5.0));
        volume_correction_ = s.param("volume_correction", 1.0) != 0;
        const SceneObject* first = !objs_.fluids.empty() ? &objs_.fluids[0] : !objs_.emitters.empty() ? &objs_.emitters[0] : nullptr;
        rho_ = find_material(first ? first->material : "water").density;
        warnings_ = objs_.warnings;
        g_.set_solids(objs_.solids, objs_.solid_velocity);
        phi_ = g_.cell_field(1e6f);
        for (const auto& o : objs_.fluids) {
            for (std::size_t i = 0; i < phi_.size(); ++i) phi_[i] = std::min(phi_[i], o.shape.sdf(g_.center(i)));
            for (int a = 0; a < D; ++a)
                for (std::size_t f = 0; f < g_.u[a].size(); ++f)
                    if (o.shape.sdf(g_.u[a].position(g_.u[a].coord(f))) < 0) g_.u[a][f] = o.velocity[a];
        }
        redistance();
        target_volume_ = volume();
    }

    std::string method() const override { return "Eulerian level-set liquid"; }
    int dim() const override { return D; }
    double time() const override { return t_; }

    void advance(double frame_dt) override {
        auto t0 = Clock::now();
        timings_.assign(4, {"", 0.0});
        substeps_ = run_substeps(
            frame_dt,
            [&] {
                Real umax = 0;
                for (int a = 0; a < D; ++a) umax = std::max(umax, g_.u[a].max_abs());
                return static_cast<double>(cfl_ * dx_ / (umax + std::sqrt(length(gravity_) * dx_)));
            },
            [&](double dt) { step(static_cast<Real>(dt)); }, cancel_, last_dt_, &warnings_);
        timings_.push_back({"total", ms_since(t0)});
    }

    Diagnostics diagnostics() const override {
        Diagnostics d;
        d.time = t_;
        d.dt = last_dt_;
        d.substeps = substeps_;
        const double cell = std::pow(dx_, D);
        double ke = 0, pe = 0, mass = 0;
        for (std::size_t i = 0; i < phi_.size(); ++i) {
            double m = rho_ * cell * heaviside(i);
            if (m == 0) continue;
            Vec<D> c = g_.center(i);
            ke += 0.5 * m * length2(g_.velocity(c));
            pe -= m * dot(gravity_, c - g_.lo);
            mass += m;
        }
        double v = volume();
        const char* vol = D == 2 ? "liquid area [m^2]" : "liquid volume [m^3]";
        d.values = {{"mass [kg]", mass},
                    {vol, v},
                    {"volume error [%]", target_volume_ > 0 ? 100 * (v / target_volume_ - 1) : 0},
                    {"kinetic energy [J]", ke},
                    {"potential energy [J]", pe},
                    {"total mechanical energy [J]", ke + pe},
                    {"max speed [m/s]", max_speed()},
                    {"max pressure [Pa]", g_.pressure.max_abs()},
                    {"pressure iterations", g_.last.iterations},
                    {"divergence residual [1/s]", g_.last.residual}};
        for (const auto& t : timings_)
            if (!t.first.empty()) d.timings_ms.push_back(t);
        d.warnings = warnings_;
        return d;
    }

    std::vector<FieldView> fields() const override {
        speed_ = g_.cell_field();
        for (std::size_t i = 0; i < speed_.size(); ++i) speed_[i] = length(g_.velocity(g_.center(i)));
        return {view("level set", "m", phi_), view("pressure", "Pa", g_.pressure), view("speed", "m/s", speed_)};
    }
    std::vector<Shape> solids() const override { return objs_.solids; }
    Vec3 velocity_at(const Vec3& p) const override { return to3(g_.velocity(to_d<D>(p))); }

    std::vector<ParamSpec> param_specs() const override {
        return {{"cfl", "CFL number", "", "Grid cells the flow may cross per substep", cfl_, 0.05, 5, true},
                {"volume_correction", "Volume correction", "", "1 = offset the level set to conserve liquid volume",
                 volume_correction_ ? 1.0 : 0.0, 0, 1, true}};
    }
    ParamResult set_param(const std::string& key, double value) override {
        if (key == "cfl") {
            if (!(value >= 0.05 && value <= 5)) return ParamResult::OutOfRange;
            cfl_ = static_cast<Real>(value);
            return ParamResult::Applied;
        }
        if (key == "volume_correction") {
            if (!(value >= 0 && value <= 1)) return ParamResult::OutOfRange;
            volume_correction_ = value != 0;
            return ParamResult::Applied;
        }
        return ParamResult::Unknown;
    }

    void serialize(StateIO& io) override {
        io.io(t_);
        io.io(target_volume_);
        io.io(emitted_volume_);
        io.io(phi_.data);
        for (int a = 0; a < D; ++a) io.io(g_.u[a].data);
        objs_.serialize(io);
        if (io.loading()) {
            bool ok = phi_.data.size() == g_.cells();
            for (int a = 0; a < D; ++a) ok &= g_.u[a].data.size() == g_.u[a].size();
            if (!ok) throw std::runtime_error("checkpoint does not match the scene");
            g_.set_solids(objs_.solids, objs_.solid_velocity);
        }
    }

private:
    GridObjects<D> objs_;
    MacGrid<D> g_;
    Field<D> phi_;
    mutable Field<D> speed_;
    Vec<D> gravity_{};
    Real dx_ = 0, eps_ = 0, rho_ = 1000, cfl_ = 1;
    bool volume_correction_ = true;
    double target_volume_ = 0, emitted_volume_ = 0, t_ = 0, last_dt_ = 0;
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

    // Smoothed liquid fraction of cell i (0 inside solids).
    double heaviside(std::size_t i) const {
        if (g_.solid_phi[i] <= 0) return 0;
        double p = phi_[i];
        if (p <= -eps_) return 1;
        if (p >= eps_) return 0;
        return 0.5 * (1 - p / eps_ - std::sin(std::numbers::pi * p / eps_) / std::numbers::pi);
    }
    double volume() const {
        double v = 0;
        for (std::size_t i = 0; i < phi_.size(); ++i) v += heaviside(i);
        return v * std::pow(dx_, D);
    }
    double max_speed() const {
        double m = 0;
        for (std::size_t i = 0; i < phi_.size(); ++i)
            if (phi_[i] < 0) m = std::max(m, static_cast<double>(length(g_.velocity(g_.center(i)))));
        return m;
    }

    void step(Real dt) {
        auto t0 = Clock::now();
        if (objs_.moving()) {
            objs_.move(dt);
            g_.set_solids(objs_.solids, objs_.solid_velocity);
        }
        g_.advect(phi_, dt);
        g_.advect_velocity(dt);
        for (int a = 0; a < D; ++a)
            if (gravity_[a] != 0)
                for (Real& uf : g_.u[a].data) uf += gravity_[a] * dt;
        timings_[0] = {"advection", timings_[0].second + ms_since(t0)};
        t0 = Clock::now();

        // Emitters add liquid moving at their velocity; sinks remove it. Both move the volume target.
        if (!objs_.emitters.empty() || !objs_.sinks.empty()) {
            double before = volume();
            for (const auto& e : objs_.emitters) {
                for (std::size_t i = 0; i < phi_.size(); ++i) phi_[i] = std::min(phi_[i], e.shape.sdf(g_.center(i)));
                for (int a = 0; a < D; ++a)
                    for (std::size_t f = 0; f < g_.u[a].size(); ++f)
                        if (e.shape.sdf(g_.u[a].position(g_.u[a].coord(f))) < 0) g_.u[a][f] = e.velocity[a];
            }
            for (const auto& s : objs_.sinks)
                for (std::size_t i = 0; i < phi_.size(); ++i) phi_[i] = std::max(phi_[i], -s.shape.sdf(g_.center(i)));
            double change = volume() - before;
            target_volume_ += change;
            emitted_volume_ += change;
        }
        redistance();
        if (volume_correction_) correct_volume();
        timings_[1] = {"level set", timings_[1].second + ms_since(t0)};
        t0 = Clock::now();
        g_.project(dt, rho_, &phi_);
        g_.extrapolate(static_cast<int>(std::ceil(cfl_)) + 3);
        timings_[2] = {"pressure", timings_[2].second + ms_since(t0)};
        t_ += dt;
    }

    // Offsets phi by (V - V_target) / interface area: the cheapest correction that keeps volume constant.
    void correct_volume() {
        for (int it = 0; it < 2; ++it) {
            double area = 0;
            for (std::size_t i = 0; i < phi_.size(); ++i) {
                double p = phi_[i];
                if (g_.solid_phi[i] > 0 && std::abs(p) < eps_) area += 0.5 / eps_ * (1 + std::cos(std::numbers::pi * p / eps_));
            }
            area *= std::pow(dx_, D);
            if (area <= 0) return;
            Real shift = static_cast<Real>((volume() - target_volume_) / area);
            shift = std::clamp(shift, -Real(0.5) * dx_, Real(0.5) * dx_);
            for (Real& p : phi_.data) p += shift;
        }
    }

    // Fast sweeping (Zhao 2005): fix distances next to the interface, then Gauss-Seidel sweeps in all 2^D
    // orderings solving the upwind Eikonal update |grad phi| = 1.
    void redistance() {
        const std::size_t N = phi_.size();
        std::vector<Real> dist(N, 1e6f);
        std::vector<char> fixed(N, 0);
        for (std::size_t i = 0; i < N; ++i) {
            IVec<D> c = phi_.coord(i);
            for (int a = 0; a < D; ++a)
                for (int s = -1; s <= 1; s += 2) {
                    IVec<D> nb = c;
                    nb[a] += s;
                    if (!phi_.inside(nb)) continue;
                    Real pj = phi_.at(nb);
                    if ((phi_[i] < 0) != (pj < 0)) {
                        dist[i] = std::min(dist[i], dx_ * phi_[i] / (phi_[i] - pj));
                        fixed[i] = 1;
                    }
                }
        }
        for (int sweep = 0; sweep < (1 << D); ++sweep)
            for_each_cell<D>(phi_.n, [&](IVec<D> c) {
                for (int d = 0; d < D; ++d)
                    if ((sweep >> d) & 1) c[d] = phi_.n[d] - 1 - c[d];
                std::size_t i = phi_.index(c);
                if (fixed[i]) return;
                std::array<Real, D> m;
                for (int a = 0; a < D; ++a) {
                    m[a] = 1e6f;
                    for (int s = -1; s <= 1; s += 2) {
                        IVec<D> nb = c;
                        nb[a] += s;
                        if (phi_.inside(nb)) m[a] = std::min(m[a], dist[phi_.index(nb)]);
                    }
                }
                std::sort(m.begin(), m.end());
                Real u = m[0] + dx_;
                if (u > m[1]) u = (m[0] + m[1] + std::sqrt(std::max(Real(0), 2 * dx_ * dx_ - (m[0] - m[1]) * (m[0] - m[1])))) / 2;
                if constexpr (D == 3) {
                    if (u > m[2]) {
                        Real s = m[0] + m[1] + m[2], q = m[0] * m[0] + m[1] * m[1] + m[2] * m[2] - dx_ * dx_;
                        u = (s + std::sqrt(std::max(Real(0), s * s - 3 * q))) / 3;
                    }
                }
                dist[i] = std::min(dist[i], u);
            });
        for (std::size_t i = 0; i < N; ++i) phi_[i] = phi_[i] < 0 ? -dist[i] : dist[i];
    }
};

}  // namespace

std::unique_ptr<Solver> make_eulerian(const SceneSetup& s) {
    if (s.dim == 2) return std::make_unique<EulerianSolver<2>>(s);
    if (s.dim == 3) return std::make_unique<EulerianSolver<3>>(s);
    throw std::invalid_argument("dim must be 2 or 3");
}

}  // namespace fx
