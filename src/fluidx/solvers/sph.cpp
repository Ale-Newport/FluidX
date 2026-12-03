// Weakly compressible SPH (Becker & Teschner 2007) with
//  - multi-fluid number-density formulation (Solenthaler & Pajarola 2008),
//  - Akinci et al. 2012 boundary particles for walls, obstacles and two-way rigid coupling,
//  - Morris et al. 1997 laminar viscosity + optional Monaghan artificial viscosity,
//  - cohesion-based surface tension (Akinci et al. 2013 kernel),
//  - SPH heat conduction (Cleary & Monaghan 1999) with temperature-dependent viscosity.
// Equations and limits: docs/SOLVERS.md#sph.
#include <chrono>
#include <cmath>

#include "fluidx/solvers/kernels.hpp"
#include "fluidx/solvers/particle_common.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace fx {
namespace {

using Clock = std::chrono::steady_clock;
double ms_since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

template <int D>
class SphSolver final : public Solver {
public:
    explicit SphSolver(const SceneSetup& s) : K_(s.resolution), C_(2 * s.resolution) {
        ps_.init(s);
        h_ = s.resolution;
        // Rest number density of a full lattice; particle volume follows from it so rest density is exact.
        Real delta0 = 0;
        IVec<D> n{};
        n.fill(5);
        for_each_cell<D>(n, [&](const IVec<D>& c) {
            Vec<D> r;
            for (int d = 0; d < D; ++d) r[d] = static_cast<Real>(c[d] - 2) * h_;
            delta0 += K_.W(length(r));
        });
        delta0_ = delta0;
        ps_.volume = 1 / delta0;

        gamma_ = static_cast<Real>(s.param("eos_exponent", 7));
        alpha_ = static_cast<Real>(s.param("artificial_viscosity", 0.02));
        cfl_ = static_cast<Real>(s.param("cfl", 0.4));
        wall_friction_ = static_cast<Real>(s.param("wall_friction", 0.5));
        st_scale_ = static_cast<Real>(s.param("surface_tension_scale", 1));
        visc_T_ = static_cast<Real>(s.param("viscosity_temperature_coeff", 0));
        ambient_T_ = static_cast<Real>(s.param("ambient_temperature", 293.15));
        ambient_h_ = static_cast<Real>(s.param("ambient_heat_transfer", 0));
        // Sound speed: ten times the largest expected flow speed keeps density errors near 1%.
        Real height = 0;
        Real vmax = 0;
        for (std::size_t i = 0; i < ps_.size(); ++i) {
            height = std::max(height, ps_.x[i][1] - ps_.lo[1]);
            vmax = std::max(vmax, length(ps_.v[i]));
        }
        for (const auto& e : ps_.emitters) {
            vmax = std::max(vmax, length(e.velocity));
            for (const auto& p : e.slots) height = std::max(height, p[1] - ps_.lo[1]);
        }
        Real g = length(ps_.gravity);
        Real vref = std::max({std::sqrt(2 * g * height), vmax, Real(0.1)});
        c_ = static_cast<Real>(s.param("sound_speed", 10 * vref));
        resize_scratch();
        ps_.compact_extra = [this](const std::vector<char>& keep) {
            auto f = [&](auto& arr) {
                std::size_t w = 0;
                for (std::size_t i = 0; i < arr.size(); ++i)
                    if (keep[i]) arr[w++] = arr[i];
                arr.resize(w);
            };
            f(rho_);
            f(p_);
            f(a_);
            f(dT_);
            f(omega_);
        };
        compute_density();
    }

    std::string method() const override { return "SPH (weakly compressible)"; }
    int dim() const override { return D; }
    double time() const override { return t_; }

    void advance(double frame_dt) override {
        auto t0 = Clock::now();
        timings_.assign(4, {"", 0.0});
        warnings_ = ps_.warnings;
        substeps_ = run_substeps(
            frame_dt, [&] { return stable_dt(); }, [&](double dt) { substep(static_cast<Real>(dt)); }, cancel_, last_dt_, &warnings_);
        timings_.push_back({"total", ms_since(t0)});
    }

    Diagnostics diagnostics() const override {
        Diagnostics d;
        d.time = t_;
        d.dt = last_dt_;
        d.substeps = substeps_;
        double err_sum = 0, err_max = 0, pmax = 0;
        std::size_t interior = 0;
        for (std::size_t i = 0; i < ps_.size(); ++i) {
            double e = rho_[i] / ps_.rest_density(i) - 1;
            pmax = std::max(pmax, static_cast<double>(p_[i]));
            if (e > -0.05) {
                err_sum += std::abs(e);
                err_max = std::max(err_max, std::abs(e));
                ++interior;
            }
        }
        double ke = ps_.kinetic_energy(), pe = ps_.potential_energy();
        d.values = {{"particles", static_cast<double>(ps_.size())},
                    {"mass [kg]", ps_.total_mass()},
                    {"kinetic energy [J]", ke},
                    {"potential energy [J]", pe},
                    {"total mechanical energy [J]", ke + pe},
                    {"max speed [m/s]", ps_.max_speed()},
                    {"mean density error [%]", interior ? 100 * err_sum / static_cast<double>(interior) : 0},
                    {"max density error [%]", 100 * err_max},
                    {"max pressure [Pa]", pmax},
                    {"sound speed [m/s]", c_},
                    {"emitted mass [kg]", ps_.emitted_mass},
                    {"removed mass [kg]", ps_.removed_mass},
                    {"rigid bodies", static_cast<double>(ps_.bodies.size())}};
        for (std::size_t b = 0; b < ps_.bodies.size(); ++b) {
            d.values.push_back({"body " + std::to_string(b) + " height [m]", ps_.bodies[b].x()[1]});
            d.values.push_back({"body " + std::to_string(b) + " speed [m/s]", length(ps_.bodies[b].v)});
        }
        for (const auto& t : timings_)
            if (!t.first.empty()) d.timings_ms.push_back(t);
        d.warnings = warnings_;
        return d;
    }

    std::vector<ParticleView> particles() const override {
        ParticleView pv;
        pv.name = "fluid";
        pv.count = ps_.size();
        pv.dim = D;
        pv.positions = ps_.x.empty() ? nullptr : ps_.x[0].v.data();
        pv.velocities = ps_.v.empty() ? nullptr : ps_.v[0].v.data();
        pv.radius = h_ * Real(0.5);
        pv.material = ps_.mat.data();
        for (const Material& m : ps_.materials) pv.palette.push_back(m.color);
        speed_.resize(ps_.size());
        for (std::size_t i = 0; i < ps_.size(); ++i) speed_[i] = length(ps_.v[i]);
        pv.scalars = {{"speed", "m/s", speed_.data()},
                      {"density", "kg/m^3", rho_.data()},
                      {"pressure", "Pa", p_.data()},
                      {"temperature", "K", ps_.T.data()},
                      {"vorticity", "1/s", omega_.data()}};
        std::vector<ParticleView> out{pv};
        if (show_boundary_) {
            ParticleView b;
            b.name = "boundary";
            b.count = ps_.bx.size();
            b.dim = D;
            b.positions = ps_.bx.empty() ? nullptr : ps_.bx[0].v.data();
            b.radius = h_ * Real(0.5);
            out.push_back(b);
        }
        return out;
    }

    std::vector<Shape> solids() const override {
        std::vector<Shape> s = ps_.statics;
        for (const auto& b : ps_.bodies) s.push_back(b.shape);
        return s;
    }

    Vec3 velocity_at(const Vec3& p3) const override {
        Vec<D> p = to_d<D>(p3);
        Vec<D> u{};
        Real wsum = 0;
        ps_.grid.for_each_candidate(p, [&](std::uint32_t j) {
            if (j >= ps_.size()) return;
            Real w = K_.W(length(p - ps_.x[j]));
            u += ps_.v[j] * w;
            wsum += w;
        });
        return wsum > 0 ? to3(u / wsum) : Vec3{};
    }

    std::vector<ParamSpec> param_specs() const override {
        return {{"sound_speed", "Speed of sound", "m/s", "Numerical speed of sound; higher = less compressible but smaller time steps", c_,
                 1, 1000, true},
                {"artificial_viscosity", "Artificial viscosity", "", "Monaghan alpha; stabilizes splashes, adds numerical damping", alpha_,
                 0, 1, true},
                {"wall_friction", "Wall friction", "", "0 = free slip, 1 = no slip", wall_friction_, 0, 1, true},
                {"surface_tension_scale", "Surface tension scale", "", "Multiplier on material surface tension (cohesion model)", st_scale_,
                 0, 100, true},
                {"cfl", "CFL number", "", "Time-step safety factor", cfl_, 0.05, 1, true},
                {"viscosity_temperature_coeff", "Viscosity temperature coefficient", "1/K",
                 "mu(T) = mu0 exp(b (T0 - T)); lava stiffens as it cools", visc_T_, 0, 0.1, true},
                {"ambient_heat_transfer", "Surface heat transfer", "W/(m^2 K)", "Newton cooling of free-surface particles", ambient_h_, 0,
                 1e4, true},
                {"show_boundary", "Show boundary particles", "", "Render wall/obstacle samples", show_boundary_ ? 1.0 : 0.0, 0, 1, true}};
    }

    ParamResult set_param(const std::string& key, double value) override {
        auto set = [&](Real& field, double lo, double hi) {
            if (!(value >= lo && value <= hi)) return ParamResult::OutOfRange;
            field = static_cast<Real>(value);
            return ParamResult::Applied;
        };
        if (key == "sound_speed") return set(c_, 1, 1000);
        if (key == "artificial_viscosity") return set(alpha_, 0, 1);
        if (key == "wall_friction") return set(wall_friction_, 0, 1);
        if (key == "surface_tension_scale") return set(st_scale_, 0, 100);
        if (key == "cfl") return set(cfl_, 0.05, 1);
        if (key == "viscosity_temperature_coeff") return set(visc_T_, 0, 0.1);
        if (key == "ambient_heat_transfer") return set(ambient_h_, 0, 1e4);
        if (key == "show_boundary") {
            show_boundary_ = value > 0.5;
            return ParamResult::Applied;
        }
        if (key == "gravity_y") {
            ps_.gravity[1] = static_cast<Real>(value);
            return ParamResult::Applied;
        }
        return ParamResult::Unknown;
    }

    void serialize(StateIO& io) override {
        ps_.serialize(io);
        io.io(t_);
        if (io.loading()) {
            resize_scratch();
            ps_.build_grids(K_.support(), true);
            compute_density();
        }
    }

private:
    Real viscosity(std::size_t i) const {
        const Material& m = ps_.materials[ps_.mat[i]];
        if (visc_T_ == 0) return m.viscosity;
        return m.viscosity * std::min(Real(1e4), std::exp(visc_T_ * (m.temperature - ps_.T[i])));
    }

    void resize_scratch() {
        std::size_t n = ps_.size();
        rho_.resize(n);
        p_.resize(n);
        a_.resize(n);
        dT_.resize(n);
        omega_.resize(n);
    }

    double stable_dt() const {
        Real vmax = static_cast<Real>(ps_.max_speed());
        Real amax =
            static_cast<Real>(parallel_max<double>(0, a_.size(), 0.0, [&](std::size_t i) { return static_cast<double>(length(a_[i])); }));
        Real dt = cfl_ * h_ / (c_ + vmax);
        if (amax > 0) dt = std::min(dt, Real(0.25) * std::sqrt(h_ / amax));
        Real nu_max = 0, kappa_max = 0;
        for (std::size_t i = 0; i < ps_.size(); i += 1) {
            const Material& m = ps_.materials[ps_.mat[i]];
            nu_max = std::max(nu_max, viscosity(i) / m.density);
            kappa_max = std::max(kappa_max, m.conductivity / (m.density * m.heat_capacity));
        }
        if (nu_max > 0) dt = std::min(dt, Real(0.125) * h_ * h_ / nu_max);
        if (kappa_max > 0 && has_heat_) dt = std::min(dt, Real(0.1) * h_ * h_ / kappa_max);
        return std::max(dt, Real(1e-7));
    }

    void compute_density() {
        const std::size_t n = ps_.size();
        bool moving = !ps_.bodies.empty();
        ps_.build_grids(K_.support(), moving);
        parallel_for(0, n, [&](std::size_t i) {
            Real delta = 0;
            const Real s2 = K_.support() * K_.support();
            ps_.grid.for_each_candidate(ps_.x[i], [&](std::uint32_t j) {
                Real r2 = length2(ps_.x[i] - ps_.x[j]);
                if (r2 < s2) delta += K_.W(std::sqrt(r2));
            });
            ps_.bgrid.for_each_candidate(ps_.x[i], [&](std::uint32_t b) {
                Real r2 = length2(ps_.x[i] - ps_.bx[b]);
                if (r2 < s2) delta += ps_.bpsi[b] * K_.W(std::sqrt(r2));
            });
            Real rho0 = ps_.rest_density(i);
            rho_[i] = rho0 * delta / delta0_;
            Real ratio = std::max(Real(1), rho_[i] / rho0);
            p_[i] = rho0 * c_ * c_ / gamma_ * (std::pow(ratio, gamma_) - 1);
        });
    }

    void substep(Real dt) {
        auto t0 = Clock::now();
        compute_density();
        timings_[0] = {"neighbors+density", timings_[0].second + ms_since(t0)};
        t0 = Clock::now();
        const std::size_t n = ps_.size();
        const Real eta2 = Real(0.01) * h_ * h_;
        has_heat_ = false;
        for (Real bt : ps_.bT)
            if (!std::isnan(bt)) {
                has_heat_ = true;
                break;
            }
        if (ambient_h_ > 0) has_heat_ = true;
        const Real support = K_.support();
        const Real nominal_volume = ps_.volume;

        parallel_for(
            0, n,
            [&](std::size_t i) {
                const Vec<D>& xi = ps_.x[i];
                const Vec<D>& vi = ps_.v[i];
                const Material& mi = ps_.materials[ps_.mat[i]];
                const Real rho_i = rho_[i], m_i = ps_.mass(i), mu_i = viscosity(i);
                Vec<D> acc = ps_.gravity;
                Real dTi = 0;
                Vec3 curl3{};
                Real delta_i = rho_i / m_i;
                ps_.grid.for_each_candidate(xi, [&](std::uint32_t j) {
                    if (j == i) return;
                    Vec<D> xij = xi - ps_.x[j];
                    Real r2 = length2(xij);
                    if (r2 >= support * support) return;
                    Real r = std::sqrt(r2);
                    Vec<D> gW = K_.gradW(xij, r);
                    const Material& mj = ps_.materials[ps_.mat[j]];
                    Real m_j = ps_.mass(j), rho_j = rho_[j];
                    Real delta_j = rho_j / m_j;
                    // Pressure (number-density form handles density ratios between fluids).
                    acc -= gW * ((p_[i] / (delta_i * delta_i) + p_[j] / (delta_j * delta_j)) / m_i);
                    Vec<D> vij = vi - ps_.v[j];
                    Real xv = dot(xij, vij);
                    Real Vj = m_j / rho_j;
                    // Laminar viscosity (Morris 1997).
                    acc += vij * (Vj * (mu_i + viscosity(j)) / rho_i * dot(xij, gW) / (r * r + eta2));
                    // Artificial viscosity (Monaghan 1992), only for approaching pairs.
                    if (alpha_ > 0 && xv < 0) {
                        Real mu = h_ * xv / (r * r + eta2);
                        Real pij = -alpha_ * c_ * mu / (Real(0.5) * (rho_i + rho_j));
                        acc -= gW * (m_j * pij);
                    }
                    // Cohesion surface tension: a ~ sigma / (rho h^2) per neighbour, symmetric in i, j.
                    Real sigma = Real(0.5) * (mi.surface_tension + mj.surface_tension) * st_scale_;
                    if (sigma > 0 && mi.model == mj.model) {
                        Real c = C_(r);
                        acc -= xij * (sigma / (rho_i * h_ * h_) * Vj / nominal_volume * c / r);
                    }
                    // Heat conduction (Cleary & Monaghan 1999).
                    if (has_heat_) {
                        Real k = 4 * mi.conductivity * mj.conductivity / (mi.conductivity + mj.conductivity + Real(1e-12));
                        dTi += Vj * k / (rho_i * mi.heat_capacity) * (ps_.T[i] - ps_.T[j]) * dot(xij, gW) / (r * r + eta2);
                    }
                    // Vorticity diagnostic: curl v = sum V_j (v_j - v_i) x gradW.
                    Vec3 dv = to3(-vij), g3 = to3(gW);
                    curl3 += cross(dv, g3) * Vj;
                });
                ps_.bgrid.for_each_candidate(xi, [&](std::uint32_t b) {
                    Vec<D> xib = xi - ps_.bx[b];
                    Real r2 = length2(xib);
                    if (r2 >= support * support) return;
                    Real r = std::sqrt(r2);
                    acc += boundary_accel(i, b, xib, r);
                    if (has_heat_ && !std::isnan(ps_.bT[b])) {
                        Real Vb = ps_.bpsi[b] * nominal_volume;
                        dTi += Vb * 2 * mi.conductivity / (rho_i * mi.heat_capacity) * (ps_.T[i] - ps_.bT[b]) * dot(xib, K_.gradW(xib, r)) /
                               (r * r + eta2);
                    }
                });
                if (ambient_h_ > 0 && rho_i < Real(0.85) * ps_.rest_density(i))
                    dTi -= ambient_h_ * (ps_.T[i] - ambient_T_) / (rho_i * mi.heat_capacity * h_);
                a_[i] = acc;
                dT_[i] = dTi;
                omega_[i] = D == 2 ? curl3[2] : length(curl3);
            },
            256);
        // Reaction forces on rigid bodies, gathered per boundary sample (race-free).
        if (!ps_.bodies.empty())
            parallel_for(
                ps_.n_static_boundary, ps_.bx.size(),
                [&](std::size_t b) {
                    Vec<D> f{};
                    ps_.grid.for_each_candidate(ps_.bx[b], [&](std::uint32_t i) {
                        Vec<D> xib = ps_.x[i] - ps_.bx[b];
                        Real r = length(xib);
                        if (r < support) f -= boundary_accel(i, b, xib, r) * ps_.mass(i);
                    });
                    ps_.bforce[b] = to3(f);
                },
                256);
        timings_[1] = {"forces", timings_[1].second + ms_since(t0)};

        t0 = Clock::now();
        parallel_for(0, n, [&](std::size_t i) {
            ps_.v[i] += a_[i] * dt;
            ps_.x[i] += ps_.v[i] * dt;
            ps_.T[i] += dT_[i] * dt;
            ps_.project(i);
        });
        ps_.step_bodies(dt);
        std::size_t before = ps_.size();
        ps_.emit_and_sink([] {});
        if (ps_.size() != before || rho_.size() != ps_.size()) resize_scratch();
        t_ += dt;
        timings_[2] = {"integrate", timings_[2].second + ms_since(t0)};
    }

    // Acceleration of fluid particle i due to boundary sample b (Akinci 2012 pressure, wall
    // viscosity, artificial viscosity). In number-density form the pressure term is
    // -(psi_b / m_i) p_i / delta_i^2 gradW = -psi_b m_i p_i / rho_i^2 gradW.
    Vec<D> boundary_accel(std::size_t i, std::size_t b, const Vec<D>& xib, Real r) const {
        const Real eta2 = Real(0.01) * h_ * h_;
        Vec<D> gW = K_.gradW(xib, r);
        Real psi = ps_.bpsi[b], m_i = ps_.mass(i), rho_i = rho_[i];
        Vec<D> a = gW * (-psi * m_i * p_[i] / (rho_i * rho_i));
        Vec<D> vib = ps_.v[i] - ps_.bv[b];
        a += vib * (wall_friction_ * psi * ps_.volume * 2 * viscosity(i) / rho_i * dot(xib, gW) / (r * r + eta2));
        Real xv = dot(xib, vib);
        if (alpha_ > 0 && xv < 0) a += gW * (psi * m_i * alpha_ * c_ * h_ * xv / ((r * r + eta2) * rho_i));
        return a;
    }

    ParticleSystem<D> ps_;
    CubicSpline<D> K_;
    Cohesion C_;
    Real h_ = 0.02f, delta0_ = 1, gamma_ = 7, c_ = 10, alpha_ = 0.02f, cfl_ = 0.4f, wall_friction_ = 0.5f, st_scale_ = 1;
    Real visc_T_ = 0, ambient_T_ = 293.15f, ambient_h_ = 0;
    bool has_heat_ = false, show_boundary_ = false;
    std::vector<Real> rho_, p_, dT_, omega_;
    std::vector<Vec<D>> a_;
    mutable std::vector<Real> speed_;
    double t_ = 0, last_dt_ = 0;
    int substeps_ = 0;
    std::vector<std::pair<std::string, double>> timings_;
    std::vector<std::string> warnings_;
};

}  // namespace

std::unique_ptr<Solver> make_sph(const SceneSetup& s) {
    if (s.dim == 2) return std::make_unique<SphSolver<2>>(s);
    if (s.dim == 3) return std::make_unique<SphSolver<3>>(s);
    throw std::invalid_argument("dim must be 2 or 3");
}

}  // namespace fx
