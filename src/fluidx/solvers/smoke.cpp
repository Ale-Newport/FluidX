// Incompressible gas on a MAC grid: smoke, heat and fire.
//  - Boussinesq buoyancy from temperature (ideal-gas expansion coefficient 1/T_ambient) and smoke weight,
//  - semi-Lagrangian or MacCormack advection (Selle et al. 2008) of smoke, temperature and water mist,
//  - vorticity confinement (Fedkiw, Stam & Jensen 2001),
//  - implicit heat diffusion (backward Euler, conjugate gradient),
//  - a one-step combustion model for static fuel (wood, vegetation; a gas burner is a hot emitter): fuel above its ignition
//    temperature burns at a rate limited by fuel left, releases heat and soot and expands the gas;
//    water mist absorbs heat and smothers burning.
// Equations: docs/SOLVERS.md#smoke-and-fire.
#include <chrono>
#include <numbers>

#include "fluidx/solvers/mac_grid.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace fx {
namespace {

using Clock = std::chrono::steady_clock;
double ms_since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

template <int D>
class SmokeSolver final : public Solver {
public:
    explicit SmokeSolver(const SceneSetup& s) : objs_(s, "Smoke/fire") {
        ambient_ = static_cast<Real>(s.param("ambient_temperature", 293.15));
        wind_ = static_cast<Real>(s.param("wind", 0));
        g_.open[2 * 1 + 1] = s.param("open_top", 1) != 0;  // smoke leaves through the ceiling
        if (wind_ != 0) g_.open[2 * 0 + 1] = true;         // wind enters on the left and leaves on the right
        g_.init(s.lo<D>(), s.hi<D>(), s.resolution);
        dx_ = g_.dx;
        gravity_ = s.g<D>();
        buoyancy_ = static_cast<Real>(s.param("buoyancy", 1));
        smoke_weight_ = static_cast<Real>(s.param("smoke_weight", 0.05));
        vorticity_ = static_cast<Real>(s.param("vorticity_confinement", 0.3));
        diffusivity_ = static_cast<Real>(s.param("thermal_diffusivity", 2.2e-5));  // air, m^2/s
        cooling_ = static_cast<Real>(s.param("cooling", 0.3));
        dissipation_ = static_cast<Real>(s.param("smoke_dissipation", 0));
        maccormack_ = s.param("maccormack", 1) != 0;
        ignition_ = static_cast<Real>(s.param("ignition_temperature", 573));
        burn_rate_ = static_cast<Real>(s.param("burn_rate", 0.3));
        heat_release_ = static_cast<Real>(s.param("heat_release", 2500));
        soot_ = static_cast<Real>(s.param("soot", 2));
        expansion_ = static_cast<Real>(s.param("expansion", 2));
        cfl_ = static_cast<Real>(std::clamp(s.param("cfl", 1.0), 0.05, 5.0));
        radiation_range_ = static_cast<Real>(s.param("radiation_range", 0.5));
        warnings_ = objs_.warnings;
        if (!objs_.fluids.empty()) warnings_.push_back("smoke/fire treats 'fluid' regions as initial smoke");
        apply_boundaries();

        smoke_ = g_.cell_field();
        temp_ = g_.cell_field(ambient_);
        fuel_ = g_.cell_field();
        water_ = g_.cell_field();
        moisture_ = g_.cell_field();
        fuel_temp_ = g_.cell_field(ambient_);
        burning_ = g_.cell_field();
        heat_ = g_.cell_field();
        for (std::size_t i = 0; i < g_.cells(); ++i) {
            Vec<D> c = g_.center(i);
            for (const auto& o : objs_.fluids)
                if (o.shape.sdf(c) < 0) {
                    smoke_[i] = 1;
                    temp_[i] = o.temperature;
                }
            for (const auto& o : objs_.fuels)
                if (o.shape.sdf(c) < 0) {
                    fuel_[i] = 1;
                    fuel_temp_[i] = o.temperature;  // above ignition: starts burning
                }
        }
        initial_fuel_ = total(fuel_);
    }

    std::string method() const override { return "Smoke and fire (Boussinesq)"; }
    int dim() const override { return D; }
    double time() const override { return t_; }

    void advance(double frame_dt) override {
        auto t0 = Clock::now();
        timings_.assign(4, {"", 0.0});
        substeps_ = run_substeps(
            frame_dt,
            [&] {
                Real umax = std::abs(wind_);
                for (int a = 0; a < D; ++a) umax = std::max(umax, g_.u[a].max_abs());
                Real tmax = 0;
                for (Real t : temp_.data) tmax = std::max(tmax, t);
                // Buoyant acceleration bounds how fast a resting plume can start moving.
                Real accel = buoyancy_ * length(gravity_) * std::max(Real(0), tmax - ambient_) / ambient_;
                return static_cast<double>(cfl_ * dx_ / (umax + std::sqrt(accel * dx_) + Real(1e-3)));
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
        double ke = 0, tmax = 0, vmax = 0;
        for (std::size_t i = 0; i < g_.cells(); ++i) {
            double v2 = length2(g_.velocity(g_.center(i)));
            ke += 0.5 * kAirDensity * v2 * cell;
            vmax = std::max(vmax, std::sqrt(v2));
            tmax = std::max(tmax, static_cast<double>(temp_[i]));
        }
        d.values = {{"smoke [m^" + std::to_string(D) + "]", total(smoke_) * cell},
                    {"max temperature [K]", tmax},
                    {"fuel left [%]", initial_fuel_ > 0 ? 100 * total(fuel_) / initial_fuel_ : 0},
                    {"heat release [kW]", heat_rate_ / 1000},
                    {"kinetic energy [J]", ke},
                    {"max speed [m/s]", vmax},
                    {"pressure iterations", g_.last.iterations},
                    {"divergence residual [1/s]", g_.last.residual}};
        for (const auto& t : timings_)
            if (!t.first.empty()) d.timings_ms.push_back(t);
        d.warnings = warnings_;
        return d;
    }

    std::vector<FieldView> fields() const override {
        speed_ = g_.cell_field();
        vort_ = g_.cell_field();
        for (std::size_t i = 0; i < g_.cells(); ++i) {
            speed_[i] = length(g_.velocity(g_.center(i)));
            Vec3 w = vorticity_at(g_.pressure.coord(i));
            vort_[i] = D == 2 ? w[0] : length(w);
        }
        return {view("smoke", "", smoke_),
                view("temperature", "K", temp_),
                view("fuel", "", fuel_),
                view("water mist", "", water_),
                view("fuel moisture", "", moisture_),
                view("fuel temperature", "K", fuel_temp_),
                view("heat release", "W/m^3", heat_),
                view("speed", "m/s", speed_),
                view("vorticity", "1/s", vort_),
                view("pressure", "Pa", g_.pressure)};
    }
    std::vector<Shape> solids() const override { return objs_.solids; }
    Vec3 velocity_at(const Vec3& p) const override { return to3(g_.velocity(to_d<D>(p))); }

    std::vector<ParamSpec> param_specs() const override {
        return {
            {"buoyancy", "Buoyancy scale", "", "Multiplies the ideal-gas buoyancy g (T - T0) / T0", buoyancy_, 0, 10, true},
            {"smoke_weight", "Smoke weight", "m/s^2 per unit", "Downward pull of dense smoke", smoke_weight_, 0, 10, true},
            {"vorticity_confinement", "Vorticity confinement", "", "Re-injects small swirls lost to numerical diffusion", vorticity_, 0, 5,
             true},
            {"thermal_diffusivity", "Thermal diffusivity", "m^2/s", "Heat conduction; air is 2.2e-5", diffusivity_, 0, 1, true},
            {"cooling", "Radiative cooling", "1/s", "Rate at which hot gas relaxes to ambient", cooling_, 0, 50, true},
            {"smoke_dissipation", "Smoke dissipation", "1/s", "Exponential fade of smoke", dissipation_, 0, 10, true},
            {"maccormack", "MacCormack advection", "", "1 = sharper second-order advection, 0 = semi-Lagrangian", maccormack_ ? 1.0 : 0.0,
             0, 1, true},
            {"ignition_temperature", "Ignition temperature", "K", "Fuel burns above this", ignition_, 300, 2000, true},
            {"burn_rate", "Burn rate", "1/s", "Fuel units a burning cell consumes per second (a full cell lasts 1 / rate)", burn_rate_, 0,
             20, true},
            {"heat_release", "Heat release", "K per unit fuel", "Temperature rise from burning one unit of fuel", heat_release_, 0, 10000,
             true},
            {"expansion", "Gas expansion", "", "Divergence produced by burning (flame push)", expansion_, 0, 20, true},
            {"radiation_range", "Radiation range", "m", "Distance over which flames preheat unburnt fuel", radiation_range_, 0, 5, true},
            {"wind", "Wind speed", "m/s", "Inflow through the left side", wind_, -50, 50, false},
            {"cfl", "CFL number", "", "Grid cells the flow may cross per substep", cfl_, 0.05, 5, true}};
    }

    ParamResult set_param(const std::string& key, double value) override {
        for (const ParamSpec& p : param_specs()) {
            if (p.key != key) continue;
            if (!(value >= p.min && value <= p.max)) return ParamResult::OutOfRange;
            if (!p.live) return ParamResult::NeedsRestart;
            Real v = static_cast<Real>(value);
            if (key == "buoyancy") buoyancy_ = v;
            if (key == "smoke_weight") smoke_weight_ = v;
            if (key == "vorticity_confinement") vorticity_ = v;
            if (key == "thermal_diffusivity") diffusivity_ = v;
            if (key == "cooling") cooling_ = v;
            if (key == "smoke_dissipation") dissipation_ = v;
            if (key == "maccormack") maccormack_ = value != 0;
            if (key == "ignition_temperature") ignition_ = v;
            if (key == "burn_rate") burn_rate_ = v;
            if (key == "heat_release") heat_release_ = v;
            if (key == "expansion") expansion_ = v;
            if (key == "cfl") cfl_ = v;
            if (key == "radiation_range") radiation_range_ = v;
            return ParamResult::Applied;
        }
        return ParamResult::Unknown;
    }

    void serialize(StateIO& io) override {
        io.io(t_);
        for (Field<D>* f : {&smoke_, &temp_, &fuel_, &water_, &moisture_, &fuel_temp_, &burning_}) io.io(f->data);
        for (int a = 0; a < D; ++a) io.io(g_.u[a].data);
        objs_.serialize(io);
        if (io.loading()) {
            bool ok = smoke_.data.size() == g_.cells() && temp_.data.size() == g_.cells() && fuel_.data.size() == g_.cells() &&
                      water_.data.size() == g_.cells() && moisture_.data.size() == g_.cells() && fuel_temp_.data.size() == g_.cells() &&
                      burning_.data.size() == g_.cells();
            for (int a = 0; a < D; ++a) ok &= g_.u[a].data.size() == g_.u[a].size();
            if (!ok) throw std::runtime_error("checkpoint does not match the scene");
            apply_boundaries();
        }
    }

private:
    static constexpr double kAirDensity = 1.2;  // kg/m^3
    // Water mist model (heuristic, see docs/SOLVERS.md#smoke-and-fire): one unit of mist evaporating cools the
    // gas by kLatentDrop kelvin (latent heat / (rho_air c_p) for 1 kg/m^3); kSmotherMist units in the gas or
    // kExtinctionMoisture units soaked into fuel stop burning; fuel soaks up the mist around it at kSoakRate.
    static constexpr Real kBoiling = 373.15f, kLatentDrop = 1874, kEvaporationRate = 10, kSmotherMist = 0.3f, kExtinctionMoisture = 0.3f,
                          kSoakRate = 5;
    static constexpr Real kRadiantFraction = 0.3f;  // typical radiant share of a wood fire's heat release
    static constexpr Real kExchangeRate = 0.2f;     // 1/s: unburnt fuel follows the gas temperature over ~5 s

    GridObjects<D> objs_;
    MacGrid<D> g_;
    Field<D> smoke_, temp_, fuel_, water_, moisture_, fuel_temp_, burning_, heat_;
    mutable Field<D> speed_, vort_;
    std::vector<Real> expand_, radiant_;
    Vec<D> gravity_{};
    Real dx_ = 0, ambient_ = 293.15f, wind_ = 0, buoyancy_ = 1, smoke_weight_ = 0.05f, vorticity_ = 0.3f, diffusivity_ = 2.2e-5f,
         cooling_ = 0.3f, dissipation_ = 0, ignition_ = 573, burn_rate_ = 0.3f, heat_release_ = 2500, soot_ = 2, expansion_ = 2, cfl_ = 1,
         radiation_range_ = 0.5f;
    bool maccormack_ = true;
    double initial_fuel_ = 0, heat_rate_ = 0, t_ = 0, last_dt_ = 0;
    int substeps_ = 0;
    std::vector<std::pair<std::string, double>> timings_;
    std::vector<std::string> warnings_;

    static double total(const Field<D>& f) {
        double s = 0;
        for (Real v : f.data) s += v;
        return s;
    }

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

    // Solids, plus wind as a "moving wall" on the left side: closed face, solid velocity = wind.
    void apply_boundaries() {
        g_.set_solids(objs_.solids, objs_.solid_velocity);
        if (wind_ == 0) return;
        for (std::size_t f = 0; f < g_.u[0].size(); ++f)
            if (g_.u[0].coord(f)[0] == 0) {
                g_.weight[0][f] = 0;
                g_.u_solid[0][f] = wind_;
                g_.u[0][f] = wind_;
            }
    }

    // Flames radiate a share of their heat to unburnt fuel nearby. Each fuel cell intercepts the share a point
    // source sends through its cross-section: dx / (2 pi r) in 2D, dx^2 / (4 pi r^2) in 3D (first-order view
    // factor, as in physics-based wildfire spread models). The rest escapes to the surroundings.
    void radiate(std::size_t src, Real energy) {
        const int R = std::max(1, std::min(D == 2 ? 16 : 8, static_cast<int>(radiation_range_ / dx_)));
        const IVec<D> c = g_.pressure.coord(src);
        IVec<D> span;
        span.fill(2 * R + 1);
        for_each_cell<D>(span, [&](const IVec<D>& o) {
            IVec<D> nb = c;
            Real r2 = 0;
            for (int d = 0; d < D; ++d) {
                nb[d] += o[d] - R;
                r2 += static_cast<Real>((o[d] - R) * (o[d] - R));
            }
            if (r2 == 0 || r2 > static_cast<Real>(R * R) || !g_.pressure.inside(nb)) return;
            std::size_t j = g_.pressure.index(nb);
            if (fuel_[j] <= 0 || burning_[j]) return;
            Real share = D == 2 ? 1 / (2 * std::numbers::pi_v<Real> * std::sqrt(r2)) : 1 / (4 * std::numbers::pi_v<Real> * r2);
            radiant_[j] += energy * std::min(share, Real(1) / (2 * D));
        });
    }

    // MacCormack (Selle et al. 2008) with the min/max clamp that keeps it from creating new extrema.
    void advect(Field<D>& q, Real dt) {
        if (!maccormack_) {
            g_.advect(q, dt);
            return;
        }
        Field<D> src = q, fwd = q;
        g_.advect(fwd, dt);
        Field<D> back = fwd;
        g_.advect(back, -dt);
        parallel_for(
            0, q.size(),
            [&](std::size_t i) {
                Real v = fwd[i] + (src[i] - back[i]) / 2;
                // Clamp to the values the backtrace interpolated between.
                Vec<D> p = g_.backtrace(g_.u, q.position(q.coord(i)), dt);
                IVec<D> base;
                for (int d = 0; d < D; ++d)
                    base[d] = std::clamp(static_cast<int>(std::floor((p[d] - q.origin[d]) / q.h)), 0, std::max(0, q.n[d] - 2));
                Real lo = 1e30f, hi = -1e30f;
                for (int corner = 0; corner < (1 << D); ++corner) {
                    IVec<D> c = base;
                    for (int d = 0; d < D; ++d) c[d] = std::min(c[d] + ((corner >> d) & 1), q.n[d] - 1);
                    lo = std::min(lo, src.at(c));
                    hi = std::max(hi, src.at(c));
                }
                q[i] = std::clamp(v, lo, hi);
            },
            256);
    }

    // Curl of the cell-centred velocity: (w_z, 0, 0) in 2D, the full vector in 3D.
    Vec3 vorticity_at(const IVec<D>& c) const {
        auto vel = [&](IVec<D> k) {
            for (int d = 0; d < D; ++d) k[d] = std::clamp(k[d], 0, g_.n[d] - 1);
            return to3(g_.velocity(g_.pressure.position(k)));
        };
        auto grad = [&](int axis) {
            IVec<D> a = c, b = c;
            a[axis] += 1;
            b[axis] -= 1;
            return (vel(a) - vel(b)) / (2 * dx_);
        };
        Vec3 dx = grad(0), dy = grad(1);
        if constexpr (D == 2) return Vec3{dx[1] - dy[0], 0, 0};
        Vec3 dz = grad(2);
        return Vec3{dy[2] - dz[1], dz[0] - dx[2], dx[1] - dy[0]};
    }

    void confine_vorticity(Real dt) {
        if (vorticity_ <= 0) return;
        const std::size_t N = g_.cells();
        std::vector<Vec3> w(N);
        std::vector<Real> mag(N);
        parallel_for(0, N, [&](std::size_t i) {
            w[i] = vorticity_at(g_.pressure.coord(i));
            mag[i] = D == 2 ? std::abs(w[i][0]) : length(w[i]);
        });
        std::array<Field<D>, D> force;
        for (int a = 0; a < D; ++a) force[a] = g_.cell_field();
        parallel_for(0, N, [&](std::size_t i) {
            IVec<D> c = g_.pressure.coord(i);
            Vec3 eta{};
            for (int a = 0; a < D; ++a) {
                IVec<D> p = c, m = c;
                p[a] = std::min(p[a] + 1, g_.n[a] - 1);
                m[a] = std::max(m[a] - 1, 0);
                eta[a] = (mag[g_.pressure.index(p)] - mag[g_.pressure.index(m)]) / (2 * dx_);
            }
            Real len = length(eta);
            if (len < 1e-8f) return;
            eta /= len;
            // f = eps * dx * (N x w); in 2D w points along z.
            Vec3 wz = D == 2 ? Vec3{0, 0, w[i][0]} : w[i];
            Vec3 f = cross(eta, wz) * (vorticity_ * dx_);
            for (int a = 0; a < D; ++a) force[a][i] = f[a];
        });
        for (int a = 0; a < D; ++a)
            parallel_for(0, g_.u[a].size(), [&](std::size_t f) {
                if (g_.weight[a][f] == 0) return;
                g_.u[a][f] += force[a].sample(g_.u[a].position(g_.u[a].coord(f))) * dt;
            });
    }

    // Backward Euler (I - dt k lap) T = T*, Neumann at walls and solids, solved with Jacobi-preconditioned CG.
    void diffuse_heat(Real dt) {
        if (diffusivity_ <= 0) return;
        const std::size_t N = g_.cells();
        const double a = static_cast<double>(diffusivity_) * dt / (dx_ * dx_);
        auto open_cell = [&](std::size_t i) { return g_.solid_phi[i] > 0; };
        auto apply = [&](const std::vector<double>& x, std::vector<double>& y) {
            parallel_for(0, N, [&](std::size_t i) {
                if (!open_cell(i)) {
                    y[i] = x[i];
                    return;
                }
                IVec<D> c = g_.pressure.coord(i);
                double v = x[i];
                for (int ax = 0; ax < D; ++ax)
                    for (int s = -1; s <= 1; s += 2) {
                        IVec<D> nb = c;
                        nb[ax] += s;
                        if (!g_.pressure.inside(nb)) continue;
                        std::size_t j = g_.pressure.index(nb);
                        if (!open_cell(j)) continue;
                        v += a * (x[i] - x[j]);
                    }
                y[i] = v;
            });
        };
        std::vector<double> x(N), b(N), r(N), p(N), q(N);
        for (std::size_t i = 0; i < N; ++i) x[i] = b[i] = temp_[i];
        apply(x, q);
        for (std::size_t i = 0; i < N; ++i) p[i] = r[i] = b[i] - q[i];
        auto dotp = [&](const std::vector<double>& u, const std::vector<double>& v) {
            return parallel_sum<double>(0, N, [&](std::size_t i) { return u[i] * v[i]; });
        };
        double rr = dotp(r, r), tol = 1e-12 * std::max(1.0, dotp(b, b));
        for (int it = 0; it < 200 && rr > tol; ++it) {
            apply(p, q);
            double alpha = rr / dotp(p, q);
            for (std::size_t i = 0; i < N; ++i) {
                x[i] += alpha * p[i];
                r[i] -= alpha * q[i];
            }
            double rr_new = dotp(r, r);
            for (std::size_t i = 0; i < N; ++i) p[i] = r[i] + rr_new / rr * p[i];
            rr = rr_new;
        }
        for (std::size_t i = 0; i < N; ++i) temp_[i] = static_cast<Real>(x[i]);
    }

    void step(Real dt) {
        auto t0 = Clock::now();
        if (objs_.moving()) {
            objs_.move(dt);
            apply_boundaries();
        }
        // 1) Sources: emitters inject smoke (or water mist) at their temperature and velocity; heaters pin T.
        for (const auto& e : objs_.emitters) {
            bool mist = find_material(e.material).model == MaterialModel::Fluid;
            for (std::size_t i = 0; i < g_.cells(); ++i)
                if (e.shape.sdf(g_.center(i)) < 0) {
                    (mist ? water_[i] : smoke_[i]) = std::max(mist ? water_[i] : smoke_[i], std::min(Real(1), e.rate));
                    temp_[i] = e.temperature;
                }
            for (int a = 0; a < D; ++a)
                for (std::size_t f = 0; f < g_.u[a].size(); ++f)
                    if (e.velocity[a] != 0 && e.shape.sdf(g_.u[a].position(g_.u[a].coord(f))) < 0) g_.u[a][f] = e.velocity[a];
        }
        for (const auto& hobj : objs_.heaters)
            for (std::size_t i = 0; i < g_.cells(); ++i)
                if (hobj.shape.sdf(g_.center(i)) < 0) temp_[i] = hobj.temperature;

        // 2) Combustion.
        expand_.assign(g_.cells(), 0);
        radiant_.assign(g_.cells(), 0);
        double heat = 0;
        const double cell = std::pow(dx_, D);
        // Fuel has its own temperature: hot gas heats it by convection and burning neighbours by radiation.
        // It ignites above the ignition temperature and burns until consumed or quenched. Mist landing on
        // fuel soaks it; wet fuel must dry first, and moisture slows burning to a stop at the moisture of
        // extinction (Rothermel 1972).
        const Real exchange = std::min(Real(1), kExchangeRate * dt);
        for (std::size_t i = 0; i < g_.cells(); ++i) {
            if (fuel_[i] <= 0) continue;
            Real soak = water_[i] * std::min(Real(1), kSoakRate * dt);
            water_[i] -= soak;
            moisture_[i] += soak;
            if (!burning_[i]) {
                fuel_temp_[i] += (temp_[i] - fuel_temp_[i]) * exchange;
                if (moisture_[i] > 0 && fuel_temp_[i] > kBoiling) {
                    Real dry = std::min(moisture_[i], (fuel_temp_[i] - kBoiling) / kLatentDrop);
                    moisture_[i] -= dry;
                    fuel_temp_[i] -= dry * kLatentDrop;
                }
                if (fuel_temp_[i] >= ignition_ && moisture_[i] < kExtinctionMoisture) burning_[i] = 1;
            } else if (moisture_[i] > 0) {  // the flame boils off soaked water
                Real dry = std::min(moisture_[i], kEvaporationRate * (temp_[i] - kBoiling) / kLatentDrop * dt);
                if (dry > 0) {
                    moisture_[i] -= dry;
                    temp_[i] -= dry * kLatentDrop;
                }
            }
        }
        for (std::size_t i = 0; i < g_.cells(); ++i) {
            heat_[i] = 0;
            if (!burning_[i]) continue;
            Real smother = std::clamp(1 - water_[i] / kSmotherMist - moisture_[i] / kExtinctionMoisture, Real(0), Real(1));
            if (smother == 0 || fuel_[i] <= 0) {  // quenched or burnt out
                burning_[i] = 0;
                fuel_temp_[i] = std::min(fuel_temp_[i], ignition_ - 1);
                continue;
            }
            Real burned = std::min(fuel_[i], burn_rate_ * smother * dt);  // flaming: steady rate until consumed
            fuel_[i] -= burned;
            Real released = heat_release_ * burned;
            temp_[i] += (1 - kRadiantFraction) * released;
            radiate(i, kRadiantFraction * released);
            smoke_[i] = std::min(Real(1), smoke_[i] + soot_ * burned);
            expand_[i] = expansion_ * burned / dt;
            heat_[i] = static_cast<Real>(kAirDensity * 1005 * heat_release_ * burned / dt);  // W/m^3 of air heated
            heat += heat_[i] * cell;
        }
        heat_rate_ = heat;
        for (std::size_t i = 0; i < g_.cells(); ++i) {
            fuel_temp_[i] += radiant_[i];
            radiant_[i] = 0;
        }
        // Mist above boiling evaporates and takes its latent heat from the gas.
        for (std::size_t i = 0; i < g_.cells(); ++i)
            if (water_[i] > 0 && temp_[i] > kBoiling) {
                Real evap = std::min(water_[i], kEvaporationRate * (temp_[i] - kBoiling) / kLatentDrop * dt);
                water_[i] -= evap;
                temp_[i] -= evap * kLatentDrop;
            }
        timings_[0] = {"sources & combustion", timings_[0].second + ms_since(t0)};
        t0 = Clock::now();

        // 3) Advection.
        advect(smoke_, dt);
        advect(temp_, dt);
        advect(water_, dt);
        g_.advect_velocity(dt);
        timings_[1] = {"advection", timings_[1].second + ms_since(t0)};
        t0 = Clock::now();

        // 4) Forces: buoyancy, mist weight, vorticity confinement; heat diffusion and cooling.
        Vec<D> up = gravity_ * Real(-1);
        Real gmag = length(gravity_);
        if (gmag > 0) up /= gmag;
        for (int a = 0; a < D; ++a) {
            if (up[a] == 0) continue;
            parallel_for(0, g_.u[a].size(), [&](std::size_t f) {
                if (g_.weight[a][f] == 0) return;
                Vec<D> p = g_.u[a].position(g_.u[a].coord(f));
                Real T = temp_.sample(p);
                Real b = buoyancy_ * gmag * (T - ambient_) / ambient_ - smoke_weight_ * smoke_.sample(p) - gmag * water_.sample(p);
                g_.u[a][f] += up[a] * b * dt;
            });
        }
        confine_vorticity(dt);
        diffuse_heat(dt);
        const Real decay = std::exp(-cooling_ * dt), fade = std::exp(-dissipation_ * dt);
        for (std::size_t i = 0; i < g_.cells(); ++i) {
            temp_[i] = ambient_ + (temp_[i] - ambient_) * decay;
            smoke_[i] *= fade;
        }
        timings_[2] = {"forces & heat", timings_[2].second + ms_since(t0)};
        t0 = Clock::now();

        // Visual gas flow tolerates a looser solve than a liquid's hydrostatics.
        g_.project(dt, static_cast<Real>(kAirDensity), nullptr, expansion_ > 0 ? &expand_ : nullptr, 1e-4);
        g_.extrapolate(2);
        timings_[3] = {"pressure", timings_[3].second + ms_since(t0)};
        t_ += dt;
    }
};

}  // namespace

std::unique_ptr<Solver> make_smoke(const SceneSetup& s) {
    if (s.dim == 2) return std::make_unique<SmokeSolver<2>>(s);
    if (s.dim == 3) return std::make_unique<SmokeSolver<3>>(s);
    throw std::invalid_argument("dim must be 2 or 3");
}

}  // namespace fx
