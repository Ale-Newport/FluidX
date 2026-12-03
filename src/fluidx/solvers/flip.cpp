// Hybrid particle-grid liquid: PIC, FLIP (Zhu & Bridson 2005) and APIC (Jiang et al. 2015).
// Particles carry velocity (and, for APIC, a per-particle affine velocity matrix); a MAC grid enforces
// incompressibility with a ghost-fluid free surface. Equations: docs/SOLVERS.md#pic-flip-apic.
#include <chrono>

#include "fluidx/core/neighbor.hpp"
#include "fluidx/core/rng.hpp"
#include "fluidx/solvers/mac_grid.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace fx {
namespace {

using Clock = std::chrono::steady_clock;
double ms_since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

// Gradient of the multilinear interpolant of `f` at p (the APIC affine matrix for linear kernels).
template <int D>
Vec<D> interp_gradient(const Field<D>& f, const Vec<D>& p) {
    IVec<D> base{};
    Vec<D> fr;
    for (int d = 0; d < D; ++d) {
        Real x = std::clamp((p[d] - f.origin[d]) / f.h, Real(0), static_cast<Real>(f.n[d] - 1));
        int i = std::min(static_cast<int>(x), std::max(0, f.n[d] - 2));
        base[d] = i;
        fr[d] = f.n[d] > 1 ? x - static_cast<Real>(i) : Real(0);
    }
    Vec<D> g{};
    for (int corner = 0; corner < (1 << D); ++corner) {
        IVec<D> c = base;
        for (int d = 0; d < D; ++d)
            if ((corner >> d) & 1) c[d] = std::min(c[d] + 1, f.n[d] - 1);
        Real v = f.at(c);
        for (int k = 0; k < D; ++k) {
            Real w = 1;
            for (int d = 0; d < D; ++d) {
                bool hi = (corner >> d) & 1;
                w *= d == k ? (hi ? 1 : -1) / f.h : (hi ? fr[d] : 1 - fr[d]);
            }
            g[k] += w * v;
        }
    }
    return g;
}

template <int D>
class FlipSolver final : public Solver {
public:
    enum Transfer { PIC = 0, FLIP = 1, APIC = 2 };

    explicit FlipSolver(const SceneSetup& s) : objs_(s, "FLIP"), rng_(s.seed) {
        g_.init(s.lo<D>(), s.hi<D>(), s.resolution);
        dx_ = g_.dx;
        gravity_ = s.g<D>();
        transfer_ = static_cast<int>(std::clamp(s.param("transfer", APIC), 0.0, 2.0));
        flip_ratio_ = static_cast<Real>(std::clamp(s.param("flip_ratio", 0.97), 0.0, 1.0));
        cfl_ = static_cast<Real>(std::clamp(s.param("cfl", 1.0), 0.05, 5.0));
        const SceneObject* first = !objs_.fluids.empty() ? &objs_.fluids[0] : !objs_.emitters.empty() ? &objs_.emitters[0] : nullptr;
        material_ = find_material(first ? first->material : "water");
        rho_ = material_.density;
        warnings_ = objs_.warnings;
        for (const auto& o : objs_.fluids)
            if (o.material != material_.name)
                warnings_.push_back("FLIP simulates one liquid: '" + o.name + "' uses " + material_.name + " instead of " + o.material);
        if (!objs_.heaters.empty() || !objs_.fuels.empty())
            warnings_.push_back("FLIP ignores heaters and fuel (use the smoke/fire method)");
        g_.set_solids(objs_.solids, objs_.solid_velocity);
        for (const auto& o : objs_.fluids) seed(o.shape, to_d<D>(o.velocity), nullptr);
        if (x_.size() > kMaxParticles) throw std::invalid_argument("scene needs more than 8M particles; increase resolution");
        phi_ = g_.cell_field(dx_);
        drift_.assign(g_.cells(), 0);
        drift_correction_ = static_cast<Real>(std::clamp(s.param("drift_correction", 0.5), 0.0, 2.0));
    }

    std::string method() const override {
        static const char* names[] = {"PIC (particle-in-cell)", "FLIP (fluid-implicit particle)", "APIC (affine particle-in-cell)"};
        return names[transfer_];
    }
    int dim() const override { return D; }
    double time() const override { return t_; }

    void advance(double frame_dt) override {
        auto t0 = Clock::now();
        timings_.assign(5, {"", 0.0});
        substeps_ = run_substeps(
            frame_dt,
            [&] {
                Real vmax = 0;
                for (const auto& v : v_) vmax = std::max(vmax, length(v));
                return static_cast<double>(cfl_ * dx_ / (vmax + std::sqrt(length(gravity_) * dx_)));
            },
            [&](double dt) { step(static_cast<Real>(dt)); }, cancel_, last_dt_, &warnings_);
        timings_.push_back({"total", ms_since(t0)});
    }

    Diagnostics diagnostics() const override {
        Diagnostics d;
        d.time = t_;
        d.dt = last_dt_;
        d.substeps = substeps_;
        const double mp = particle_mass();
        double ke = 0, pe = 0, vmax = 0;
        for (std::size_t i = 0; i < x_.size(); ++i) {
            ke += 0.5 * mp * length2(v_[i]);
            pe -= mp * dot(gravity_, x_[i] - g_.lo);
            vmax = std::max(vmax, static_cast<double>(length(v_[i])));
        }
        double cells = 0;
        for (char c : g_.fluid_cells()) cells += c ? 1 : 0;
        d.values = {{"particles", static_cast<double>(x_.size())},
                    {"mass [kg]", mp * static_cast<double>(x_.size())},
                    {D == 2 ? "liquid area [m^2]" : "liquid volume [m^3]", cells * std::pow(dx_, D)},
                    {"kinetic energy [J]", ke},
                    {"potential energy [J]", pe},
                    {"total mechanical energy [J]", ke + pe},
                    {"max speed [m/s]", vmax},
                    {"max pressure [Pa]", g_.pressure.max_abs()},
                    {"pressure iterations", g_.last.iterations},
                    {"divergence residual [1/s]", g_.last.residual},
                    {"transfer (0 PIC, 1 FLIP, 2 APIC)", transfer_}};
        for (const auto& t : timings_)
            if (!t.first.empty()) d.timings_ms.push_back(t);
        d.warnings = warnings_;
        return d;
    }

    std::vector<ParticleView> particles() const override {
        ParticleView pv;
        pv.name = "liquid";
        pv.count = x_.size();
        pv.dim = D;
        pv.positions = x_.empty() ? nullptr : x_[0].v.data();
        pv.velocities = v_.empty() ? nullptr : v_[0].v.data();
        pv.radius = dx_ * Real(0.3);
        speed_.resize(x_.size());
        for (std::size_t i = 0; i < x_.size(); ++i) speed_[i] = length(v_[i]);
        pv.scalars = {{"speed", "m/s", speed_.data()}};
        return {pv};
    }

    std::vector<FieldView> fields() const override {
        cell_speed_ = g_.cell_field();
        for (std::size_t i = 0; i < cell_speed_.size(); ++i) cell_speed_[i] = length(g_.velocity(g_.center(i)));
        return {field("pressure", "Pa", g_.pressure), field("level set", "m", phi_), field("speed", "m/s", cell_speed_)};
    }

    std::vector<Shape> solids() const override { return objs_.solids; }
    Vec3 velocity_at(const Vec3& p) const override { return to3(g_.velocity(to_d<D>(p))); }

    std::vector<ParamSpec> param_specs() const override {
        return {{"transfer", "Particle-grid transfer", "", "0 = PIC (damped), 1 = FLIP (lively, noisy), 2 = APIC (lively, stable)",
                 double(transfer_), 0, 2, true},
                {"flip_ratio", "FLIP ratio", "", "FLIP/PIC blend when transfer = 1; 1 = pure FLIP", flip_ratio_, 0, 1, true},
                {"cfl", "CFL number", "", "Grid cells a particle may cross per substep", cfl_, 0.05, 5, true},
                {"drift_correction", "Drift correction", "", "Spreads over-packed particles to keep volume; 0 = off", drift_correction_, 0,
                 2, true}};
    }

    ParamResult set_param(const std::string& key, double value) override {
        auto set = [&](auto& field, double lo, double hi) {
            if (!(value >= lo && value <= hi)) return ParamResult::OutOfRange;
            field = static_cast<std::remove_reference_t<decltype(field)>>(value);
            return ParamResult::Applied;
        };
        if (key == "transfer") {
            ParamResult r = set(transfer_, 0, 2);
            if (r == ParamResult::Applied)
                for (auto& c : C_) c = {};
            return r;
        }
        if (key == "flip_ratio") return set(flip_ratio_, 0, 1);
        if (key == "cfl") return set(cfl_, 0.05, 5);
        if (key == "drift_correction") return set(drift_correction_, 0, 2);
        return ParamResult::Unknown;
    }

    void serialize(StateIO& io) override {
        io.io(t_);
        io.io(x_);
        io.io(v_);
        io.io(C_);
        io.io(rng_);
        objs_.serialize(io);
        if (io.loading()) {
            if (x_.size() != v_.size() || C_.size() != x_.size()) throw std::runtime_error("checkpoint does not match the scene");
            g_.set_solids(objs_.solids, objs_.solid_velocity);
        }
    }

private:
    using Affine = std::array<Vec<D>, D>;  // row a: gradient of velocity component a

    GridObjects<D> objs_;
    MacGrid<D> g_;
    std::array<Field<D>, D> u_old_;
    Field<D> phi_;
    mutable Field<D> cell_speed_;
    NeighborGrid<D> bins_;
    std::vector<Vec<D>> x_, v_;
    std::vector<Affine> C_;
    mutable std::vector<Real> speed_;
    Rng rng_;
    Material material_;
    Vec<D> gravity_{};
    std::vector<Real> drift_;
    Real dx_ = 0, rho_ = 1000, flip_ratio_ = 0.97f, cfl_ = 1, drift_correction_ = 0.5f;
    int transfer_ = APIC;
    double t_ = 0, last_dt_ = 0;
    int substeps_ = 0;
    std::vector<std::pair<std::string, double>> timings_;
    std::vector<std::string> warnings_;

    static constexpr int kPerAxis = 2;  // 2^D particles per cell
    Real particle_mass() const { return rho_ * std::pow(dx_, D) / static_cast<Real>(1 << D); }

    FieldView field(const char* name, const char* unit, const Field<D>& f) const {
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

    // Jittered 2^D particles per cell inside `shape`. With `count` (particles per cell), only tops up cells
    // that have fewer than half their share, so an emitter keeps a steady supply without piling up.
    void seed(const Shape& shape, const Vec<D>& vel, const std::vector<int>* count) {
        const Real sub = dx_ / kPerAxis;
        for_each_cell<D>(g_.n, [&](const IVec<D>& c) {
            std::size_t ci = g_.pressure.index(c);
            if (count && (*count)[ci] >= (1 << D) / 2) return;
            IVec<D> k;
            k.fill(kPerAxis);
            for_each_cell<D>(k, [&](const IVec<D>& s) {
                Vec<D> p;
                for (int d = 0; d < D; ++d)
                    p[d] = g_.lo[d] + static_cast<Real>(c[d]) * dx_ + (static_cast<Real>(s[d]) + Real(0.5)) * sub +
                           static_cast<Real>(rng_.uniform(-0.3, 0.3)) * sub;
                if (shape.sdf(p) >= 0 || g_.solid_sdf(p, objs_.solids) <= 0) return;
                x_.push_back(p);
                v_.push_back(vel);
                C_.push_back({});
            });
        });
    }

    void step(Real dt) {
        auto t0 = Clock::now();
        if (objs_.moving()) {
            objs_.move(dt);
            g_.set_solids(objs_.solids, objs_.solid_velocity);
        }
        // 1) Particles to grid.
        bins_.build(x_, dx_, g_.lo, g_.hi);
        for (int a = 0; a < D; ++a)
            parallel_for(
                0, g_.u[a].size(),
                [&](std::size_t f) {
                    Vec<D> pos = g_.u[a].position(g_.u[a].coord(f));
                    Real sum = 0, wsum = 0;
                    bins_.for_each_candidate(pos, [&](std::uint32_t j) {
                        Vec<D> r = pos - x_[j];
                        Real w = 1;
                        for (int d = 0; d < D; ++d) w *= std::max(Real(0), 1 - std::abs(r[d]) / dx_);
                        if (w <= 0) return;
                        Real val = v_[j][a];
                        if (transfer_ == APIC) val += dot(C_[j][a], r);
                        sum += w * val;
                        wsum += w;
                    });
                    g_.u[a][f] = wsum > 0 ? sum / wsum : 0;
                    g_.valid[a][f] = wsum > 0;
                },
                256);
        g_.extrapolate(2);
        u_old_ = g_.u;
        timings_[0] = {"particles to grid", timings_[0].second + ms_since(t0)};
        t0 = Clock::now();

        // 2) Forces, liquid level set and pressure projection.
        for (int a = 0; a < D; ++a)
            if (gravity_[a] != 0)
                for (Real& uf : g_.u[a].data) uf += gravity_[a] * dt;
        const Real radius = Real(0.5) * dx_;
        parallel_for(
            0, g_.cells(),
            [&](std::size_t i) {
                Vec<D> c = g_.center(i);
                Real best = Real(1.5) * dx_ + radius;
                bins_.for_each_candidate(c, [&](std::uint32_t j) { best = std::min(best, length(x_[j] - c)); });
                phi_[i] = best - radius;
            },
            256);
        // Particle drift correction: linear interpolation lets particles crowd against walls and in splashes,
        // which loses visible volume. Over-packed cells (kernel weight above 1.2 x the 2^D seeded particles; the
        // margin absorbs seeding jitter) get a positive target divergence that spreads them out again (in the
        // spirit of Kugelstadt et al. 2019).
        if (drift_correction_ > 0)
            parallel_for(
                0, g_.cells(),
                [&](std::size_t i) {
                    Vec<D> c = g_.center(i);
                    Real wsum = 0;
                    bins_.for_each_candidate(c, [&](std::uint32_t j) {
                        Real w = 1;
                        for (int d = 0; d < D; ++d) w *= std::max(Real(0), 1 - std::abs(x_[j][d] - c[d]) / dx_);
                        wsum += w;
                    });
                    Real excess = wsum / static_cast<Real>(1 << D) - 1.2f;
                    drift_[i] = excess > 0 ? drift_correction_ * excess / dt : 0;
                },
                256);
        g_.project(dt, rho_, &phi_, drift_correction_ > 0 ? &drift_ : nullptr);
        g_.extrapolate(static_cast<int>(std::ceil(cfl_)) + 2);
        timings_[1] = {"pressure", timings_[1].second + ms_since(t0)};
        t0 = Clock::now();

        // 3) Grid to particles, then advect through the divergence-free grid velocity.
        parallel_for(0, x_.size(), [&](std::size_t i) {
            Vec<D> vp = g_.velocity(x_[i]);
            if (transfer_ == FLIP) {
                Vec<D> vf = v_[i] + vp - MacGrid<D>::sample_faces(u_old_, x_[i]);
                v_[i] = vp * (1 - flip_ratio_) + vf * flip_ratio_;
            } else {
                v_[i] = vp;
            }
            if (transfer_ == APIC)
                for (int a = 0; a < D; ++a) C_[i][a] = interp_gradient(g_.u[a], x_[i]);
            Vec<D> mid = x_[i] + g_.velocity(x_[i]) * (dt / 2);
            x_[i] += g_.velocity(mid) * dt;
            // Keep particles out of solids and walls; drop the velocity component pointing into them.
            Vec<D> nrm;
            const Real margin = Real(0.1) * dx_;
            Real phi = g_.solid_sdf(x_[i], objs_.solids, &nrm);
            if (phi < margin) {
                x_[i] += nrm * (margin - phi);
                Real vn = dot(v_[i], nrm);
                if (vn < 0) v_[i] -= nrm * vn;
            }
        });
        timings_[2] = {"grid to particles", timings_[2].second + ms_since(t0)};
        t0 = Clock::now();
        emit_and_sink();
        timings_[3] = {"emitters", timings_[3].second + ms_since(t0)};
        t_ += dt;
    }

    void emit_and_sink() {
        if (!objs_.sinks.empty()) {
            std::size_t w = 0;
            for (std::size_t i = 0; i < x_.size(); ++i) {
                bool gone = false;
                for (const auto& s : objs_.sinks) gone |= s.shape.sdf(x_[i]) < 0;
                if (gone) continue;
                x_[w] = x_[i];
                v_[w] = v_[i];
                C_[w] = C_[i];
                ++w;
            }
            x_.resize(w);
            v_.resize(w);
            C_.resize(w);
        }
        if (objs_.emitters.empty()) return;
        std::vector<int> count(g_.cells(), 0);
        for (const auto& p : x_) {
            IVec<D> c;
            for (int d = 0; d < D; ++d) c[d] = std::clamp(static_cast<int>((p[d] - g_.lo[d]) / dx_), 0, g_.n[d] - 1);
            ++count[g_.pressure.index(c)];
        }
        for (const auto& e : objs_.emitters) {
            Vec<D> vel = to_d<D>(e.velocity);
            // Particles inside an emitter move at its prescribed velocity.
            for (std::size_t i = 0; i < x_.size(); ++i)
                if (e.shape.sdf(x_[i]) < 0) {
                    v_[i] = vel;
                    C_[i] = {};
                }
            if (x_.size() < kMaxParticles) seed(e.shape, vel, &count);
        }
    }
};

}  // namespace

std::unique_ptr<Solver> make_flip(const SceneSetup& s) {
    if (s.dim == 2) return std::make_unique<FlipSolver<2>>(s);
    if (s.dim == 3) return std::make_unique<FlipSolver<3>>(s);
    throw std::invalid_argument("dim must be 2 or 3");
}

}  // namespace fx
