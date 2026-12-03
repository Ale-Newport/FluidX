// Material Point Method, MLS-MPM flavour (Hu et al. 2018) with quadratic B-splines and APIC transfers.
// Constitutive models chosen by each object's material:
//  - elastic: fixed-corotated hyperelasticity (Stomakhin et al. 2012),
//  - snow: fixed-corotated with clamped singular values and plastic hardening (Stomakhin et al. 2013),
//  - sand: Hencky elasticity with Drucker-Prager return mapping (Klar et al. 2016),
//  - fluid: weakly compressible equation of state on J with Newtonian viscosity.
// Rigid bodies couple two-way through the grid: nodes inside a body take its velocity (no penetration,
// Coulomb friction) and the momentum change is applied back to the body. Equations: docs/SOLVERS.md#mpm.
#include <chrono>
#include <numbers>

#include "fluidx/core/rng.hpp"
#include "fluidx/solvers/mac_grid.hpp"
#include "fluidx/solvers/rigid.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace fx {
namespace {

using Clock = std::chrono::steady_clock;
double ms_since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

// Signed SVD F = U diag(s) V^T with det U = det V = 1 (the smallest singular value carries the sign of det F).
// Eigen-decomposition of F^T F by cyclic Jacobi rotations; exact enough for constitutive updates.
template <int D>
void svd(const Mat<D>& F, Mat<D>& U, Vec<D>& s, Mat<D>& V) {
    Mat<D> A = F.transposed() * F;
    V = Mat<D>::identity();
    for (int sweep = 0; sweep < 8; ++sweep) {
        Real off = 0;
        for (int p = 0; p < D; ++p)
            for (int q = p + 1; q < D; ++q) off += A(p, q) * A(p, q);
        if (off < Real(1e-20)) break;
        for (int p = 0; p < D; ++p)
            for (int q = p + 1; q < D; ++q) {
                if (std::abs(A(p, q)) < Real(1e-20)) continue;
                Real theta = (A(q, q) - A(p, p)) / (2 * A(p, q));
                Real t = (theta >= 0 ? 1 : -1) / (std::abs(theta) + std::sqrt(theta * theta + 1));
                Real c = 1 / std::sqrt(t * t + 1), sn = t * c;
                for (int k = 0; k < D; ++k) {  // A = J^T A J
                    Real akp = A(k, p), akq = A(k, q);
                    A(k, p) = c * akp - sn * akq;
                    A(k, q) = sn * akp + c * akq;
                }
                for (int k = 0; k < D; ++k) {
                    Real apk = A(p, k), aqk = A(q, k);
                    A(p, k) = c * apk - sn * aqk;
                    A(q, k) = sn * apk + c * aqk;
                }
                for (int k = 0; k < D; ++k) {
                    Real vkp = V(k, p), vkq = V(k, q);
                    V(k, p) = c * vkp - sn * vkq;
                    V(k, q) = sn * vkp + c * vkq;
                }
            }
    }
    // Sort eigenpairs by decreasing eigenvalue.
    std::array<int, D> idx;
    for (int i = 0; i < D; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return A(a, a) > A(b, b); });
    Mat<D> Vs;
    for (int i = 0; i < D; ++i)
        for (int k = 0; k < D; ++k) Vs(k, i) = V(k, idx[i]);
    V = Vs;
    if (determinant(V) < 0)
        for (int k = 0; k < D; ++k) V(k, D - 1) = -V(k, D - 1);
    std::array<Vec<D>, D> u;
    for (int i = 0; i < D - 1; ++i) {
        Vec<D> vi;
        for (int k = 0; k < D; ++k) vi[k] = V(k, i);
        Vec<D> fi = F * vi;
        Real len = length(fi);
        if (len > Real(1e-12)) {
            u[i] = fi / len;
        } else {  // degenerate: any unit vector orthogonal to the previous columns
            u[i] = Vec<D>{};
            u[i][i] = 1;
        }
        for (int j = 0; j < i; ++j) u[i] -= u[j] * dot(u[i], u[j]);
        u[i] /= std::max(length(u[i]), Real(1e-12));
    }
    if constexpr (D == 2) {
        u[1] = Vec<2>{-u[0][1], u[0][0]};
    } else {
        Vec3 c = cross(Vec3{u[0][0], u[0][1], u[0][2]}, Vec3{u[1][0], u[1][1], u[1][2]});
        u[2] = Vec<D>{c[0], c[1], c[2]};
    }
    for (int i = 0; i < D; ++i) {
        Vec<D> vi;
        for (int k = 0; k < D; ++k) {
            U(k, i) = u[i][k];
            vi[k] = V(k, i);
        }
        s[i] = dot(u[i], F * vi);
    }
}

template <int D>
Mat<D> diag(const Vec<D>& d) {
    Mat<D> m{};
    for (int i = 0; i < D; ++i) m(i, i) = d[i];
    return m;
}

template <int D>
class MpmSolver final : public Solver {
public:
    explicit MpmSolver(const SceneSetup& s) : objs_(s, "MPM"), rng_(s.seed) {
        dx_ = s.resolution;
        lo_ = s.lo<D>();
        hi_ = s.hi<D>();
        gravity_ = s.g<D>();
        for (int d = 0; d < D; ++d) n_[d] = std::max(4, static_cast<int>(std::lround((hi_[d] - lo_[d]) / dx_)));
        nodes_ = 1;
        for (int d = 0; d < D; ++d) nodes_ *= static_cast<std::size_t>(n_[d] + 1);
        if (nodes_ > kMaxGridSamples) throw std::invalid_argument("MPM grid too fine for the domain");
        cfl_ = static_cast<Real>(std::clamp(s.param("cfl", 0.4), 0.05, 1.0));
        bulk_ = static_cast<Real>(s.param("bulk_modulus", 2e5));
        friction_ = static_cast<Real>(s.param("wall_friction", 0.3));
        stiffness_ = static_cast<Real>(s.param("stiffness_scale", 1));
        // Rigid and soft roles: GridObjects turned them into obstacles; MPM simulates both, so undo that.
        objs_.solids.clear();
        objs_.solid_velocity.clear();
        for (const SceneObject& o : s.objects) {
            if (o.role == Role::Obstacle) {
                objs_.solids.push_back(o.shape);
                objs_.solid_velocity.push_back(o.kinematic ? o.velocity : Vec3{});
            }
            if (o.role == Role::Rigid) bodies_.push_back(make_rigid_body(o, D, dx_ / 2));
            if (o.role == Role::Fluid || o.role == Role::Soft) seed(o, nullptr);
        }
        if (!objs_.heaters.empty() || !objs_.fuels.empty()) warnings_.push_back("MPM ignores heaters and fuel");
        if (x_.size() > kMaxParticles) throw std::invalid_argument("scene needs more than 8M particles; increase resolution");
        grid_m_.assign(nodes_, 0);
        grid_v_.assign(nodes_, Vec<D>{});
    }

    std::string method() const override { return "MPM (MLS, elastic / snow / sand / fluid)"; }
    int dim() const override { return D; }
    double time() const override { return t_; }

    void advance(double frame_dt) override {
        auto t0 = Clock::now();
        timings_.assign(3, {"", 0.0});
        substeps_ = run_substeps(
            frame_dt, [&] { return stable_dt(); }, [&](double dt) { step(static_cast<Real>(dt)); }, cancel_, last_dt_, &warnings_);
        timings_.push_back({"total", ms_since(t0)});
    }

    Diagnostics diagnostics() const override {
        Diagnostics d;
        d.time = t_;
        d.dt = last_dt_;
        d.substeps = substeps_;
        double ke = 0, pe = 0, mass = 0, vmax = 0;
        for (std::size_t p = 0; p < x_.size(); ++p) {
            double m = mats_[mat_[p]].mass;
            mass += m;
            ke += 0.5 * m * length2(v_[p]);
            pe -= m * dot(gravity_, x_[p] - lo_);
            vmax = std::max(vmax, static_cast<double>(length(v_[p])));
        }
        for (const auto& b : bodies_) {
            ke += b.kinetic_energy();
            pe -= b.mass * dot(to3(gravity_), b.x() - to3(lo_));
        }
        d.values = {{"particles", static_cast<double>(x_.size())},
                    {"mass [kg]", mass},
                    {"kinetic energy [J]", ke},
                    {"potential energy [J]", pe},
                    {"total mechanical energy [J]", ke + pe},
                    {"max speed [m/s]", vmax},
                    {"rigid bodies", static_cast<double>(bodies_.size())}};
        for (std::size_t b = 0; b < bodies_.size(); ++b) {
            d.values.push_back({"body " + std::to_string(b) + " height [m]", bodies_[b].x()[1]});
            d.values.push_back({"body " + std::to_string(b) + " speed [m/s]", length(bodies_[b].v)});
        }
        for (const auto& t : timings_)
            if (!t.first.empty()) d.timings_ms.push_back(t);
        d.warnings = warnings_;
        return d;
    }

    std::vector<ParticleView> particles() const override {
        ParticleView pv;
        pv.name = "material points";
        pv.count = x_.size();
        pv.dim = D;
        pv.positions = x_.empty() ? nullptr : x_[0].v.data();
        pv.velocities = v_.empty() ? nullptr : v_[0].v.data();
        pv.radius = dx_ * Real(0.3);
        pv.material = mat_.data();
        for (const PointMaterial& pm : mats_) pv.palette.push_back(pm.m.color);
        speed_.resize(x_.size());
        J_.resize(x_.size());
        for (std::size_t p = 0; p < x_.size(); ++p) {
            speed_[p] = length(v_[p]);
            J_[p] = determinant(F_[p]);
        }
        pv.scalars = {{"speed", "m/s", speed_.data()}, {"volume ratio J", "", J_.data()}, {"plastic J", "", Jp_.data()}};
        return {pv};
    }

    std::vector<Shape> solids() const override {
        std::vector<Shape> s = objs_.solids;
        for (const auto& b : bodies_) s.push_back(b.shape);
        return s;
    }

    Vec3 velocity_at(const Vec3& p3) const override {
        // Multilinear interpolation of the last grid velocities, over nodes that carried mass.
        Vec<D> p = to_d<D>(p3);
        IVec<D> base, two;
        Vec<D> f;
        for (int d = 0; d < D; ++d) {
            Real g = std::clamp((p[d] - lo_[d]) / dx_, Real(0), static_cast<Real>(n_[d]) - Real(1e-3));
            base[d] = static_cast<int>(g);
            f[d] = g - static_cast<Real>(base[d]);
        }
        two.fill(2);
        Vec<D> u{};
        Real wsum = 0;
        for_each_cell<D>(two, [&](const IVec<D>& o) {
            IVec<D> c;
            Real w = 1;
            for (int d = 0; d < D; ++d) {
                c[d] = base[d] + o[d];
                w *= o[d] ? f[d] : 1 - f[d];
            }
            std::size_t i = node_index(c);
            if (i < grid_m_.size() && grid_m_[i] > 0) {
                u += grid_v_[i] * w;
                wsum += w;
            }
        });
        return wsum > 0 ? to3(u / wsum) : Vec3{};
    }

    std::vector<ParamSpec> param_specs() const override {
        return {{"cfl", "CFL number", "", "Fraction of a cell the fastest wave may cross per substep", cfl_, 0.05, 1, true},
                {"bulk_modulus", "Fluid bulk modulus", "Pa", "Stiffness of MPM liquids; real water is 2.2e9 (scaled down for speed)", bulk_,
                 1e3, 1e8, true},
                {"stiffness_scale", "Stiffness scale", "", "Multiplies every material's Young's modulus", stiffness_, 0.01, 100, true},
                {"wall_friction", "Wall friction", "", "Coulomb friction against walls and obstacles", friction_, 0, 2, true}};
    }
    ParamResult set_param(const std::string& key, double value) override {
        for (const ParamSpec& p : param_specs()) {
            if (p.key != key) continue;
            if (!(value >= p.min && value <= p.max)) return ParamResult::OutOfRange;
            Real v = static_cast<Real>(value);
            if (key == "cfl") cfl_ = v;
            if (key == "bulk_modulus") bulk_ = v;
            if (key == "stiffness_scale") stiffness_ = v;
            if (key == "wall_friction") friction_ = v;
            return ParamResult::Applied;
        }
        return ParamResult::Unknown;
    }

    void serialize(StateIO& io) override {
        io.io(t_);
        io.io(x_);
        io.io(v_);
        io.io(C_);
        io.io(F_);
        io.io(Jp_);
        io.io(mat_);
        io.io(rng_);
        for (auto& b : bodies_) {
            io.io(b.shape.position);
            io.io(b.shape.rotation);
            io.io(b.v);
            io.io(b.w);
        }
        objs_.serialize(io);
        if (io.loading()) {
            std::size_t n = x_.size();
            if (v_.size() != n || C_.size() != n || F_.size() != n || Jp_.size() != n || mat_.size() != n)
                throw std::runtime_error("checkpoint does not match the scene");
            for (auto m : mat_)
                if (m >= mats_.size()) throw std::runtime_error("checkpoint does not match the scene");
        }
    }

private:
    struct PointMaterial {
        Material m;
        Real mu = 0, lambda = 0, mass = 0, volume = 0, alpha = 0;  // alpha: Drucker-Prager friction coefficient
    };

    GridObjects<D> objs_;
    std::vector<RigidBody> bodies_;
    std::vector<PointMaterial> mats_;
    std::vector<Vec<D>> x_, v_;
    std::vector<Mat<D>> C_, F_;
    std::vector<Real> Jp_;
    std::vector<std::uint8_t> mat_;
    // Per-substep scratch.
    std::vector<std::array<std::array<Real, 3>, D>> w_;
    std::vector<IVec<D>> base_;
    std::vector<Mat<D>> affine_;
    std::vector<std::uint32_t> bin_start_, bin_sorted_;
    std::vector<Real> grid_m_;
    std::vector<Vec<D>> node_impulse_;
    std::vector<Vec<D>> grid_v_;
    mutable std::vector<Real> speed_, J_;
    Rng rng_;
    IVec<D> n_{};
    std::size_t nodes_ = 0;
    Vec<D> lo_{}, hi_{}, gravity_{};
    Real dx_ = 0, cfl_ = 0.4f, bulk_ = 2e5, friction_ = 0.3f, stiffness_ = 1;
    double t_ = 0, last_dt_ = 0;
    int substeps_ = 0;
    std::vector<std::pair<std::string, double>> timings_;
    std::vector<std::string> warnings_;

    static constexpr int kPerAxis = 2;

    std::uint8_t material_index(const SceneObject& o) {
        const Material& m = find_material(o.material);
        for (std::size_t i = 0; i < mats_.size(); ++i)
            if (mats_[i].m.name == m.name && (o.density <= 0 || mats_[i].m.density == o.density)) return static_cast<std::uint8_t>(i);
        if (mats_.size() >= 255) throw std::invalid_argument("too many materials");
        PointMaterial pm;
        pm.m = m;
        if (o.density > 0) pm.m.density = o.density;
        if (o.role == Role::Soft && pm.m.model == MaterialModel::Fluid) pm.m.model = MaterialModel::Elastic;
        if (pm.m.model == MaterialModel::Rigid || pm.m.model == MaterialModel::Gas) pm.m.model = MaterialModel::Elastic;
        pm.volume = std::pow(dx_ / kPerAxis, D);
        pm.mass = pm.m.density * pm.volume;
        Real sinphi = std::sin(pm.m.friction_angle * std::numbers::pi_v<Real> / 180);
        pm.alpha = std::sqrt(Real(2) / 3) * 2 * sinphi / (3 - sinphi);
        mats_.push_back(pm);
        update_moduli();
        return static_cast<std::uint8_t>(mats_.size() - 1);
    }
    void update_moduli() {
        for (auto& pm : mats_) {
            Real E = pm.m.youngs_modulus * stiffness_, nu = pm.m.poisson_ratio;
            pm.mu = E / (2 * (1 + nu));
            pm.lambda = E * nu / ((1 + nu) * (1 - 2 * nu));
        }
    }

    // Jittered 2^D points per cell inside the object's shape (top-up mode for emitters).
    void seed(const SceneObject& o, const std::vector<int>* count) {
        std::uint8_t mi = material_index(o);
        const Real sub = dx_ / kPerAxis;
        Vec<D> vel = to_d<D>(o.velocity);
        for_each_cell<D>(n_, [&](const IVec<D>& c) {
            if (count) {
                std::size_t ci = 0;
                for (int d = D - 1; d >= 0; --d) ci = ci * static_cast<std::size_t>(n_[d]) + static_cast<std::size_t>(c[d]);
                if ((*count)[ci] >= (1 << D) / 2) return;
            }
            IVec<D> k;
            k.fill(kPerAxis);
            for_each_cell<D>(k, [&](const IVec<D>& s) {
                Vec<D> p;
                for (int d = 0; d < D; ++d)
                    p[d] = lo_[d] + static_cast<Real>(c[d]) * dx_ + (static_cast<Real>(s[d]) + Real(0.5)) * sub +
                           static_cast<Real>(rng_.uniform(-0.3, 0.3)) * sub;
                if (o.shape.sdf(p) >= 0) return;
                bool blocked = false;
                for (const Shape& sh : objs_.solids) blocked |= sh.sdf(p) < 0;
                for (int d = 0; d < D; ++d) blocked |= p[d] < lo_[d] + dx_ * Real(1.5) || p[d] > hi_[d] - dx_ * Real(1.5);
                if (blocked) return;
                x_.push_back(p);
                v_.push_back(vel);
                C_.push_back(Mat<D>{});
                F_.push_back(Mat<D>::identity());
                Jp_.push_back(1);
                mat_.push_back(mi);
            });
        });
    }

    Real wave_speed() const {
        Real c = 0;
        for (const auto& pm : mats_) {
            Real k = pm.m.model == MaterialModel::Fluid ? bulk_ : pm.lambda + 2 * pm.mu;
            c = std::max(c, std::sqrt(k / pm.m.density));
        }
        return c;
    }
    double stable_dt() const {
        Real vmax = 0;
        for (const auto& v : v_) vmax = std::max(vmax, length(v));
        for (const auto& b : bodies_) vmax = std::max(vmax, length(b.v));
        double dt = cfl_ * dx_ / (vmax + wave_speed() + Real(1e-6));
        for (const auto& pm : mats_)  // explicit viscosity: dt < rho dx^2 / (2 D mu)
            if (pm.m.model == MaterialModel::Fluid && pm.m.viscosity > 0)
                dt = std::min(dt, 0.5 * pm.m.density * dx_ * dx_ / (2 * D * pm.m.viscosity));
        return dt;
    }

    std::size_t node_index(const IVec<D>& c) const {
        std::size_t i = static_cast<std::size_t>(c[D - 1]);
        for (int d = D - 2; d >= 0; --d) i = i * static_cast<std::size_t>(n_[d] + 1) + static_cast<std::size_t>(c[d]);
        return i;
    }
    IVec<D> node_coord(std::size_t i) const {
        IVec<D> c;
        for (int d = 0; d < D; ++d) {
            c[d] = static_cast<int>(i % static_cast<std::size_t>(n_[d] + 1));
            i /= static_cast<std::size_t>(n_[d] + 1);
        }
        return c;
    }
    Vec<D> node_pos(const IVec<D>& c) const {
        Vec<D> p;
        for (int d = 0; d < D; ++d) p[d] = lo_[d] + static_cast<Real>(c[d]) * dx_;
        return p;
    }

    // Kirchhoff stress of particle p (Hu et al. 2018 notation).
    Mat<D> kirchhoff(std::size_t p) const {
        const PointMaterial& pm = mats_[mat_[p]];
        const Mat<D>& F = F_[p];
        Real J = determinant(F);
        switch (pm.m.model) {
            case MaterialModel::Fluid: {
                Mat<D> tau = Mat<D>::identity() * (bulk_ * (J - 1) * J);
                return tau + (C_[p] + C_[p].transposed()) * (pm.m.viscosity * J);  // Newtonian viscosity
            }
            case MaterialModel::Sand: {
                Mat<D> U, V;
                Vec<D> s;
                svd(F, U, s, V);
                Vec<D> eps;
                Real tr = 0;
                for (int i = 0; i < D; ++i) {
                    eps[i] = std::log(std::max(std::abs(s[i]), Real(1e-6)));
                    tr += eps[i];
                }
                Vec<D> t;
                for (int i = 0; i < D; ++i) t[i] = 2 * pm.mu * eps[i] + pm.lambda * tr;
                return U * diag(t) * U.transposed();
            }
            default: {  // elastic and snow: fixed corotated, snow hardens with compaction
                Real h = pm.m.model == MaterialModel::Snow ? std::exp(10 * (1 - Jp_[p])) : Real(1);
                Mat<D> U, V;
                Vec<D> s;
                svd(F, U, s, V);
                Mat<D> R = U * V.transposed();
                return (F - R) * F.transposed() * (2 * pm.mu * h) + Mat<D>::identity() * (pm.lambda * h * (J - 1) * J);
            }
        }
    }

    void step(Real dt) {
        auto t0 = Clock::now();
        const std::size_t P = x_.size();
        const Real inv_dx = 1 / dx_;
        // 1) Per-particle weights and the MLS-MPM affine momentum (stress + APIC).
        w_.resize(P);
        base_.resize(P);
        affine_.resize(P);
        parallel_for(0, P, [&](std::size_t p) {
            for (int d = 0; d < D; ++d) {
                Real xg = (x_[p][d] - lo_[d]) * inv_dx;
                int b = std::clamp(static_cast<int>(std::floor(xg - Real(0.5))), 0, n_[d] - 2);
                Real f = xg - static_cast<Real>(b);
                base_[p][d] = b;
                w_[p][d] = {Real(0.5) * (Real(1.5) - f) * (Real(1.5) - f), Real(0.75) - (f - 1) * (f - 1),
                            Real(0.5) * (f - Real(0.5)) * (f - Real(0.5))};
            }
            const PointMaterial& pm = mats_[mat_[p]];
            affine_[p] = kirchhoff(p) * (-dt * pm.volume * 4 * inv_dx * inv_dx) + C_[p] * pm.mass;
        });
        // Bin particles by base cell (counting sort) so nodes can gather deterministically.
        IVec<D> nb;
        std::size_t bins = 1;
        for (int d = 0; d < D; ++d) {
            nb[d] = n_[d] - 1;
            bins *= static_cast<std::size_t>(nb[d]);
        }
        auto bin_of = [&](const IVec<D>& b) {
            std::size_t i = static_cast<std::size_t>(b[D - 1]);
            for (int d = D - 2; d >= 0; --d) i = i * static_cast<std::size_t>(nb[d]) + static_cast<std::size_t>(b[d]);
            return i;
        };
        bin_start_.assign(bins + 1, 0);
        for (std::size_t p = 0; p < P; ++p) ++bin_start_[bin_of(base_[p]) + 1];
        for (std::size_t b = 0; b < bins; ++b) bin_start_[b + 1] += bin_start_[b];
        bin_sorted_.resize(P);
        {
            std::vector<std::uint32_t> fill(bin_start_.begin(), bin_start_.end() - 1);
            for (std::size_t p = 0; p < P; ++p) bin_sorted_[fill[bin_of(base_[p])]++] = static_cast<std::uint32_t>(p);
        }
        // 2) Particle to grid (gather per node).
        parallel_for(
            0, nodes_,
            [&](std::size_t i) {
                IVec<D> c = node_coord(i);
                Real m = 0;
                Vec<D> mv{};
                Vec<D> xi = node_pos(c);
                IVec<D> span;
                span.fill(3);
                for_each_cell<D>(span, [&](const IVec<D>& o) {
                    IVec<D> b;
                    for (int d = 0; d < D; ++d) {
                        b[d] = c[d] - o[d];
                        if (b[d] < 0 || b[d] >= nb[d]) return;
                    }
                    std::size_t bi = bin_of(b);
                    for (std::uint32_t s = bin_start_[bi]; s < bin_start_[bi + 1]; ++s) {
                        std::uint32_t p = bin_sorted_[s];
                        Real w = 1;
                        for (int d = 0; d < D; ++d) w *= w_[p][d][o[d]];
                        const PointMaterial& pm = mats_[mat_[p]];
                        m += w * pm.mass;
                        mv += (v_[p] * pm.mass + affine_[p] * (xi - x_[p])) * w;
                    }
                });
                grid_m_[i] = m;
                grid_v_[i] = m > 0 ? mv / m : Vec<D>{};
            },
            256);
        timings_[0] = {"particles to grid", timings_[0].second + ms_since(t0)};
        t0 = Clock::now();

        // 3) Grid update: gravity, walls, obstacles, rigid bodies (two-way).
        parallel_for(0, nodes_, [&](std::size_t i) {
            if (grid_m_[i] <= 0) return;
            Vec<D>& v = grid_v_[i];
            v += gravity_ * dt;
            IVec<D> c = node_coord(i);
            for (int d = 0; d < D; ++d) {
                // Separating walls within two nodes of the boundary, with Coulomb friction.
                Vec<D> nrm{};
                if (c[d] < 3 && v[d] < 0) nrm[d] = 1;
                if (c[d] > n_[d] - 3 && v[d] > 0) nrm[d] = -1;
                if (nrm[d] != 0) collide(v, nrm, Vec<D>{});
            }
            Vec<D> xi = node_pos(c);
            for (std::size_t k = 0; k < objs_.solids.size(); ++k) {
                Real phi = objs_.solids[k].sdf(xi);
                if (phi < 0) collide(v, objs_.solids[k].normal(xi), to_d<D>(objs_.solid_velocity[k]));
            }
        });
        // Two-way rigid coupling: nodes inside a body are projected onto its velocity field; the
        // momentum they lose or gain acts on the body. Per-node impulses are summed serially (deterministic).
        node_impulse_.resize(nodes_);
        for (RigidBody& body : bodies_) {
            parallel_for(0, nodes_, [&](std::size_t i) {
                node_impulse_[i] = Vec<D>{};
                if (grid_m_[i] <= 0) return;
                Vec<D> xi = node_pos(node_coord(i));
                if (body.shape.sdf(xi) >= 0) return;
                Vec<D> before = grid_v_[i];
                collide(grid_v_[i], body.shape.normal(xi), to_d<D>(body.point_velocity(to3(xi))));
                node_impulse_[i] = (grid_v_[i] - before) * grid_m_[i];  // impulse the body gave the material
            });
            for (std::size_t i = 0; i < nodes_; ++i) {
                if (length2(node_impulse_[i]) == 0) continue;
                Vec3 j = to3(node_impulse_[i]);
                body.force -= j / dt;
                body.torque -= cross(to3(node_pos(node_coord(i))) - body.x(), j) / dt;
            }
            body.integrate(dt, to3(gravity_));
        }
        if (!bodies_.empty()) resolve_rigid_contacts(bodies_, objs_.solids, to3(lo_), to3(hi_), D, dt);
        timings_[1] = {"grid update", timings_[1].second + ms_since(t0)};
        t0 = Clock::now();

        // 4) Grid to particles, deformation update and plasticity.
        parallel_for(0, P, [&](std::size_t p) {
            Vec<D> v{};
            Mat<D> B{};
            IVec<D> span;
            span.fill(3);
            for_each_cell<D>(span, [&](const IVec<D>& o) {
                IVec<D> c;
                Real w = 1;
                for (int d = 0; d < D; ++d) {
                    c[d] = base_[p][d] + o[d];
                    w *= w_[p][d][o[d]];
                }
                const Vec<D>& vi = grid_v_[node_index(c)];
                v += vi * w;
                B = B + outer(vi, node_pos(c) - x_[p]) * (w * 4 * inv_dx * inv_dx);
            });
            v_[p] = v;
            C_[p] = B;
            x_[p] += v * dt;
            for (int d = 0; d < D; ++d) x_[p][d] = std::clamp(x_[p][d], lo_[d] + dx_ * Real(1.01), hi_[d] - dx_ * Real(1.01));
            F_[p] = (Mat<D>::identity() + B * dt) * F_[p];
            plasticity(p);
        });
        timings_[2] = {"grid to particles", timings_[2].second + ms_since(t0)};
        emit_and_sink();
        t_ += dt;
    }

    // Grid velocity boundary condition against a solid moving at vs: no penetration, Coulomb friction.
    void collide(Vec<D>& v, const Vec<D>& n, const Vec<D>& vs) const {
        Vec<D> rel = v - vs;
        Real vn = dot(rel, n);
        if (vn >= 0) return;
        Vec<D> vt = rel - n * vn;
        Real vtl = length(vt);
        vt = vtl > -friction_ * vn ? vt * (1 + friction_ * vn / vtl) : Vec<D>{};
        v = vs + vt;
    }

    void plasticity(std::size_t p) {
        const PointMaterial& pm = mats_[mat_[p]];
        Mat<D>& F = F_[p];
        switch (pm.m.model) {
            case MaterialModel::Fluid: {  // keep only the volume change
                Real J = determinant(F);
                F = Mat<D>::identity() * std::pow(std::max(J, Real(1e-6)), Real(1) / D);
                break;
            }
            case MaterialModel::Snow: {
                Mat<D> U, V;
                Vec<D> s;
                svd(F, U, s, V);
                Real before = 1, after = 1;
                for (int i = 0; i < D; ++i) {
                    before *= s[i];
                    s[i] = std::clamp(s[i], Real(1 - 2.5e-2), Real(1 + 7.5e-3));
                    after *= s[i];
                }
                Jp_[p] = std::clamp(Jp_[p] * before / after, Real(0.6), Real(20));
                F = U * diag(s) * V.transposed();
                break;
            }
            case MaterialModel::Sand: {  // Drucker-Prager return mapping in log-strain space
                Mat<D> U, V;
                Vec<D> s;
                svd(F, U, s, V);
                Vec<D> eps;
                Real tr = 0;
                for (int i = 0; i < D; ++i) {
                    eps[i] = std::log(std::max(std::abs(s[i]), Real(1e-6)));
                    tr += eps[i];
                }
                Vec<D> dev = eps;
                for (int i = 0; i < D; ++i) dev[i] -= tr / D;
                Real devn = length(dev);
                if (tr >= 0) {  // pulled apart: cohesionless sand carries no stress
                    for (int i = 0; i < D; ++i) s[i] = 1;
                } else if (devn > Real(1e-10)) {
                    Real dgamma = devn + (D * pm.lambda + 2 * pm.mu) / (2 * pm.mu) * tr * pm.alpha;
                    if (dgamma > 0) {
                        Vec<D> h = eps - dev * (dgamma / devn);
                        for (int i = 0; i < D; ++i) s[i] = std::exp(h[i]);
                    }
                }
                F = U * diag(s) * V.transposed();
                break;
            }
            default:
                break;
        }
    }

    void emit_and_sink() {
        if (!objs_.sinks.empty()) {
            std::size_t w = 0;
            for (std::size_t p = 0; p < x_.size(); ++p) {
                bool gone = false;
                for (const auto& s : objs_.sinks) gone |= s.shape.sdf(x_[p]) < 0;
                if (gone) continue;
                x_[w] = x_[p];
                v_[w] = v_[p];
                C_[w] = C_[p];
                F_[w] = F_[p];
                Jp_[w] = Jp_[p];
                mat_[w] = mat_[p];
                ++w;
            }
            x_.resize(w);
            v_.resize(w);
            C_.resize(w);
            F_.resize(w);
            Jp_.resize(w);
            mat_.resize(w);
        }
        if (objs_.emitters.empty() || x_.size() >= kMaxParticles) return;
        std::vector<int> count(grid_cells(), 0);
        for (const auto& p : x_) {
            std::size_t ci = 0;
            for (int d = D - 1; d >= 0; --d)
                ci = ci * static_cast<std::size_t>(n_[d]) +
                     static_cast<std::size_t>(std::clamp(static_cast<int>((p[d] - lo_[d]) / dx_), 0, n_[d] - 1));
            ++count[ci];
        }
        for (const auto& e : objs_.emitters) {
            Vec<D> vel = to_d<D>(e.velocity);
            for (std::size_t p = 0; p < x_.size(); ++p)
                if (e.shape.sdf(x_[p]) < 0) v_[p] = vel;
            seed(e, &count);
        }
    }
    std::size_t grid_cells() const {
        std::size_t c = 1;
        for (int d = 0; d < D; ++d) c *= static_cast<std::size_t>(n_[d]);
        return c;
    }
};

}  // namespace

std::unique_ptr<Solver> make_mpm(const SceneSetup& s) {
    if (s.dim == 2) return std::make_unique<MpmSolver<2>>(s);
    if (s.dim == 3) return std::make_unique<MpmSolver<3>>(s);
    throw std::invalid_argument("dim must be 2 or 3");
}

}  // namespace fx
