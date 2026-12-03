// Position Based Fluids (Macklin & Müller 2013) in a unified particle framework
// (after Macklin et al. 2014):
//  - fluid density constraints with constraint-force-mixing relaxation,
//  - soft bodies as XPBD lattice springs (Macklin et al. 2016) with strain-based fracture,
//  - rigid bodies as shape-matched particle clusters (Müller et al. 2005),
//  - granular grains with contact constraints and Coulomb friction,
//  - fluid-solid coupling through mass-weighted contact constraints, so every
//    interaction conserves momentum and stays stable under the Jacobi solve.
// Equations and limits: docs/SOLVERS.md#pbf.
#include <chrono>
#include <cmath>

#include "fluidx/solvers/kernels.hpp"
#include "fluidx/solvers/particle_common.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace fx {
namespace {

using Clock = std::chrono::steady_clock;
double ms_since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

constexpr int kFluid = -1;
constexpr int kGranular = -2;

// Rotation part of A (polar decomposition) by the iterative quaternion method of
// Müller et al. 2016, "A Robust Method to Extract the Rotational Part of Deformations".
Quat extract_rotation(const Mat<3>& A, Quat q, int iterations = 8) {
    for (int it = 0; it < iterations; ++it) {
        Vec3 c[3] = {q.rotate({1, 0, 0}), q.rotate({0, 1, 0}), q.rotate({0, 0, 1})};
        Vec3 a[3] = {{A(0, 0), A(1, 0), A(2, 0)}, {A(0, 1), A(1, 1), A(2, 1)}, {A(0, 2), A(1, 2), A(2, 2)}};
        Vec3 omega = (cross(c[0], a[0]) + cross(c[1], a[1]) + cross(c[2], a[2])) /
                     (std::abs(dot(c[0], a[0]) + dot(c[1], a[1]) + dot(c[2], a[2])) + Real(1e-9));
        Real w = length(omega);
        if (w < 1e-9f) break;
        q = Quat::from_axis_angle(omega / w, w) * q;
        q.normalize();
    }
    return q;
}

template <int D>
class PbfSolver final : public Solver {
public:
    explicit PbfSolver(const SceneSetup& s) : K_(Real(2) * s.resolution) {
        ps_.accept_soft = true;
        ps_.rigid_as_groups = true;
        ps_.init(s);
        h_ = s.resolution;
        iterations_ = static_cast<int>(std::clamp(s.param("iterations", 4.0), 1.0, 50.0));
        substeps_per_frame_ = static_cast<int>(std::clamp(s.param("substeps", 4.0), 1.0, 100.0));
        vorticity_eps_ = static_cast<Real>(s.param("vorticity_confinement", 0.0));
        stiffness_scale_ = static_cast<Real>(s.param("stiffness_scale", 1.0));
        fracture_strain_ = static_cast<Real>(s.param("fracture_strain", 0.0));
        friction_ = static_cast<Real>(s.param("granular_friction", 0.6));
        relaxation_ = static_cast<Real>(s.param("relaxation", 0.2));
        for (std::size_t i = 0; i < ps_.size(); ++i) {
            MaterialModel m = ps_.materials[ps_.mat[i]].model;
            if (ps_.group[i] == kFluid && (m == MaterialModel::Sand || m == MaterialModel::Snow)) ps_.group[i] = kGranular;
        }
        // Rest density of the poly6 kernel on the seeding lattice, so a lattice at rest satisfies C = 0,
        // and |grad C|^2 of a full rest neighbourhood (the CFM relaxation is a fraction of it).
        IVec<D> n{};
        n.fill(5);
        Real sum = 0;
        for_each_cell<D>(n, [&](const IVec<D>& c) {
            Vec<D> r;
            for (int d = 0; d < D; ++d) r[d] = static_cast<Real>(c[d] - 2) * h_;
            sum += K_.W(length(r));
        });
        ps_.volume = 1 / sum;
        Vec<D> gsum{};
        for_each_cell<D>(n, [&](const IVec<D>& c) {
            Vec<D> r;
            for (int d = 0; d < D; ++d) r[d] = static_cast<Real>(2 - c[d]) * h_;
            Real l = length(r);
            if (l == 0) return;
            Vec<D> g = K_.gradW(r, l) * ps_.volume;
            gsum += g;
            grad2_rest_ += length2(g);
        });
        grad2_rest_ += length2(gsum);

        is_rigid_.assign(static_cast<std::size_t>(ps_.soft_bodies), 0);
        for (const auto& rg : ps_.rigid_groups) is_rigid_[static_cast<std::size_t>(rg.group)] = 1;
        if (!ps_.bodies.empty()) ps_.warnings.push_back("internal: rigid bodies should be particle groups in PBF");
        build_springs();
        build_rigid_rest();
        ps_.compact_extra = [this](const std::vector<char>& keep) { on_compact(keep); };
        resize_scratch();
    }

    std::string method() const override { return "PBF (position based fluids + XPBD solids)"; }
    int dim() const override { return D; }
    double time() const override { return t_; }

    void advance(double frame_dt) override {
        auto t0 = Clock::now();
        timings_.assign(3, {"", 0.0});
        warnings_ = ps_.warnings;
        double sub = frame_dt / substeps_per_frame_;
        substeps_ = run_substeps(
            frame_dt,
            [&] {
                double vmax = ps_.max_speed();
                return vmax > 0 ? std::min(sub, 0.4 * h_ / vmax) : sub;  // move at most 0.4 h per substep
            },
            [&](double dt) { substep(static_cast<Real>(dt)); }, cancel_, last_dt_, &warnings_);
        timings_.push_back({"total", ms_since(t0)});
    }

    Diagnostics diagnostics() const override {
        Diagnostics d;
        d.time = t_;
        d.dt = last_dt_;
        d.substeps = substeps_;
        double err = 0, err_max = 0;
        std::size_t nf = 0;
        for (std::size_t i = 0; i < ps_.size(); ++i)
            if (ps_.group[i] == kFluid && i < density_.size() && density_[i] > 0) {
                double e = density_[i] / ps_.rest_density(i) - 1;
                if (e > -0.05) {
                    err += std::abs(e);
                    err_max = std::max(err_max, std::abs(e));
                    ++nf;
                }
            }
        std::size_t intact = 0;
        for (const Spring& sp : springs_) intact += sp.broken ? 0 : 1;
        double ke = ps_.kinetic_energy(), pe = ps_.potential_energy();
        d.values = {{"particles", static_cast<double>(ps_.size())},
                    {"mass [kg]", ps_.total_mass()},
                    {"kinetic energy [J]", ke},
                    {"potential energy [J]", pe},
                    {"total mechanical energy [J]", ke + pe},
                    {"max speed [m/s]", ps_.max_speed()},
                    {"mean density error [%]", nf ? 100 * err / static_cast<double>(nf) : 0},
                    {"max density error [%]", 100 * err_max},
                    {"constraint iterations", static_cast<double>(iterations_)},
                    {"intact springs", static_cast<double>(intact)},
                    {"broken springs", static_cast<double>(springs_.size() - intact)},
                    {"rigid bodies", static_cast<double>(rigid_.size())}};
        for (std::size_t b = 0; b < rigid_.size(); ++b) {
            d.values.push_back({"body " + std::to_string(b) + " height [m]", rigid_[b].com[1]});
            d.values.push_back({"body " + std::to_string(b) + " speed [m/s]", length(rigid_[b].vel)});
        }
        for (const auto& t : timings_)
            if (!t.first.empty()) d.timings_ms.push_back(t);
        d.warnings = warnings_;
        return d;
    }

    std::vector<ParticleView> particles() const override {
        ParticleView pv;
        pv.name = "particles";
        pv.count = ps_.size();
        pv.dim = D;
        pv.positions = ps_.x.empty() ? nullptr : ps_.x[0].v.data();
        pv.velocities = ps_.v.empty() ? nullptr : ps_.v[0].v.data();
        pv.radius = h_ * Real(0.5);
        pv.material = ps_.mat.data();
        for (const Material& m : ps_.materials) pv.palette.push_back(m.color);
        speed_.resize(ps_.size());
        phase_.resize(ps_.size());
        for (std::size_t i = 0; i < ps_.size(); ++i) {
            speed_[i] = length(ps_.v[i]);
            phase_[i] = static_cast<Real>(ps_.group[i]);
        }
        pv.scalars = {{"speed", "m/s", speed_.data()},
                      {"density", "kg/m^3", density_.data()},
                      {"phase", "-1 fluid, -2 granular, >=0 body", phase_.data()},
                      {"vorticity", "1/s", omega_.data()},
                      {"temperature", "K", ps_.T.data()}};
        return {pv};
    }

    std::vector<Shape> solids() const override {
        std::vector<Shape> s = ps_.statics;
        for (std::size_t b = 0; b < rigid_.size(); ++b) {
            Shape sh = ps_.rigid_groups[b].shape;
            sh.rotation = rigid_[b].rot * sh.rotation;
            sh.rotation.normalize();
            sh.position = to3(rigid_[b].com) + rigid_[b].rot.rotate(ps_.rigid_groups[b].center_offset);
            s.push_back(sh);
        }
        return s;
    }

    Vec3 velocity_at(const Vec3& p3) const override {
        Vec<D> p = to_d<D>(p3), u{};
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
        return {
            {"iterations", "Solver iterations", "", "Constraint projection iterations per substep", double(iterations_), 1, 50, true},
            {"substeps", "Substeps per frame", "", "More substeps = stiffer, more accurate", double(substeps_per_frame_), 1, 100, true},
            {"vorticity_confinement", "Vorticity confinement", "1/s", "Re-injects small-scale rotation lost to damping", vorticity_eps_, 0,
             1, true},
            {"stiffness_scale", "Soft body stiffness scale", "", "Multiplies material Young's modulus", stiffness_scale_, 0.001, 1000,
             true},
            {"fracture_strain", "Fracture strain", "", "Springs break beyond this strain (0 = unbreakable)", fracture_strain_, 0, 10, true},
            {"granular_friction", "Granular friction", "", "Coulomb coefficient between grains", friction_, 0, 2, true},
            {"relaxation", "Constraint relaxation", "",
             "Constraint force mixing as a fraction of the rest gradient norm; higher = softer, more stable", relaxation_, 0, 10, true}};
    }

    ParamResult set_param(const std::string& key, double value) override {
        auto set = [&](auto& field, double lo, double hi) {
            if (!(value >= lo && value <= hi)) return ParamResult::OutOfRange;
            field = static_cast<std::remove_reference_t<decltype(field)>>(value);
            return ParamResult::Applied;
        };
        if (key == "iterations") return set(iterations_, 1, 50);
        if (key == "substeps") return set(substeps_per_frame_, 1, 100);
        if (key == "vorticity_confinement") return set(vorticity_eps_, 0, 1);
        if (key == "stiffness_scale") return set(stiffness_scale_, 0.001, 1000);
        if (key == "fracture_strain") return set(fracture_strain_, 0, 10);
        if (key == "granular_friction") return set(friction_, 0, 2);
        if (key == "relaxation") return set(relaxation_, 0, 10);
        if (key == "gravity_y") {
            ps_.gravity[1] = static_cast<Real>(value);
            return ParamResult::Applied;
        }
        return ParamResult::Unknown;
    }

    void serialize(StateIO& io) override {
        ps_.min_particles = 0;  // springs index particles: a checkpoint must hold every particle they name
        for (const Spring& sp : springs_)
            ps_.min_particles = std::max<std::size_t>(ps_.min_particles, std::max(sp.a, sp.b) + std::size_t(1));
        ps_.serialize(io);
        io.io(t_);
        std::vector<std::uint8_t> broken(springs_.size());
        for (std::size_t k = 0; k < springs_.size(); ++k) broken[k] = springs_[k].broken;
        io.io(broken);
        std::vector<Rigid> rig = rigid_;
        io.io(rig);
        if (io.loading()) {
            if (broken.size() != springs_.size() || rig.size() != rigid_.size())
                throw std::runtime_error("checkpoint does not match the scene");
            for (std::size_t k = 0; k < springs_.size(); ++k) springs_[k].broken = broken[k];
            rigid_ = rig;
            resize_scratch();
            rebuild_adjacency();
        }
    }

private:
    struct Spring {
        std::uint32_t a, b;
        Real rest, compliance;
        std::uint8_t broken;
    };
    struct Rigid {
        Vec<D> com{}, vel{};
        Quat rot{};
    };

    void build_springs() {
        NeighborGrid<D> g;
        Vec<D> pad(2 * h_);
        g.build(ps_.x, Real(1.5) * h_, ps_.lo - pad, ps_.hi + pad);
        for (std::size_t i = 0; i < ps_.size(); ++i) {
            int gi = ps_.group[i];
            if (gi < 0 || is_rigid_[static_cast<std::size_t>(gi)]) continue;
            g.for_each_candidate(ps_.x[i], [&](std::uint32_t j) {
                if (j <= i || ps_.group[j] != gi) return;
                Real r = length(ps_.x[i] - ps_.x[j]);
                if (r > Real(1.5) * h_) return;
                // Rod of cross-section h^(D-1) and length r: k = E h^(D-1) / r; XPBD compliance = 1/k.
                Real E = ps_.materials[ps_.mat[i]].youngs_modulus;
                Real k = E * std::pow(h_, Real(D - 1)) / r;
                springs_.push_back({static_cast<std::uint32_t>(i), j, r, 1 / std::max(k, Real(1e-9)), 0});
            });
        }
        rebuild_adjacency();
    }

    void build_rigid_rest() {
        rigid_.assign(ps_.rigid_groups.size(), Rigid{});
        rest_.assign(ps_.size(), Vec<D>{});
        for (std::size_t b = 0; b < ps_.rigid_groups.size(); ++b) {
            int g = ps_.rigid_groups[b].group;
            Vec<D> com{};
            Real m = 0;
            for (std::size_t i = 0; i < ps_.size(); ++i)
                if (ps_.group[i] == g) {
                    com += ps_.x[i] * ps_.mass(i);
                    m += ps_.mass(i);
                }
            com /= m;
            for (std::size_t i = 0; i < ps_.size(); ++i)
                if (ps_.group[i] == g) rest_[i] = ps_.x[i] - com;
            rigid_[b].com = com;
            // The shape's centre offset was measured from the unweighted centroid; re-express from the COM.
            ps_.rigid_groups[b].center_offset = ps_.rigid_groups[b].shape.position - to3(com);
        }
    }

    // Moves each rigid cluster onto the best-fit rigid transform of its particles.
    void shape_match() {
        for (std::size_t b = 0; b < rigid_.size(); ++b) {
            int g = ps_.rigid_groups[b].group;
            Vec<D> com{};
            Real m = 0;
            for (std::size_t i = 0; i < ps_.size(); ++i)
                if (ps_.group[i] == g) {
                    com += ps_.x[i] * ps_.mass(i);
                    m += ps_.mass(i);
                }
            if (m <= 0) continue;
            com /= m;
            Quat q = rigid_[b].rot;
            if constexpr (D == 2) {
                Real s = 0, c = 0;
                for (std::size_t i = 0; i < ps_.size(); ++i)
                    if (ps_.group[i] == g) {
                        Vec<D> p = ps_.x[i] - com;
                        s += ps_.mass(i) * cross2(rest_[i], p);
                        c += ps_.mass(i) * dot(rest_[i], p);
                    }
                q = Quat::from_axis_angle({0, 0, 1}, std::atan2(s, c));
            } else {
                Mat<3> A{};
                for (std::size_t i = 0; i < ps_.size(); ++i)
                    if (ps_.group[i] == g) A = A + outer(to3(ps_.x[i] - com), to3(rest_[i])) * ps_.mass(i);
                q = extract_rotation(A, q);
            }
            rigid_[b].com = com;
            rigid_[b].rot = q;
            for (std::size_t i = 0; i < ps_.size(); ++i)
                if (ps_.group[i] == g) ps_.x[i] = com + to_d<D>(q.rotate(to3(rest_[i])));
        }
    }

    // Shape matching can leave a rotated cluster slightly inside a wall; leftover penetration would turn
    // into spurious velocity next substep, so translate each cluster rigidly out of contact.
    void depenetrate_rigid() {
        const Real margin = Real(0.5) * h_;
        for (std::size_t b = 0; b < rigid_.size(); ++b) {
            int g = ps_.rigid_groups[b].group;
            Vec<D> push{};
            for (std::size_t i = 0; i < ps_.size(); ++i) {
                if (ps_.group[i] != g) continue;
                const Vec<D>& p = ps_.x[i] + push;
                for (int d = 0; d < D; ++d) {
                    push[d] += std::max(Real(0), ps_.lo[d] + margin - p[d]);
                    push[d] -= std::max(Real(0), p[d] - (ps_.hi[d] - margin));
                }
                for (const Shape& sh : ps_.statics) {
                    Vec<D> q = ps_.x[i] + push;
                    Real phi = sh.sdf(q);
                    if (phi < Real(0.25) * margin) push += sh.normal(q) * (Real(0.25) * margin - phi);
                }
            }
            if (length2(push) == 0) continue;
            for (std::size_t i = 0; i < ps_.size(); ++i)
                if (ps_.group[i] == g) ps_.x[i] += push;
            rigid_[b].com += push;
        }
    }

    void rebuild_adjacency() {
        adj_start_.assign(ps_.size() + 1, 0);
        for (const Spring& sp : springs_) {
            ++adj_start_[sp.a + 1];
            ++adj_start_[sp.b + 1];
        }
        for (std::size_t i = 0; i < ps_.size(); ++i) adj_start_[i + 1] += adj_start_[i];
        adj_.resize(springs_.size() * 2);
        std::vector<std::uint32_t> fill(adj_start_.begin(), adj_start_.end() - 1);
        for (std::uint32_t k = 0; k < springs_.size(); ++k) {
            adj_[fill[springs_[k].a]++] = k;
            adj_[fill[springs_[k].b]++] = k;
        }
        spring_lambda_.assign(springs_.size(), 0);
    }

    void on_compact(const std::vector<char>& keep) {
        std::vector<std::uint32_t> remap(keep.size(), UINT32_MAX);
        std::uint32_t w = 0;
        for (std::size_t i = 0; i < keep.size(); ++i)
            if (keep[i]) remap[i] = w++;
        std::vector<Spring> kept;
        for (Spring sp : springs_)
            if (remap[sp.a] != UINT32_MAX && remap[sp.b] != UINT32_MAX) {
                sp.a = remap[sp.a];
                sp.b = remap[sp.b];
                kept.push_back(sp);
            }
        springs_ = std::move(kept);
        auto f = [&](auto& arr) {
            std::size_t k = 0;
            for (std::size_t i = 0; i < arr.size(); ++i)
                if (keep[i]) arr[k++] = arr[i];
            arr.resize(k);
        };
        f(prev_);
        f(density_);
        f(lambda_);
        f(dx_);
        f(omega_);
        f(rest_);
        needs_adjacency_ = true;
    }

    void resize_scratch() {
        std::size_t n = ps_.size();
        prev_.resize(n);
        density_.resize(n);
        lambda_.resize(n);
        dx_.resize(n);
        omega_.resize(n);
        rest_.resize(n);
    }

    Real inv_mass(std::size_t i) const { return 1 / ps_.mass(i); }

    void substep(Real dt) {
        auto t0 = Clock::now();
        const std::size_t n = ps_.size();
        const Real hs = K_.hs;
        // 1) Predict.
        parallel_for(0, n, [&](std::size_t i) {
            prev_[i] = ps_.x[i];
            ps_.v[i] += ps_.gravity * dt;
            ps_.x[i] += ps_.v[i] * dt;
        });
        ps_.build_grids(hs, false);
        timings_[0] = {"predict+neighbors", timings_[0].second + ms_since(t0)};
        t0 = Clock::now();
        std::fill(spring_lambda_.begin(), spring_lambda_.end(), Real(0));
        const Real eps = relaxation_ * grad2_rest_;
        const Real contact = h_;  // solids keep one particle spacing from everything else

        for (int it = 0; it < iterations_; ++it) {
            // 2a) Density constraint multipliers (fluid neighbours and static boundary only).
            parallel_for(0, n, [&](std::size_t i) {
                if (ps_.group[i] != kFluid) {
                    lambda_[i] = 0;
                    return;
                }
                Real rho0 = ps_.rest_density(i);
                Real rho = 0, grad2 = 0;
                Vec<D> gi{};
                ps_.grid.for_each_candidate(ps_.x[i], [&](std::uint32_t j) {
                    Vec<D> r = ps_.x[i] - ps_.x[j];
                    Real d = length(r);
                    if (d >= hs) return;
                    // Solid neighbours count with the fluid's own rest density (they occupy volume, not mass).
                    Real mj = ps_.group[j] == kFluid ? ps_.mass(j) : rho0 * ps_.volume;
                    rho += mj * K_.W(d);
                    if (j == i) return;
                    Vec<D> g = K_.gradW(r, d) * (mj / rho0);
                    gi += g;
                    if (ps_.group[j] == kFluid) grad2 += length2(g);
                });
                ps_.bgrid.for_each_candidate(ps_.x[i], [&](std::uint32_t b) {
                    Vec<D> r = ps_.x[i] - ps_.bx[b];
                    Real d = length(r);
                    if (d >= hs) return;
                    rho += rho0 * ps_.volume * ps_.bpsi[b] * K_.W(d);
                    gi += K_.gradW(r, d) * (ps_.volume * ps_.bpsi[b]);
                });
                grad2 += length2(gi);
                density_[i] = rho;
                Real C = std::max(Real(0), rho / rho0 - 1);  // unilateral: no tensile clustering at the surface
                lambda_[i] = -C / (grad2 + eps);
            });
            // 2b) Position corrections, gathered per particle (race-free, deterministic).
            parallel_for(0, n, [&](std::size_t i) {
                Vec<D> dens{}, cont{};
                int contacts = 0;
                const int gi = ps_.group[i];
                const Real wi = inv_mass(i);
                ps_.grid.for_each_candidate(ps_.x[i], [&](std::uint32_t j) {
                    if (j == i) return;
                    const int gj = ps_.group[j];
                    Vec<D> r = ps_.x[i] - ps_.x[j];
                    Real d = length(r);
                    if (gi == kFluid) {
                        if (d >= hs) return;
                        if (gj == kFluid)
                            dens += K_.gradW(r, d) * ((lambda_[i] + lambda_[j]) * ps_.mass(j) / ps_.rest_density(i));
                        else
                            dens += K_.gradW(r, d) * (lambda_[i] * ps_.volume);  // pushed off a solid like off a wall
                        return;
                    }
                    if (gj == kFluid) {
                        // Reaction on the solid: m_s dx_s = -m_f dx_f (momentum conserving).
                        if (d < hs)
                            dens += K_.gradW(r, d) *
                                    (lambda_[j] * ps_.mass(j) / ps_.rest_density(j) * ps_.rest_density(j) * ps_.volume / ps_.mass(i));
                        return;
                    }
                    if (gi == gj && gi >= 0) return;  // same body: springs or shape matching handle it
                    if (d >= contact || d < 1e-9f) return;
                    // Contact: push apart along the line of centres, split by inverse mass.
                    Real wj = inv_mass(j);
                    Vec<D> nrm = r / d;
                    Real pen = contact - d;
                    Vec<D> corr = nrm * (pen * wi / (wi + wj));
                    if (gi != kFluid && gj != kFluid) {
                        // Coulomb friction on the relative tangential displacement this substep.
                        Vec<D> rel = (ps_.x[i] - prev_[i]) - (ps_.x[j] - prev_[j]);
                        Vec<D> tang = rel - nrm * dot(rel, nrm);
                        Real tl = length(tang);
                        if (tl > 0) corr -= tang * (std::min(Real(1), friction_ * pen / tl) * wi / (wi + wj));
                    }
                    cont += corr;
                    ++contacts;
                });
                if (gi == kFluid)
                    ps_.bgrid.for_each_candidate(ps_.x[i], [&](std::uint32_t b) {
                        Vec<D> r = ps_.x[i] - ps_.bx[b];
                        Real d = length(r);
                        if (d < hs) dens += K_.gradW(r, d) * (lambda_[i] * ps_.volume * ps_.bpsi[b]);
                    });
                if (gi >= 0) {
                    // XPBD distance constraints (Jacobi): each endpoint applies its share.
                    for (std::uint32_t s = adj_start_[i]; s < adj_start_[i + 1]; ++s) {
                        const Spring& sp = springs_[adj_[s]];
                        if (sp.broken) continue;
                        std::uint32_t j = sp.a == i ? sp.b : sp.a;
                        Vec<D> r = ps_.x[i] - ps_.x[j];
                        Real d = length(r);
                        if (d < 1e-9f) continue;
                        Real alpha = sp.compliance / (stiffness_scale_ * dt * dt);
                        Real dl = (-(d - sp.rest) - alpha * spring_lambda_[adj_[s]]) / (wi + inv_mass(j) + alpha);
                        cont += r / d * (dl * wi);
                        ++contacts;
                    }
                }
                if (contacts > 1) cont *= Real(1) / static_cast<Real>(contacts);  // Jacobi averaging
                dx_[i] = dens + cont;
            });
            parallel_for(0, springs_.size(), [&](std::size_t k) {
                Spring& sp = springs_[k];
                if (sp.broken) return;
                Real d = length(ps_.x[sp.a] - ps_.x[sp.b]);
                Real alpha = sp.compliance / (stiffness_scale_ * dt * dt);
                spring_lambda_[k] += (-(d - sp.rest) - alpha * spring_lambda_[k]) / (inv_mass(sp.a) + inv_mass(sp.b) + alpha);
            });
            parallel_for(0, n, [&](std::size_t i) {
                ps_.x[i] += dx_[i];
                ps_.project(i);
            });
            shape_match();
        }
        depenetrate_rigid();
        timings_[1] = {"constraints", timings_[1].second + ms_since(t0)};
        t0 = Clock::now();

        // 3) Velocity update, XSPH viscosity, vorticity confinement.
        parallel_for(0, n, [&](std::size_t i) { ps_.v[i] = (ps_.x[i] - prev_[i]) / dt; });
        std::vector<Vec<D>> vnew(ps_.v);
        omega_vec_.assign(n, Vec3{});
        parallel_for(0, n, [&](std::size_t i) {
            if (ps_.group[i] != kFluid) return;
            const Material& m = ps_.materials[ps_.mat[i]];
            // XSPH coefficient from kinematic viscosity (approximates viscous diffusion per step), clamped.
            Real c = std::clamp(m.viscosity / m.density * dt / (h_ * h_) * 8, Real(0.01), Real(0.5));
            Vec<D> dv{};
            Vec3 w3{};
            ps_.grid.for_each_candidate(ps_.x[i], [&](std::uint32_t j) {
                if (j == i || ps_.group[j] != kFluid) return;
                Vec<D> r = ps_.x[i] - ps_.x[j];
                Real d = length(r);
                if (d >= hs) return;
                Real Vj = ps_.mass(j) / std::max(density_[j], Real(1e-6));
                dv += (ps_.v[j] - ps_.v[i]) * (Vj * K_.W(d));
                w3 += cross(to3(ps_.v[j] - ps_.v[i]), to3(K_.gradW(r, d))) * Vj;
            });
            vnew[i] = ps_.v[i] + dv * c;
            omega_[i] = D == 2 ? w3[2] : length(w3);
            omega_vec_[i] = w3;
        });
        if (vorticity_eps_ > 0) apply_vorticity(vnew, dt);
        ps_.v.swap(vnew);
        for (std::size_t b = 0; b < rigid_.size(); ++b) {
            Vec<D> p{};
            Real m = 0;
            for (std::size_t i = 0; i < n; ++i)
                if (ps_.group[i] == ps_.rigid_groups[b].group) {
                    p += ps_.v[i] * ps_.mass(i);
                    m += ps_.mass(i);
                }
            rigid_[b].vel = m > 0 ? p / m : Vec<D>{};
        }

        // 4) Fracture, emitters, sinks.
        if (fracture_strain_ > 0)
            for (Spring& sp : springs_)
                if (!sp.broken && length(ps_.x[sp.a] - ps_.x[sp.b]) > sp.rest * (1 + fracture_strain_)) sp.broken = 1;
        std::size_t before = ps_.size();
        ps_.emit_and_sink([] {});
        if (ps_.size() != before || prev_.size() != ps_.size()) resize_scratch();
        if (needs_adjacency_ || adj_start_.size() != ps_.size() + 1) {
            rebuild_adjacency();
            needs_adjacency_ = false;
        }
        t_ += dt;
        timings_[2] = {"velocity", timings_[2].second + ms_since(t0)};
    }

    void apply_vorticity(std::vector<Vec<D>>& vnew, Real dt) {
        const Real hs = K_.hs;
        parallel_for(0, ps_.size(), [&](std::size_t i) {
            if (ps_.group[i] != kFluid) return;
            Vec3 eta{};
            ps_.grid.for_each_candidate(ps_.x[i], [&](std::uint32_t j) {
                if (j == i || ps_.group[j] != kFluid) return;
                Vec<D> r = ps_.x[i] - ps_.x[j];
                Real d = length(r);
                if (d >= hs) return;
                eta += to3(K_.gradW(r, d)) * (-length(omega_vec_[j]) * ps_.mass(j) / std::max(density_[j], Real(1e-6)));
            });
            Real l = length(eta);
            if (l < 1e-9f) return;
            vnew[i] += to_d<D>(cross(eta / l, omega_vec_[i]) * vorticity_eps_) * dt;
        });
    }

    ParticleSystem<D> ps_;
    PolySpiky<D> K_;
    Real h_ = 0.02f, grad2_rest_ = 0, relaxation_ = 0.2f, vorticity_eps_ = 0, stiffness_scale_ = 1, fracture_strain_ = 0, friction_ = 0.6f;
    int iterations_ = 4, substeps_per_frame_ = 4;
    std::vector<Spring> springs_;
    std::vector<std::uint32_t> adj_start_, adj_;
    std::vector<std::uint8_t> is_rigid_;
    std::vector<Rigid> rigid_;
    std::vector<Real> spring_lambda_, density_, lambda_, omega_;
    std::vector<Vec3> omega_vec_;
    std::vector<Vec<D>> prev_, dx_, rest_;
    mutable std::vector<Real> speed_, phase_;
    bool needs_adjacency_ = false;
    double t_ = 0, last_dt_ = 0;
    int substeps_ = 0;
    std::vector<std::pair<std::string, double>> timings_;
    std::vector<std::string> warnings_;
};

}  // namespace

std::unique_ptr<Solver> make_pbf(const SceneSetup& s) {
    if (s.dim == 2) return std::make_unique<PbfSolver<2>>(s);
    if (s.dim == 3) return std::make_unique<PbfSolver<3>>(s);
    throw std::invalid_argument("dim must be 2 or 3");
}

}  // namespace fx
