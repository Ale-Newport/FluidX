// State and services shared by the Lagrangian particle solvers (SPH, PBF):
// fluid particles, boundary particles (Akinci et al. 2012) for walls, obstacles
// and rigid bodies, emitters, sinks and collision projection.
#pragma once

#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include "fluidx/core/neighbor.hpp"
#include "fluidx/core/parallel.hpp"
#include "fluidx/solver.hpp"
#include "fluidx/solvers/rigid.hpp"

namespace fx {

template <int D>
struct ParticleSystem {
    // Fluid particles.
    std::vector<Vec<D>> x, v;
    std::vector<Real> T;            // temperature (K)
    std::vector<std::uint8_t> mat;  // index into materials
    std::vector<int> group;         // -1 = fluid, >= 0 = soft-body index (solvers that support soft bodies)
    bool accept_soft = false;       // set before init() by solvers that simulate Role::Soft
    bool rigid_as_groups = false;   // seed Role::Rigid objects as particle groups (shape matching) instead of RigidBody
    int soft_bodies = 0;
    std::size_t min_particles = 0;  // a loaded checkpoint must have at least this many (set by solvers that index particles)
    struct RigidGroup {
        int group;
        Shape shape;
        Vec3 center_offset;
    };  // offset of the shape centre from the group COM
    std::vector<RigidGroup> rigid_groups;
    // Boundary particles: static ones first, then rigid-body samples.
    std::vector<Vec<D>> bx, bv;
    std::vector<Real> bpsi;    // Akinci volume weight (dimensionless, ~1 for a full lattice)
    std::vector<Real> bT;      // boundary temperature, NaN = insulating
    std::vector<int> bbody;    // -1 = static, otherwise rigid body index
    std::vector<Vec3> bforce;  // fluid -> boundary force (for rigid coupling)
    std::size_t n_static_boundary = 0;

    std::vector<Material> materials;
    std::vector<RigidBody> bodies;
    std::vector<int> body_first_sample;  // offset into bx of each body's samples
    std::vector<Shape> statics;          // static/kinematic obstacles (for projection)
    std::vector<Shape> seed_blockers;    // obstacles and heaters: no fluid is seeded inside them
    std::vector<Vec3> static_velocity;
    struct Emitter {
        std::vector<Vec<D>> slots;
        Vec<D> velocity;
        std::uint8_t mat;
        Real temperature;
    };
    std::vector<Emitter> emitters;
    std::vector<Shape> sinks;

    Real spacing = 0.02f;
    Real volume = 0;  // rest volume per particle; solvers may refine it from their kernel
    Vec<D> lo{}, hi{}, gravity{};
    std::size_t max_particles = 2'000'000;
    NeighborGrid<D> grid, bgrid;
    std::vector<std::string> warnings;
    double removed_mass = 0, emitted_mass = 0;

    Real rest_density(std::size_t i) const { return materials[mat[i]].density; }
    Real mass(std::size_t i) const { return rest_density(i) * particle_volume(); }
    Real particle_volume() const { return volume; }
    std::size_t size() const { return x.size(); }

    std::uint8_t material_index(const std::string& name) {
        for (std::size_t i = 0; i < materials.size(); ++i)
            if (materials[i].name == name) return static_cast<std::uint8_t>(i);
        if (materials.size() >= 255) throw std::invalid_argument("too many distinct materials in one scene");
        materials.push_back(find_material(name));
        return static_cast<std::uint8_t>(materials.size() - 1);
    }

    void init(const SceneSetup& s) {
        spacing = s.resolution;
        if (!(spacing > 0)) throw std::invalid_argument("resolution must be positive");
        volume = D == 2 ? spacing * spacing : spacing * spacing * spacing;
        lo = s.lo<D>();
        hi = s.hi<D>();
        gravity = s.g<D>();
        max_particles = static_cast<std::size_t>(std::clamp(s.param("max_particles", 2e6), 1.0, static_cast<double>(kMaxParticles)));
        for (int d = 0; d < D; ++d)
            if (!(hi[d] > lo[d])) throw std::invalid_argument("domain max must exceed domain min on every axis");

        std::vector<Vec3> boundary = sample_domain_walls(D, spacing, 2, to3(lo), to3(hi));
        std::vector<Real> boundary_T(boundary.size(), std::nanf(""));
        std::vector<std::size_t> object_start{0};  // psi is computed per object
        object_start.push_back(boundary.size());

        for (const SceneObject& o : s.objects)  // collected first so object order does not matter
            if (o.role == Role::Obstacle || o.role == Role::Heater) seed_blockers.push_back(o.shape);
        for (const SceneObject& o : s.objects) {
            switch (o.role) {
                case Role::Fluid:
                    seed(o, -1);
                    break;
                case Role::Soft:
                    if (!accept_soft) {
                        warnings.push_back("soft body '" + o.name + "' is ignored by this solver (use PBF or MPM)");
                        break;
                    }
                    seed(o, soft_bodies++);
                    break;
                case Role::Obstacle:
                case Role::Heater: {
                    auto pts = sample_solid_shell(o.shape, D, spacing, 2 * spacing, to3(lo), to3(hi));
                    Real t = o.role == Role::Heater ? o.temperature : std::nanf("");
                    boundary.insert(boundary.end(), pts.begin(), pts.end());
                    boundary_T.insert(boundary_T.end(), pts.size(), t);
                    object_start.push_back(boundary.size());
                    statics.push_back(o.shape);
                    static_velocity.push_back(o.kinematic ? o.velocity : Vec3{});
                    break;
                }
                case Role::Rigid:
                    if (rigid_as_groups) {
                        int g = soft_bodies++;
                        std::size_t first = x.size();
                        seed(o, g);
                        if (x.size() == first)
                            throw std::invalid_argument("rigid body '" + o.name + "' is smaller than the particle spacing");
                        Vec<D> com{};
                        for (std::size_t i = first; i < x.size(); ++i) com += x[i];
                        com /= static_cast<Real>(x.size() - first);
                        rigid_groups.push_back({g, o.shape, o.shape.position - to3(com)});
                        if (o.density > 0) {
                            // Per-object density override: register a private copy of the material.
                            Material m = materials[mat[first]];
                            m.name = o.name + " (" + m.name + ")";
                            m.density = o.density;
                            materials.push_back(m);
                            for (std::size_t i = first; i < x.size(); ++i) mat[i] = static_cast<std::uint8_t>(materials.size() - 1);
                        }
                    } else {
                        bodies.push_back(make_rigid_body(o, D, spacing));
                    }
                    break;
                case Role::Emitter: {
                    Emitter e{{}, to_d<D>(o.velocity), material_index(o.material), o.temperature};
                    for (const Vec3& p : sample_solid_shell(o.shape, D, spacing, 1e9f, to3(lo), to3(hi)))
                        if (inside_domain(to_d<D>(p))) e.slots.push_back(to_d<D>(p));
                    emitters.push_back(std::move(e));
                    break;
                }
                case Role::Sink:
                    sinks.push_back(o.shape);
                    break;
                default:
                    warnings.push_back("object '" + o.name + "' (" + role_name(o.role) + ") is ignored by this solver");
                    break;
            }
        }
        n_static_boundary = boundary.size();
        for (std::size_t i = 0; i < boundary.size(); ++i) {
            bx.push_back(to_d<D>(boundary[i]));
            bT.push_back(boundary_T[i]);
            bbody.push_back(-1);
        }
        for (std::size_t b = 0; b < bodies.size(); ++b) {
            body_first_sample.push_back(static_cast<int>(bx.size()));
            for (const Vec3& sl : bodies[b].samples_local) {
                bx.push_back(to_d<D>(bodies[b].world(sl)));
                bT.push_back(std::nanf(""));
                bbody.push_back(static_cast<int>(b));
            }
            object_start.push_back(bx.size());
        }
        bv.assign(bx.size(), Vec<D>{});
        bforce.assign(bx.size(), Vec3{});
        bpsi.assign(bx.size(), 1);
        compute_psi(object_start);
        if (x.empty() && emitters.empty()) warnings.push_back("scene has no fluid particles or emitters");
    }

    static std::string role_name(Role r) {
        switch (r) {
            case Role::Fluid:
                return "fluid";
            case Role::Obstacle:
                return "obstacle";
            case Role::Rigid:
                return "rigid";
            case Role::Soft:
                return "soft body";
            case Role::Emitter:
                return "emitter";
            case Role::Sink:
                return "sink";
            case Role::Heater:
                return "heater";
            case Role::Fuel:
                return "fuel";
        }
        return "object";
    }

    // Seeds closer than half a spacing to a wall would overlap the wall's boundary particles and be blown
    // away by the pressure spike on the first step (the seed lattice can land exactly on a wall).
    bool inside_domain(const Vec<D>& p) const {
        const Real margin = Real(0.49) * spacing;
        for (int d = 0; d < D; ++d)
            if (p[d] < lo[d] + margin || p[d] > hi[d] - margin) return false;
        return true;
    }

    void seed(const SceneObject& o, int grp) {
        std::uint8_t m = material_index(o.material);
        auto pts = sample_solid_shell(o.shape, D, spacing, 1e9f, to3(lo), to3(hi));
        for (const Vec3& p3 : pts) {
            Vec<D> p = to_d<D>(p3);
            if (!inside_domain(p)) continue;
            // Same clearance project() keeps, so a fluid drawn over a wall does not start inside it.
            if (std::any_of(seed_blockers.begin(), seed_blockers.end(), [&](const Shape& b) { return b.sdf(p) < Real(0.25) * spacing; }))
                continue;
            if (x.size() >= max_particles) {
                warnings.push_back("particle limit reached while seeding '" + o.name + "'");
                return;
            }
            x.push_back(p);
            v.push_back(to_d<D>(o.velocity));
            T.push_back(o.temperature);
            mat.push_back(m);
            group.push_back(grp);
        }
    }

    // Akinci boundary weight: psi_b = delta0 / sum_k W_bk over the same object's samples.
    void compute_psi(const std::vector<std::size_t>& object_start) {
        // Lattice-normalized weights with the cubic spline at h = spacing; delta0 is the full-lattice sum.
        const Real h = spacing;
        auto W = [&](Real r) {
            Real q = r / h;
            if (q >= 2) return Real(0);
            if (q < 1) return 1 - Real(1.5) * q * q + Real(0.75) * q * q * q;
            Real t = 2 - q;
            return Real(0.25) * t * t * t;
        };
        Real delta0 = 0;
        {
            IVec<D> n{};
            n.fill(5);
            for_each_cell<D>(n, [&](const IVec<D>& c) {
                Vec<D> r;
                for (int d = 0; d < D; ++d) r[d] = static_cast<Real>(c[d] - 2) * h;
                delta0 += W(length(r));
            });
        }
        for (std::size_t o = 0; o + 1 < object_start.size(); ++o) {
            std::size_t a = object_start[o], b = object_start[o + 1];
            if (a == b) continue;
            std::vector<Vec<D>> pts(bx.begin() + static_cast<long>(a), bx.begin() + static_cast<long>(b));
            Vec<D> plo = pts[0], phi = pts[0];
            for (const auto& p : pts) {
                plo = cmin(plo, p);
                phi = cmax(phi, p);
            }
            NeighborGrid<D> g;
            g.build(pts, 2 * h, plo, phi);
            parallel_for(0, pts.size(), [&](std::size_t i) {
                Real sum = 0;
                g.for_each_candidate(pts[i], [&](std::uint32_t j) { sum += W(length(pts[i] - pts[j])); });
                bpsi[a + i] = sum > 0 ? delta0 / sum : 1;
            });
        }
    }

    // Moves rigid-body samples to their bodies' current poses.
    void update_body_samples() {
        for (std::size_t b = 0; b < bodies.size(); ++b) {
            const RigidBody& rb = bodies[b];
            std::size_t first = static_cast<std::size_t>(body_first_sample[b]);
            for (std::size_t k = 0; k < rb.samples_local.size(); ++k) {
                Vec3 p = rb.world(rb.samples_local[k]);
                bx[first + k] = to_d<D>(p);
                bv[first + k] = to_d<D>(rb.point_velocity(p));
            }
        }
    }

    void build_grids(Real radius, bool boundary_moved) {
        Vec<D> pad(2 * spacing + radius);
        grid.build(x, radius, lo - pad, hi + pad);
        if (boundary_moved || bgrid.sorted().size() != bx.size()) bgrid.build(bx, radius, lo - pad, hi + pad);
    }

    // Applies accumulated boundary forces to rigid bodies, then integrates and collides them.
    void step_bodies(Real dt) {
        if (bodies.empty()) return;
        for (std::size_t k = n_static_boundary; k < bx.size(); ++k) {
            RigidBody& rb = bodies[static_cast<std::size_t>(bbody[k])];
            Vec3 p = to3(bx[k]);
            if (D == 2) p[2] = 0;
            rb.add_force_at(bforce[k], p);
            bforce[k] = Vec3{};
        }
        for (RigidBody& rb : bodies) rb.integrate(dt, to3(gravity));
        resolve_rigid_contacts(bodies, statics, to3(lo), to3(hi), D, dt);
        update_body_samples();
    }

    // Keeps particles inside the domain and outside static solids (velocity-level projection).
    void project(std::size_t i) {
        Vec<D>& p = x[i];
        Vec<D>& u = v[i];
        const Real margin = Real(0.5) * spacing;
        for (int d = 0; d < D; ++d) {
            if (p[d] < lo[d] + margin) {
                p[d] = lo[d] + margin;
                if (u[d] < 0) u[d] = 0;
            }
            if (p[d] > hi[d] - margin) {
                p[d] = hi[d] - margin;
                if (u[d] > 0) u[d] = 0;
            }
        }
        for (std::size_t s = 0; s < statics.size(); ++s) {
            Real phi = statics[s].sdf(p);
            if (phi < margin * Real(0.5)) {
                Vec<D> n = statics[s].normal(p);
                p += n * (margin * Real(0.5) - phi);
                Vec<D> vs = to_d<D>(static_velocity[s]);
                Real vn = dot(u - vs, n);
                if (vn < 0) u -= n * vn;
            }
        }
        for (const RigidBody& rb : bodies) {
            Real phi = rb.shape.sdf(p);
            if (phi < 0) {
                Vec<D> n = rb.shape.normal(p);
                p += n * (-phi);
                Vec<D> vb = to_d<D>(rb.point_velocity(to3(p)));
                Real vn = dot(u - vb, n);
                if (vn < 0) u -= n * vn;
            }
        }
    }

    // Spawns particles at free emitter slots and deletes those inside sinks.
    template <class OnAdd>
    void emit_and_sink(OnAdd&& on_add) {
        for (const Emitter& e : emitters) {
            for (const Vec<D>& slot : e.slots) {
                if (x.size() >= max_particles) break;
                bool occupied = false;
                grid.for_each_candidate(slot, [&](std::uint32_t j) {
                    if (j < x.size() && length2(x[j] - slot) < Real(0.81) * spacing * spacing) occupied = true;
                });
                if (occupied) continue;
                x.push_back(slot);
                v.push_back(e.velocity);
                T.push_back(e.temperature);
                mat.push_back(e.mat);
                group.push_back(-1);
                emitted_mass += materials[e.mat].density * particle_volume();
                on_add();
            }
        }
        if (sinks.empty()) return;
        std::vector<char> keep(x.size(), 1);
        bool any = false;
        for (std::size_t i = 0; i < x.size(); ++i)
            for (const Shape& s : sinks)
                if (s.sdf(x[i]) < 0) {
                    keep[i] = 0;
                    any = true;
                    removed_mass += mass(i);
                    break;
                }
        if (any) compact(keep);
    }

    // Removes particles whose keep flag is 0; derived solvers compact their own arrays via hook.
    std::function<void(const std::vector<char>&)> compact_extra;
    void compact(const std::vector<char>& keep) {
        auto filter = [&](auto& arr) {
            std::size_t w = 0;
            for (std::size_t i = 0; i < arr.size(); ++i)
                if (keep[i]) arr[w++] = arr[i];
            arr.resize(w);
        };
        if (compact_extra) compact_extra(keep);
        filter(x);
        filter(v);
        filter(T);
        filter(mat);
        filter(group);
    }

    double total_mass() const {
        double m = 0;
        for (std::size_t i = 0; i < x.size(); ++i) m += mass(i);
        return m;
    }
    double kinetic_energy() const {
        return parallel_sum<double>(0, x.size(), [&](std::size_t i) { return 0.5 * mass(i) * length2(v[i]); });
    }
    double potential_energy() const {
        return parallel_sum<double>(0, x.size(), [&](std::size_t i) { return -mass(i) * dot(gravity, x[i] - lo); });
    }
    double max_speed() const {
        return parallel_max<double>(0, x.size(), 0.0, [&](std::size_t i) { return static_cast<double>(length(v[i])); });
    }

    void serialize(StateIO& io) {
        if (!io.loading()) {
            serialize_fields(io, x, v, T, mat, group, emitted_mass, removed_mass, bodies);
            return;
        }
        // Checkpoints may come from files: read into copies and check them, so a bad one changes nothing.
        auto x2 = x, v2 = v;
        auto T2 = T;
        auto mat2 = mat;
        auto group2 = group;
        double emitted2 = emitted_mass, removed2 = removed_mass;
        auto bodies2 = bodies;
        serialize_fields(io, x2, v2, T2, mat2, group2, emitted2, removed2, bodies2);
        const std::size_t n = x2.size();
        if (n < min_particles) throw std::runtime_error("checkpoint does not match the scene (particle count)");
        if (v2.size() != n || T2.size() != n || mat2.size() != n || group2.size() != n)
            throw std::runtime_error("checkpoint is corrupt (particle arrays differ in length)");
        for (std::size_t i = 0; i < n; ++i)
            if (mat2[i] >= materials.size() || group2[i] < -2 || group2[i] >= std::max(soft_bodies, 0))
                throw std::runtime_error("checkpoint does not match the scene (material or body index)");
        x = std::move(x2);
        v = std::move(v2);
        T = std::move(T2);
        mat = std::move(mat2);
        group = std::move(group2);
        emitted_mass = emitted2;
        removed_mass = removed2;
        bodies = std::move(bodies2);
        update_body_samples();
    }

private:
    static void serialize_fields(StateIO& io, std::vector<Vec<D>>& x, std::vector<Vec<D>>& v, std::vector<Real>& T,
                                 std::vector<std::uint8_t>& mat, std::vector<int>& group, double& emitted, double& removed,
                                 std::vector<RigidBody>& bodies) {
        io.io(x);
        io.io(v);
        io.io(T);
        io.io(mat);
        io.io(group);
        io.io(emitted);
        io.io(removed);
        std::uint64_t nb = bodies.size();
        io.io(nb);
        if (nb != bodies.size()) throw std::runtime_error("checkpoint does not match the scene (rigid body count)");
        for (RigidBody& b : bodies) {
            io.io(b.shape.position);
            io.io(b.shape.rotation);
            io.io(b.v);
            io.io(b.w);
        }
    }
};

}  // namespace fx
