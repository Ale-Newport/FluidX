// Staggered (MAC) grid shared by the grid-based solvers: face velocities, solids as face open fractions,
// pressure projection with a MIC(0)-preconditioned conjugate gradient (Bridson 2015, ch. 5), a ghost-fluid
// free surface (Gibou et al. 2002), velocity extrapolation and semi-Lagrangian advection.
// Equations: docs/SOLVERS.md#pressure-projection.
#pragma once

#include <cmath>
#include <vector>

#include "fluidx/core/grid.hpp"
#include "fluidx/core/parallel.hpp"
#include "fluidx/geometry/shape.hpp"
#include "fluidx/solver.hpp"

namespace fx {

// Scene objects as the grid solvers see them. Grid methods have no dynamic bodies: rigid and soft bodies
// become static obstacles with a warning (SPH, PBF and MPM couple them two-way).
template <int D>
struct GridObjects {
    std::vector<Shape> solids;
    std::vector<Vec3> solid_velocity;  // kinematic obstacles translate with it
    std::vector<SceneObject> fluids, emitters, sinks, heaters, fuels;
    std::vector<std::string> warnings;

    GridObjects(const SceneSetup& s, const std::string& method) {
        for (const SceneObject& o : s.objects) switch (o.role) {
                case Role::Fluid:
                    fluids.push_back(o);
                    break;
                case Role::Emitter:
                    emitters.push_back(o);
                    break;
                case Role::Sink:
                    sinks.push_back(o);
                    break;
                case Role::Heater:
                    heaters.push_back(o);
                    break;
                case Role::Fuel:
                    fuels.push_back(o);
                    break;
                case Role::Rigid:
                case Role::Soft:
                    warnings.push_back(method + " has no dynamic bodies: '" + o.name +
                                       "' is a static obstacle (SPH, PBF and MPM couple bodies two-way)");
                    [[fallthrough]];
                case Role::Obstacle:
                    solids.push_back(o.shape);
                    solid_velocity.push_back(o.kinematic ? o.velocity : Vec3{});
                    break;
            }
    }
    bool moving() const {
        for (const Vec3& v : solid_velocity)
            if (length2(v) > 0) return true;
        return false;
    }
    void move(Real dt) {
        for (std::size_t k = 0; k < solids.size(); ++k) solids[k].position += solid_velocity[k] * dt;
    }
    void serialize(StateIO& io) {
        for (Shape& sh : solids) io.io(sh.position);
    }
};

struct ProjectionStats {
    int iterations = 0;
    double residual = 0;  // largest velocity divergence left in a fluid cell (1/s)
};

template <int D>
struct MacGrid {
    IVec<D> n{};
    Real dx = 1;
    Vec<D> lo{}, hi{};
    std::array<Field<D>, D> u;               // component a lives on the faces normal to axis a
    std::array<Field<D>, D> u_solid;         // velocity of the solid seen through each face
    std::array<Field<D>, D> weight;          // open fraction of each face: 1 = fluid crosses freely, 0 = solid
    std::array<std::vector<char>, D> valid;  // faces that carry a fluid velocity
    Field<D> solid_phi;                      // distance to the nearest solid or closed wall at cell centres
    Field<D> pressure;                       // Pa; also the layout every cell-centred field shares
    std::array<bool, 2 * D> open{};          // side 2a (low) / 2a+1 (high) is an outflow at p = 0, not a wall
    ProjectionStats last;

    void init(const Vec<D>& lo_in, const Vec<D>& hi_in, Real h) {
        dx = h;
        lo = lo_in;
        Vec<D> c0;
        for (int d = 0; d < D; ++d) {
            n[d] = std::max(1, static_cast<int>(std::lround((hi_in[d] - lo_in[d]) / h)));
            hi[d] = lo[d] + static_cast<Real>(n[d]) * h;
            c0[d] = lo[d] + h / 2;
        }
        pressure.resize(n, h, c0);
        solid_phi.resize(n, h, c0, 1e6f);
        for (int a = 0; a < D; ++a) {
            IVec<D> m = n;
            m[a] += 1;
            Vec<D> o = c0;
            o[a] -= h / 2;
            u[a].resize(m, h, o);
            u_solid[a].resize(m, h, o);
            weight[a].resize(m, h, o, 1);
            valid[a].assign(u[a].size(), 0);
        }
    }

    Field<D> cell_field(Real value = 0) const { return Field<D>(n, dx, pressure.origin, value); }
    std::size_t cells() const { return pressure.size(); }
    Vec<D> center(std::size_t i) const { return pressure.position(pressure.coord(i)); }

    Real wall_distance(const Vec<D>& p) const {
        Real w = 1e6f;
        for (int d = 0; d < D; ++d) {
            if (!open[2 * d]) w = std::min(w, p[d] - lo[d]);
            if (!open[2 * d + 1]) w = std::min(w, hi[d] - p[d]);
        }
        return w;
    }

    // Solid distance (walls and shapes) and its outward normal at any point.
    Real solid_sdf(const Vec<D>& p, const std::vector<Shape>& shapes, Vec<D>* normal = nullptr) const {
        Real best = 1e6f;
        Vec<D> nrm{};
        for (int d = 0; d < D; ++d)
            for (int s = 0; s < 2; ++s) {
                if (open[2 * d + s]) continue;
                Real w = s ? hi[d] - p[d] : p[d] - lo[d];
                if (w < best) {
                    best = w;
                    nrm = Vec<D>{};
                    nrm[d] = s ? Real(-1) : Real(1);
                }
            }
        for (const Shape& sh : shapes) {
            Real phi = sh.sdf(p);
            if (phi < best) {
                best = phi;
                if (normal) nrm = sh.normal(p);
            }
        }
        if (normal) *normal = nrm;
        return best;
    }

    // Rebuilds solid_phi, face open fractions and solid face velocities from the walls and `shapes`
    // (each translating with velocities[k]).
    void set_solids(const std::vector<Shape>& shapes, const std::vector<Vec3>& velocities) {
        parallel_for(0, cells(), [&](std::size_t i) { solid_phi[i] = solid_sdf(center(i), shapes); }, 256);
        for (int a = 0; a < D; ++a)
            parallel_for(
                0, u[a].size(),
                [&](std::size_t f) {
                    IVec<D> c = u[a].coord(f);
                    Real w = 0, us = 0;
                    bool boundary = c[a] == 0 || c[a] == n[a];
                    if (!boundary || open[2 * a + (c[a] == 0 ? 0 : 1)]) {
                        Vec<D> p = u[a].position(c);
                        Real phi = 1e6f;
                        for (std::size_t k = 0; k < shapes.size(); ++k) {
                            Real s = shapes[k].sdf(p);
                            if (s < phi) {
                                phi = s;
                                us = velocities[k][a];
                            }
                        }
                        // Smoothed fraction of the face outside the solid (variational weights, Batty et al. 2007).
                        // Slivers are closed: a face open by rounding error alone would give a near-empty matrix row
                        // and an unbounded pressure in the cell behind it.
                        w = std::clamp(phi / dx + Real(0.5), Real(0), Real(1));
                        if (w < Real(0.01)) w = 0;
                    }
                    weight[a][f] = w;
                    u_solid[a][f] = us;
                },
                256);
    }

    Vec<D> velocity(const Vec<D>& p) const { return sample_faces(u, p); }
    static Vec<D> sample_faces(const std::array<Field<D>, D>& f, const Vec<D>& p) {
        Vec<D> v;
        for (int a = 0; a < D; ++a) v[a] = f[a].sample(p);
        return v;
    }
    // Midpoint (RK2) backtrace through the velocity field `f`.
    Vec<D> backtrace(const std::array<Field<D>, D>& f, const Vec<D>& p, Real dt) const {
        Vec<D> mid = p - sample_faces(f, p) * (dt / 2);
        return p - sample_faces(f, mid) * dt;
    }

    // Semi-Lagrangian advection of a cell-centred field and of the velocity itself.
    void advect(Field<D>& q, Real dt) const {
        Field<D> src = q;
        parallel_for(0, q.size(), [&](std::size_t i) { q[i] = src.sample(backtrace(u, q.position(q.coord(i)), dt)); }, 256);
    }
    void advect_velocity(Real dt) {
        std::array<Field<D>, D> old = u;
        for (int a = 0; a < D; ++a)
            parallel_for(
                0, u[a].size(), [&](std::size_t f) { u[a][f] = old[a].sample(backtrace(old, u[a].position(u[a].coord(f)), dt)); }, 256);
    }

    // Makes the velocity divergence-free in fluid cells. `liquid_phi` (cell centres, negative inside) selects
    // the liquid and places the free surface; nullptr treats every open cell as fluid (gas, wind tunnel).
    // `target_div` (per cell, 1/s) asks for a non-zero divergence instead, e.g. to spread over-packed particles.
    ProjectionStats project(Real dt, Real rho, const Field<D>* liquid_phi, const std::vector<Real>* target_div = nullptr,
                            double rel_tol = 1e-6, int max_iter = 2000) {
        const std::size_t N = cells();
        const double scale = dt / (static_cast<double>(rho) * dx * dx);
        auto liquid = [&](std::size_t i) { return !liquid_phi || (*liquid_phi)[i] < 0; };
        auto theta = [&](std::size_t in, std::size_t out) {
            Real a = (*liquid_phi)[in], b = (*liquid_phi)[out];
            return std::max(static_cast<double>(a / (a - b)), 0.01);
        };
        if (coord_.size() != N) {
            coord_.resize(N);
            parallel_for(0, N, [&](std::size_t i) { coord_[i] = pressure.coord(i); });
        }
        fluid_.assign(N, 0);
        parallel_for(0, N, [&](std::size_t i) {
            if (!liquid(i)) return;
            const IVec<D>& c = coord_[i];
            for (int a = 0; a < D; ++a) {
                IVec<D> f = c;
                if (weight[a].at(f) > 0) fluid_[i] = 1;
                f[a] += 1;
                if (weight[a].at(f) > 0) fluid_[i] = 1;
            }
        });
        diag_.assign(N, 0);
        rhs_.assign(N, 0);
        for (int a = 0; a < D; ++a) off_[a].assign(N, 0);
        std::vector<char> dirichlet(N, 0);
        parallel_for(0, N, [&](std::size_t i) {
            if (!fluid_[i]) return;
            const IVec<D>& c = coord_[i];
            double dg = 0, div = 0;
            for (int a = 0; a < D; ++a)
                for (int s = 0; s < 2; ++s) {
                    IVec<D> f = c;
                    f[a] += s;
                    std::size_t fi = weight[a].index(f);
                    double w = weight[a][fi];
                    div += (s ? 1.0 : -1.0) * (w * u[a][fi] + (1 - w) * u_solid[a][fi]);
                    if (w == 0) continue;
                    IVec<D> nb = c;
                    nb[a] += s ? 1 : -1;
                    if (nb[a] < 0 || nb[a] >= n[a]) {  // open side: ghost pressure 0
                        dg += scale * w;
                        dirichlet[i] = 1;
                        continue;
                    }
                    std::size_t j = pressure.index(nb);
                    if (fluid_[j]) {
                        dg += scale * w;
                        if (s) off_[a][i] = -scale * w;
                    } else if (!liquid(j)) {  // free surface
                        dg += scale * w / theta(i, j);
                        dirichlet[i] = 1;
                    }
                }
            diag_[i] = dg;
            rhs_[i] = -div / dx + (target_div ? (*target_div)[i] : 0);
        });
        bool any_dirichlet = false;
        for (char d : dirichlet) any_dirichlet |= d != 0;
        if (!any_dirichlet) {  // closed container: the pure-Neumann system needs a compatible right-hand side
            double sum = 0, count = 0;
            for (std::size_t i = 0; i < N; ++i)
                if (fluid_[i]) {
                    sum += rhs_[i];
                    count += 1;
                }
            if (count > 0)
                for (std::size_t i = 0; i < N; ++i)
                    if (fluid_[i]) rhs_[i] -= sum / count;
        }
        last = solve(rel_tol, max_iter);

        for (std::size_t i = 0; i < N; ++i) pressure[i] = fluid_[i] ? static_cast<Real>(p_[i]) : Real(0);
        const double k = dt / (static_cast<double>(rho) * dx);
        for (int a = 0; a < D; ++a)
            parallel_for(
                0, u[a].size(),
                [&](std::size_t f) {
                    valid[a][f] = 0;
                    if (weight[a][f] == 0) {
                        u[a][f] = u_solid[a][f];
                        valid[a][f] = 1;
                        return;
                    }
                    IVec<D> c = u[a].coord(f);
                    bool has_lo = c[a] > 0, has_hi = c[a] < n[a];
                    IVec<D> cl = c;
                    cl[a] -= 1;
                    std::size_t il = has_lo ? pressure.index(cl) : 0, ih = has_hi ? pressure.index(c) : 0;
                    bool fl = has_lo && fluid_[il], fh = has_hi && fluid_[ih];
                    if (!fl && !fh) return;
                    double pl = fl ? p_[il] : 0, ph = fh ? p_[ih] : 0, th = 1;
                    if (liquid_phi && has_lo && has_hi && fl != fh) {
                        std::size_t in = fl ? il : ih, out = fl ? ih : il;
                        if (!liquid(out)) th = theta(in, out);
                    }
                    u[a][f] -= static_cast<Real>(k * (ph - pl) / th);
                    valid[a][f] = 1;
                },
                1024);
        last.residual = max_divergence(target_div);
        return last;
    }

    // Largest |div u - target| over the fluid cells of the last projection (1/s).
    double max_divergence(const std::vector<Real>* target_div = nullptr) const {
        double m = 0;
        for (std::size_t i = 0; i < cells(); ++i) {
            if (!fluid_.empty() && !fluid_[i]) continue;
            IVec<D> c = pressure.coord(i);
            double div = 0;
            for (int a = 0; a < D; ++a) {
                IVec<D> f = c;
                double w0 = weight[a].at(f), u0 = w0 * u[a].at(f) + (1 - w0) * u_solid[a].at(f);
                f[a] += 1;
                double w1 = weight[a].at(f), u1 = w1 * u[a].at(f) + (1 - w1) * u_solid[a].at(f);
                div += u1 - u0;
            }
            m = std::max(m, std::abs(div / dx - (target_div ? (*target_div)[i] : 0)));
        }
        return m;
    }

    const std::vector<char>& fluid_cells() const { return fluid_; }

    // Fills faces without a fluid velocity with the average of valid neighbours, `layers` faces deep,
    // so particles and backtraces just outside the liquid see a sensible velocity.
    void extrapolate(int layers) {
        for (int a = 0; a < D; ++a) {
            Field<D>& f = u[a];
            std::vector<char> cur = valid[a], next;
            for (int l = 0; l < layers; ++l) {
                next = cur;
                parallel_for(
                    0, f.size(),
                    [&](std::size_t i) {
                        if (cur[i]) return;
                        IVec<D> c = f.coord(i);
                        Real sum = 0;
                        int cnt = 0;
                        for (int d = 0; d < D; ++d)
                            for (int s = -1; s <= 1; s += 2) {
                                IVec<D> nb = c;
                                nb[d] += s;
                                if (!f.inside(nb)) continue;
                                std::size_t j = f.index(nb);
                                if (!cur[j]) continue;
                                sum += f[j];
                                ++cnt;
                            }
                        if (cnt) {
                            f[i] = sum / static_cast<Real>(cnt);
                            next[i] = 1;
                        }
                    },
                    1024);
                cur.swap(next);
            }
            for (std::size_t i = 0; i < f.size(); ++i)
                if (!cur[i]) f[i] = 0;
        }
    }

private:
    std::vector<char> fluid_;
    std::vector<IVec<D>> coord_;  // cell index -> coordinates, cached: the solver's inner loops need them
    std::vector<double> diag_, rhs_, precon_, p_, r_, z_, s_;
    std::array<std::vector<double>, D> off_;            // coupling between cell i and i + e_a
    static constexpr std::size_t kVectorGrain = 16384;  // cheap per-element work: big chunks amortise scheduling

    void apply_A(const std::vector<double>& x, std::vector<double>& y) const {
        parallel_for(
            0, x.size(),
            [&](std::size_t i) {
                if (!fluid_[i]) {
                    y[i] = 0;
                    return;
                }
                const IVec<D>& c = coord_[i];
                double v = diag_[i] * x[i];
                for (int a = 0; a < D; ++a) {
                    std::size_t st = pressure.stride(a);
                    if (c[a] + 1 < n[a]) v += off_[a][i] * x[i + st];
                    if (c[a] > 0) v += off_[a][i - st] * x[i - st];
                }
                y[i] = v;
            },
            kVectorGrain);
    }

    // Modified incomplete Cholesky, level zero (Bridson 2015, fig. 5.7), generalised to D dimensions.
    // shortcut: the triangular solves are serial, so pressure does not scale with threads; switch to a
    // multigrid preconditioner if large 3D grids become the bottleneck.
    void build_preconditioner() {
        const double tau = 0.97, sigma = 0.25;
        precon_.assign(diag_.size(), 0);
        for (std::size_t i = 0; i < diag_.size(); ++i) {
            if (!fluid_[i]) continue;
            const IVec<D>& c = coord_[i];
            double e = diag_[i];
            for (int a = 0; a < D; ++a) {
                if (c[a] == 0) continue;
                std::size_t j = i - pressure.stride(a);
                double aj = off_[a][j] * precon_[j];
                e -= aj * aj;
                double other = 0;
                for (int b = 0; b < D; ++b)
                    if (b != a) other += off_[b][j];
                e -= tau * off_[a][j] * other * precon_[j] * precon_[j];
            }
            if (e < sigma * diag_[i]) e = diag_[i];
            precon_[i] = 1 / std::sqrt(e);
        }
    }
    void apply_preconditioner(const std::vector<double>& r, std::vector<double>& z) const {
        const std::size_t N = r.size();
        for (std::size_t i = 0; i < N; ++i) {
            if (!fluid_[i]) {
                z[i] = 0;
                continue;
            }
            const IVec<D>& c = coord_[i];
            double t = r[i];
            for (int a = 0; a < D; ++a)
                if (c[a] > 0) {
                    std::size_t j = i - pressure.stride(a);
                    t -= off_[a][j] * precon_[j] * z[j];
                }
            z[i] = t * precon_[i];
        }
        for (std::size_t i = N; i-- > 0;) {
            if (!fluid_[i]) continue;
            const IVec<D>& c = coord_[i];
            double t = z[i];
            for (int a = 0; a < D; ++a)
                if (c[a] + 1 < n[a]) t -= off_[a][i] * precon_[i] * z[i + pressure.stride(a)];
            z[i] = t * precon_[i];
        }
    }
    double dot(const std::vector<double>& a, const std::vector<double>& b) const {
        return parallel_sum<double>(0, a.size(), [&](std::size_t i) { return a[i] * b[i]; }, kVectorGrain);
    }
    static double max_abs(const std::vector<double>& v) {
        double m = 0;
        for (double x : v) m = std::max(m, std::abs(x));
        return m;
    }

    ProjectionStats solve(double rel_tol, int max_iter) {
        const std::size_t N = diag_.size();
        p_.assign(N, 0);
        r_ = rhs_;
        z_.assign(N, 0);
        double tol = rel_tol * max_abs(r_);
        ProjectionStats st;
        if (max_abs(r_) == 0) return st;
        build_preconditioner();
        apply_preconditioner(r_, z_);
        s_ = z_;
        double sigma = dot(z_, r_);
        for (st.iterations = 1; st.iterations <= max_iter; ++st.iterations) {
            apply_A(s_, z_);
            double alpha = sigma / dot(z_, s_);
            parallel_for(
                0, N,
                [&](std::size_t i) {
                    p_[i] += alpha * s_[i];
                    r_[i] -= alpha * z_[i];
                },
                kVectorGrain);
            if (max_abs(r_) <= tol) break;
            apply_preconditioner(r_, z_);
            double sigma_new = dot(z_, r_);
            double beta = sigma_new / sigma;
            parallel_for(0, N, [&](std::size_t i) { s_[i] = z_[i] + beta * s_[i]; }, kVectorGrain);
            sigma = sigma_new;
        }
        st.iterations = std::min(st.iterations, max_iter);
        return st;
    }
};

}  // namespace fx
