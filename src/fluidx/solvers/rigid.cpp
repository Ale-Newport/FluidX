#include "fluidx/solvers/rigid.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace fx {
namespace {

Real shape_sdf(const Shape& s, const Vec3& p, int dim) { return dim == 2 ? s.sdf2(Vec2{p[0], p[1]}) : s.sdf(p); }
Vec3 shape_normal(const Shape& s, const Vec3& p, int dim) {
    if (dim == 3) return s.normal(p);
    Vec2 n = s.normal2(Vec2{p[0], p[1]});
    return {n[0], n[1], 0};
}

template <class F>
void lattice(const Vec3& lo, const Vec3& hi, int dim, Real h, F&& fn) {
    int n[3] = {1, 1, 1};
    for (int d = 0; d < dim; ++d) n[d] = std::max(1, static_cast<int>(std::floor((hi[d] - lo[d]) / h)) + 1);
    if (static_cast<double>(n[0]) * n[1] * n[2] > 4e7)
        throw std::length_error("solid sampling too fine: increase the resolution (spacing)");
    for (int k = 0; k < n[2]; ++k)
        for (int j = 0; j < n[1]; ++j)
            for (int i = 0; i < n[0]; ++i) {
                Vec3 p{lo[0] + (i + Real(0.5)) * h, lo[1] + (j + Real(0.5)) * h, dim == 3 ? lo[2] + (k + Real(0.5)) * h : Real(0)};
                fn(p);
            }
}

}  // namespace

Mat<3> RigidBody::inv_inertia_world() const {
    if (planar) return inv_inertia_local;  // only the zz entry is used and it is rotation invariant
    Mat<3> R;
    Vec3 cols[3] = {shape.rotation.rotate({1, 0, 0}), shape.rotation.rotate({0, 1, 0}), shape.rotation.rotate({0, 0, 1})};
    for (int c = 0; c < 3; ++c)
        for (int r = 0; r < 3; ++r) R(r, c) = cols[c][r];
    return R * inv_inertia_local * R.transposed();
}

void RigidBody::add_force_at(const Vec3& f, const Vec3& p) {
    force += f;
    torque += cross(p - shape.position, f);
}

void RigidBody::apply_impulse(const Vec3& j, const Vec3& p) {
    if (kinematic) return;
    v += j * inv_mass;
    w += inv_inertia_world() * cross(p - shape.position, j);
    if (planar) {
        v[2] = 0;
        w[0] = w[1] = 0;
    }
}

void RigidBody::integrate(Real dt, const Vec3& gravity) {
    if (!kinematic) {
        v += (force * inv_mass + gravity) * dt;
        Mat<3> Iw_inv = inv_inertia_world();
        Mat<3> Iw = planar ? inertia_local : inverse(Iw_inv);
        w += Iw_inv * (torque - cross(w, Iw * w)) * dt;
        if (planar) {
            v[2] = 0;
            w[0] = w[1] = 0;
        }
    }
    shape.position += v * dt;
    Quat dq{0, w[0], w[1], w[2]};
    Quat qd = dq * shape.rotation;
    shape.rotation.w += Real(0.5) * dt * qd.w;
    shape.rotation.x += Real(0.5) * dt * qd.x;
    shape.rotation.y += Real(0.5) * dt * qd.y;
    shape.rotation.z += Real(0.5) * dt * qd.z;
    shape.rotation.normalize();
    force = torque = Vec3{};
}

double RigidBody::kinetic_energy() const {
    if (kinematic) return 0;
    Mat<3> I = planar ? inertia_local : inverse(inv_inertia_world());
    return 0.5 * mass * length2(v) + 0.5 * dot(w, I * w);
}

RigidBody make_rigid_body(const SceneObject& obj, int dim, Real h) {
    RigidBody b;
    b.shape = obj.shape;
    b.planar = dim == 2;
    b.kinematic = obj.kinematic;
    b.v = obj.velocity;
    b.w = obj.angular_velocity;
    if (b.planar) {
        b.v[2] = 0;
        b.w[0] = b.w[1] = 0;
    }
    Real rho = obj.density > 0 ? obj.density : find_material(obj.material).density;
    Real cell = dim == 2 ? h * h : h * h * h;

    Vec3 lo, hi;
    b.shape.bounds(lo, hi);
    std::vector<Vec3> interior;
    lattice(lo, hi, dim, h, [&](const Vec3& p) {
        if (shape_sdf(b.shape, p, dim) < 0) interior.push_back(p);
    });
    if (interior.empty()) throw std::invalid_argument("rigid body '" + obj.name + "' is smaller than the simulation resolution");

    // Centre of mass: the body frame origin is moved there so torques are taken about it.
    Vec3 com{};
    for (const Vec3& p : interior) com += p;
    com /= static_cast<Real>(interior.size());
    b.mass = rho * cell * static_cast<Real>(interior.size());
    b.inv_mass = 1 / b.mass;
    Mat<3> I{};
    Real pm = rho * cell;
    for (const Vec3& p : interior) {
        Vec3 r = b.shape.rotation.inverse_rotate(p - com);
        I = I + (Mat<3>::identity() * length2(r) - outer(r, r)) * pm;
    }
    if (b.planar) {
        Real izz = std::max(I(2, 2), Real(1e-9));
        b.inertia_local = Mat<3>{};
        b.inertia_local(2, 2) = izz;
        b.inv_inertia_local = Mat<3>{};
        b.inv_inertia_local(2, 2) = 1 / izz;
    } else {
        for (int d = 0; d < 3; ++d) I(d, d) = std::max(I(d, d), Real(1e-9));
        b.inertia_local = I;
        b.inv_inertia_local = inverse(I);
    }
    // Recentre the shape on the centre of mass: geometry is offset inside the shape instead.
    Vec3 offset = com - b.shape.position;
    for (const Vec3& p : interior)
        if (shape_sdf(b.shape, p, dim) > -2 * h) b.samples_local.push_back(b.shape.rotation.inverse_rotate(p - com));
    b.shape.position = com;
    // Shift geometry so the SDF stays where it was: store the offset in the shape itself.
    if (length2(offset) > 0) {
        Vec3 lo_off = b.shape.rotation.inverse_rotate(offset);
        switch (b.shape.kind) {
            case ShapeKind::Polygon:
                for (Vec2& v : b.shape.polygon) {
                    v[0] -= lo_off[0];
                    v[1] -= lo_off[1];
                }
                break;
            case ShapeKind::Mesh: {
                auto mesh = std::make_shared<TriMesh>(*b.shape.mesh);
                for (Vec3& v : mesh->vertices) v -= lo_off;
                b.shape.mesh = mesh;
                auto sdf = std::make_shared<MeshSDF>(*b.shape.mesh_sdf);
                sdf->phi.origin -= lo_off;
                b.shape.mesh_sdf = sdf;
                break;
            }
            default:
                b.shape.position = com - offset;
                for (Vec3& s : b.samples_local) s += lo_off;
                break;  // symmetric shapes: COM ~ centre
        }
    }
    return b;
}

void resolve_rigid_contacts(std::vector<RigidBody>& bodies, const std::vector<Shape>& statics, const Vec3& lo, const Vec3& hi, int dim,
                            Real dt) {
    auto respond = [&](RigidBody& a, RigidBody* b, const Vec3& p, const Vec3& n, Real depth) {
        Vec3 vrel = a.point_velocity(p) - (b ? b->point_velocity(p) : Vec3{});
        Real vn = dot(vrel, n);
        auto eff = [&](const RigidBody& r) {
            if (r.kinematic) return Real(0);
            Vec3 rn = cross(p - r.shape.position, n);
            return r.inv_mass + dot(n, cross(r.inv_inertia_world() * rn, p - r.shape.position));
        };
        Real k = eff(a) + (b ? eff(*b) : 0);
        if (k <= 0) return;
        if (vn < 0) {
            // Restitution only for real impacts; resting contacts get a small Baumgarte bias instead.
            Real e = vn < -Real(0.5) ? a.restitution : 0;
            Real jn = (-(1 + e) * vn + Real(0.1) * std::max(Real(0), depth) / dt) / k;
            Vec3 J = n * jn;
            Vec3 vt = vrel - n * vn;
            Real vtl = length(vt);
            if (vtl > 1e-6f) J -= vt / vtl * std::min(a.friction * jn, vtl / k);
            a.apply_impulse(J, p);
            if (b) b->apply_impulse(-J, p);
        }
    };
    for (std::size_t ia = 0; ia < bodies.size(); ++ia) {
        RigidBody& a = bodies[ia];
        if (a.kinematic) continue;
        Real max_depth = 0;
        Vec3 push{};
        for (const Vec3& sl : a.samples_local) {
            Vec3 p = a.world(sl);
            // Domain walls behave as static planes.
            Real phi = 1e9f;
            Vec3 n{};
            for (int d = 0; d < dim; ++d) {
                if (p[d] - lo[d] < phi) {
                    phi = p[d] - lo[d];
                    n = Vec3{};
                    n[d] = 1;
                }
                if (hi[d] - p[d] < phi) {
                    phi = hi[d] - p[d];
                    n = Vec3{};
                    n[d] = -1;
                }
            }
            for (const Shape& s : statics) {
                Real d = shape_sdf(s, p, dim);
                if (d < phi) {
                    phi = d;
                    n = shape_normal(s, p, dim);
                }
            }
            if (phi < 0) {
                respond(a, nullptr, p, n, -phi);
                if (-phi > max_depth) {
                    max_depth = -phi;
                    push = n;
                }
            }
            for (std::size_t ib = 0; ib < bodies.size(); ++ib) {
                if (ib == ia) continue;
                RigidBody& b = bodies[ib];
                Real d = shape_sdf(b.shape, p, dim);
                if (d < 0) respond(a, &b, p, shape_normal(b.shape, p, dim), -d);
            }
        }
        if (max_depth > 0) a.shape.position += push * (max_depth * Real(0.8));
    }
}

std::vector<Vec3> sample_solid_shell(const Shape& s, int dim, Real h, Real thickness, const Vec3& lo, const Vec3& hi) {
    Vec3 a, b;
    s.bounds(a, b);
    Vec3 pad(thickness);
    a = cmax(a, lo - pad);
    b = cmin(b, hi + pad);
    std::vector<Vec3> out;
    if (dim == 2) {
        a[2] = b[2] = 0;
    }
    for (int d = 0; d < dim; ++d)
        if (a[d] > b[d]) return out;
    // Snap the lattice to the domain lattice so boundary and fluid particles align.
    for (int d = 0; d < dim; ++d) a[d] = lo[d] + std::floor((a[d] - lo[d]) / h) * h;
    lattice(a, b, dim, h, [&](const Vec3& p) {
        Real d = shape_sdf(s, p, dim);
        if (d < 0 && d > -thickness) out.push_back(p);
    });
    return out;
}

std::vector<Vec3> sample_domain_walls(int dim, Real h, int layers, const Vec3& lo, const Vec3& hi) {
    Vec3 a = lo - Vec3(h * static_cast<Real>(layers)), b = hi + Vec3(h * static_cast<Real>(layers));
    if (dim == 2) {
        a[2] = b[2] = 0;
    }
    std::vector<Vec3> out;
    lattice(a, b, dim, h, [&](const Vec3& p) {
        for (int d = 0; d < dim; ++d)
            if (p[d] < lo[d] || p[d] > hi[d]) {
                out.push_back(p);
                return;
            }
    });
    return out;
}

}  // namespace fx
