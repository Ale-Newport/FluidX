// Rigid bodies shared by the particle and MPM solvers. Bodies carry surface
// sample points; fluid solvers apply forces at those points (two-way coupling),
// and bodies resolve contacts against static solids, walls and each other
// with sequential impulses. 2D bodies are planar: they move in xy and rotate about z.
#pragma once

#include <vector>

#include "fluidx/solver.hpp"

namespace fx {

struct RigidBody {
    Shape shape;  // position/rotation track the body
    Vec3 v{}, w{};
    Real mass = 1, inv_mass = 1;
    Mat<3> inertia_local{}, inv_inertia_local{};
    bool planar = false;
    bool kinematic = false;
    std::vector<Vec3> samples_local;  // surface samples in body coordinates
    Vec3 force{}, torque{};           // accumulated during a substep
    Real restitution = 0.2f, friction = 0.5f;

    const Vec3& x() const { return shape.position; }
    Vec3 world(const Vec3& local) const { return shape.rotation.rotate(local) + shape.position; }
    Vec3 point_velocity(const Vec3& p) const { return v + cross(w, p - shape.position); }
    Mat<3> inv_inertia_world() const;
    void add_force_at(const Vec3& f, const Vec3& p);
    void integrate(Real dt, const Vec3& gravity);
    void apply_impulse(const Vec3& j, const Vec3& p);
    double kinetic_energy() const;
};

// Builds a body from a scene object: mass properties from an interior lattice of
// spacing `h`, and surface samples (points within 2h of the surface, inside the solid).
RigidBody make_rigid_body(const SceneObject& obj, int dim, Real h);

// Resolves contacts of all bodies against static solids, the domain box and each other.
void resolve_rigid_contacts(std::vector<RigidBody>& bodies, const std::vector<Shape>& statics, const Vec3& lo, const Vec3& hi, int dim,
                            Real dt);

// Static samples: lattice points of spacing h inside each solid, within `thickness` of its surface,
// restricted to the domain (padded by thickness). Used as boundary particles.
std::vector<Vec3> sample_solid_shell(const Shape& s, int dim, Real h, Real thickness, const Vec3& lo, const Vec3& hi);
// Boundary particles for the walls of the domain box (a shell of `layers` lattice layers outside it).
std::vector<Vec3> sample_domain_walls(int dim, Real h, int layers, const Vec3& lo, const Vec3& hi);

}  // namespace fx
