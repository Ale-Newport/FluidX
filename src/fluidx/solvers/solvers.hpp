// Factories for every simulation method. Each builds a ready-to-run solver
// from a scene; invalid scenes throw std::invalid_argument with a readable reason.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "fluidx/solver.hpp"

namespace fx {

struct MethodInfo {
    std::string id;         // scene "solver.type"
    std::string name;       // display name
    std::string category;   // Liquids, Gases & fire, Solids & granular, Aerodynamics, Compressible
    std::vector<int> dims;  // supported dimensions
    std::string summary;
};

const std::vector<MethodInfo>& methods();

std::unique_ptr<Solver> make_sph(const SceneSetup& s);                              // weakly compressible SPH
std::unique_ptr<Solver> make_pbf(const SceneSetup& s);                              // position based fluids (+ XPBD soft/rigid clusters)
std::unique_ptr<Solver> make_flip(const SceneSetup& s);                             // PIC / FLIP / APIC hybrid ("transfer" param)
std::unique_ptr<Solver> make_eulerian(const SceneSetup& s);                         // semi-Lagrangian level-set liquid on a MAC grid
std::unique_ptr<Solver> make_smoke(const SceneSetup& s);                            // incompressible smoke, heat and combustion
std::unique_ptr<Solver> make_mpm(const SceneSetup& s);                              // MLS-MPM: elastic, snow, sand, fluid
std::unique_ptr<Solver> make_lbm(const SceneSetup& s);                              // lattice Boltzmann wind tunnel (D2Q9 / D3Q19)
std::unique_ptr<Solver> make_lbm(const SceneSetup& s, const std::string& backend);  // backend: cpu or metal
std::unique_ptr<Solver> make_euler(const SceneSetup& s);                            // compressible Euler equations (finite volume, HLLC)

// Dispatch on a method id from methods(); `backend` is "cpu" or "metal" (LBM only).
std::unique_ptr<Solver> make_solver(const std::string& id, const SceneSetup& s, const std::string& backend = "cpu");

}  // namespace fx
