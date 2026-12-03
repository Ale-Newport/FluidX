#include <set>
#include <stdexcept>

#include "fluidx/solvers/solvers.hpp"

namespace fx {

const std::vector<MethodInfo>& methods() {
    static const std::vector<MethodInfo> m = {
        {"sph",
         "SPH (weakly compressible)",
         "Liquids",
         {2, 3},
         "Smoothed particle hydrodynamics with Tait equation of state, multi-fluid, heat and two-way rigid coupling"},
        {"pbf",
         "Position Based Fluids",
         "Liquids",
         {2, 3},
         "Unified position-based particles: incompressible fluid, XPBD soft bodies, shape-matched rigid bodies, granular contact"},
        {"flip",
         "PIC / FLIP / APIC",
         "Liquids",
         {2, 3},
         "Hybrid particle-grid liquid with selectable transfer (param 'transfer': 0 PIC, 1 FLIP, 2 APIC)"},
        {"eulerian",
         "Eulerian level-set liquid",
         "Liquids",
         {2, 3},
         "Grid-only liquid: semi-Lagrangian advection, level-set free surface, ghost-fluid pressure, volume correction"},
        {"smoke",
         "Smoke and fire",
         "Gases & fire",
         {2, 3},
         "Boussinesq gas with heat diffusion, vorticity confinement, combustion of static fuel and water-mist extinguishing"},
        {"mpm",
         "Material Point Method",
         "Solids & granular",
         {2, 3},
         "MLS-MPM with elastic, snow, sand (Drucker-Prager) and fluid materials; rigid bodies coupled two-way through the grid"},
        {"lbm",
         "Lattice Boltzmann wind tunnel",
         "Aerodynamics",
         {2, 3},
         "D2Q9 / D3Q19 regularized BGK with Smagorinsky LES and interpolated bounce-back; drag, lift and Strouhal number (CPU or Metal)"},
        {"euler",
         "Compressible Euler",
         "Compressible",
         {2, 3},
         "Finite-volume ideal gas: MUSCL-Hancock reconstruction, HLLC fluxes; shocks, blast waves, shear-layer instabilities"},
    };
    return m;
}

namespace {

std::unique_ptr<Solver> create(const std::string& id, const SceneSetup& s, const std::string& backend) {
    if (id == "lbm") return make_lbm(s, backend);
    if (backend != "cpu") throw std::invalid_argument("backend '" + backend + "' is not available for method '" + id + "'");
    if (id == "sph") return make_sph(s);
    if (id == "pbf") return make_pbf(s);
    if (id == "flip") return make_flip(s);
    if (id == "eulerian") return make_eulerian(s);
    if (id == "smoke") return make_smoke(s);
    if (id == "mpm") return make_mpm(s);
    if (id == "euler") return make_euler(s);
    std::string valid;
    for (const auto& m : methods()) valid += " " + m.id;
    throw std::invalid_argument("unknown solver type '" + id + "'; available:" + valid);
}

}  // namespace

std::unique_ptr<Solver> make_solver(const std::string& id, const SceneSetup& s, const std::string& backend) {
    // A misspelt parameter would otherwise be ignored silently and the scene would run with the default.
    // Known keys: those the solver read while being built, plus its adjustable ones.
    std::set<std::string> known;
    SceneSetup::param_reads = &known;
    std::unique_ptr<Solver> solver;
    try {
        solver = create(id, s, backend);
    } catch (...) {
        SceneSetup::param_reads = nullptr;
        throw;
    }
    SceneSetup::param_reads = nullptr;
    for (const auto& p : solver->param_specs()) known.insert(p.key);
    for (const auto& [key, value] : s.params) {
        if (known.count(key)) continue;
        std::string valid;
        for (const auto& k : known) valid += " " + k;
        throw std::invalid_argument("solver.params." + key + ": unknown parameter for '" + id + "'; available:" + valid);
    }
    return solver;
}

}  // namespace fx
