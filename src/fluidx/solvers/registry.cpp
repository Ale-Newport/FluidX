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
    };
    return m;
}

std::unique_ptr<Solver> make_solver(const std::string& id, const SceneSetup& s, const std::string& backend) {
    if (backend != "cpu") throw std::invalid_argument("backend '" + backend + "' is not available for method '" + id + "'");
    if (id == "sph") return make_sph(s);
    if (id == "pbf") return make_pbf(s);
    std::string valid;
    for (const auto& m : methods()) valid += " " + m.id;
    throw std::invalid_argument("unknown solver type '" + id + "'; available:" + valid);
}

}  // namespace fx
