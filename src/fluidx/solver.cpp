#include "fluidx/solver.hpp"

#include <sstream>

#include "fluidx/core/rng.hpp"

namespace fx {

const std::vector<Material>& material_library() {
    // Representative room-temperature values; sources in docs/MATERIALS.md.
    static const std::vector<Material> lib = [] {
        std::vector<Material> m;
        auto add = [&](Material x) { m.push_back(std::move(x)); };
        add({"water", MaterialModel::Fluid, 1000, 1.0e-3f, 0.072f, 0, 0, 0, 4186, 0.6f, 293.15f, {0.15f, 0.45f, 0.95f}});
        add({"seawater", MaterialModel::Fluid, 1025, 1.08e-3f, 0.073f, 0, 0, 0, 3990, 0.6f, 288.15f, {0.1f, 0.38f, 0.7f}});
        add({"oil", MaterialModel::Fluid, 910, 0.08f, 0.032f, 0, 0, 0, 1970, 0.17f, 293.15f, {0.85f, 0.7f, 0.15f}});
        add({"honey", MaterialModel::Fluid, 1420, 10.0f, 0.05f, 0, 0, 0, 2500, 0.5f, 293.15f, {0.95f, 0.6f, 0.05f}});
        add({"lava", MaterialModel::Fluid, 2600, 500.0f, 0.4f, 0, 0, 0, 1200, 1.5f, 1400.0f, {1.0f, 0.3f, 0.05f}});
        add({"mud", MaterialModel::Fluid, 1600, 5.0f, 0.07f, 0, 0, 0, 2000, 1.0f, 288.15f, {0.42f, 0.3f, 0.2f}});
        add({"sand", MaterialModel::Sand, 1600, 0, 0, 3.5e5f, 0.3f, 32, 830, 0.3f, 293.15f, {0.86f, 0.73f, 0.47f}});
        add({"soil", MaterialModel::Sand, 1800, 0, 0, 5e5f, 0.3f, 28, 800, 0.5f, 288.15f, {0.45f, 0.33f, 0.22f}});
        add({"snow", MaterialModel::Snow, 400, 0, 0, 1.4e5f, 0.2f, 0, 2090, 0.1f, 263.15f, {0.92f, 0.95f, 1.0f}});
        add({"rubber", MaterialModel::Elastic, 1100, 0, 0, 1e6f, 0.45f, 0, 2000, 0.16f, 293.15f, {0.9f, 0.2f, 0.25f}});
        add({"jelly", MaterialModel::Elastic, 1050, 0, 0, 5e4f, 0.4f, 0, 3500, 0.5f, 293.15f, {0.4f, 0.9f, 0.45f}});
        add({"wood", MaterialModel::Rigid, 600, 0, 0, 1e10f, 0.3f, 0, 1700, 0.12f, 293.15f, {0.6f, 0.42f, 0.25f}});
        add({"ice", MaterialModel::Rigid, 917, 0, 0, 9e9f, 0.33f, 0, 2050, 2.2f, 268.15f, {0.8f, 0.92f, 1.0f}});
        add({"steel", MaterialModel::Rigid, 7850, 0, 0, 2e11f, 0.3f, 0, 490, 50.0f, 293.15f, {0.6f, 0.62f, 0.66f}});
        add({"concrete", MaterialModel::Rigid, 2400, 0, 0, 3e10f, 0.2f, 0, 880, 1.7f, 293.15f, {0.65f, 0.65f, 0.62f}});
        add({"air", MaterialModel::Gas, 1.204f, 1.81e-5f, 0, 0, 0, 0, 1005, 0.026f, 293.15f, {0.8f, 0.85f, 0.9f}});
        return m;
    }();
    return lib;
}

const Material& find_material(std::string_view name) {
    for (const Material& m : material_library())
        if (m.name == name) return m;
    std::ostringstream os;
    os << "unknown material '" << name << "'; available:";
    for (const Material& m : material_library()) os << ' ' << m.name;
    throw std::invalid_argument(os.str());
}

std::uint64_t Solver::state_hash() {
    StateIO io = StateIO::writer();
    serialize(io);
    return fnv1a(io.bytes().data(), io.bytes().size());
}

}  // namespace fx
