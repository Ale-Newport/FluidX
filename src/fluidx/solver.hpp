// The contract every simulation method implements, plus the scene description
// solvers are built from. Units are SI throughout (m, s, kg, K, Pa).
#pragma once

#include <cmath>

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include "fluidx/core/vec.hpp"
#include "fluidx/geometry/shape.hpp"

namespace fx {

// ---------------------------------------------------------------- materials
enum class MaterialModel { Fluid, Elastic, Snow, Sand, Rigid, Gas };

struct Material {
    std::string name = "water";
    MaterialModel model = MaterialModel::Fluid;
    Real density = 1000;            // kg/m^3
    Real viscosity = 1.0e-3f;       // dynamic viscosity, Pa*s
    Real surface_tension = 0.072f;  // N/m
    Real youngs_modulus = 1e5f;     // Pa (elastic / snow / sand)
    Real poisson_ratio = 0.3f;
    Real friction_angle = 30;    // degrees (sand)
    Real heat_capacity = 4186;   // J/(kg*K)
    Real conductivity = 0.6f;    // W/(m*K)
    Real temperature = 293.15f;  // K, initial
    std::array<float, 3> color{0.2f, 0.45f, 0.9f};
};

// Built-in library: water, seawater, oil, honey, lava, mud, sand, snow, rubber, jelly, wood, ice, steel, concrete, air.
const std::vector<Material>& material_library();
// Throws std::invalid_argument listing the valid names if `name` is unknown.
const Material& find_material(std::string_view name);

// ------------------------------------------------------------------- scene
enum class Role {
    Fluid,     // initial fluid / material region
    Obstacle,  // static (or kinematic, if velocity set) solid
    Rigid,     // dynamic rigid body, two-way coupled where the solver supports it
    Soft,      // deformable body (MPM / XPBD)
    Emitter,   // source of fluid, smoke, fuel or heat
    Sink,      // removes fluid
    Heater,    // fixed-temperature region
    Fuel,      // combustible region (fire solver)
};

struct SceneObject {
    std::string name;
    Role role = Role::Fluid;
    Shape shape;
    std::string material = "water";
    Vec3 velocity{};             // initial or prescribed velocity (m/s)
    Vec3 angular_velocity{};     // rad/s
    Real temperature = 293.15f;  // K
    Real rate = 1;               // emitter strength (m/s inflow, or 1/s injection rate)
    Real density = 0;            // rigid bodies: kg/m^3 (0 = use material density)
    bool kinematic = false;      // obstacles moving at `velocity` regardless of forces
    std::string mesh_path;       // original mesh path (for re-saving the scene)
};

struct SceneSetup {
    int dim = 2;
    Vec3 domain_min{0, 0, 0};
    Vec3 domain_max{1, 1, 1};
    Vec3 gravity{0, -9.81f, 0};
    Real resolution = 0.02f;  // particle spacing or grid cell size (m)
    std::uint64_t seed = 1;
    std::vector<SceneObject> objects;
    std::map<std::string, double> params;  // solver-specific settings (see ParamSpec)

    // Set by make_solver while it constructs a solver, to find parameters no solver reads (typos).
    static inline thread_local std::set<std::string>* param_reads = nullptr;

    double param(const std::string& key, double fallback) const {
        if (param_reads) param_reads->insert(key);
        auto it = params.find(key);
        return it == params.end() ? fallback : it->second;
    }
    template <int D>
    Vec<D> lo() const {
        Vec<D> v;
        for (int d = 0; d < D; ++d) v[d] = domain_min[d];
        return v;
    }
    template <int D>
    Vec<D> hi() const {
        Vec<D> v;
        for (int d = 0; d < D; ++d) v[d] = domain_max[d];
        return v;
    }
    template <int D>
    Vec<D> g() const {
        Vec<D> v;
        for (int d = 0; d < D; ++d) v[d] = gravity[d];
        return v;
    }
};

// ------------------------------------------------------------------ outputs
struct Channel {
    std::string name, unit;
    const Real* data = nullptr;
};

struct ParticleView {
    std::string name;
    std::size_t count = 0;
    int dim = 2;  // stride of positions/velocities
    const Real* positions = nullptr;
    const Real* velocities = nullptr;  // may be null
    Real radius = 0.01f;
    std::vector<Channel> scalars;
    const std::uint8_t* material = nullptr;     // index into palette (may be null)
    std::vector<std::array<float, 3>> palette;  // display colour of each material index
};

struct FieldView {
    std::string name, unit;
    int dim = 2;
    std::array<int, 3> n{1, 1, 1};
    Real h = 1;
    std::array<Real, 3> origin{};  // position of sample 0 (cell centre)
    const Real* data = nullptr;
};

struct Diagnostics {
    double time = 0;                                         // simulated time (s)
    double dt = 0;                                           // last substep (s)
    int substeps = 0;                                        // substeps taken in the last advance()
    std::vector<std::pair<std::string, double>> values;      // e.g. {"mass [kg]", 12.0}
    std::vector<std::pair<std::string, double>> timings_ms;  // per phase, last advance()
    std::vector<std::string> warnings;                       // stability or setup problems

    double value(std::string_view name, double fallback = 0) const {
        for (const auto& [k, v] : values)
            if (k == name) return v;
        return fallback;
    }
};

struct ParamSpec {
    std::string key, label, unit, help;
    double default_value = 0, min = 0, max = 1;
    bool live = true;  // false: changing it requires rebuilding the simulation
};

enum class ParamResult { Applied, NeedsRestart, Unknown, OutOfRange };

// Symmetric binary (de)serializer for checkpoints: the same io() calls save and load.
class StateIO {
public:
    static StateIO writer() { return StateIO(false); }
    static StateIO reader(std::vector<char> bytes) {
        StateIO s(true);
        s.buf_ = std::move(bytes);
        return s;
    }
    bool loading() const { return loading_; }
    const std::vector<char>& bytes() const { return buf_; }

    template <class T>
    void io(T& v) {
        static_assert(std::is_trivially_copyable_v<T>);
        if (loading_) {
            if (pos_ + sizeof(T) > buf_.size()) throw std::runtime_error("checkpoint truncated");
            std::memcpy(&v, buf_.data() + pos_, sizeof(T));
            pos_ += sizeof(T);
        } else {
            const char* p = reinterpret_cast<const char*>(&v);
            buf_.insert(buf_.end(), p, p + sizeof(T));
        }
    }
    template <class T>
    void io(std::vector<T>& v) {
        std::uint64_t n = v.size();
        io(n);
        if (loading_) {
            if (n * sizeof(T) > buf_.size() - pos_) throw std::runtime_error("checkpoint truncated or corrupt");
            v.resize(n);
            std::memcpy(v.data(), buf_.data() + pos_, n * sizeof(T));
            pos_ += n * sizeof(T);
        } else {
            const char* p = reinterpret_cast<const char*>(v.data());
            buf_.insert(buf_.end(), p, p + n * sizeof(T));
        }
    }

private:
    explicit StateIO(bool loading) : loading_(loading) {}
    bool loading_;
    std::vector<char> buf_;
    std::size_t pos_ = 0;
};

// ------------------------------------------------------------------ solver
class Solver {
public:
    virtual ~Solver() = default;

    // Human-readable method name, e.g. "SPH (weakly compressible)".
    virtual std::string method() const = 0;
    virtual int dim() const = 0;
    // Advance by `frame_dt` seconds using as many stable substeps as needed.
    virtual void advance(double frame_dt) = 0;
    virtual double time() const = 0;
    virtual Diagnostics diagnostics() const = 0;

    virtual std::vector<ParticleView> particles() const { return {}; }
    virtual std::vector<FieldView> fields() const { return {}; }
    // Current solid geometry (static obstacles and moving rigid bodies) for rendering.
    virtual std::vector<Shape> solids() const { return {}; }
    // Velocity at a world point (probes, streamlines); zero where undefined.
    virtual Vec3 velocity_at(const Vec3& p) const {
        (void)p;
        return {};
    }

    virtual std::vector<ParamSpec> param_specs() const { return {}; }
    virtual ParamResult set_param(const std::string& key, double value) {
        (void)key;
        (void)value;
        return ParamResult::Unknown;
    }

    // Full state for checkpoints / deterministic replay.
    virtual void serialize(StateIO& io) = 0;
    std::uint64_t state_hash();

    // Cooperative cancellation: long advance() calls return early once set.
    void set_cancel_flag(const std::atomic<bool>* flag) { cancel_ = flag; }

protected:
    bool cancelled() const { return cancel_ && cancel_->load(std::memory_order_relaxed); }
    const std::atomic<bool>* cancel_ = nullptr;
};

// Hard safety limits applied when building any solver.
inline constexpr std::size_t kMaxParticles = 8'000'000;
inline constexpr int kMaxSubstepsPerFrame = 4000;

// Generic adaptive time stepping helper: splits what is left of the frame into equal substeps no larger
// than stable_dt(), so the frame never ends in a sliver (position-based solvers derive v = dx / dt and
// would amplify any correction made in a tiny step). Returns the number of substeps taken.
template <class StableDt, class Step>
int run_substeps(double frame_dt, StableDt&& stable_dt, Step&& step, const std::atomic<bool>* cancel, double& last_dt,
                 std::vector<std::string>* warnings = nullptr) {
    double remaining = frame_dt;
    int n = 0;
    while (remaining > 1e-12 && n < kMaxSubstepsPerFrame) {
        if (cancel && cancel->load(std::memory_order_relaxed)) break;
        double stable = stable_dt();
        double dt = stable > 0 ? remaining / std::ceil(remaining / stable - 1e-9) : remaining;
        step(dt);
        last_dt = dt;
        remaining -= dt;
        ++n;
    }
    if (n >= kMaxSubstepsPerFrame && warnings)
        warnings->push_back("substep limit reached: the simulation is running slower than real time to stay stable");
    return n;
}

}  // namespace fx
