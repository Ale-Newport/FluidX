// Python bindings: scenes, simulations, NumPy views of particles and fields, parameters, checkpoints.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <atomic>
#include <cmath>
#include <memory>
#include <mutex>

#include "fluidx/core/parallel.hpp"
#include "fluidx/io/export.hpp"
#include "fluidx/scene/scene.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace py = pybind11;
using namespace fx;

namespace {

// nlohmann::json <-> Python objects through the json module (scenes are small).
py::object to_py(const nlohmann::json& j) { return py::module_::import("json").attr("loads")(j.dump()); }
nlohmann::json from_py(const py::handle& o) {
    return fx::parse_json_limited(py::module_::import("json").attr("dumps")(o).cast<std::string>(), "scene dict");
}

py::array_t<float> copy_array(const Real* data, std::vector<py::ssize_t> shape) {
    py::array_t<float> a(shape);
    std::size_t n = 1;
    for (auto s : shape) n *= static_cast<std::size_t>(s);
    if (data) std::copy(data, data + n, a.mutable_data());
    return a;
}

class Simulation {
public:
    Simulation(const Scene& scene, const std::string& backend) : scene_(scene) {
        solver_ = make_solver(scene.solver, scene.setup, backend);
        solver_->set_cancel_flag(&cancel_);
    }

    void advance(py::object dt) {
        double step = dt.is_none() ? scene_.frame_dt : dt.cast<double>();
        if (!std::isfinite(step) || step <= 0) throw py::value_error("dt must be a positive, finite number of seconds");
        py::gil_scoped_release release;  // other Python threads run meanwhile; mu_ keeps them off the solver
        std::lock_guard lock(mu_);
        solver_->advance(step);
    }

    py::dict diagnostics() const {
        auto lock = lock_solver();
        Diagnostics d = solver_->diagnostics();
        py::dict out;
        for (const auto& [k, v] : d.values) out[py::str(k)] = v;
        out["time [s]"] = d.time;
        out["dt [s]"] = d.dt;
        out["substeps"] = d.substeps;
        py::dict t;
        for (const auto& [k, v] : d.timings_ms) t[py::str(k)] = v;
        out["timings [ms]"] = t;
        out["warnings"] = d.warnings;
        return out;
    }

    py::list particles() const {
        auto lock = lock_solver();
        py::list out;
        for (const ParticleView& p : solver_->particles()) {
            py::dict d;
            auto n = static_cast<py::ssize_t>(p.count);
            d["name"] = p.name;
            d["positions"] = copy_array(p.positions, {n, p.dim});
            if (p.velocities) d["velocities"] = copy_array(p.velocities, {n, p.dim});
            d["radius"] = p.radius;
            py::dict scalars;
            for (const Channel& c : p.scalars) scalars[py::str(c.name)] = copy_array(c.data, {n});
            d["scalars"] = scalars;
            if (p.material) {
                py::array_t<std::uint8_t> m(n);
                std::copy(p.material, p.material + p.count, m.mutable_data());
                d["material"] = m;
            }
            out.append(d);
        }
        return out;
    }

    // Fields as arrays indexed [z][y][x] (2D: [y][x]), with grid metadata.
    py::dict fields() const {
        auto lock = lock_solver();
        py::dict out;
        for (const FieldView& f : solver_->fields()) {
            py::dict d;
            std::vector<py::ssize_t> shape;
            for (int a = f.dim - 1; a >= 0; --a) shape.push_back(f.n[a]);
            d["data"] = copy_array(f.data, shape);
            d["unit"] = f.unit;
            d["spacing"] = f.h;
            d["origin"] = std::vector<Real>(f.origin.begin(), f.origin.begin() + f.dim);
            out[py::str(f.name)] = d;
        }
        return out;
    }

    py::list params() const {
        auto lock = lock_solver();
        py::list out;
        for (const ParamSpec& p : solver_->param_specs()) {
            py::dict d;
            d["key"] = p.key;
            d["label"] = p.label;
            d["unit"] = p.unit;
            d["help"] = p.help;
            d["value"] = p.default_value;
            d["min"] = p.min;
            d["max"] = p.max;
            d["live"] = p.live;
            out.append(d);
        }
        return out;
    }

    std::string set_param(const std::string& key, double value) {
        auto lock = lock_solver();
        switch (solver_->set_param(key, value)) {
            case ParamResult::Applied:
                return "applied";
            case ParamResult::NeedsRestart:
                return "needs restart";
            case ParamResult::OutOfRange:
                throw py::value_error("value out of range for '" + key + "'");
            default:
                throw py::key_error("unknown parameter '" + key + "'");
        }
    }

    py::bytes save_checkpoint() {
        auto lock = lock_solver();
        StateIO w = StateIO::writer();
        solver_->serialize(w);
        return py::bytes(w.bytes().data(), w.bytes().size());
    }
    void load_checkpoint(const py::bytes& b) {
        auto lock = lock_solver();
        std::string s = b;
        StateIO r = StateIO::reader(std::vector<char>(s.begin(), s.end()));
        solver_->serialize(r);
    }

    py::tuple velocity_at(double x, double y, double z) const {
        auto lock = lock_solver();
        Vec3 u = solver_->velocity_at(Vec3{static_cast<Real>(x), static_cast<Real>(y), static_cast<Real>(z)});
        return py::make_tuple(u[0], u[1], u[2]);
    }

    std::vector<std::string> export_frame(const std::string& dir, int frame, const std::vector<std::string>& formats) const {
        auto lock = lock_solver();
        return fx::export_frame(*solver_, dir, frame, formats);
    }

    // Runs f(solver) under the lock, for the small accessors bound below.
    template <class F>
    auto with_solver(F f) {
        auto lock = lock_solver();
        return f(*solver_);
    }
    const Scene& scene() const { return scene_; }
    void cancel() { cancel_ = true; }

private:
    // Waits for a running advance() with the GIL released, so that thread can finish; returns holding the lock.
    std::unique_lock<std::mutex> lock_solver() const {
        py::gil_scoped_release release;
        return std::unique_lock<std::mutex>(mu_);
    }

    Scene scene_;
    mutable std::mutex mu_;
    std::unique_ptr<Solver> solver_;
    std::atomic<bool> cancel_{false};
};

}  // namespace

PYBIND11_MODULE(_fluidx, m) {
    m.doc() = "FluidX physics and fluid simulation engine (native module)";
    m.attr("__version__") = FLUIDX_VERSION;
    m.attr("SCENE_FORMAT_VERSION") = kSceneFormatVersion;

    m.def("methods", [] {
        py::list out;
        for (const MethodInfo& mi : methods()) {
            py::dict d;
            d["id"] = mi.id;
            d["name"] = mi.name;
            d["category"] = mi.category;
            d["dims"] = mi.dims;
            d["summary"] = mi.summary;
            out.append(d);
        }
        return out;
    });
    m.def("set_threads", &set_thread_count, py::arg("n"), "Worker threads (0 = all cores).");
    m.def("threads", &thread_count);
    m.def("materials", [] {
        py::list out;
        for (const Material& mat : material_library()) {
            py::dict d;
            d["name"] = mat.name;
            d["density"] = mat.density;
            d["viscosity"] = mat.viscosity;
            d["youngs_modulus"] = mat.youngs_modulus;
            d["poisson_ratio"] = mat.poisson_ratio;
            d["friction_angle"] = mat.friction_angle;
            d["heat_capacity"] = mat.heat_capacity;
            d["conductivity"] = mat.conductivity;
            out.append(d);
        }
        return out;
    });

    py::class_<Scene>(m, "Scene", "A validated scene: metadata, solver choice and setup.")
        .def_static(
            "load", [](const std::string& path) { return load_scene(path); }, py::arg("path"))
        .def_static(
            "from_dict", [](const py::dict& d, const std::string& base_dir) { return parse_scene(from_py(d), base_dir); }, py::arg("data"),
            py::arg("base_dir") = ".")
        .def_static(
            "read_dict", [](const std::string& path) { return to_py(read_scene_json(path)); }, py::arg("path"),
            "The raw JSON document of a scene file, for editing before from_dict().")
        .def_property_readonly("name", [](const Scene& s) { return s.info.name; })
        .def_property_readonly("category", [](const Scene& s) { return s.info.category; })
        .def_property_readonly("description", [](const Scene& s) { return s.info.description; })
        .def_property_readonly("expected", [](const Scene& s) { return s.info.expected; })
        .def_property_readonly("references", [](const Scene& s) { return s.info.references; })
        .def_property_readonly("solver", [](const Scene& s) { return s.solver; })
        .def_property_readonly("dim", [](const Scene& s) { return s.setup.dim; })
        .def_property_readonly("frame_dt", [](const Scene& s) { return s.frame_dt; })
        .def_property_readonly("duration", [](const Scene& s) { return s.duration; })
        .def("__repr__", [](const Scene& s) { return "<fluidx.Scene '" + s.info.name + "' (" + s.solver + ")>"; });

    py::class_<Simulation>(m, "Simulation", "A running solver for one scene.")
        .def(py::init<const Scene&, const std::string&>(), py::arg("scene"), py::arg("backend") = "cpu")
        .def("advance", &Simulation::advance, py::arg("dt") = py::none(), "Advance by dt seconds (default: the scene's frame_dt).")
        .def_property_readonly("time", [](Simulation& s) { return s.with_solver([](Solver& v) { return v.time(); }); })
        .def_property_readonly("method", [](Simulation& s) { return s.with_solver([](Solver& v) { return v.method(); }); })
        .def_property_readonly("dim", [](Simulation& s) { return s.with_solver([](Solver& v) { return v.dim(); }); })
        .def_property_readonly("scene", &Simulation::scene)
        .def("diagnostics", &Simulation::diagnostics)
        .def("particles", &Simulation::particles)
        .def("fields", &Simulation::fields)
        .def("params", &Simulation::params)
        .def("set_param", &Simulation::set_param, py::arg("key"), py::arg("value"))
        .def("save_checkpoint", &Simulation::save_checkpoint)
        .def("load_checkpoint", &Simulation::load_checkpoint, py::arg("data"))
        .def("state_hash", [](Simulation& s) { return s.with_solver([](Solver& v) { return v.state_hash(); }); })
        .def("velocity_at", &Simulation::velocity_at, py::arg("x"), py::arg("y"), py::arg("z") = 0.0)
        .def("export", &Simulation::export_frame, py::arg("directory"), py::arg("frame"),
             py::arg("formats") = std::vector<std::string>{"csv", "json"})
        .def("__repr__", [](Simulation& s) {
            return s.with_solver([](Solver& v) { return "<fluidx.Simulation " + v.method() + " t=" + std::to_string(v.time()) + ">"; });
        });
}
