// fluidx: headless runner for automated experiments, exports and benchmarks.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "fluidx/core/parallel.hpp"
#include "fluidx/io/export.hpp"
#include "fluidx/scene/scene.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace {

const char* kUsage = R"(FluidX command-line runner

Usage:
  fluidx list [scene-dir]           List built-in methods and the scenes in a folder
  fluidx info <scene.json>          Show a scene's description and solver parameters
  fluidx run <scene.json> [options] Run a scene headless
  fluidx bench <scene.json> [opts]  Time a scene (warm-up + repeated runs, median and spread)
  fluidx version

Run / bench options:
  --duration S        simulated seconds (default: scene duration)
  --frames N          number of output frames (overrides --duration)
  --backend B         cpu (default) or metal where supported
  --threads N         worker threads (default: all cores)
  --set key=value     override a solver parameter (repeatable)
  --out DIR           write exports and diagnostics.csv into DIR
  --every K           export every K-th frame (default 10)
  --format LIST       comma list of csv,vtk,json (default csv,json)
  --repeat N          bench repetitions (default 5)
  --quiet             only print the summary
)";

struct Options {
    std::string command, scene;
    double duration = -1;
    int frames = -1, every = 10, threads = 0, repeat = 5;
    std::string backend, out;
    std::vector<std::string> formats{"csv", "json"};
    std::vector<std::pair<std::string, double>> overrides;
    bool quiet = false;
};

std::vector<std::string> split(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, sep))
        if (!item.empty()) out.push_back(item);
    return out;
}

Options parse(int argc, char** argv) {
    Options o;
    if (argc < 2) throw std::invalid_argument("missing command");
    o.command = argv[1];
    int i = 2;
    if (i < argc && argv[i][0] != '-') o.scene = argv[i++];
    auto next = [&](const char* flag) -> std::string {
        if (i + 1 >= argc) throw std::invalid_argument(std::string(flag) + " needs a value");
        return argv[++i];
    };
    // Integers are range-checked as doubles, before the cast (casting an out-of-range double is undefined).
    auto to_int = [](double x, const char* flag, double lo, double hi) {
        if (x < lo || x > hi) throw std::invalid_argument(std::string(flag) + " out of range");
        return static_cast<int>(x);
    };
    auto to_num = [](const std::string& v, const char* flag) {
        try {
            std::size_t used = 0;
            double x = std::stod(v, &used);
            if (used != v.size() || !std::isfinite(x)) throw 0;
            return x;
        } catch (...) {
            throw std::invalid_argument(std::string(flag) + ": not a number: " + v);
        }
    };
    for (; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--duration") {
            o.duration = to_num(next("--duration"), "--duration");
            if (o.duration < 0) throw std::invalid_argument("--duration must not be negative");
        } else if (a == "--frames")
            o.frames = to_int(to_num(next("--frames"), "--frames"), "--frames", 0, 10'000'000);
        else if (a == "--backend")
            o.backend = next("--backend");
        else if (a == "--threads")
            o.threads = to_int(to_num(next("--threads"), "--threads"), "--threads", 0, 4096);
        else if (a == "--out")
            o.out = next("--out");
        else if (a == "--every")
            o.every = to_int(to_num(next("--every"), "--every"), "--every", 1, 1e9);
        else if (a == "--format") {
            o.formats = split(next("--format"), ',');
            for (const std::string& f : o.formats)
                if (f != "csv" && f != "vtk" && f != "json")
                    throw std::invalid_argument("--format: unknown format '" + f + "' (csv, vtk, json)");
        } else if (a == "--repeat")
            o.repeat = to_int(to_num(next("--repeat"), "--repeat"), "--repeat", 1, 1000);
        else if (a == "--quiet")
            o.quiet = true;
        else if (a == "--set") {
            std::string kv = next("--set");
            auto eq = kv.find('=');
            if (eq == std::string::npos) throw std::invalid_argument("--set expects key=value");
            o.overrides.push_back({kv.substr(0, eq), to_num(kv.substr(eq + 1), "--set")});
        } else
            throw std::invalid_argument("unknown option " + a);
    }
    return o;
}

fx::Scene load(const Options& o) {
    if (o.scene.empty()) throw std::invalid_argument("missing scene file");
    fx::Scene sc = fx::load_scene(o.scene);
    for (const auto& [k, v] : o.overrides) sc.setup.params[k] = v;
    if (!o.backend.empty()) sc.backend = o.backend;
    return sc;
}

int frame_count(const Options& o, const fx::Scene& sc) {
    if (o.frames >= 0) return o.frames;
    double d = o.duration >= 0 ? o.duration : sc.duration;
    const double n = std::ceil(d / sc.frame_dt - 1e-9);
    if (!(n <= 10'000'000)) throw std::invalid_argument("duration / frame_dt is over 10 million frames; use --frames");
    return static_cast<int>(std::max(n, 0.0));
}

int cmd_list(const Options& o) {
    std::cout << "Methods:\n";
    for (const auto& m : fx::methods()) {
        std::cout << "  " << std::left << std::setw(10) << m.id << std::setw(34) << m.name << " dims:";
        for (int d : m.dims) std::cout << ' ' << d << 'D';
        std::cout << "\n";
    }
    std::string dir = o.scene.empty() ? "scenes" : o.scene;
    if (!std::filesystem::is_directory(dir)) return 0;
    std::cout << "\nScenes in " << dir << ":\n";
    std::vector<std::filesystem::path> files;
    for (const auto& e : std::filesystem::directory_iterator(dir))
        if (e.path().extension() == ".json") files.push_back(e.path());
    std::sort(files.begin(), files.end());
    for (const auto& f : files) {
        try {
            auto j = fx::read_scene_json(f.string());
            std::cout << "  " << std::left << std::setw(34) << f.filename().string() << std::setw(22) << j.value("category", "")
                      << j.value("name", "") << "\n";
        } catch (const std::exception& e) {
            std::cout << "  " << f.filename().string() << "  (invalid: " << e.what() << ")\n";
        }
    }
    return 0;
}

int cmd_info(const Options& o) {
    fx::Scene sc = load(o);
    std::cout << sc.info.name << "  [" << sc.info.category << ", " << sc.info.complexity << ", " << sc.info.hardware << "]\n\n"
              << sc.info.description << "\n\nSolver: " << sc.solver << " " << sc.setup.dim << "D, resolution " << sc.setup.resolution
              << " m\n";
    for (const auto& a : sc.info.assumptions) std::cout << "  assumption: " << a << "\n";
    if (!sc.info.expected.empty()) std::cout << "Expected: " << sc.info.expected << "\n";
    for (const auto& r : sc.info.references) std::cout << "Reference: " << r << "\n";
    auto solver = fx::make_solver(sc.solver, sc.setup, sc.backend);
    std::cout << "\nParameters (" << solver->method() << "):\n";
    for (const auto& p : solver->param_specs())
        std::cout << "  " << std::left << std::setw(30) << p.key << std::setw(12) << p.default_value << p.unit << "  " << p.help
                  << (p.live ? "" : " [restart]") << "\n";
    return 0;
}

int cmd_run(const Options& o) {
    fx::Scene sc = load(o);
    auto solver = fx::make_solver(sc.solver, sc.setup, sc.backend);
    const int frames = frame_count(o, sc);
    fx::TimeSeries series;
    auto t0 = std::chrono::steady_clock::now();
    if (!o.quiet)
        std::cout << "# " << sc.info.name << " | " << solver->method() << " | " << frames << " frames | " << fx::thread_count()
                  << " threads\n";
    for (int f = 0; f <= frames; ++f) {
        if (f > 0) solver->advance(sc.frame_dt);
        fx::Diagnostics d = solver->diagnostics();
        series.add(d);
        for (const auto& w : d.warnings)
            if (f == 0 || f == frames) std::cerr << "warning: " << w << "\n";
        if (!o.quiet && (f % o.every == 0 || f == frames)) {
            std::cout << "frame " << std::setw(5) << f << "  t=" << std::fixed << std::setprecision(4) << d.time
                      << "s  steps=" << d.substeps;
            for (std::size_t k = 0; k < std::min<std::size_t>(4, d.values.size()); ++k)
                std::cout << "  " << d.values[k].first << "=" << std::setprecision(5) << std::defaultfloat << d.values[k].second;
            std::cout << std::defaultfloat << "\n";
        }
        if (!o.out.empty() && f % o.every == 0) fx::export_frame(*solver, o.out, f, o.formats);
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!o.out.empty()) {
        std::ofstream csv(std::filesystem::path(o.out) / "diagnostics.csv");
        series.write_csv(csv);
        csv.close();
        if (csv.fail()) throw std::runtime_error("cannot write diagnostics.csv in " + o.out);
    }
    fx::Diagnostics d = solver->diagnostics();
    std::cout << "done: " << frames << " frames, simulated " << d.time << " s in " << secs << " s wall (" << (secs > 0 ? frames / secs : 0)
              << " frames/s), state hash " << std::hex << solver->state_hash() << std::dec << "\n";
    for (const auto& [k, v] : d.values) std::cout << "  " << k << " = " << v << "\n";
    return 0;
}

int cmd_bench(const Options& o) {
    fx::Scene sc = load(o);
    const int frames = o.frames >= 0 || o.duration >= 0 ? frame_count(o, sc) : 60;
    if (frames < 1) throw std::invalid_argument("bench needs at least one frame");
    std::vector<double> times;
    std::string method;
    double particles = 0;
    for (int r = -1; r < o.repeat; ++r) {  // r = -1 is warm-up
        auto solver = fx::make_solver(sc.solver, sc.setup, sc.backend);
        method = solver->method();
        auto t0 = std::chrono::steady_clock::now();
        for (int f = 0; f < frames; ++f) solver->advance(sc.frame_dt);
        double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (r >= 0) times.push_back(s);
        particles = solver->diagnostics().value("particles", solver->diagnostics().value("cells", 0));
    }
    std::sort(times.begin(), times.end());
    double median = times[times.size() / 2];
    double spread = times.back() - times.front();
    const nlohmann::json result = {
        {"scene", sc.info.name},  {"method", method},      {"backend", sc.backend}, {"threads", fx::thread_count()},
        {"frames", frames},       {"repeats", o.repeat},   {"elements", particles}, {"median_s", median},
        {"min_s", times.front()}, {"max_s", times.back()}, {"spread_s", spread},    {"frames_per_s", median > 0 ? frames / median : 0.0}};
    std::cout << result.dump() << "\n";
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2 || !std::strcmp(argv[1], "--help") || !std::strcmp(argv[1], "-h") || !std::strcmp(argv[1], "help")) {
            std::cout << kUsage;
            return argc < 2 ? 1 : 0;
        }
        Options o = parse(argc, argv);
        if (o.threads > 0) fx::set_thread_count(o.threads);
        if (o.command == "version") {
            std::cout << "fluidx " << FLUIDX_VERSION << "\n";
            return 0;
        }
        if (o.command == "list") return cmd_list(o);
        if (o.command == "info") return cmd_info(o);
        if (o.command == "run") return cmd_run(o);
        if (o.command == "bench") return cmd_bench(o);
        throw std::invalid_argument("unknown command '" + o.command + "'");
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
}
