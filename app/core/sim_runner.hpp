// Runs a solver on a worker thread so the UI never blocks on physics. The UI sends commands
// (play, pause, step, reset, parameter changes) and reads immutable snapshots of the latest frame.
#pragma once

#include <atomic>
#include <condition_variable>
#include <deque>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "app/core/recording.hpp"
#include "fluidx/io/export.hpp"
#include "fluidx/scene/scene.hpp"
#include "fluidx/solver.hpp"

namespace fx::app {

// Owned copies of the solver's views: safe to read on the UI thread while the solver runs.
struct ParticleSet {
    std::string name;
    int dim = 2;
    Real radius = 0.01f;
    std::vector<Real> positions, velocities;
    std::vector<std::string> scalar_names, scalar_units;
    std::vector<std::vector<Real>> scalars;
    std::vector<std::uint8_t> material;
    std::vector<std::array<float, 3>> palette;  // colour per material index
    std::size_t count() const { return positions.size() / static_cast<std::size_t>(dim); }
};

struct FieldGrid {
    std::string name, unit;
    int dim = 2;
    std::array<int, 3> n{1, 1, 1};
    Real h = 1;
    std::array<Real, 3> origin{};
    std::vector<Real> data;
    // Nearest-sample lookup (probes); NaN outside the grid.
    Real at(const Vec3& p) const;
};

struct Probe {
    std::string name;
    Vec3 position{};
};

struct Frame {
    std::uint64_t index = 0;  // frames advanced since the last load/reset
    int dim = 2;
    std::string method;
    Diagnostics diagnostics;
    std::vector<ParticleSet> particles;
    std::vector<FieldGrid> fields;
    std::vector<Shape> solids;
    std::vector<std::vector<Vec3>> streamlines;
    std::vector<ParamSpec> params;  // default_value holds the current value
};

class SimRunner {
public:
    SimRunner();
    ~SimRunner();
    SimRunner(const SimRunner&) = delete;
    SimRunner& operator=(const SimRunner&) = delete;

    // Builds the solver on the worker thread (errors show up in error()). Stops playback.
    void load(const Scene& scene, const std::string& backend = "cpu");
    void reset();  // rebuild from the loaded scene
    void play();
    void pause();
    void step(int frames = 1);
    bool playing() const { return playing_; }
    bool loaded() const;

    // Queue work that needs the solver (checkpoints, exports, recording); runs between frames on the worker.
    void post(std::function<void(Solver&)> job);
    // Parameter change; the result arrives in the message log ("applied", "restart required", ...).
    void set_param(const std::string& key, double value);
    // Called on the worker after each advanced frame, with the solver (e.g. to record). Replaces any previous hook.
    void set_frame_hook(std::function<void(Solver&, const Frame&)> hook);

    // Replay support. Parameter changes applied since the last load/reset, with the frame they preceded.
    std::vector<ParamEvent> applied_params() const;
    // Applies these changes, each right before the frame it names is advanced. Queued: call after load().
    void schedule_params(std::vector<ParamEvent> events);
    // Restores a checkpoint taken at `frame`, then re-applies the scheduled changes up to that frame.
    void restore(std::vector<char> checkpoint, std::uint64_t frame);

    void set_probes(std::vector<Probe> probes);
    std::vector<Probe> probes() const;
    // Streamlines are traced from these seeds after every frame and right away (empty: off).
    void set_streamline_seeds(std::vector<Vec3> seeds);

    std::shared_ptr<const Frame> latest() const;
    const Scene& scene() const { return scene_; }  // UI thread only
    std::string backend() const;

    // Diagnostics per frame and probe samples (columns: time, then "<probe> |u|" and "<probe> <field>").
    TimeSeries history() const;
    TimeSeries probe_history() const;

    std::string error() const;
    std::vector<std::string> take_messages();  // drains the log
    double last_frame_ms() const { return last_frame_ms_; }

    // Blocks until no command, step or playback is pending (or the timeout passes). For tests and scripted capture.
    bool wait_idle(double timeout_s = 60);
    // Adds a message to the log; safe from any thread, including jobs passed to post().
    void log(std::string msg);

private:
    void worker();
    void rebuild();
    void publish();
    std::vector<std::vector<Vec3>> trace_streamlines(const std::vector<Vec3>& seeds) const;
    void apply_param(const std::string& key, double value);  // worker thread

    Scene scene_;  // UI-thread copy
    mutable std::mutex mu_;
    std::condition_variable cv_, idle_cv_;
    std::deque<std::function<void()>> commands_;
    int pending_steps_ = 0;
    bool busy_ = false, quit_ = false;
    std::atomic<bool> playing_{false}, cancel_{false};
    std::atomic<double> last_frame_ms_{0};

    // Worker-owned (guarded by mu_ where also read by the UI).
    Scene worker_scene_;
    std::string backend_ = "cpu";
    std::unique_ptr<Solver> solver_;
    std::uint64_t frame_index_ = 0;
    std::shared_ptr<const Frame> latest_;
    TimeSeries history_, probe_history_;
    std::vector<Probe> probes_;
    std::vector<Vec3> seeds_;
    std::vector<ParamEvent> applied_, scheduled_;
    std::vector<ParamEvent> scheduled_initial_;  // values of the scheduled keys at frame 0, for seeking back
    std::size_t next_scheduled_ = 0;
    std::function<void(Solver&, const Frame&)> hook_;
    std::string error_;
    std::vector<std::string> messages_;
    std::thread thread_;
};

// Streamline through `seed`, integrated both ways with RK2 at step `h` until the speed vanishes or it leaves the box.
std::vector<Vec3> trace_streamline(const Solver& s, const Vec3& seed, const Vec3& lo, const Vec3& hi, Real h, int max_steps = 400);

}  // namespace fx::app
