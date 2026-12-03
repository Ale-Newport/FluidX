#include "app/core/sim_runner.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <utility>

#include "fluidx/solvers/solvers.hpp"

namespace fx::app {

Real FieldGrid::at(const Vec3& p) const {
    std::size_t idx = 0, stride = 1;
    for (int a = 0; a < dim; ++a) {
        int i = static_cast<int>(std::lround((p[a] - origin[a]) / h));
        if (i < 0 || i >= n[a]) return std::numeric_limits<Real>::quiet_NaN();
        idx += static_cast<std::size_t>(i) * stride;
        stride *= static_cast<std::size_t>(n[a]);
    }
    return data[idx];
}

std::vector<Vec3> trace_streamline(const Solver& s, const Vec3& seed, const Vec3& lo, const Vec3& hi, Real h, int max_steps) {
    const int dim = s.dim();
    auto inside = [&](const Vec3& p) {
        for (int a = 0; a < dim; ++a)
            if (p[a] < lo[a] || p[a] > hi[a]) return false;
        return true;
    };
    auto half = [&](Real sign) {
        std::vector<Vec3> pts;
        Vec3 p = seed;
        for (int k = 0; k < max_steps && inside(p); ++k) {
            Vec3 u = s.velocity_at(p);
            Real speed = length(u);
            if (!(speed > 1e-6f)) break;
            Vec3 mid = p + u * (sign * h * Real(0.5) / speed);  // RK2 with unit-length steps: even spacing
            Vec3 um = s.velocity_at(mid);
            Real sm = length(um);
            if (!(sm > 1e-6f)) break;
            p = p + um * (sign * h / sm);
            pts.push_back(p);
        }
        return pts;
    };
    std::vector<Vec3> back = half(-1), fwd = half(1);
    std::vector<Vec3> line(back.rbegin(), back.rend());
    line.push_back(seed);
    line.insert(line.end(), fwd.begin(), fwd.end());
    return line;
}

SimRunner::SimRunner() : thread_([this] { worker(); }) {}

SimRunner::~SimRunner() {
    {
        std::lock_guard lock(mu_);
        quit_ = true;
    }
    cancel_ = true;
    cv_.notify_all();
    thread_.join();
}

void SimRunner::load(const Scene& scene, const std::string& backend) {
    scene_ = scene;
    playing_ = false;
    cancel_ = true;  // abandon a long frame in progress
    std::lock_guard lock(mu_);
    pending_steps_ = 0;
    commands_.push_back([this, scene, backend] {
        worker_scene_ = scene;
        {
            std::lock_guard l(mu_);
            backend_ = backend;
        }
        rebuild();
    });
    cv_.notify_all();
}

void SimRunner::reset() {
    playing_ = false;
    cancel_ = true;
    std::lock_guard lock(mu_);
    pending_steps_ = 0;
    commands_.push_back([this] { rebuild(); });
    cv_.notify_all();
}

void SimRunner::play() {
    playing_ = true;
    cv_.notify_all();
}

void SimRunner::pause() {
    playing_ = false;
    std::lock_guard lock(mu_);
    pending_steps_ = 0;
    idle_cv_.notify_all();
}

void SimRunner::step(int frames) {
    playing_ = false;
    std::lock_guard lock(mu_);
    pending_steps_ += std::max(frames, 0);
    cv_.notify_all();
}

bool SimRunner::loaded() const {
    std::lock_guard lock(mu_);
    return latest_ != nullptr;
}

void SimRunner::post(std::function<void(Solver&)> job) {
    std::lock_guard lock(mu_);
    commands_.push_back([this, job = std::move(job)] {
        if (!solver_) return;
        try {
            job(*solver_);
        } catch (const std::exception& e) {
            log(std::string("error: ") + e.what());
        }
    });
    cv_.notify_all();
}

void SimRunner::set_param(const std::string& key, double value) {
    std::lock_guard lock(mu_);
    commands_.push_back([this, key, value] {
        if (solver_) apply_param(key, value);
    });
    cv_.notify_all();
}

// Worker thread.
void SimRunner::apply_param(const std::string& key, double value) {
    switch (solver_->set_param(key, value)) {
        case ParamResult::Applied:
            worker_scene_.setup.params[key] = value;
            break;
        case ParamResult::NeedsRestart:
            worker_scene_.setup.params[key] = value;
            log(key + ": takes effect after Reset");
            break;
        case ParamResult::OutOfRange:
            log(key + ": value out of range");
            return;
        case ParamResult::Unknown:
            log(key + ": unknown parameter");
            return;
    }
    std::lock_guard lock(mu_);
    applied_.push_back({frame_index_, key, value});
}

std::vector<ParamEvent> SimRunner::applied_params() const {
    std::lock_guard lock(mu_);
    return applied_;
}

void SimRunner::schedule_params(std::vector<ParamEvent> events) {
    std::stable_sort(events.begin(), events.end(), [](const ParamEvent& a, const ParamEvent& b) { return a.frame < b.frame; });
    std::lock_guard lock(mu_);
    commands_.push_back([this, events = std::move(events)] {
        std::vector<ParamEvent> initial;  // runs right after the load: the solver holds the scene's own values
        if (solver_)
            for (const ParamSpec& p : solver_->param_specs())
                for (const ParamEvent& e : events)
                    if (e.key == p.key) {
                        initial.push_back({0, p.key, p.default_value});
                        break;
                    }
        std::lock_guard l(mu_);
        scheduled_ = events;
        scheduled_initial_ = std::move(initial);
        next_scheduled_ = 0;
    });
    cv_.notify_all();
}

void SimRunner::restore(std::vector<char> checkpoint, std::uint64_t frame) {
    playing_ = false;
    std::lock_guard lock(mu_);
    pending_steps_ = 0;
    commands_.push_back([this, checkpoint = std::move(checkpoint), frame]() mutable {
        if (!solver_) return;
        try {
            StateIO r = StateIO::reader(std::move(checkpoint));
            solver_->serialize(r);
        } catch (const std::exception& e) {
            log(std::string("cannot restore checkpoint: ") + e.what());
            return;
        }
        std::vector<ParamEvent> redo;
        {
            std::lock_guard l(mu_);
            redo = scheduled_initial_;  // undo changes made after `frame`, then redo the ones before it
            frame_index_ = frame;
            history_.clear();
            probe_history_.clear();
            next_scheduled_ = 0;
            while (next_scheduled_ < scheduled_.size() && scheduled_[next_scheduled_].frame < frame)
                redo.push_back(scheduled_[next_scheduled_++]);
        }
        for (const ParamEvent& e : redo) apply_param(e.key, e.value);  // parameters are not part of the state
        publish();
    });
    cv_.notify_all();
}

void SimRunner::set_frame_hook(std::function<void(Solver&, const Frame&)> hook) {
    std::lock_guard lock(mu_);
    commands_.push_back([this, hook = std::move(hook)] { hook_ = hook; });
    cv_.notify_all();
}

void SimRunner::set_probes(std::vector<Probe> probes) {
    std::lock_guard lock(mu_);
    probes_ = std::move(probes);
    probe_history_.clear();
}

std::vector<Probe> SimRunner::probes() const {
    std::lock_guard lock(mu_);
    return probes_;
}

void SimRunner::set_streamline_seeds(std::vector<Vec3> seeds) {
    std::lock_guard lock(mu_);
    seeds_ = seeds;
    // Retrace on the current state as well, so new seeds show while paused and not only after the next frame.
    commands_.push_back([this, seeds = std::move(seeds)] {
        std::shared_ptr<const Frame> current = latest();
        if (!solver_ || !current) return;
        auto f = std::make_shared<Frame>(*current);
        f->streamlines = trace_streamlines(seeds);
        std::lock_guard l(mu_);
        latest_ = std::move(f);
    });
    cv_.notify_all();
}

std::shared_ptr<const Frame> SimRunner::latest() const {
    std::lock_guard lock(mu_);
    return latest_;
}

std::string SimRunner::backend() const {
    std::lock_guard lock(mu_);
    return backend_;
}

TimeSeries SimRunner::history() const {
    std::lock_guard lock(mu_);
    return history_;
}

TimeSeries SimRunner::probe_history() const {
    std::lock_guard lock(mu_);
    return probe_history_;
}

std::string SimRunner::error() const {
    std::lock_guard lock(mu_);
    return error_;
}

std::vector<std::string> SimRunner::take_messages() {
    std::lock_guard lock(mu_);
    return std::exchange(messages_, {});
}

void SimRunner::log(std::string msg) {
    std::lock_guard lock(mu_);
    messages_.push_back(std::move(msg));
}

bool SimRunner::wait_idle(double timeout_s) {
    std::unique_lock lock(mu_);
    return idle_cv_.wait_for(lock, std::chrono::duration<double>(timeout_s),
                             [this] { return commands_.empty() && pending_steps_ == 0 && !busy_ && !playing_; });
}

// Worker thread only.
void SimRunner::rebuild() {
    cancel_ = false;
    std::unique_ptr<Solver> s;
    std::string err;
    try {
        s = make_solver(worker_scene_.solver, worker_scene_.setup, backend_);
        s->set_cancel_flag(&cancel_);
    } catch (const std::exception& e) {
        err = e.what();
    }
    {
        std::lock_guard lock(mu_);
        error_ = err;
        history_.clear();
        probe_history_.clear();
        frame_index_ = 0;
        applied_.clear();
        scheduled_.clear();
        next_scheduled_ = 0;
        if (!s) latest_.reset();
    }
    solver_ = std::move(s);
    if (solver_) publish();
}

std::vector<std::vector<Vec3>> SimRunner::trace_streamlines(const std::vector<Vec3>& seeds) const {
    const SceneSetup& st = worker_scene_.setup;
    Real h = std::max(st.resolution, (st.domain_max[0] - st.domain_min[0]) / 300);
    std::vector<std::vector<Vec3>> lines;
    for (const Vec3& seed : seeds) lines.push_back(trace_streamline(*solver_, seed, st.domain_min, st.domain_max, h));
    return lines;
}

void SimRunner::publish() {
    auto f = std::make_shared<Frame>();
    f->index = frame_index_;
    f->dim = solver_->dim();
    f->method = solver_->method();
    f->diagnostics = solver_->diagnostics();
    for (const ParticleView& p : solver_->particles()) {
        ParticleSet ps;
        ps.name = p.name;
        ps.dim = p.dim;
        ps.radius = p.radius;
        std::size_t n = p.count * static_cast<std::size_t>(p.dim);
        ps.positions.assign(p.positions, p.positions + n);
        if (p.velocities) ps.velocities.assign(p.velocities, p.velocities + n);
        for (const Channel& c : p.scalars) {
            ps.scalar_names.push_back(c.name);
            ps.scalar_units.push_back(c.unit);
            ps.scalars.emplace_back(c.data, c.data + p.count);
        }
        if (p.material) ps.material.assign(p.material, p.material + p.count);
        ps.palette = p.palette;
        f->particles.push_back(std::move(ps));
    }
    for (const FieldView& v : solver_->fields()) {
        FieldGrid g{v.name, v.unit, v.dim, v.n, v.h, v.origin, {}};
        std::size_t n = static_cast<std::size_t>(v.n[0]) * v.n[1] * v.n[2];
        g.data.assign(v.data, v.data + n);
        f->fields.push_back(std::move(g));
    }
    f->solids = solver_->solids();
    f->params = solver_->param_specs();

    std::vector<Vec3> seeds;
    {
        std::lock_guard lock(mu_);
        seeds = seeds_;
    }
    f->streamlines = trace_streamlines(seeds);

    std::lock_guard lock(mu_);
    const std::vector<Probe>& probes = probes_;  // read under this lock: set_probes clears the probe history
    if (frame_index_ > 0) history_.add(f->diagnostics);
    if (!probes.empty() && frame_index_ > 0) {
        Diagnostics row;
        row.time = f->diagnostics.time;
        for (const Probe& p : probes) {
            row.values.emplace_back(p.name + " |u| [m/s]", length(solver_->velocity_at(p.position)));
            for (const FieldGrid& g : f->fields) row.values.emplace_back(p.name + " " + g.name + " [" + g.unit + "]", g.at(p.position));
        }
        probe_history_.add(row);
    }
    latest_ = std::move(f);
}

void SimRunner::worker() {
    std::unique_lock lock(mu_);
    while (true) {
        idle_cv_.notify_all();
        cv_.wait(lock, [this] { return quit_ || !commands_.empty() || pending_steps_ > 0 || (playing_ && solver_); });
        if (quit_) return;
        busy_ = true;
        if (!commands_.empty()) {
            auto cmd = std::move(commands_.front());
            commands_.pop_front();
            lock.unlock();
            cmd();
            lock.lock();
            busy_ = false;
            continue;
        }
        if (!solver_) {  // nothing to step
            pending_steps_ = 0;
            playing_ = false;
            busy_ = false;
            continue;
        }
        if (pending_steps_ > 0) --pending_steps_;
        std::vector<ParamEvent> due;
        while (next_scheduled_ < scheduled_.size() && scheduled_[next_scheduled_].frame <= frame_index_)
            due.push_back(scheduled_[next_scheduled_++]);
        lock.unlock();
        for (const ParamEvent& e : due) apply_param(e.key, e.value);
        auto t0 = std::chrono::steady_clock::now();
        std::string err;
        try {
            solver_->advance(worker_scene_.frame_dt);
        } catch (const std::exception& e) {
            err = e.what();
        }
        last_frame_ms_ = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (!err.empty()) {
            playing_ = false;
            lock.lock();
            error_ = "simulation stopped: " + err;
            pending_steps_ = 0;
            busy_ = false;
            continue;
        }
        if (cancel_) {  // a load/reset interrupted this frame: its partial state is discarded by the rebuild
            lock.lock();
            busy_ = false;
            continue;
        }
        ++frame_index_;
        publish();
        if (hook_) {
            try {
                hook_(*solver_, *latest());
            } catch (const std::exception& e) {
                log(std::string("error: ") + e.what());
                hook_ = nullptr;
            }
        }
        lock.lock();
        busy_ = false;
    }
}

}  // namespace fx::app
