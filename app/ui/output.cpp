// Getting results out of the lab: screenshots, MJPEG videos of the window, CSV/VTK/JSON exports and
// replay files (.fxrec) that re-run a session exactly, with state hashes to prove it.
#include <glad/gl.h>
#include <imgui.h>

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <map>
#include <mutex>

#include "app/ui/lab.hpp"

namespace fx::app {

namespace fs = std::filesystem;

// Filled by the runner's frame hook on the worker thread; read by the UI.
struct ReplayLog {
    std::mutex mu;
    // Recording.
    std::vector<std::pair<std::uint64_t, std::uint64_t>> hashes;
    std::vector<std::pair<std::uint64_t, std::vector<char>>> checkpoints;
    // Replay check against a recording.
    std::map<std::uint64_t, std::uint64_t> expected;
    int matched = 0;
    bool diverged = false;
    std::uint64_t diverged_at = 0;
};

namespace {

constexpr std::uint64_t kHashEvery = 10, kCheckpointEvery = 100;

std::vector<char> checkpoint_of(Solver& s) {
    StateIO w = StateIO::writer();
    s.serialize(w);
    return w.bytes();
}

std::string timestamp() {
    const auto now = std::chrono::system_clock::now();
    const std::time_t t = std::chrono::system_clock::to_time_t(now);
    const auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(now.time_since_epoch()).count() % 1000;
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%d_%H-%M-%S", &tm);
    char frac[8];
    std::snprintf(frac, sizeof frac, ".%03d", static_cast<int>(ms));
    return std::string(buf) + frac;
}

}  // namespace

std::string Lab::output_path(const std::string& kind, const std::string& ext) const {
    std::string stem = doc_.path().empty() ? "untitled" : fs::path(doc_.path()).stem().string();
    fs::path dir = fs::path(opt_.output_dir) / kind;
    std::error_code ec;
    fs::create_directories(dir, ec);
    return (dir / (stem + "_" + timestamp() + ext)).string();
}

void Lab::toggle_play() {
    if (sim_playing()) {
        runner_.pause();
        video_running_ = false;
    } else {
        runner_.play();
    }
}

// ------------------------------------------------------------------ screenshots and video
void Lab::request_screenshot(const std::string& path) { screenshot_request_ = path.empty() ? output_path("screenshots", ".png") : path; }

void Lab::start_video(const std::string& path) {
    stop_video();
    video_path_ = path.empty() ? output_path("videos", ".avi") : path;
    video_last_ = ~0ull;
    video_w_ = video_h_ = 0;  // the first captured frame fixes the size
    video_open_ = true;
    log("recording video: one frame per simulation frame (stop with V or Capture > Stop video)");
}

void Lab::stop_video() {
    if (!video_open_) return;
    video_open_ = false;
    video_running_ = false;
    video_frames_left_ = 0;
    if (video_) {
        try {
            video_->close();
            log("saved video " + video_path_ + " (" + std::to_string(video_->frames()) + " frames)");
        } catch (const std::exception& e) {
            log(std::string("video: ") + e.what());
        }
        video_.reset();
    }
}

void Lab::drive_capture() {
    if (!video_open_) return;
    // While recording, the lab steps the simulation itself, one frame per captured image, so no frame is skipped
    // however slow encoding is. Play turns into "keep stepping".
    if (runner_.playing()) {
        runner_.pause();
        video_running_ = true;
    }
    auto f = runner_.latest();
    if ((video_running_ || video_frames_left_ > 0) && f && video_last_ == f->index && runner_.wait_idle(0)) {
        runner_.step(1);
        if (video_frames_left_ > 0) --video_frames_left_;
    }
}

void Lab::after_render(int fb_w, int fb_h) {
    const bool want_video = video_open_ && rendered_index_ != ~0ull && rendered_index_ != video_last_;
    if (screenshot_request_.empty() && !want_video) return;
    std::vector<std::uint8_t> px(static_cast<std::size_t>(fb_w) * fb_h * 4), img(px.size());
    glReadPixels(0, 0, fb_w, fb_h, GL_RGBA, GL_UNSIGNED_BYTE, px.data());
    const std::size_t row = static_cast<std::size_t>(fb_w) * 4;
    for (int y = 0; y < fb_h; ++y) std::memcpy(&img[y * row], &px[(fb_h - 1 - y) * row], row);  // GL rows run bottom-up
    for (std::size_t i = 3; i < img.size(); i += 4) img[i] = 255;

    if (!screenshot_request_.empty()) {
        try {
            write_png(screenshot_request_, img, fb_w, fb_h);
            log("saved screenshot " + screenshot_request_);
        } catch (const std::exception& e) {
            log(e.what());
        }
        screenshot_request_.clear();
    }
    if (want_video) {
        try {
            if (!video_) {
                const double dt = runner_.scene().frame_dt;
                const int fps = std::clamp(static_cast<int>(std::lround(dt > 0 ? 1 / dt : 30)), 1, 120);
                video_ = std::make_unique<AviWriter>(video_path_, fb_w, fb_h, fps);
                video_w_ = fb_w;
                video_h_ = fb_h;
            }
            if (fb_w != video_w_ || fb_h != video_h_) {
                log("video stopped: the window was resized");
                stop_video();
                return;
            }
            video_->add_frame(encode_jpeg(img, fb_w, fb_h, 90));
            video_last_ = rendered_index_;
        } catch (const std::exception& e) {
            log(std::string("video stopped: ") + e.what());
            stop_video();  // finishes the file with the frames written so far
        }
    }
}

// ------------------------------------------------------------------ exports
void Lab::export_frame_files(const std::vector<std::string>& formats) {
    runner_.pause();  // export the frame on screen, not one a running simulation has moved past
    video_running_ = false;
    runner_.wait_idle(5);
    auto f = runner_.latest();
    if (!f) return;
    const std::string dir = output_path("exports", "_frame" + std::to_string(f->index));
    const int frame = static_cast<int>(f->index);
    runner_.post([runner = &runner_, dir, frame, formats](Solver& s) {
        std::error_code ec;
        fs::create_directories(dir, ec);
        auto files = export_frame(s, dir, frame, formats);
        runner->log("exported " + std::to_string(files.size()) + " files to " + dir);
    });
}

void Lab::export_series() {
    const std::string dir = output_path("exports", "_series");
    std::error_code ec;
    fs::create_directories(dir, ec);
    auto write = [&](const TimeSeries& t, const std::string& name) {
        if (t.rows().empty()) return;
        std::ofstream out(fs::path(dir) / name);
        t.write_csv(out);
        if (!out) log("cannot write " + name);
    };
    write(runner_.history(), "diagnostics.csv");
    write(runner_.probe_history(), "probes.csv");
    log("exported the time series to " + dir);
}

// ------------------------------------------------------------------ replay files
void Lab::start_recording() {
    if (!has_scene_) return;
    replay_.reset();
    reset_simulation();  // a replay always starts from frame 0 of the scene as it is now
    rec_ = std::make_shared<ReplayLog>();
    rec_scene_ = with_absolute_paths(doc_.doc(), doc_.base_dir());
    auto log_ptr = rec_;
    runner_.post([log_ptr](Solver& s) {
        std::lock_guard lock(log_ptr->mu);
        log_ptr->checkpoints.emplace_back(0, checkpoint_of(s));
    });
    runner_.set_frame_hook([log_ptr](Solver& s, const Frame& f) {
        if (f.index % kHashEvery == 0) {
            const std::uint64_t h = s.state_hash();
            std::lock_guard lock(log_ptr->mu);
            log_ptr->hashes.emplace_back(f.index, h);
        }
        if (f.index % kCheckpointEvery == 0) {
            auto cp = checkpoint_of(s);
            std::lock_guard lock(log_ptr->mu);
            log_ptr->checkpoints.emplace_back(f.index, std::move(cp));
        }
    });
    log("recording a replay from frame 0; parameter changes are recorded too");
}

void Lab::stop_recording(bool save) {
    if (!rec_) return;
    runner_.pause();
    runner_.set_frame_hook(nullptr);
    runner_.wait_idle(10);
    auto f = runner_.latest();
    Recording r;
    r.scene = rec_scene_;
    r.backend = runner_.backend();
    r.frames = f ? f->index : 0;
    r.events = runner_.applied_params();
    {
        std::lock_guard lock(rec_->mu);
        r.hashes = rec_->hashes;
        r.checkpoints = rec_->checkpoints;
    }
    rec_.reset();
    if (!save) return;
    const std::string path = output_path("replays", ".fxrec");
    try {
        save_recording(path, r);
        log("saved replay " + path + " (" + std::to_string(r.frames) + " frames, " + std::to_string(r.events.size()) +
            " parameter changes)");
    } catch (const std::exception& e) {
        log(e.what());
    }
}

void Lab::open_replay(const std::string& path) {
    Recording r;
    try {
        r = load_recording(path);
        Document d(r.scene, "");
        (void)d.scene();  // validate before replacing the open document
        stop_recording(false);
        doc_ = std::move(d);
    } catch (const std::exception& e) {
        log("cannot open replay: " + std::string(e.what()));
        return;
    }
    if (r.backend != backend_) backend_ = r.backend;
    replay_ = std::move(r);
    has_scene_ = true;
    show_gallery_ = false;
    selected_ = -1;
    apply_document(false);  // also schedules the recorded parameter changes (restart_replay)
    log("replaying " + fs::path(path).filename().string() + ": " + std::to_string(replay_->frames) +
        " frames. Play to run it; the state is checked against the recording every " + std::to_string(kHashEvery) + " frames.");
}

// After every load or reset: a replay starts over. (A recording in progress was saved before the restart.)
void Lab::restart_replay() {
    if (!replay_) return;
    runner_.schedule_params(replay_->events);
    replay_started_ = false;
    check_ = std::make_shared<ReplayLog>();
    check_->expected.insert(replay_->hashes.begin(), replay_->hashes.end());
    auto check = check_;
    runner_.set_frame_hook([check](Solver& s, const Frame& f) {
        std::uint64_t want = 0;
        {
            std::lock_guard lock(check->mu);
            auto it = check->expected.find(f.index);
            if (it == check->expected.end()) return;
            want = it->second;
        }
        const std::uint64_t got = s.state_hash();
        std::lock_guard lock(check->mu);
        if (got == want) {
            ++check->matched;
        } else if (!check->diverged) {
            check->diverged = true;
            check->diverged_at = f.index;
        }
    });
}

void Lab::end_replay() {
    if (!replay_) return;
    replay_.reset();
    check_.reset();
    runner_.set_frame_hook(nullptr);
}

void Lab::replay_status() {
    if (rec_) {
        auto f = runner_.latest();
        ImGui::SameLine(0, 24);
        ImGui::AlignTextToFramePadding();
        ImGui::TextColored({1.0f, 0.35f, 0.35f, 1}, "REC replay  %llu frames", static_cast<unsigned long long>(f ? f->index : 0));
    }
    if (video_open_) {
        ImGui::SameLine(0, 24);
        ImGui::AlignTextToFramePadding();
        ImGui::TextColored({1.0f, 0.35f, 0.35f, 1}, "REC video  %d frames", video_ ? video_->frames() : 0);
    }
    if (!replay_) return;
    auto f = runner_.latest();
    int matched = 0;
    bool diverged = false;
    std::uint64_t at = 0;
    {
        std::lock_guard lock(check_->mu);
        matched = check_->matched;
        diverged = check_->diverged;
        at = check_->diverged_at;
    }
    // Until the reloaded run publishes its first frame, latest() is still the previous run's last frame.
    if (f && f->index < replay_->frames) replay_started_ = true;
    if (replay_started_ && f && f->index >= replay_->frames && runner_.playing()) {  // the end of the recording
        runner_.pause();
        video_running_ = false;
        log(diverged      ? "replay diverged from the recording at frame " + std::to_string(at)
            : matched > 0 ? "replay finished: all " + std::to_string(matched) + " state checks matched the recording"
                          : "replay finished (too short for a state check)");
    }
    ImGui::SameLine(0, 24);
    ImGui::AlignTextToFramePadding();
    if (diverged)
        ImGui::TextColored({1.0f, 0.45f, 0.35f, 1}, "Replay diverged at frame %llu", static_cast<unsigned long long>(at));
    else
        ImGui::TextColored({0.5f, 0.85f, 0.5f, 1}, "Replay: %d checks OK", matched);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(160);
    ImGui::SliderInt("##seek", &seek_frame_, 0, static_cast<int>(std::min<std::uint64_t>(replay_->frames, INT_MAX)), "frame %d");
    ImGui::SameLine();
    if (ImGui::Button("Go") && !replay_->checkpoints.empty()) {
        const auto target = static_cast<std::uint64_t>(seek_frame_);
        const auto* best = &replay_->checkpoints.front();
        for (const auto& cp : replay_->checkpoints)
            if (cp.first <= target && cp.first >= best->first) best = &cp;
        {
            std::lock_guard lock(check_->mu);
            check_->matched = 0;  // the frames from the checkpoint on are checked again
        }
        runner_.restore(best->second, best->first);
        if (target > best->first) runner_.step(static_cast<int>(target - best->first));
    }
}

// ------------------------------------------------------------------ menu
void Lab::capture_menu() {
    if (!ImGui::BeginMenu("Capture", has_scene_)) return;
    if (ImGui::MenuItem("Save screenshot", "P")) request_screenshot();
    if (ImGui::MenuItem(video_open_ ? "Stop video" : "Record video", "V")) video_open_ ? stop_video() : start_video();
    ImGui::Separator();
    if (ImGui::BeginMenu("Export frame")) {
        ImGui::Checkbox("CSV (particles)", &export_fmt_[0]);
        ImGui::Checkbox("VTK (ParaView)", &export_fmt_[1]);
        ImGui::Checkbox("JSON (diagnostics)", &export_fmt_[2]);
        if (ImGui::MenuItem("Export")) {
            std::vector<std::string> formats;
            const char* names[] = {"csv", "vtk", "json"};
            for (int i = 0; i < 3; ++i)
                if (export_fmt_[i]) formats.emplace_back(names[i]);
            if (!formats.empty()) export_frame_files(formats);
        }
        ImGui::EndMenu();
    }
    if (ImGui::MenuItem("Export time series (CSV)")) export_series();
    ImGui::Separator();
    if (ImGui::MenuItem(rec_ ? "Stop and save replay" : "Record replay", nullptr, false, !replay_))
        rec_ ? stop_recording(true) : start_recording();
    if (ImGui::MenuItem("Open replay...")) replay_popup_ = true;
    if (ImGui::MenuItem("Close replay", nullptr, false, replay_.has_value())) end_replay();
    ImGui::Separator();
    ImGui::TextDisabled("Files go to %s", opt_.output_dir.c_str());
    ImGui::EndMenu();
}

void Lab::capture_popups() {
    if (replay_popup_) {
        ImGui::OpenPopup("Open replay");
        replay_popup_ = false;
    }
    if (ImGui::BeginPopupModal("Open replay", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::TextUnformatted("Path to a replay file (.fxrec). You can also drop it on the window.");
        ImGui::SetNextItemWidth(520);
        bool enter = ImGui::InputText("##replay", path_buf_, sizeof path_buf_, ImGuiInputTextFlags_EnterReturnsTrue);
        if (ImGui::Button("Open") || enter) {
            std::string p = path_buf_;
            guard_unsaved([this, p] { open_replay(p); });
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel")) ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
    }
}

}  // namespace fx::app
