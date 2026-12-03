// The desktop laboratory: experiment gallery, viewport, inspector, charts and log around one SimRunner.
#pragma once

#include <deque>
#include <functional>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "app/core/document.hpp"
#include "app/core/image_io.hpp"
#include "app/core/recording.hpp"
#include "app/core/sim_runner.hpp"
#include "app/ui/renderer.hpp"

struct GLFWwindow;

namespace fx::app {

struct LabOptions {
    std::string scene;  // open at start (otherwise the gallery is shown)
    std::string backend = "cpu";
    std::string scenes_dir;  // default: found next to the executable or in the source tree
    std::string exe_dir;     // directory of the executable (resources are looked up relative to it)
    std::string output_dir;  // screenshots, videos, exports and replays (default: ~/FluidX)
    bool play = false;
};

struct GalleryEntry {
    std::string path, name, category, complexity, hardware, description, solver;
    int dim = 2;
};

struct ReplayLog;

class Lab {
public:
    explicit Lab(LabOptions options);
    ~Lab();
    Lab(const Lab&) = delete;
    Lab& operator=(const Lab&) = delete;
    void init(GLFWwindow* window);  // GL context current
    void frame();                   // one UI frame: input, panels, viewport render
    bool quit_requested() const { return quit_; }
    void drop_files(const std::vector<std::string>& paths);
    // True while the simulation runs: the main loop then redraws continuously instead of waiting for events.
    bool animating() const { return runner_.playing() || video_running_ || video_frames_left_ > 0; }
    // Scripted runs (--frames): queue frames and poll until they are done.
    void step_frames(int n) { video_open_ ? (void)(video_frames_left_ += n) : runner_.step(n); }
    bool idle() { return video_frames_left_ == 0 && runner_.wait_idle(0); }
    // Capture (output.cpp). The main loop calls after_render once the window has been drawn.
    void request_screenshot(const std::string& path = "");
    void start_video(const std::string& path = "");
    void stop_video();
    void after_render(int fb_w, int fb_h);

private:
    // lab.cpp
    void open_scene(const std::string& path);
    void apply_document(bool keep_camera);  // (re)load the runner from the document
    void reset_simulation();                // Reset: picks up scene edits made since the last load
    void new_scene();
    void scan_gallery();
    void menu_bar();
    void gallery_window();
    void toolbar();
    void viewport();
    void viewport_input(const Vec2& origin, int w, int h, bool hovered);
    void status_bar();
    void shortcuts();
    void log(const std::string& msg);
    void apply_display_defaults();
    void update_ranges(const Frame& f);
    // editor.cpp
    const Scene* edit_scene();  // parsed document, cached per revision
    void report(const std::string& err);
    void objects_panel();
    void object_properties(std::size_t i, int dim);
    void scene_settings();
    void materials_panel();
    bool editor_input(const Vec2& mouse_px, int pw, int ph, bool hovered);  // true: the mouse event was an edit
    void draw_selection(const Vec2& origin, int pw, int ph, float scale);
    void save_scene(bool as);
    std::vector<std::string> prefab_dirs() const;
    void insert_prefab_file(const std::string& path);
    void editor_popups();
    void guard_unsaved(std::function<void()> action);
    void edit_menu();
    void edit_shortcuts();
    // measure.cpp
    void probes_panel();
    bool measure_input(const Vec2& mouse_px, int pw, int ph, bool hovered);  // true: a probe or seed was placed
    void draw_measure(const Vec2& origin, int pw, int ph, float scale);
    void set_probes(std::vector<Probe> probes);
    void set_seeds(std::vector<Vec3> seeds);
    void apply_measure_defaults();  // probes and streamline seeds suggested by the scene
    // output.cpp
    std::string output_path(const std::string& kind, const std::string& ext) const;
    bool sim_playing() const { return runner_.playing() || video_running_; }
    void toggle_play();
    void drive_capture();
    void export_frame_files(const std::vector<std::string>& formats);
    void export_series();
    void start_recording();
    void stop_recording(bool save);
    void open_replay(const std::string& path);
    void restart_replay();
    void end_replay();
    void replay_status();
    void capture_menu();
    void capture_popups();
    // panels.cpp
    void scene_panel();
    void simulation_panel();
    void display_panel();
    void diagnostics_panel();
    void charts_panel();
    void log_panel();

    LabOptions opt_;
    GLFWwindow* window_ = nullptr;
    SimRunner runner_;
    Document doc_;
    bool has_scene_ = false;
    std::string backend_ = "cpu";
    Renderer renderer_;
    Camera cam_;
    ViewSettings view_;
    bool auto_range_ = true, auto_particle_range_ = true;
    std::uint64_t ranged_frame_ = ~0ull;
    bool fit_pending_ = true;

    std::vector<GalleryEntry> gallery_;
    std::string scenes_dir_;
    bool show_gallery_ = false;
    char gallery_filter_[128] = {};
    char open_path_[1024] = {};
    bool open_popup_ = false;

    // Editing state.
    Scene cached_scene_;
    bool cached_scene_ok_ = false;
    std::uint64_t cached_revision_ = ~0ull, applied_revision_ = 0, gesture_ = 0;
    int selected_ = -1, tool_ = 0;  // tool: 0 select, 1 box, 2 sphere
    std::string new_role_ = "obstacle", new_material_ = "concrete", edit_error_;
    bool drag_object_ = false;
    Vec2 drag_from_{};
    bool save_as_popup_ = false, prefab_popup_ = false, confirm_discard_ = false;
    char path_buf_[1024] = {};
    std::function<void()> pending_action_;

    // Measurement tools.
    std::vector<Probe> probes_;
    std::vector<Vec3> seeds_;
    int measure_tool_ = 0, next_probe_ = 1;  // tool: 0 off, 1 place probes, 2 seed streamlines
    std::string probe_quantity_ = "|u| [m/s]";

    // Capture state.
    std::string screenshot_request_, video_path_;
    std::unique_ptr<AviWriter> video_;
    bool video_open_ = false, video_running_ = false;
    int video_w_ = 0, video_h_ = 0, video_frames_left_ = 0;
    std::uint64_t video_last_ = ~0ull, rendered_index_ = ~0ull;
    bool export_fmt_[3] = {true, true, true}, replay_popup_ = false;
    std::shared_ptr<ReplayLog> rec_, check_;
    json rec_scene_;
    std::optional<Recording> replay_;
    int seek_frame_ = 0;
    bool replay_started_ = false;

    std::deque<std::string> log_;
    std::set<std::string> chart_columns_;
    bool quit_ = false;
    double fps_ = 0;
};

}  // namespace fx::app
