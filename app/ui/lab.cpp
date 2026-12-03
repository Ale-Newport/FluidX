#include "app/ui/lab.hpp"

#include <GLFW/glfw3.h>
#include <imgui.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <tuple>

namespace fx::app {

namespace fs = std::filesystem;

namespace {

constexpr float kLeftWidth = 300, kRightWidth = 340, kBottomHeight = 230, kToolbarHeight = 36, kStatusHeight = 24;

std::string find_scenes_dir(const LabOptions& o) {
    if (!o.scenes_dir.empty()) return o.scenes_dir;
    std::vector<fs::path> candidates;
    if (const char* env = std::getenv("FLUIDX_SCENES")) candidates.emplace_back(env);
    if (!o.exe_dir.empty()) {
        fs::path e(o.exe_dir);
        candidates.push_back(e / ".." / "Resources" / "scenes");  // macOS .app bundle
        candidates.push_back(e / ".." / "share" / "fluidx" / "scenes");
        candidates.push_back(e / "scenes");
    }
#ifdef FLUIDX_SOURCE_DIR
    candidates.push_back(fs::path(FLUIDX_SOURCE_DIR) / "scenes");
#endif
    candidates.push_back(fs::current_path() / "scenes");
    for (const fs::path& c : candidates) {
        std::error_code ec;
        if (fs::is_directory(c, ec)) return fs::weakly_canonical(c, ec).string();
    }
    return "scenes";
}

// Robust range: 2nd-98th percentile of a sample of the finite values.
std::pair<float, float> percentile_range(const std::vector<Real>& v, bool symmetric) {
    std::vector<float> s;
    std::size_t stride = std::max<std::size_t>(1, v.size() / 20000);
    for (std::size_t i = 0; i < v.size(); i += stride)
        if (std::isfinite(v[i])) s.push_back(static_cast<float>(v[i]));
    if (s.empty()) return {0, 1};
    auto at = [&](double q) {
        auto k = static_cast<std::size_t>(q * static_cast<double>(s.size() - 1));
        std::nth_element(s.begin(), s.begin() + static_cast<std::ptrdiff_t>(k), s.end());
        return s[k];
    };
    float lo = at(0.02), hi = at(0.98);
    if (symmetric) {
        float m = std::max(std::abs(lo), std::abs(hi));
        lo = -m;
        hi = m;
    }
    if (!(hi > lo)) hi = lo + std::max(std::abs(lo) * 1e-3f, 1e-6f);
    return {lo, hi};
}

void blend_range(float& lo, float& hi, std::pair<float, float> target, bool first) {
    const float a = first ? 1.0f : 0.15f;  // smooth over frames so the colours do not flicker
    lo += a * (target.first - lo);
    hi += a * (target.second - hi);
}

}  // namespace

Lab::Lab(LabOptions options) : opt_(std::move(options)), backend_(opt_.backend) {
    if (opt_.output_dir.empty()) {
#ifdef _WIN32
        const char* home = std::getenv("USERPROFILE");
#else
        const char* home = std::getenv("HOME");
#endif
        opt_.output_dir = (fs::path(home ? home : ".") / "FluidX").string();
    }
}

Lab::~Lab() {  // finish files in progress rather than lose them on quit
    stop_video();
    if (rec_) stop_recording(true);
}

void Lab::init(GLFWwindow* window) {
    window_ = window;
    renderer_.init();
    scenes_dir_ = find_scenes_dir(opt_);
    scan_gallery();
    if (!opt_.scene.empty())
        open_scene(opt_.scene);
    else
        show_gallery_ = true;
    if (opt_.play && has_scene_) runner_.play();
}

void Lab::log(const std::string& msg) {
    log_.push_back(msg);
    if (log_.size() > 500) log_.pop_front();
}

void Lab::scan_gallery() {
    gallery_.clear();
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(scenes_dir_, ec)) {
        if (e.path().extension() != ".json") continue;
        try {
            json j = read_scene_json(e.path().string());
            if (j.value("format", std::string()) != "fluidx-scene") continue;
            GalleryEntry g;
            g.path = e.path().string();
            g.name = j.value("name", e.path().stem().string());
            g.category = j.value("category", std::string("Other"));
            g.complexity = j.value("complexity", std::string("basic"));
            g.hardware = j.value("hardware", std::string("laptop"));
            g.description = j.value("description", std::string());
            if (j.contains("solver")) {
                g.solver = j["solver"].value("type", std::string("?"));
                g.dim = j["solver"].value("dim", 2);
            }
            gallery_.push_back(std::move(g));
        } catch (const std::exception& ex) {
            log("gallery: " + e.path().filename().string() + ": " + ex.what());
        }
    }
    std::sort(gallery_.begin(), gallery_.end(), [](const GalleryEntry& a, const GalleryEntry& b) {
        static const std::vector<std::string> order = {"basic", "intermediate", "advanced"};
        auto rank = [](const std::string& c) { return std::find(order.begin(), order.end(), c) - order.begin(); };
        return std::make_tuple(a.category, rank(a.complexity), a.name) < std::make_tuple(b.category, rank(b.complexity), b.name);
    });
}

void Lab::open_scene(const std::string& path) {
    try {
        doc_ = Document::open(path);
    } catch (const std::exception& e) {
        log(std::string("cannot open scene: ") + e.what());
        return;
    }
    end_replay();
    has_scene_ = true;
    show_gallery_ = false;
    selected_ = -1;
    tool_ = 0;
    edit_error_.clear();
    std::string method = doc_.doc()["solver"].value("type", std::string());
    if (backend_ != "cpu" && method != "lbm") backend_ = "cpu";  // only the wind tunnel has a GPU backend
    apply_document(false);
    log("opened " + fs::path(path).filename().string());
}

void Lab::apply_document(bool keep_camera) {
    Scene s;
    try {
        s = doc_.scene();
    } catch (const std::exception& e) {
        log(e.what());
        return;
    }
    stop_recording(true);  // keep what was recorded so far; a replay always covers one run from frame 0
    runner_.load(s, backend_);
    applied_revision_ = doc_.revision();
    restart_replay();
    if (!keep_camera) {
        fit_pending_ = true;
        apply_display_defaults();
        apply_measure_defaults();
    }
    ranged_frame_ = ~0ull;
    glfwSetWindowTitle(window_, ("FluidX - " + s.info.name).c_str());
}

void Lab::reset_simulation() {
    // A replay restarts from the recorded scene: the runner's copy carries the parameter changes it replayed.
    if (doc_.revision() != applied_revision_ || replay_) {
        apply_document(true);
    } else {
        stop_recording(true);
        runner_.reset();
        restart_replay();
    }
}

void Lab::new_scene() {
    end_replay();
    doc_ = Document();
    has_scene_ = true;
    show_gallery_ = false;
    selected_ = -1;
    apply_document(false);
    log("new scene: add objects in the Objects tab, then Save as");
}

void Lab::apply_display_defaults() {
    // Scenes may suggest how to look at them: "display": {"field", "colormap", "range", "particles", "mask", "charts"}.
    view_ = ViewSettings{};
    auto_range_ = auto_particle_range_ = true;
    const json& d = doc_.doc().contains("display") ? doc_.doc()["display"] : json::object();
    std::string method = doc_.doc()["solver"].value("type", std::string());
    view_.field = d.value("field", std::string(method == "lbm"        ? "vorticity"
                                               : method == "smoke"    ? "smoke"
                                               : method == "euler"    ? "density"
                                               : method == "eulerian" ? "speed"
                                                                      : ""));
    view_.colormap = d.value("colormap", std::string(method == "lbm"        ? "coolwarm"
                                                     : method == "eulerian" ? "ocean"
                                                     : method == "smoke"    ? "inferno"
                                                                            : "viridis"));
    if (method == "eulerian") view_.mask_field = "level set";
    if (method == "lbm" && doc_.doc()["solver"].value("dim", 2) == 3 && !d.contains("colormap")) view_.colormap = "inferno";  // |vorticity|
    view_.mask_field = d.value("mask", view_.mask_field);
    if (d.contains("range") && d["range"].is_array() && d["range"].size() == 2) {
        view_.lo = d["range"][0].get<float>();
        view_.hi = d["range"][1].get<float>();
        auto_range_ = false;
    }
    // Mixed materials (MPM, PBF) read best in their own colours; single liquids by speed.
    view_.particle_channel = d.value("particles", std::string(method == "mpm" || method == "pbf" ? "" : "speed"));
    view_.particle_colormap = d.value("particle_colormap", view_.particle_colormap);
    if (d.contains("particle_range") && d["particle_range"].is_array() && d["particle_range"].size() == 2) {
        view_.particle_lo = d["particle_range"][0].get<float>();
        view_.particle_hi = d["particle_range"][1].get<float>();
        auto_particle_range_ = false;
    }
    chart_columns_.clear();
    if (d.contains("charts") && d["charts"].is_array())
        for (const auto& c : d["charts"])
            if (c.is_string()) chart_columns_.insert(c.get<std::string>());
}

void Lab::update_ranges(const Frame& f) {
    if (f.index == ranged_frame_) return;
    bool first = ranged_frame_ == ~0ull;
    ranged_frame_ = f.index;
    if (auto_range_)
        for (const FieldGrid& g : f.fields)
            if (g.name == view_.field)
                blend_range(view_.lo, view_.hi, percentile_range(g.data, colormap_is_diverging(view_.colormap)), first);
    if (auto_particle_range_)
        for (const ParticleSet& p : f.particles)
            for (std::size_t k = 0; k < p.scalar_names.size(); ++k)
                if (p.scalar_names[k] == view_.particle_channel) {
                    auto r = percentile_range(p.scalars[k], colormap_is_diverging(view_.particle_colormap));
                    if (view_.particle_channel == "speed") r.first = 0;
                    blend_range(view_.particle_lo, view_.particle_hi, r, first);
                }
}

void Lab::drop_files(const std::vector<std::string>& paths) {
    for (const std::string& p : paths) {
        std::string ext = fs::path(p).extension().string();
        std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (ext == ".obj" || ext == ".stl" || ext == ".gltf" || ext == ".glb") {
            if (!has_scene_) new_scene();
            const Scene* sc = edit_scene();
            Real size = sc ? (sc->setup.domain_max[1] - sc->setup.domain_min[1]) * Real(0.25) : Real(0.25);
            report(doc_.import_mesh(p, "obstacle", size));
            if (edit_error_.empty()) {
                selected_ = static_cast<int>(doc_.doc()["objects"].size()) - 1;
                log("imported mesh " + fs::path(p).filename().string() + " as an obstacle");
            }
        } else if (ext == ".fxrec") {
            guard_unsaved([this, p] { open_replay(p); });
        } else if (ext == ".json") {
            bool prefab = false;
            try {
                prefab = read_scene_json(p).value("format", std::string()) == "fluidx-prefab";
            } catch (const std::exception&) {
            }
            if (prefab && has_scene_)
                insert_prefab_file(p);
            else
                guard_unsaved([this, p] { open_scene(p); });
        } else {
            log("cannot open " + fs::path(p).filename().string() +
                " (drop a scene or prefab .json, a .fxrec replay, or an OBJ/STL/glTF mesh)");
        }
    }
}

// ------------------------------------------------------------------ frame
void Lab::frame() {
    for (const std::string& m : runner_.take_messages()) log(m);
    ImGuiIO& io = ImGui::GetIO();
    fps_ = io.Framerate;
    shortcuts();
    edit_shortcuts();
    menu_bar();
    editor_popups();
    capture_popups();
    drive_capture();
    // Scene edits show up immediately while the simulation has not started; otherwise on Reset.
    if (has_scene_ && doc_.revision() != applied_revision_ && !runner_.playing()) {
        auto f = runner_.latest();
        if (!f || f->index == 0) apply_document(true);
    }

    const float top = ImGui::GetFrameHeight();
    const ImVec2 ds = io.DisplaySize;
    const ImGuiWindowFlags fixed = ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse;

    if (show_gallery_ || !has_scene_) {
        gallery_window();
        return;
    }

    ImGui::SetNextWindowPos({0, top});
    ImGui::SetNextWindowSize({kLeftWidth, ds.y - top - kStatusHeight});
    if (ImGui::Begin("Experiment", nullptr, fixed)) {
        if (ImGui::BeginTabBar("left")) {
            if (ImGui::BeginTabItem("About")) {
                scene_panel();
                ImGui::EndTabItem();
            }
            if (ImGui::BeginTabItem("Objects")) {
                objects_panel();
                ImGui::EndTabItem();
            }
            if (ImGui::BeginTabItem("Materials")) {
                materials_panel();
                ImGui::EndTabItem();
            }
            ImGui::EndTabBar();
        }
    }
    ImGui::End();

    ImGui::SetNextWindowPos({ds.x - kRightWidth, top});
    ImGui::SetNextWindowSize({kRightWidth, ds.y - top - kStatusHeight});
    if (ImGui::Begin("Inspector", nullptr, fixed)) {
        if (ImGui::BeginTabBar("inspector")) {
            if (ImGui::BeginTabItem("Simulation")) {
                simulation_panel();
                ImGui::EndTabItem();
            }
            if (ImGui::BeginTabItem("Display")) {
                display_panel();
                ImGui::EndTabItem();
            }
            if (ImGui::BeginTabItem("Diagnostics")) {
                diagnostics_panel();
                ImGui::EndTabItem();
            }
            ImGui::EndTabBar();
        }
    }
    ImGui::End();

    const float cw = ds.x - kLeftWidth - kRightWidth;
    ImGui::SetNextWindowPos({kLeftWidth, ds.y - kStatusHeight - kBottomHeight});
    ImGui::SetNextWindowSize({cw, kBottomHeight});
    if (ImGui::Begin("Analysis", nullptr, fixed | ImGuiWindowFlags_NoTitleBar)) {
        if (ImGui::BeginTabBar("analysis")) {
            if (ImGui::BeginTabItem("Charts")) {
                charts_panel();
                ImGui::EndTabItem();
            }
            if (ImGui::BeginTabItem("Probes")) {
                probes_panel();
                ImGui::EndTabItem();
            }
            if (ImGui::BeginTabItem("Log")) {
                log_panel();
                ImGui::EndTabItem();
            }
            ImGui::EndTabBar();
        }
    }
    ImGui::End();

    ImGui::SetNextWindowPos({kLeftWidth, top});
    ImGui::SetNextWindowSize({cw, ds.y - top - kStatusHeight - kBottomHeight});
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    if (ImGui::Begin("Viewport", nullptr,
                     fixed | ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse)) {
        toolbar();
        viewport();
    }
    ImGui::End();
    ImGui::PopStyleVar();

    status_bar();
}

void Lab::shortcuts() {
    ImGuiIO& io = ImGui::GetIO();
    if (io.WantTextInput || !has_scene_) return;
    if (ImGui::IsKeyPressed(ImGuiKey_Space, false)) toggle_play();
    if (ImGui::IsKeyPressed(ImGuiKey_Period) || ImGui::IsKeyPressed(ImGuiKey_RightArrow)) runner_.step();
    if (ImGui::IsKeyPressed(ImGuiKey_R, false) && !io.KeyCtrl && !io.KeySuper) reset_simulation();
    if (ImGui::IsKeyPressed(ImGuiKey_F, false) && !io.KeyCtrl && !io.KeySuper) fit_pending_ = true;
    if (ImGui::IsKeyPressed(ImGuiKey_P, false) && !io.KeyCtrl && !io.KeySuper) request_screenshot();
    if (ImGui::IsKeyPressed(ImGuiKey_V, false) && !io.KeyCtrl && !io.KeySuper) video_open_ ? stop_video() : start_video();
    if (ImGui::IsKeyPressed(ImGuiKey_G, false) && !io.KeyCtrl && !io.KeySuper) show_gallery_ = true;
    if (ImGui::IsKeyPressed(ImGuiKey_Q, false) && (io.KeyCtrl || io.KeySuper)) quit_ = true;
}

void Lab::menu_bar() {
    if (!ImGui::BeginMainMenuBar()) return;
    if (ImGui::BeginMenu("File")) {
        if (ImGui::MenuItem("Experiment gallery", "G")) show_gallery_ = true;
        if (ImGui::MenuItem("New scene")) guard_unsaved([this] { new_scene(); });
        if (ImGui::MenuItem("Open scene...")) open_popup_ = true;
        ImGui::Separator();
        if (ImGui::MenuItem("Save", "Ctrl+S", false, has_scene_)) save_scene(false);
        if (ImGui::MenuItem("Save as...", nullptr, false, has_scene_)) save_scene(true);
        if (ImGui::MenuItem("Revert to saved", nullptr, false, has_scene_ && !doc_.path().empty())) open_scene(doc_.path());
        ImGui::Separator();
        if (ImGui::MenuItem("Quit", "Ctrl+Q")) quit_ = true;
        ImGui::EndMenu();
    }
    edit_menu();
    if (ImGui::BeginMenu("Simulation", has_scene_)) {
        if (ImGui::MenuItem(sim_playing() ? "Pause" : "Play", "Space")) toggle_play();
        if (ImGui::MenuItem("Step one frame", ".")) runner_.step();
        if (ImGui::MenuItem("Reset", "R")) reset_simulation();
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("View", has_scene_)) {
        ImGui::MenuItem("Particles", nullptr, &view_.show_particles);
        ImGui::MenuItem("Field", nullptr, &view_.show_field);
        ImGui::MenuItem("Solids", nullptr, &view_.show_solids);
        ImGui::MenuItem("Streamlines", nullptr, &view_.show_streamlines);
        ImGui::MenuItem("Domain outline", nullptr, &view_.show_domain);
        ImGui::Separator();
        if (ImGui::MenuItem("Fit to domain", "F")) fit_pending_ = true;
        ImGui::EndMenu();
    }
    capture_menu();
    if (ImGui::BeginMenu("Help")) {
        ImGui::MenuItem("FluidX " FLUIDX_VERSION, nullptr, false, false);
        ImGui::TextDisabled("Space play/pause  .  step  R reset  F fit  G gallery  P screenshot  V video");
        ImGui::TextDisabled("2D: scroll zoom, drag pan.  3D: drag orbit, right-drag pan, scroll zoom.");
        ImGui::EndMenu();
    }
    ImGui::EndMainMenuBar();

    if (open_popup_) {
        ImGui::OpenPopup("Open scene");
        open_popup_ = false;
    }
    if (ImGui::BeginPopupModal("Open scene", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::TextUnformatted("Path to a scene file (.json). You can also drop files on the window.");
        ImGui::SetNextItemWidth(520);
        bool enter = ImGui::InputText("##path", open_path_, sizeof open_path_, ImGuiInputTextFlags_EnterReturnsTrue);
        if (ImGui::Button("Open") || enter) {
            std::string p = open_path_;
            guard_unsaved([this, p] { open_scene(p); });
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel")) ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
    }
}

void Lab::gallery_window() {
    const ImVec2 ds = ImGui::GetIO().DisplaySize;
    const float top = ImGui::GetFrameHeight();
    ImGui::SetNextWindowPos({0, top});
    ImGui::SetNextWindowSize({ds.x, ds.y - top});
    ImGui::Begin("Experiment gallery", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse);
    ImGui::TextWrapped("%zu experiments in %s. Pick one to open it; everything can be edited and saved as a new scene.", gallery_.size(),
                       scenes_dir_.c_str());
    ImGui::SetNextItemWidth(320);
    ImGui::InputTextWithHint("##filter", "Filter by name, method or description", gallery_filter_, sizeof gallery_filter_);
    if (has_scene_) {
        ImGui::SameLine();
        if (ImGui::Button("Back to the experiment")) show_gallery_ = false;
    }
    ImGui::Separator();
    std::string filter = gallery_filter_;
    std::transform(filter.begin(), filter.end(), filter.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    auto matches = [&](const GalleryEntry& g) {
        if (filter.empty()) return true;
        std::string hay = g.name + " " + g.category + " " + g.solver + " " + g.description;
        std::transform(hay.begin(), hay.end(), hay.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        return hay.find(filter) != std::string::npos;
    };

    const float card_w = 340, card_h = 150;
    int columns = std::max(1, static_cast<int>((ImGui::GetContentRegionAvail().x + 8) / (card_w + 8)));
    std::string category;
    int col = 0;
    for (std::size_t i = 0; i < gallery_.size(); ++i) {
        const GalleryEntry& g = gallery_[i];
        if (!matches(g)) continue;
        if (g.category != category) {
            category = g.category;
            col = 0;
            ImGui::Spacing();
            ImGui::SeparatorText(category.c_str());
        }
        if (col > 0) ImGui::SameLine();
        ImGui::PushID(static_cast<int>(i));
        ImGui::BeginChild("card", {card_w, card_h}, ImGuiChildFlags_Borders);
        ImGui::TextUnformatted(g.name.c_str());
        ImGui::TextDisabled("%s  |  %dD  |  %s  |  %s", g.solver.c_str(), g.dim, g.complexity.c_str(), g.hardware.c_str());
        // The description gets the space above the button and is clipped there; the full text is in About.
        const float desc_h = card_h - ImGui::GetCursorPosY() - ImGui::GetFrameHeightWithSpacing() - 10;
        ImGui::BeginChild("desc", {card_w - 16, desc_h}, ImGuiChildFlags_None, ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoInputs);
        ImGui::TextWrapped("%s", g.description.c_str());
        ImGui::EndChild();
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", g.description.c_str());
        ImGui::SetCursorPosY(card_h - ImGui::GetFrameHeightWithSpacing() - 4);
        if (ImGui::Button("Open")) {
            std::string p = g.path;
            guard_unsaved([this, p] { open_scene(p); });
        }
        ImGui::EndChild();
        ImGui::PopID();
        col = (col + 1) % columns;
    }
    ImGui::End();
}

void Lab::toolbar() {
    ImGui::SetCursorPos({8, 6});
    if (ImGui::Button(sim_playing() ? "Pause" : " Play ")) toggle_play();
    ImGui::SameLine();
    if (ImGui::Button("Step")) runner_.step();
    ImGui::SameLine();
    if (ImGui::Button("Reset")) reset_simulation();
    ImGui::SameLine();
    if (ImGui::Button("Fit")) fit_pending_ = true;
    ImGui::SameLine();
    if (ImGui::Button("Gallery")) show_gallery_ = true;
    auto f = runner_.latest();
    if (f) {
        ImGui::SameLine(0, 24);
        ImGui::AlignTextToFramePadding();
        ImGui::Text("t = %.3f s   frame %llu", f->diagnostics.time, static_cast<unsigned long long>(f->index));
    }
    if (has_scene_ && doc_.revision() != applied_revision_) {
        ImGui::SameLine(0, 24);
        ImGui::AlignTextToFramePadding();
        ImGui::TextColored({1.0f, 0.78f, 0.35f, 1}, "Scene edited: Reset to apply");
    }
    replay_status();
}

void Lab::viewport() {
    ImVec2 pos = ImGui::GetCursorScreenPos();
    pos.y = ImGui::GetWindowPos().y + kToolbarHeight;
    ImGui::SetCursorScreenPos(pos);
    ImVec2 avail = ImGui::GetContentRegionAvail();
    int w = std::max(16, static_cast<int>(avail.x)), h = std::max(16, static_cast<int>(avail.y));
    float scale = ImGui::GetIO().DisplayFramebufferScale.x;  // render at native pixels on HiDPI screens
    int pw = static_cast<int>(w * scale), ph = static_cast<int>(h * scale);

    auto f = runner_.latest();
    std::string err = runner_.error();
    if (!f) {
        ImGui::Dummy({static_cast<float>(w), static_cast<float>(h)});
        ImGui::SetCursorScreenPos({pos.x + 16, pos.y + 16});
        if (!err.empty())
            ImGui::TextColored({1, 0.45f, 0.4f, 1}, "%s", err.c_str());
        else
            ImGui::TextDisabled("Building the simulation...");
        return;
    }
    const SceneSetup& st = runner_.scene().setup;
    if (fit_pending_) {
        cam_.fit(st.domain_min, st.domain_max, pw, ph, f->dim);
        fit_pending_ = false;
    }
    cam_.dim = f->dim;
    update_ranges(*f);
    renderer_.render(*f, st, view_, cam_, pw, ph);
    rendered_index_ = f->index;
    ImGui::Image((ImTextureID)(std::intptr_t)renderer_.texture(), {static_cast<float>(w), static_cast<float>(h)}, {0, 1}, {1, 0});
    bool hovered = ImGui::IsItemHovered();
    viewport_input({pos.x, pos.y}, w, h, hovered);
    draw_selection({pos.x, pos.y}, pw, ph, scale);
    draw_measure({pos.x, pos.y}, pw, ph, scale);

    ImDrawList* dl = ImGui::GetWindowDrawList();
    if (f->dim == 2) {  // scale bar
        float ppm = cam_.zoom / scale;
        double target = 120 / ppm, mag = std::pow(10.0, std::floor(std::log10(target)));
        double len = target / mag >= 5 ? 5 * mag : target / mag >= 2 ? 2 * mag : mag;
        float px = static_cast<float>(len * ppm);
        ImVec2 a{pos.x + 16, pos.y + h - 20};
        dl->AddLine(a, {a.x + px, a.y}, IM_COL32(230, 230, 230, 220), 2);
        char buf[32];
        std::snprintf(buf, sizeof buf,
                      len >= 1      ? "%.0f m"
                      : len >= 0.01 ? "%.0f cm"
                                    : "%.1f mm",
                      len >= 1      ? len
                      : len >= 0.01 ? len * 100
                                    : len * 1000);
        dl->AddText({a.x, a.y - 18}, IM_COL32(230, 230, 230, 220), buf);
    }
    if (!err.empty()) dl->AddText({pos.x + 16, pos.y + 12}, IM_COL32(255, 120, 100, 255), err.c_str());
    if (!f->diagnostics.warnings.empty())
        dl->AddText({pos.x + 16, pos.y + 30}, IM_COL32(255, 200, 90, 255), f->diagnostics.warnings.front().c_str());
}

void Lab::viewport_input(const Vec2& origin, int w, int h, bool hovered) {
    ImGuiIO& io = ImGui::GetIO();
    float scale = io.DisplayFramebufferScale.x;
    int pw = static_cast<int>(w * scale), ph = static_cast<int>(h * scale);
    Vec2 mouse{(io.MousePos.x - origin[0]) * scale, (io.MousePos.y - origin[1]) * scale};
    static bool dragging = false;  // a drag that started inside the viewport keeps going outside it
    if (hovered && (ImGui::IsMouseClicked(ImGuiMouseButton_Left) || ImGui::IsMouseClicked(ImGuiMouseButton_Right) ||
                    ImGui::IsMouseClicked(ImGuiMouseButton_Middle)))
        dragging = true;
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left) && !ImGui::IsMouseDown(ImGuiMouseButton_Right) &&
        !ImGui::IsMouseDown(ImGuiMouseButton_Middle))
        dragging = false;
    Vec2 d{io.MouseDelta.x * scale, io.MouseDelta.y * scale};
    if (measure_input(mouse, pw, ph, hovered) || editor_input(mouse, pw, ph, hovered)) {
        dragging = false;
        return;
    }

    if (cam_.dim == 2) {
        if (hovered && io.MouseWheel != 0) {  // zoom about the cursor
            Vec3 before = cam_.to_world(mouse, pw, ph);
            cam_.zoom *= std::pow(1.15f, io.MouseWheel);
            Vec3 after = cam_.to_world(mouse, pw, ph);
            cam_.center = cam_.center + (before - after);
        }
        if (dragging && (ImGui::IsMouseDown(ImGuiMouseButton_Left) || ImGui::IsMouseDown(ImGuiMouseButton_Right) ||
                         ImGui::IsMouseDown(ImGuiMouseButton_Middle))) {
            cam_.center[0] -= d[0] / cam_.zoom;
            cam_.center[1] += d[1] / cam_.zoom;
        }
    } else {
        if (hovered && io.MouseWheel != 0) cam_.distance *= std::pow(0.87f, io.MouseWheel);
        if (dragging && ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
            cam_.yaw -= d[0] * 0.006f;
            cam_.pitch = std::clamp(cam_.pitch + d[1] * 0.006f, -1.5f, 1.5f);
        }
        if (dragging && (ImGui::IsMouseDown(ImGuiMouseButton_Right) || ImGui::IsMouseDown(ImGuiMouseButton_Middle))) {
            Vec3 fwd = cam_.target - cam_.eye();
            Vec3 right = cross(fwd, Vec3{0, 1, 0});
            right = right / std::max(length(right), Real(1e-9));
            Vec3 up = cross(right, fwd / std::max(length(fwd), Real(1e-9)));
            Real k = cam_.distance * 0.0015f;
            cam_.target = cam_.target - right * (d[0] * k) + up * (d[1] * k);
        }
    }
}

void Lab::status_bar() {
    const ImVec2 ds = ImGui::GetIO().DisplaySize;
    ImGui::SetNextWindowPos({0, ds.y - kStatusHeight});
    ImGui::SetNextWindowSize({ds.x, kStatusHeight});
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {8, 4});
    ImGui::Begin(
        "status", nullptr,
        ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoFocusOnAppearing);
    auto f = runner_.latest();
    if (f) {
        std::size_t particles = 0;
        for (const auto& p : f->particles) particles += p.count();
        ImGui::Text("%s  |  %s  |  %s  |  %zu particles  |  %.1f ms/frame  |  %d substeps  |  UI %.0f fps", f->method.c_str(),
                    runner_.backend().c_str(), runner_.playing() ? "running" : "paused", particles, runner_.last_frame_ms(),
                    f->diagnostics.substeps, fps_);
    } else {
        ImGui::TextUnformatted("No simulation");
    }
    ImGui::End();
    ImGui::PopStyleVar();
}

}  // namespace fx::app
