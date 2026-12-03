// Measurement tools: point probes (time series of speed and every field at a point) and streamline seeds.
// Placed by clicking in a 2D view or by editing positions; scenes may suggest some under "display".
#include <imgui.h>
#include <implot.h>

#include <algorithm>
#include <cmath>
#include <string>

#include "app/ui/lab.hpp"

namespace fx::app {

namespace {

Vec3 read_point(const json& p) {
    Vec3 v{};
    for (std::size_t d = 0; d < std::min<std::size_t>(3, p.size()); ++d) v[d] = p[d].get<float>();
    return v;
}

}  // namespace

void Lab::set_probes(std::vector<Probe> probes) {
    probes_ = std::move(probes);
    runner_.set_probes(probes_);
}

void Lab::set_seeds(std::vector<Vec3> seeds) {
    seeds_ = std::move(seeds);
    runner_.set_streamline_seeds(seeds_);
}

void Lab::apply_measure_defaults() {
    // "display": {"probes": [[x, y], ...], "streamlines": [[x, y], ...]}; malformed entries are ignored.
    std::vector<Probe> probes;
    std::vector<Vec3> seeds;
    const json& doc = doc_.doc();
    if (doc.contains("display") && doc["display"].is_object()) {
        const json& d = doc["display"];
        auto points = [&](const char* key, auto&& add) {
            if (!d.contains(key) || !d[key].is_array()) return;
            for (const json& p : d[key])
                if (p.is_array() && p.size() >= 2 && std::all_of(p.begin(), p.end(), [](const json& c) { return c.is_number(); }))
                    add(read_point(p));
        };
        points("probes", [&](const Vec3& p) { probes.push_back({"P" + std::to_string(probes.size() + 1), p}); });
        points("streamlines", [&](const Vec3& p) { seeds.push_back(p); });
    }
    next_probe_ = static_cast<int>(probes.size()) + 1;
    measure_tool_ = 0;
    set_probes(std::move(probes));
    set_seeds(std::move(seeds));
}

bool Lab::measure_input(const Vec2& mouse_px, int pw, int ph, bool hovered) {
    if (measure_tool_ == 0) return false;
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) {
        measure_tool_ = 0;
        return false;
    }
    if (cam_.dim != 2 || !hovered || !ImGui::IsMouseClicked(ImGuiMouseButton_Left)) return false;
    Vec3 p = cam_.to_world(mouse_px, pw, ph);
    if (measure_tool_ == 1) {
        auto probes = probes_;
        probes.push_back({"P" + std::to_string(next_probe_++), p});
        set_probes(std::move(probes));
    } else {
        auto seeds = seeds_;
        seeds.push_back(p);
        set_seeds(std::move(seeds));
        view_.show_streamlines = true;
    }
    return true;
}

void Lab::draw_measure(const Vec2& origin, int pw, int ph, float scale) {
    ImDrawList* dl = ImGui::GetWindowDrawList();
    auto px = [&](const Vec3& w) {
        Vec2 q = cam_.to_screen(w, pw, ph);
        return ImVec2{origin[0] + q[0] / scale, origin[1] + q[1] / scale};
    };
    const ImU32 probe_col = IM_COL32(255, 210, 80, 255), seed_col = IM_COL32(255, 255, 255, 200);
    for (const Probe& p : probes_) {
        ImVec2 c = px(p.position);
        dl->AddCircle(c, 6, probe_col, 16, 2);
        dl->AddLine({c.x - 9, c.y}, {c.x + 9, c.y}, probe_col);
        dl->AddLine({c.x, c.y - 9}, {c.x, c.y + 9}, probe_col);
        dl->AddText({c.x + 8, c.y - 18}, probe_col, p.name.c_str());
    }
    if (view_.show_streamlines)
        for (const Vec3& s : seeds_) dl->AddCircleFilled(px(s), 2.5f, seed_col);
    if (measure_tool_ != 0) {
        const char* hint = cam_.dim != 2        ? "Clicking places tools in 2D views; in 3D edit positions in the Probes tab"
                           : measure_tool_ == 1 ? "Click to place a probe  (Esc: done)"
                                                : "Click to seed a streamline  (Esc: done)";
        dl->AddText({origin[0] + 16, origin[1] + static_cast<float>(ph) / scale - 46}, IM_COL32(255, 210, 80, 255), hint);
    }
}

void Lab::probes_panel() {
    auto f = runner_.latest();
    if (!has_scene_ || !f) {
        ImGui::TextDisabled("Open a scene to place probes and streamlines.");
        return;
    }
    const SceneSetup& st = runner_.scene().setup;
    const int dim = f->dim;

    ImGui::BeginChild("tools", {330, 0}, ImGuiChildFlags_Borders);
    auto tool_button = [&](const char* label, int tool) {
        bool on = measure_tool_ == tool;
        if (on) ImGui::PushStyleColor(ImGuiCol_Button, ImGui::GetStyleColorVec4(ImGuiCol_ButtonActive));
        if (ImGui::Button(label)) measure_tool_ = on ? 0 : tool;
        if (on) ImGui::PopStyleColor();
    };
    ImGui::BeginDisabled(dim != 2);
    tool_button("Place probes", 1);
    ImGui::SameLine();
    tool_button("Seed streamlines", 2);
    ImGui::EndDisabled();
    const Vec3 centre = (st.domain_min + st.domain_max) * 0.5f;
    if (ImGui::Button("Add probe")) {
        auto probes = probes_;
        probes.push_back({"P" + std::to_string(next_probe_++), centre});
        set_probes(std::move(probes));
    }
    ImGui::SameLine();
    if (ImGui::Button("Seed line")) {  // a rake across the domain near the inflow side
        std::vector<Vec3> seeds;
        const Vec3 lo = st.domain_min, hi = st.domain_max;
        const float x = lo[0] + 0.03f * (hi[0] - lo[0]);
        const int ny = 12, nz = dim == 3 ? 4 : 1;
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                seeds.push_back(
                    {x, lo[1] + (hi[1] - lo[1]) * (j + 0.5f) / ny, dim == 3 ? lo[2] + (hi[2] - lo[2]) * (k + 0.5f) / nz : 0.0f});
        set_seeds(std::move(seeds));
        view_.show_streamlines = true;
    }
    ImGui::SameLine();
    ImGui::BeginDisabled(seeds_.empty());
    if (ImGui::Button("Clear lines")) set_seeds({});
    ImGui::EndDisabled();

    ImGui::SeparatorText("Probes");
    if (probes_.empty()) ImGui::TextDisabled("None yet.");
    TimeSeries hist = runner_.probe_history();
    const auto& cols = hist.columns();
    const auto& rows = hist.rows();
    int remove = -1;
    bool moved = false;
    std::vector<Probe> edited = probes_;
    for (std::size_t i = 0; i < edited.size(); ++i) {
        ImGui::PushID(static_cast<int>(i));
        ImGui::TextUnformatted(edited[i].name.c_str());
        ImGui::SameLine(40);
        ImGui::SetNextItemWidth(dim == 3 ? 200 : 140);
        float* xyz = &edited[i].position[0];
        if (dim == 3 ? ImGui::DragFloat3("##p", xyz, 0.005f, 0, 0, "%.3f") : ImGui::DragFloat2("##p", xyz, 0.005f, 0, 0, "%.3f"))
            moved = true;
        ImGui::SameLine();
        if (ImGui::SmallButton("x")) remove = static_cast<int>(i);
        ImGui::PopID();
    }
    if (remove >= 0) edited.erase(edited.begin() + remove);
    if (moved || remove >= 0) set_probes(std::move(edited));  // restarts the recorded series
    ImGui::EndChild();
    ImGui::SameLine();

    if (probes_.empty() || cols.size() < 2) {
        ImGui::TextDisabled(probes_.empty() ? "Probes record the flow speed and every field at a point, frame by frame."
                                            : "Run the simulation to record the probes.");
        return;
    }
    // Quantities recorded for the first probe: "|u| [m/s]", "<field> [unit]", ...
    std::vector<std::string> quantities;
    const std::string prefix = probes_.front().name + " ";
    for (const std::string& c : cols)
        if (c.rfind(prefix, 0) == 0) quantities.push_back(c.substr(prefix.size()));
    if (std::find(quantities.begin(), quantities.end(), probe_quantity_) == quantities.end() && !quantities.empty())
        probe_quantity_ = quantities.front();
    ImGui::BeginGroup();
    ImGui::SetNextItemWidth(220);
    if (ImGui::BeginCombo("quantity", probe_quantity_.c_str())) {
        for (const std::string& q : quantities)
            if (ImGui::Selectable(q.c_str(), q == probe_quantity_)) probe_quantity_ = q;
        ImGui::EndCombo();
    }
    if (ImPlot::BeginPlot("##probes", {-1, -1})) {
        ImPlot::SetupAxes("time [s]", probe_quantity_.c_str(), ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
        std::vector<double> t(rows.size()), y(rows.size());
        for (std::size_t r = 0; r < rows.size(); ++r) t[r] = rows[r][0];
        for (const Probe& p : probes_) {
            auto it = std::find(cols.begin(), cols.end(), p.name + " " + probe_quantity_);
            if (it == cols.end()) continue;
            const std::size_t c = static_cast<std::size_t>(it - cols.begin());
            for (std::size_t r = 0; r < rows.size(); ++r) y[r] = rows[r][c];
            ImPlot::PlotLine(p.name.c_str(), t.data(), y.data(), static_cast<int>(rows.size()));
        }
        ImPlot::EndPlot();
    }
    ImGui::EndGroup();
}

}  // namespace fx::app
