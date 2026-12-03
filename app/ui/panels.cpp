// Inspector, display, diagnostics, charts and log panels of the lab.
#include <imgui.h>
#include <implot.h>

#include <algorithm>
#include <cmath>
#include <map>

#include "app/ui/lab.hpp"

namespace fx::app {

namespace {

void wrapped(const char* label, const std::string& text) {
    if (text.empty()) return;
    ImGui::SeparatorText(label);
    ImGui::TextWrapped("%s", text.c_str());
}

void help_marker(const std::string& text) {
    if (text.empty()) return;
    ImGui::SameLine();
    ImGui::TextDisabled("(?)");
    if (ImGui::BeginItemTooltip()) {
        ImGui::PushTextWrapPos(ImGui::GetFontSize() * 30);
        ImGui::TextUnformatted(text.c_str());
        ImGui::PopTextWrapPos();
        ImGui::EndTooltip();
    }
}

bool combo(const char* label, std::string& value, const std::vector<std::string>& items, const char* empty_label = nullptr) {
    bool changed = false;
    const char* preview = value.empty() && empty_label ? empty_label : value.c_str();
    if (ImGui::BeginCombo(label, preview)) {
        if (empty_label && ImGui::Selectable(empty_label, value.empty())) {
            value.clear();
            changed = true;
        }
        for (const std::string& it : items)
            if (ImGui::Selectable(it.c_str(), it == value)) {
                value = it;
                changed = true;
            }
        ImGui::EndCombo();
    }
    return changed;
}

}  // namespace

void Lab::scene_panel() {
    const json& d = doc_.doc();
    const Scene& s = runner_.scene();
    ImGui::PushTextWrapPos(0);
    ImGui::TextUnformatted(s.info.name.c_str());
    ImGui::PopTextWrapPos();
    ImGui::TextDisabled("%s  |  %s  |  %dD  |  %s", s.info.category.c_str(), s.solver.c_str(), s.setup.dim, s.info.complexity.c_str());
    if (!doc_.path().empty()) ImGui::TextDisabled("%s", doc_.path().c_str());
    wrapped("Description", s.info.description);
    wrapped("How to use it", s.info.instructions);
    wrapped("What to expect", s.info.expected);
    if (!s.info.assumptions.empty()) {
        ImGui::SeparatorText("Assumptions");
        for (const std::string& a : s.info.assumptions) {
            ImGui::Bullet();
            ImGui::TextWrapped("%s", a.c_str());
        }
    }
    if (!s.info.references.empty()) {
        ImGui::SeparatorText("References");
        for (const std::string& r : s.info.references) {
            ImGui::Bullet();
            ImGui::TextWrapped("%s", r.c_str());
        }
    }
    ImGui::SeparatorText("Objects");
    if (d.contains("objects"))
        for (const auto& o : d["objects"])
            ImGui::BulletText("%s  (%s, %s)", o.value("name", std::string("object")).c_str(), o.value("role", std::string("fluid")).c_str(),
                              o.value("shape", std::string("box")).c_str());
}

void Lab::simulation_panel() {
    auto f = runner_.latest();
    const Scene& s = runner_.scene();
    ImGui::Text("Method: %s", f ? f->method.c_str() : s.solver.c_str());
    if (s.solver == "lbm") {
        std::string b = backend_;
        ImGui::SetNextItemWidth(140);
        if (combo("Backend", b, {"cpu", "metal"})) {
            backend_ = b;
            apply_document(true);
        }
        help_marker("metal runs the lattice Boltzmann kernels on the Apple GPU; cpu is the reference implementation.");
    }
    ImGui::Text("Frame step: %.4f s   Suggested duration: %.1f s", s.frame_dt, s.duration);
    ImGui::Text("Resolution: %.4g m", s.setup.resolution);
    if (!f) return;

    ImGui::SeparatorText("Parameters");
    static std::map<std::string, double> editing;  // value while a slider is held
    bool restart_note = false;
    for (const ParamSpec& p : f->params) {
        ImGui::PushID(p.key.c_str());
        double v = editing.count(p.key) ? editing[p.key] : p.default_value;
        double lo = p.min, hi = p.max;
        ImGuiSliderFlags flags = ImGuiSliderFlags_AlwaysClamp;
        if (lo > 0 && hi / lo > 1000) flags |= ImGuiSliderFlags_Logarithmic;
        ImGui::SetNextItemWidth(150);
        std::string fmt = "%.4g" + (p.unit.empty() ? std::string() : " " + p.unit);
        bool changed = ImGui::SliderScalar(p.label.c_str(), ImGuiDataType_Double, &v, &lo, &hi, fmt.c_str(), flags);
        if (ImGui::IsItemActive()) editing[p.key] = v;
        if (changed && p.live) runner_.set_param(p.key, v);
        if (ImGui::IsItemDeactivatedAfterEdit()) {
            if (!p.live) runner_.set_param(p.key, v);
            const bool in_sync = doc_.revision() == applied_revision_;
            doc_.edit("Set " + p.label, [&](json& d) { d["solver"]["params"][p.key] = v; });
            if (in_sync) applied_revision_ = doc_.revision();  // the runner already has this value
            editing.erase(p.key);
        }
        help_marker(p.help + (p.live ? "" : "\n(Takes effect after Reset.)"));
        if (!p.live && std::abs(v - p.default_value) > 1e-12 * std::max(1.0, std::abs(v))) restart_note = true;
        ImGui::PopID();
    }
    if (restart_note) ImGui::TextColored({1, 0.8f, 0.3f, 1}, "Some changes take effect after Reset.");
}

void Lab::display_panel() {
    auto f = runner_.latest();
    if (!f) return;
    std::vector<std::string> fields;
    for (const FieldGrid& g : f->fields) fields.push_back(g.name);
    std::vector<std::string> channels;
    for (const ParticleSet& p : f->particles)
        for (const std::string& n : p.scalar_names)
            if (std::find(channels.begin(), channels.end(), n) == channels.end()) channels.push_back(n);

    if (!fields.empty()) {
        ImGui::SeparatorText("Field");
        ImGui::Checkbox("Show field", &view_.show_field);
        if (combo("Quantity", view_.field, fields, "(none)")) ranged_frame_ = ~0ull;
        if (combo("Colour map", view_.colormap, colormap_names())) ranged_frame_ = ~0ull;
        ImGui::Checkbox("Automatic range", &auto_range_);
        if (!auto_range_) {
            ImGui::DragFloat("Min", &view_.lo, std::max(std::abs(view_.hi - view_.lo), 1e-6f) * 0.005f);
            ImGui::DragFloat("Max", &view_.hi, std::max(std::abs(view_.hi - view_.lo), 1e-6f) * 0.005f);
        } else {
            ImGui::TextDisabled("range %.4g .. %.4g", view_.lo, view_.hi);
        }
        std::string mask = view_.mask_field;
        if (combo("Mask", mask, fields, "(none)")) view_.mask_field = mask;
        help_marker("Draw the field only where the mask is negative, e.g. inside the liquid (level set < 0).");
        if (f->dim == 3) {
            int vol = view_.volume ? 1 : 0;
            if (ImGui::RadioButton("Volume", &vol, 1)) view_.volume = true;
            ImGui::SameLine();
            if (ImGui::RadioButton("Slice", &vol, 0)) view_.volume = false;
            if (view_.volume)
                ImGui::SliderFloat("Opacity", &view_.opacity, 0.02f, 3.0f, "%.2f", ImGuiSliderFlags_Logarithmic);
            else {
                const char* axes[] = {"x", "y", "z"};
                ImGui::Combo("Slice axis", &view_.slice_axis, axes, 3);
                ImGui::SliderFloat("Slice position", &view_.slice, 0, 1);
            }
        }
    }
    if (!f->particles.empty()) {
        ImGui::SeparatorText("Particles");
        ImGui::Checkbox("Show particles", &view_.show_particles);
        if (combo("Colour by", view_.particle_channel, channels, "material colours")) ranged_frame_ = ~0ull;
        if (!view_.particle_channel.empty()) {
            combo("Particle colours", view_.particle_colormap, colormap_names());
            ImGui::Checkbox("Automatic particle range", &auto_particle_range_);
            if (!auto_particle_range_) {
                float step = std::max(std::abs(view_.particle_hi - view_.particle_lo), 1e-6f) * 0.005f;
                ImGui::DragFloat("Particle min", &view_.particle_lo, step);
                ImGui::DragFloat("Particle max", &view_.particle_hi, step);
            } else {
                ImGui::TextDisabled("range %.4g .. %.4g", view_.particle_lo, view_.particle_hi);
            }
        }
        ImGui::SliderFloat("Point size", &view_.point_scale, 0.25f, 4, "%.2fx", ImGuiSliderFlags_Logarithmic);
    }
    ImGui::SeparatorText("Overlays");
    ImGui::Checkbox("Solids", &view_.show_solids);
    ImGui::SameLine();
    ImGui::Checkbox("Domain", &view_.show_domain);
    ImGui::SameLine();
    ImGui::Checkbox("Streamlines", &view_.show_streamlines);
}

void Lab::diagnostics_panel() {
    auto f = runner_.latest();
    if (!f) return;
    const Diagnostics& d = f->diagnostics;
    for (const std::string& w : d.warnings) {
        ImGui::PushTextWrapPos(0);
        ImGui::TextColored({1, 0.75f, 0.3f, 1}, "%s", w.c_str());
        ImGui::PopTextWrapPos();
    }
    if (ImGui::BeginTable("diag", 2, ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerV)) {
        ImGui::TableSetupColumn("quantity", ImGuiTableColumnFlags_WidthStretch);
        ImGui::TableSetupColumn("value", ImGuiTableColumnFlags_WidthFixed, 110);
        auto row = [](const std::string& k, double v) {
            ImGui::TableNextRow();
            ImGui::TableNextColumn();
            ImGui::TextUnformatted(k.c_str());
            ImGui::TableNextColumn();
            ImGui::Text("%.6g", v);
        };
        row("time [s]", d.time);
        row("substep dt [s]", d.dt);
        row("substeps", d.substeps);
        for (const auto& [k, v] : d.values) row(k, v);
        ImGui::EndTable();
    }
    if (!d.timings_ms.empty()) {
        ImGui::SeparatorText("Time per phase (last frame)");
        for (const auto& [k, v] : d.timings_ms) ImGui::Text("%-24s %8.2f ms", k.c_str(), v);
    }
}

void Lab::charts_panel() {
    TimeSeries h = runner_.history();
    const auto& cols = h.columns();
    const auto& rows = h.rows();
    if (cols.size() <= 3) {
        ImGui::TextDisabled("Run the simulation to record diagnostics over time.");
        return;
    }
    if (chart_columns_.empty()) {  // a quantity that tells the story of most experiments
        auto has = [&](const char* c) { return std::find(cols.begin(), cols.end(), c) != cols.end(); };
        if (has("drag coefficient"))
            chart_columns_ = {"drag coefficient", "lift coefficient"};
        else if (has("kinetic energy [J]"))
            chart_columns_ = {"kinetic energy [J]"};
        else if (has("max speed [m/s]"))
            chart_columns_ = {"max speed [m/s]"};
        if (chart_columns_.empty()) chart_columns_.insert(cols[3]);
    }
    ImGui::BeginChild("columns", {230, 0}, ImGuiChildFlags_Borders);
    for (std::size_t c = 1; c < cols.size(); ++c) {
        bool on = chart_columns_.count(cols[c]) > 0;
        if (ImGui::Checkbox(cols[c].c_str(), &on)) on ? (void)chart_columns_.insert(cols[c]) : (void)chart_columns_.erase(cols[c]);
    }
    ImGui::EndChild();
    ImGui::SameLine();
    if (ImPlot::BeginPlot("##history", {-1, -1})) {
        ImPlot::SetupAxes("time [s]", nullptr, ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
        std::vector<double> t(rows.size()), y(rows.size());
        for (std::size_t r = 0; r < rows.size(); ++r) t[r] = rows[r][0];
        for (std::size_t c = 1; c < cols.size(); ++c) {
            if (!chart_columns_.count(cols[c])) continue;
            for (std::size_t r = 0; r < rows.size(); ++r) y[r] = rows[r][c];
            ImPlot::PlotLine(cols[c].c_str(), t.data(), y.data(), static_cast<int>(rows.size()));
        }
        ImPlot::EndPlot();
    }
}

void Lab::log_panel() {
    if (ImGui::SmallButton("Clear")) log_.clear();
    ImGui::BeginChild("logtext");
    for (const std::string& m : log_) ImGui::TextUnformatted(m.c_str());
    if (ImGui::GetScrollY() >= ImGui::GetScrollMaxY()) ImGui::SetScrollHereY(1.0f);
    ImGui::EndChild();
}

}  // namespace fx::app
