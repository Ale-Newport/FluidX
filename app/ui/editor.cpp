// Scene editing in the lab: object list and properties, viewport selection and dragging, adding shapes,
// materials, prefabs, mesh import, undo/redo and saving. All edits go through Document (validated, undoable).
#include <imgui.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>

#include "app/ui/lab.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace fx::app {

namespace fs = std::filesystem;

namespace {

const std::vector<std::string> kRoles = {"fluid", "obstacle", "rigid", "soft", "emitter", "sink", "heater", "fuel"};

std::vector<std::string> material_names() {
    std::vector<std::string> n;
    for (const Material& m : material_library()) n.push_back(m.name);
    return n;
}

bool combo(const char* label, std::string& value, const std::vector<std::string>& items) {
    bool changed = false;
    if (ImGui::BeginCombo(label, value.c_str())) {
        for (const std::string& it : items)
            if (ImGui::Selectable(it.c_str(), it == value)) {
                value = it;
                changed = true;
            }
        ImGui::EndCombo();
    }
    return changed;
}

// Reads a [x, y(, z)] array from an object (missing components = fallback).
std::array<float, 3> get3(const json& o, const char* key, std::array<float, 3> fallback) {
    if (o.contains(key) && o[key].is_array())
        for (std::size_t a = 0; a < 3 && a < o[key].size(); ++a)
            if (o[key][a].is_number()) fallback[a] = o[key][a].get<float>();
    return fallback;
}

json put3(const std::array<float, 3>& v, int dim) {
    json a = json::array({v[0], v[1]});
    if (dim == 3) a.push_back(v[2]);
    return a;
}

ImU32 role_colour(const std::string& role) {
    if (role == "fluid") return IM_COL32(90, 170, 255, 255);
    if (role == "emitter") return IM_COL32(120, 230, 160, 255);
    if (role == "sink") return IM_COL32(200, 120, 255, 255);
    if (role == "heater" || role == "fuel") return IM_COL32(255, 150, 60, 255);
    if (role == "rigid" || role == "soft") return IM_COL32(255, 220, 90, 255);
    return IM_COL32(230, 230, 230, 255);
}

}  // namespace

const Scene* Lab::edit_scene() {
    if (!cached_scene_ok_ || cached_revision_ != doc_.revision()) {
        cached_revision_ = doc_.revision();
        try {
            cached_scene_ = doc_.scene();
            cached_scene_ok_ = true;
        } catch (const std::exception& e) {
            cached_scene_ok_ = false;
            log(e.what());
        }
    }
    return cached_scene_ok_ ? &cached_scene_ : nullptr;
}

void Lab::report(const std::string& err) {
    if (!err.empty()) {
        edit_error_ = err;
        log(err);
    } else {
        edit_error_.clear();
    }
}

// ------------------------------------------------------------------ objects panel
void Lab::objects_panel() {
    json& doc = const_cast<json&>(doc_.doc());  // read-only use; all writes go through doc_.edit
    const int dim = doc["solver"].value("dim", 2);
    const std::size_t count = doc.contains("objects") ? doc["objects"].size() : 0;
    if (selected_ >= static_cast<int>(count)) selected_ = -1;

    if (ImGui::Button("Undo") && doc_.undo()) selected_ = std::min(selected_, static_cast<int>(doc_.doc()["objects"].size()) - 1);
    ImGui::SetItemTooltip("%s", doc_.can_undo() ? ("Undo " + doc_.undo_label()).c_str() : "Nothing to undo");
    ImGui::SameLine();
    if (ImGui::Button("Redo")) doc_.redo();
    ImGui::SetItemTooltip("%s", doc_.can_redo() ? ("Redo " + doc_.redo_label()).c_str() : "Nothing to redo");
    ImGui::SameLine();
    if (ImGui::Button("Save")) save_scene(false);
    ImGui::SameLine();
    if (ImGui::Button("Save as")) save_as_popup_ = true;

    ImGui::SeparatorText("Add");
    const char* tools[] = {"Select", "Box", "Sphere"};
    for (int t = 0; t < 3; ++t) {
        if (t) ImGui::SameLine();
        if (ImGui::RadioButton(tools[t], tool_ == t)) tool_ = t;
    }
    if (tool_ != 0) {
        ImGui::SetNextItemWidth(120);
        combo("Role##new", new_role_, kRoles);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(110);
        combo("Material##new", new_material_, material_names());
        ImGui::TextDisabled("Click in the viewport to place it.");
    }

    ImGui::SeparatorText("Objects");
    ImGui::BeginChild("objlist", {0, 150}, ImGuiChildFlags_Borders);
    for (std::size_t i = 0; i < count; ++i) {
        const json& o = doc["objects"][i];
        ImGui::PushID(static_cast<int>(i));
        ImGui::PushStyleColor(ImGuiCol_Text, role_colour(o.value("role", std::string("fluid"))));
        if (ImGui::Selectable((o.value("name", std::string("object")) + "  (" + o.value("role", std::string("fluid")) + ")").c_str(),
                              selected_ == static_cast<int>(i)))
            selected_ = static_cast<int>(i);
        ImGui::PopStyleColor();
        ImGui::PopID();
    }
    ImGui::EndChild();
    if (selected_ >= 0) {
        if (ImGui::Button("Duplicate")) {
            const Scene* s = edit_scene();
            Real off = s ? (s->setup.domain_max[0] - s->setup.domain_min[0]) * Real(0.05) : Real(0.05);
            report(doc_.duplicate_object(static_cast<std::size_t>(selected_), Vec3{off, 0, 0}));
            if (edit_error_.empty()) ++selected_;
        }
        ImGui::SameLine();
        if (ImGui::Button("Delete")) {
            report(doc_.remove_object(static_cast<std::size_t>(selected_)));
            selected_ = -1;
        }
        ImGui::SameLine();
        if (ImGui::Button("Save as prefab")) prefab_popup_ = true;
    }
    if (!edit_error_.empty()) {
        ImGui::PushTextWrapPos(0);
        ImGui::TextColored({1, 0.45f, 0.4f, 1}, "%s", edit_error_.c_str());
        ImGui::PopTextWrapPos();
    }

    if (selected_ >= 0) object_properties(static_cast<std::size_t>(selected_), dim);
    scene_settings();
}

void Lab::object_properties(std::size_t i, int dim) {
    const json o = doc_.doc()["objects"][i];  // copy: edits replace the document
    ImGui::SeparatorText("Properties");
    ImGui::PushID("props");
    // Each widget gesture (press ... release) becomes one undo step.
    auto key = [&](const char* field) {
        if (ImGui::IsItemActivated()) ++gesture_;
        return "prop-" + std::to_string(i) + "-" + field + "-" + std::to_string(gesture_);
    };
    auto set = [&](const char* field, const json& value) {
        std::string k = key(field);
        report(doc_.edit("Edit " + o.value("name", std::string("object")), [&](json& d) { d["objects"][i][field] = value; }, k));
    };

    char name[128];
    std::snprintf(name, sizeof name, "%s", o.value("name", std::string("object")).c_str());
    if (ImGui::InputText("Name", name, sizeof name, ImGuiInputTextFlags_EnterReturnsTrue)) set("name", std::string(name));
    std::string role = o.value("role", std::string("fluid"));
    if (combo("Role", role, kRoles)) set("role", role);
    std::string mat = o.value("material", std::string(role == "obstacle" ? "concrete" : "water"));
    if (combo("Material", mat, material_names())) set("material", mat);

    std::string shape = o.value("shape", std::string("box"));
    ImGui::TextDisabled("Shape: %s", shape.c_str());
    const char* fmt = "%.3f";
    const int n = dim;
    if (shape != "terrain") {
        auto c = get3(o, "center", {0, 0, 0});
        bool ch = ImGui::DragScalarN("Centre [m]", ImGuiDataType_Float, c.data(), n, 0.005f, nullptr, nullptr, fmt);
        std::string k = key("center");
        if (ch)
            report(
                doc_.edit("Move " + o.value("name", std::string("object")), [&](json& d) { d["objects"][i]["center"] = put3(c, dim); }, k));
    }
    if (shape == "box" || shape == "mesh") {
        if (shape == "box") {
            auto sz = get3(o, "size", {1, 1, 1});
            if (ImGui::DragScalarN("Size [m]", ImGuiDataType_Float, sz.data(), n, 0.005f, nullptr, nullptr, fmt))
                for (float& v : sz) v = std::max(v, 1e-4f);
            if (ImGui::IsItemEdited())
                set("size", put3(sz, dim));
            else
                (void)key("size");
        } else {
            float sz = o.value("size", 1.0f);
            if (ImGui::DragFloat("Size [m]", &sz, 0.005f, 1e-4f, 1e4f, fmt))
                set("size", sz);
            else
                (void)key("size");
            ImGui::TextDisabled("%s", o.value("path", std::string()).c_str());
        }
    }
    if (shape == "sphere") {
        float r = o.value("radius", 0.5f);
        if (ImGui::DragFloat("Radius [m]", &r, 0.002f, 1e-4f, 1e4f, fmt))
            set("radius", r);
        else
            (void)key("radius");
    }
    if (shape == "box" || shape == "polygon" || shape == "mesh") {
        auto rot = get3(o, "rotation", {0, 0, 0});
        if (dim == 2) {
            if (ImGui::DragFloat("Rotation [deg]", &rot[2], 0.5f, -360, 360, "%.1f"))
                set("rotation", json::array({0, 0, rot[2]}));
            else
                (void)key("rotation");
        } else {
            if (ImGui::DragFloat3("Rotation xyz [deg]", rot.data(), 0.5f, -360, 360, "%.1f"))
                set("rotation", json::array({rot[0], rot[1], rot[2]}));
            else
                (void)key("rotation");
        }
    }
    if (shape == "naca") {
        float aoa = o.value("angle_of_attack", 0.0f);
        if (ImGui::DragFloat("Angle of attack [deg]", &aoa, 0.1f, -90, 90, "%.1f"))
            set("angle_of_attack", aoa);
        else
            (void)key("angle_of_attack");
    }
    auto v = get3(o, "velocity", {0, 0, 0});
    if (ImGui::DragScalarN("Velocity [m/s]", ImGuiDataType_Float, v.data(), n, 0.01f, nullptr, nullptr, "%.2f"))
        set("velocity", put3(v, dim));
    else
        (void)key("velocity");
    float temp = o.value("temperature", find_material(mat).temperature);
    if (ImGui::DragFloat("Temperature [K]", &temp, 1, 0, 1e5f, "%.1f"))
        set("temperature", temp);
    else
        (void)key("temperature");
    if (role == "emitter" || role == "sink" || role == "fuel") {
        float rate = o.value("rate", 1.0f);
        if (ImGui::DragFloat("Rate", &rate, 0.01f, 0, 1e6f, "%.3g"))
            set("rate", rate);
        else
            (void)key("rate");
    }
    if (role == "rigid") {
        float rho = o.value("density", 0.0f);
        // 0 means "use the material's density"
        if (ImGui::DragFloat("Density [kg/m^3]", &rho, 5, 0, 1e6f, rho > 0 ? "%.0f" : "from material"))
            set("density", rho);
        else
            (void)key("density");
    }
    if (role == "obstacle") {
        bool kin = o.value("kinematic", false);
        if (ImGui::Checkbox("Moves at its velocity (kinematic)", &kin)) set("kinematic", kin);
    }
    ImGui::PopID();
}

void Lab::scene_settings() {
    if (!ImGui::CollapsingHeader("Scene settings")) return;
    const json d = doc_.doc();
    const int dim = d["solver"].value("dim", 2);
    auto edit = [&](const char* label, const std::function<void(json&)>& fn, const char* field) {
        if (ImGui::IsItemActivated()) ++gesture_;
        report(doc_.edit(label, fn, std::string("scene-") + field + "-" + std::to_string(gesture_)));
    };
    char name[128];
    std::snprintf(name, sizeof name, "%s", d.value("name", std::string("Untitled")).c_str());
    if (ImGui::InputText("Title", name, sizeof name, ImGuiInputTextFlags_EnterReturnsTrue))
        report(doc_.edit("Rename scene", [&](json& j) { j["name"] = std::string(name); }));

    std::vector<std::string> ids;
    for (const MethodInfo& m : methods()) ids.push_back(m.id);
    std::string method = d["solver"].value("type", std::string("sph"));
    if (combo("Method", method, ids)) report(doc_.edit("Change method", [&](json& j) { j["solver"]["type"] = method; }));
    int new_dim = dim;
    if (ImGui::RadioButton("2D", new_dim == 2)) new_dim = 2;
    ImGui::SameLine();
    if (ImGui::RadioButton("3D", new_dim == 3)) new_dim = 3;
    if (new_dim != dim)
        report(doc_.edit("Change dimension", [&](json& j) {
            j["solver"]["dim"] = new_dim;
            for (const char* k : {"min", "max"}) {  // 3D needs a depth; 2D ignores it
                auto v = get3(j["domain"], k, {0, 0, k[1] == 'a' ? 1.0f : 0.0f});
                j["domain"][k] = put3(v, new_dim);
            }
        }));
    auto lo = get3(d["domain"], "min", {0, 0, 0}), hi = get3(d["domain"], "max", {1, 1, 1});
    if (ImGui::DragScalarN("Domain min [m]", ImGuiDataType_Float, lo.data(), dim, 0.01f, nullptr, nullptr, "%.3f"))
        edit("Resize domain", [&](json& j) { j["domain"]["min"] = put3(lo, dim); }, "dmin");
    if (ImGui::DragScalarN("Domain max [m]", ImGuiDataType_Float, hi.data(), dim, 0.01f, nullptr, nullptr, "%.3f"))
        edit("Resize domain", [&](json& j) { j["domain"]["max"] = put3(hi, dim); }, "dmax");
    float res = d["solver"].value("resolution", 0.02f);
    if (ImGui::DragFloat("Resolution [m]", &res, 0.0005f, 1e-4f, 10, "%.4f", ImGuiSliderFlags_Logarithmic))
        edit("Change resolution", [&](json& j) { j["solver"]["resolution"] = res; }, "res");
    auto g = get3(d["solver"], "gravity", {0, -9.81f, 0});
    if (ImGui::DragScalarN("Gravity [m/s^2]", ImGuiDataType_Float, g.data(), dim, 0.05f, nullptr, nullptr, "%.2f"))
        edit("Change gravity", [&](json& j) { j["solver"]["gravity"] = put3(g, dim); }, "grav");
    float fdt = d.value("frame_dt", 1.0f / 60);
    if (ImGui::DragFloat("Frame step [s]", &fdt, 0.0005f, 1e-4f, 1, "%.4f"))
        edit("Change frame step", [&](json& j) { j["frame_dt"] = fdt; }, "fdt");
    float dur = d.value("duration", 10.0f);
    if (ImGui::DragFloat("Duration [s]", &dur, 0.1f, 0, 1e5f, "%.1f"))
        edit("Change duration", [&](json& j) { j["duration"] = dur; }, "dur");
    ImGui::TextDisabled("Scene edits apply when the simulation is reset.");
}

void Lab::materials_panel() {
    ImGui::TextWrapped("Built-in materials. Select an object, then assign one. Hover a row for its properties.");
    const ImGuiTableFlags flags = ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerV | ImGuiTableFlags_ScrollY;
    if (ImGui::BeginTable("materials", 4, flags, {0, 0})) {
        ImGui::TableSetupColumn("material", ImGuiTableColumnFlags_WidthStretch);
        ImGui::TableSetupColumn("model", ImGuiTableColumnFlags_WidthFixed);
        ImGui::TableSetupColumn("kg/m^3", ImGuiTableColumnFlags_WidthFixed);
        ImGui::TableSetupColumn("", ImGuiTableColumnFlags_WidthFixed);
        ImGui::TableHeadersRow();
        static const char* models[] = {"fluid", "elastic", "snow", "sand", "rigid", "gas"};
        for (const Material& m : material_library()) {
            ImGui::PushID(m.name.c_str());
            ImGui::TableNextRow();
            ImGui::TableNextColumn();
            ImGui::ColorButton("##c", {m.color[0], m.color[1], m.color[2], 1}, ImGuiColorEditFlags_NoTooltip, {12, 12});
            ImGui::SameLine();
            ImGui::TextUnformatted(m.name.c_str());
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("%s\ndensity %.0f kg/m^3\nviscosity %.3g Pa s\nYoung's modulus %.3g Pa", m.name.c_str(), m.density,
                                  m.viscosity, m.youngs_modulus);
            ImGui::TableNextColumn();
            ImGui::TextUnformatted(models[static_cast<int>(m.model)]);
            ImGui::TableNextColumn();
            ImGui::Text("%.0f", m.density);
            ImGui::TableNextColumn();
            ImGui::BeginDisabled(selected_ < 0);
            if (ImGui::SmallButton("Assign")) {
                std::size_t i = static_cast<std::size_t>(selected_);
                report(doc_.edit("Assign " + m.name, [&](json& d) { d["objects"][i]["material"] = m.name; }));
            }
            ImGui::EndDisabled();
            ImGui::PopID();
        }
        ImGui::EndTable();
    }
}

// ------------------------------------------------------------------ viewport editing (2D)
bool Lab::editor_input(const Vec2& mouse_px, int pw, int ph, bool hovered) {
    if (cam_.dim != 2) return false;
    const Scene* s = edit_scene();
    if (!s) return false;
    Vec3 world = cam_.to_world(mouse_px, pw, ph);
    Vec2 p{world[0], world[1]};

    if (hovered && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        if (tool_ == 1 || tool_ == 2) {  // place a new shape, a tenth of the domain across
            Real size =
                std::min(s->setup.domain_max[0] - s->setup.domain_min[0], s->setup.domain_max[1] - s->setup.domain_min[1]) * Real(0.1);
            json o = {{"name", new_role_ + " " + std::to_string(doc_.doc()["objects"].size() + 1)},
                      {"role", new_role_},
                      {"material", new_material_},
                      {"shape", tool_ == 1 ? "box" : "sphere"},
                      {"center", json::array({p[0], p[1]})}};
            if (tool_ == 1)
                o["size"] = json::array({size, size});
            else
                o["radius"] = size / 2;
            report(doc_.add_object(o));
            if (edit_error_.empty()) selected_ = static_cast<int>(doc_.doc()["objects"].size()) - 1;
            tool_ = 0;
            return true;
        }
        // Topmost object under the cursor (later objects draw on top).
        int hit = -1;
        for (int i = static_cast<int>(s->setup.objects.size()) - 1; i >= 0; --i)
            if (s->setup.objects[static_cast<std::size_t>(i)].shape.sdf2(p) <= 0) {
                hit = i;
                break;
            }
        selected_ = hit;
        if (hit >= 0) {
            drag_object_ = true;
            drag_from_ = p;
            ++gesture_;
            return true;
        }
        return false;
    }
    if (drag_object_) {
        if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
            drag_object_ = false;
            return true;
        }
        Vec2 delta = p - drag_from_;
        if (length(delta) > 0 && selected_ >= 0) {
            report(doc_.move_object(static_cast<std::size_t>(selected_), Vec3{delta[0], delta[1], 0}, "drag-" + std::to_string(gesture_)));
            drag_from_ = p;
        }
        return true;
    }
    return false;
}

void Lab::draw_selection(const Vec2& origin, int pw, int ph, float scale) {
    if (selected_ < 0 || cam_.dim != 2) return;
    const Scene* s = edit_scene();
    if (!s || selected_ >= static_cast<int>(s->setup.objects.size())) return;
    const SceneObject& o = s->setup.objects[static_cast<std::size_t>(selected_)];
    ImDrawList* dl = ImGui::GetWindowDrawList();
    auto px = [&](const Vec3& w) {
        Vec2 q = cam_.to_screen(w, pw, ph);
        return ImVec2{origin[0] + q[0] / scale, origin[1] + q[1] / scale};
    };
    ImU32 col = role_colour(o.role == Role::Fluid ? "fluid" : o.role == Role::Obstacle ? "obstacle" : "rigid");
    const Shape& sh = o.shape;
    if (sh.kind == ShapeKind::Sphere) {
        ImVec2 c = px(sh.position);
        dl->AddCircle(c, sh.radius * cam_.zoom / scale, col, 48, 2);
    } else if (sh.kind == ShapeKind::Box || sh.kind == ShapeKind::Polygon) {
        std::vector<ImVec2> pts;
        if (sh.kind == ShapeKind::Box) {
            const Vec3 e = sh.half_extents;
            for (Vec3 l : {Vec3{-e[0], -e[1], 0}, Vec3{e[0], -e[1], 0}, Vec3{e[0], e[1], 0}, Vec3{-e[0], e[1], 0}})
                pts.push_back(px(sh.position + sh.rotation.rotate(l)));
        } else {
            for (const Vec2& v : sh.polygon) pts.push_back(px(sh.position + sh.rotation.rotate(Vec3{v[0], v[1], 0})));
        }
        dl->AddPolyline(pts.data(), static_cast<int>(pts.size()), col, ImDrawFlags_Closed, 2);
    } else {
        Vec3 lo, hi;
        sh.bounds(lo, hi);
        dl->AddRect(px({lo[0], hi[1], 0}), px({hi[0], lo[1], 0}), col, 0, 0, 2);
    }
    dl->AddText(px(sh.position), col, o.name.c_str());
}

// ------------------------------------------------------------------ files
void Lab::save_scene(bool as) {
    try {
        if (as || doc_.path().empty()) {
            save_as_popup_ = true;
            return;
        }
        doc_.save();
        log("saved " + doc_.path());
    } catch (const std::exception& e) {
        log(std::string("save failed: ") + e.what());
    }
}

// Built-in prefabs ship next to the scenes (read-only inside an app bundle); the user's own go to the output folder.
std::vector<std::string> Lab::prefab_dirs() const {
    return {(fs::path(scenes_dir_).parent_path() / "prefabs").string(), (fs::path(opt_.output_dir) / "prefabs").string()};
}

void Lab::insert_prefab_file(const std::string& path) {
    try {
        json p = read_prefab(path);
        report(doc_.insert_prefab(p, cam_.dim == 2 ? Vec3{cam_.center[0], cam_.center[1], 0} : cam_.target));
        if (edit_error_.empty()) {
            selected_ = static_cast<int>(doc_.doc()["objects"].size()) - 1;
            log("inserted prefab " + p.value("name", fs::path(path).stem().string()));
        }
    } catch (const std::exception& e) {
        report(e.what());
    }
}

void Lab::editor_popups() {
    if (save_as_popup_) {
        ImGui::OpenPopup("Save scene as");
        std::snprintf(path_buf_, sizeof path_buf_, "%s",
                      doc_.path().empty() ? (fs::current_path() / "my_scene.json").string().c_str() : doc_.path().c_str());
        save_as_popup_ = false;
    }
    if (ImGui::BeginPopupModal("Save scene as", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::SetNextItemWidth(520);
        bool enter = ImGui::InputText("##saveas", path_buf_, sizeof path_buf_, ImGuiInputTextFlags_EnterReturnsTrue);
        if (ImGui::Button("Save") || enter) {
            try {
                doc_.save_as(path_buf_);
                log("saved " + doc_.path());
            } catch (const std::exception& e) {
                log(std::string("save failed: ") + e.what());
            }
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel")) ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
    }
    if (prefab_popup_) {
        ImGui::OpenPopup("Save as prefab");
        std::snprintf(path_buf_, sizeof path_buf_, "%s",
                      doc_.doc()["objects"][static_cast<std::size_t>(std::max(selected_, 0))].value("name", std::string("prefab")).c_str());
        prefab_popup_ = false;
    }
    if (ImGui::BeginPopupModal("Save as prefab", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::TextUnformatted("Prefab name (saved in the prefabs folder):");
        ImGui::SetNextItemWidth(320);
        bool enter = ImGui::InputText("##prefab", path_buf_, sizeof path_buf_, ImGuiInputTextFlags_EnterReturnsTrue);
        if ((ImGui::Button("Save") || enter) && selected_ >= 0) {
            try {
                std::string name = path_buf_;
                std::string file = name;
                for (char& c : file)
                    if (!std::isalnum(static_cast<unsigned char>(c))) c = '_';
                const fs::path dir = prefab_dirs().back();
                fs::create_directories(dir);
                fs::path out = dir / (file + ".json");
                json p = make_prefab(doc_.doc(), {static_cast<std::size_t>(selected_)}, name);
                std::ofstream f(out);
                f << p.dump(2) << '\n';
                if (!f) throw std::runtime_error("cannot write " + out.string());
                log("saved prefab " + out.string());
            } catch (const std::exception& e) {
                log(std::string("prefab save failed: ") + e.what());
            }
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel")) ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
    }
    if (confirm_discard_) {
        ImGui::OpenPopup("Unsaved changes");
        confirm_discard_ = false;
    }
    if (ImGui::BeginPopupModal("Unsaved changes", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::TextUnformatted("The scene has unsaved changes. Discard them?");
        if (ImGui::Button("Discard")) {
            auto action = std::move(pending_action_);
            pending_action_ = nullptr;
            ImGui::CloseCurrentPopup();
            if (action) action();
        }
        ImGui::SameLine();
        if (ImGui::Button("Keep editing")) {
            pending_action_ = nullptr;
            ImGui::CloseCurrentPopup();
        }
        ImGui::EndPopup();
    }
}

void Lab::guard_unsaved(std::function<void()> action) {
    if (has_scene_ && doc_.dirty()) {
        pending_action_ = std::move(action);
        confirm_discard_ = true;
    } else {
        action();
    }
}

void Lab::edit_menu() {
    if (!ImGui::BeginMenu("Edit", has_scene_)) return;
    if (ImGui::MenuItem(("Undo " + doc_.undo_label()).c_str(), "Ctrl+Z", false, doc_.can_undo())) doc_.undo();
    if (ImGui::MenuItem(("Redo " + doc_.redo_label()).c_str(), "Ctrl+Shift+Z", false, doc_.can_redo())) doc_.redo();
    ImGui::Separator();
    if (ImGui::MenuItem("Delete object", "Del", false, selected_ >= 0)) {
        report(doc_.remove_object(static_cast<std::size_t>(selected_)));
        selected_ = -1;
    }
    if (ImGui::BeginMenu("Insert prefab")) {
        bool any = false;
        for (const std::string& dir : prefab_dirs()) {
            std::error_code ec;
            std::vector<fs::path> files;
            for (const auto& e : fs::directory_iterator(dir, ec))
                if (e.path().extension() == ".json") files.push_back(e.path());
            std::sort(files.begin(), files.end());
            if (any && !files.empty()) ImGui::Separator();  // built-in ones first, then the user's
            for (const fs::path& f : files)
                if (ImGui::MenuItem(f.stem().string().c_str())) insert_prefab_file(f.string());
            any = any || !files.empty();
        }
        if (!any) ImGui::MenuItem("(no prefabs yet)", nullptr, false, false);
        ImGui::EndMenu();
    }
    ImGui::TextDisabled("Import a mesh: drop an OBJ, STL, glTF or GLB file on the window.");
    ImGui::EndMenu();
}

void Lab::edit_shortcuts() {
    ImGuiIO& io = ImGui::GetIO();
    if (io.WantTextInput || !has_scene_) return;
    const bool mod = io.KeyCtrl || io.KeySuper;
    if (mod && ImGui::IsKeyPressed(ImGuiKey_Z, false)) io.KeyShift ? (void)doc_.redo() : (void)doc_.undo();
    if (mod && ImGui::IsKeyPressed(ImGuiKey_Y, false)) doc_.redo();
    if (mod && ImGui::IsKeyPressed(ImGuiKey_S, false)) save_scene(io.KeyShift);
    if (!mod && selected_ >= 0 && (ImGui::IsKeyPressed(ImGuiKey_Delete, false) || ImGui::IsKeyPressed(ImGuiKey_Backspace, false))) {
        report(doc_.remove_object(static_cast<std::size_t>(selected_)));
        selected_ = -1;
    }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape, false)) {
        tool_ = 0;
        selected_ = -1;
    }
}

}  // namespace fx::app
