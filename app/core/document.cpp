#include "app/core/document.hpp"

#include <filesystem>
#include <stdexcept>

#include "fluidx/geometry/mesh.hpp"

namespace fx::app {

namespace fs = std::filesystem;

namespace {

json default_scene() {
    return json::parse(R"({
  "format": "fluidx-scene", "version": 1, "name": "Untitled", "category": "Liquids",
  "description": "", "frame_dt": 0.0166667, "duration": 5,
  "solver": {"type": "sph", "dim": 2, "resolution": 0.02, "gravity": [0, -9.81]},
  "domain": {"min": [0, 0], "max": [2, 1]},
  "objects": [{"name": "water", "role": "fluid", "material": "water", "shape": "box", "center": [0.3, 0.25], "size": [0.5, 0.5]}]
})");
}

Vec3 domain_centre(const json& doc) {
    Vec3 c{};
    if (!doc.contains("domain")) return c;
    const json& d = doc["domain"];
    for (std::size_t a = 0; a < 3 && a < d.value("min", json::array()).size() && a < d.value("max", json::array()).size(); ++a)
        c[static_cast<int>(a)] = (d["min"][a].get<Real>() + d["max"][a].get<Real>()) / 2;
    return c;
}

void shift(json& v, const Vec3& delta, int dim) {
    if (!v.is_array()) v = json::array();
    while (static_cast<int>(v.size()) < dim) v.push_back(0.0);
    for (std::size_t a = 0; a < v.size() && a < 3; ++a)
        if (v[a].is_number()) v[a] = v[a].get<double>() + delta[static_cast<int>(a)];
}

}  // namespace

void translate_object(json& object, const Vec3& delta) {
    int dim = (delta[2] != 0) ? 3 : 2;
    if (object.value("shape", "box") == "terrain") {
        for (const char* k : {"min", "max"})
            if (object.contains(k)) shift(object[k], delta, std::max(dim, static_cast<int>(object[k].size())));
        return;
    }
    json& c = object["center"];
    shift(c, delta, std::max(dim, c.is_array() ? static_cast<int>(c.size()) : 2));
}

Document::Document() : doc_(default_scene()) {}

Document::Document(json doc, std::string path) : doc_(std::move(doc)), path_(std::move(path)) {
    (void)parse_scene(doc_, base_dir());  // throws with the offending field
}

Document Document::open(const std::string& path) { return Document(read_scene_json(path), path); }

std::string Document::base_dir() const { return path_.empty() ? std::string(".") : fs::path(path_).parent_path().string(); }

Scene Document::scene() const { return parse_scene(doc_, base_dir()); }

std::string Document::edit(const std::string& label, const std::function<void(json&)>& fn, const std::string& merge_key) {
    json next = doc_;
    try {
        fn(next);
        (void)parse_scene(next, base_dir());
    } catch (const std::exception& e) {
        return e.what();
    }
    if (next == doc_) return "";
    bool merge = !merge_key.empty() && !undo_.empty() && undo_.back().merge_key == merge_key && redo_.empty();
    if (!merge) {
        undo_.push_back({label, merge_key, doc_, revision_});
        if (undo_.size() > kMaxUndo) undo_.erase(undo_.begin());
    }
    redo_.clear();
    doc_ = std::move(next);
    revision_ = next_revision_++;
    return "";
}

bool Document::undo() {
    if (undo_.empty()) return false;
    Step s = std::move(undo_.back());
    undo_.pop_back();
    redo_.push_back({s.label, "", doc_, revision_});
    doc_ = std::move(s.before);
    revision_ = s.revision;
    return true;
}

bool Document::redo() {
    if (redo_.empty()) return false;
    Step s = std::move(redo_.back());
    redo_.pop_back();
    undo_.push_back({s.label, "", doc_, revision_});
    doc_ = std::move(s.before);
    revision_ = s.revision;
    return true;
}

void Document::save() {
    if (path_.empty()) throw std::runtime_error("the scene has no file yet: use Save As");
    write_scene_json(doc_, path_);
    saved_revision_ = revision_;
}

void Document::save_as(const std::string& path) {
    std::string old = path_;
    path_ = path;
    try {
        save();
    } catch (...) {
        path_ = old;
        throw;
    }
}

std::string Document::add_object(json object) {
    std::string name = object.value("name", "object");
    return edit("Add " + name, [&](json& d) { d["objects"].push_back(object); });
}

std::string Document::remove_object(std::size_t i) {
    if (!doc_.contains("objects") || i >= doc_["objects"].size()) return "no such object";
    return edit("Delete " + doc_["objects"][i].value("name", "object"), [&](json& d) { d["objects"].erase(i); });
}

std::string Document::duplicate_object(std::size_t i, const Vec3& offset) {
    if (!doc_.contains("objects") || i >= doc_["objects"].size()) return "no such object";
    json copy = doc_["objects"][i];
    copy["name"] = copy.value("name", "object") + " copy";
    translate_object(copy, offset);
    return edit("Duplicate " + doc_["objects"][i].value("name", "object"),
                [&](json& d) { d["objects"].insert(d["objects"].begin() + static_cast<std::ptrdiff_t>(i) + 1, copy); });
}

std::string Document::move_object(std::size_t i, const Vec3& delta, const std::string& merge_key) {
    if (!doc_.contains("objects") || i >= doc_["objects"].size()) return "no such object";
    return edit(
        "Move " + doc_["objects"][i].value("name", "object"), [&](json& d) { translate_object(d["objects"][i], delta); }, merge_key);
}

std::string Document::import_mesh(const std::string& file, const std::string& role, double size) {
    try {
        (void)load_mesh(file);  // a readable error now rather than a scene error later
    } catch (const std::exception& e) {
        return e.what();
    }
    fs::path p = fs::absolute(file);
    std::string stored = p.string();
    if (!path_.empty()) {  // keep scenes portable: relative to the scene file when possible
        std::error_code ec;
        fs::path rel = fs::relative(p, fs::absolute(base_dir()), ec);
        if (!ec && !rel.empty()) stored = rel.generic_string();
    }
    Vec3 c = domain_centre(doc_);
    int dim = doc_["solver"].value("dim", 2);
    json center = json::array({c[0], c[1]});
    if (dim == 3) center.push_back(c[2]);
    return add_object({{"name", p.stem().string()},
                       {"role", role},
                       {"material", role == "obstacle" ? "concrete"
                                    : role == "rigid"  ? "wood"
                                                       : "water"},
                       {"shape", "mesh"},
                       {"path", stored},
                       {"size", size},
                       {"center", center}});
}

std::string Document::insert_prefab(const json& prefab, const Vec3& at) {
    if (!prefab.contains("objects") || !prefab["objects"].is_array()) return "prefab has no objects";
    return edit("Insert " + prefab.value("name", std::string("prefab")), [&](json& d) {
        for (json o : prefab["objects"]) {
            translate_object(o, at);
            d["objects"].push_back(std::move(o));
        }
    });
}

json make_prefab(const json& scene, const std::vector<std::size_t>& objects, const std::string& name) {
    json out = {{"format", "fluidx-prefab"}, {"version", 1}, {"name", name}, {"objects", json::array()}};
    std::vector<json> picked;
    Vec3 sum{};
    int counted = 0;
    for (std::size_t i : objects) {
        if (i >= scene["objects"].size()) continue;
        const json& o = scene["objects"][i];
        picked.push_back(o);
        if (o.contains("center"))
            for (std::size_t a = 0; a < o["center"].size() && a < 3; ++a) sum[static_cast<int>(a)] += o["center"][a].get<Real>();
        ++counted;
    }
    Vec3 origin = counted ? sum / static_cast<Real>(counted) : Vec3{};
    for (json& o : picked) {
        translate_object(o, -origin);
        out["objects"].push_back(std::move(o));
    }
    return out;
}

json read_prefab(const std::string& path) {
    json j = read_scene_json(path);  // same size limits and JSON errors
    if (j.value("format", std::string()) != "fluidx-prefab") throw std::runtime_error("not a FluidX prefab: " + path);
    if (!j.contains("objects") || !j["objects"].is_array()) throw std::runtime_error("prefab has no objects: " + path);
    return j;
}

}  // namespace fx::app
