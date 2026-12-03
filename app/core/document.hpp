// The editor's model: a scene's JSON document with validated edits and undo/redo.
// Every edit is checked by parse_scene before it is accepted, so the document is always loadable.
#pragma once

#include <functional>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "fluidx/scene/scene.hpp"

namespace fx::app {

using nlohmann::json;

class Document {
public:
    Document();  // an empty 2D SPH tank
    Document(json doc, std::string path);
    static Document open(const std::string& path);

    const json& doc() const { return doc_; }
    const std::string& path() const { return path_; }
    std::string base_dir() const;
    bool dirty() const { return revision_ != saved_revision_; }
    // Changes on every edit, undo and redo: cache anything derived from doc() against it.
    std::uint64_t revision() const { return revision_; }
    // Parsed form for simulation. Never throws for a document built through edit().
    Scene scene() const;

    // Applies fn to a copy; keeps it only if the result is a valid scene. Returns "" or the reason it was rejected.
    // Edits with the same non-empty merge_key in a row collapse into one undo step (dragging, slider scrubbing).
    std::string edit(const std::string& label, const std::function<void(json&)>& fn, const std::string& merge_key = "");
    bool undo();
    bool redo();
    bool can_undo() const { return !undo_.empty(); }
    bool can_redo() const { return !redo_.empty(); }
    std::string undo_label() const { return undo_.empty() ? "" : undo_.back().label; }
    std::string redo_label() const { return redo_.empty() ? "" : redo_.back().label; }

    void save();  // to path(); throws if there is none or the write fails
    void save_as(const std::string& path);

    // Object helpers (indices into doc()["objects"]). Each is one undoable edit.
    std::string add_object(json object);
    std::string remove_object(std::size_t i);
    std::string duplicate_object(std::size_t i, const Vec3& offset);
    std::string move_object(std::size_t i, const Vec3& delta, const std::string& merge_key = "");
    // Imports a mesh file (OBJ, STL, glTF/GLB) as an object scaled to `size`, centred in the domain.
    std::string import_mesh(const std::string& file, const std::string& role, double size);
    // Inserts the objects of a prefab document centred at `at`.
    std::string insert_prefab(const json& prefab, const Vec3& at);

    static constexpr std::size_t kMaxUndo = 200;

private:
    struct Step {
        std::string label, merge_key;
        json before;
        std::uint64_t revision;
    };
    json doc_;
    std::string path_;
    std::vector<Step> undo_, redo_;
    std::uint64_t revision_ = 0, saved_revision_ = 0, next_revision_ = 1;
};

// Prefabs: reusable groups of objects stored relative to their own origin.
// {"format": "fluidx-prefab", "version": 1, "name": ..., "objects": [...]}
json make_prefab(const json& scene, const std::vector<std::size_t>& objects, const std::string& name);
json read_prefab(const std::string& path);  // validates the format tag
// Moves an object by delta in every field that is a position (center, terrain min/max).
void translate_object(json& object, const Vec3& delta);

}  // namespace fx::app
