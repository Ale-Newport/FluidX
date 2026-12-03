// Versioned JSON scene files: metadata for the experiment catalogue, the solver
// choice and the SceneSetup. See docs/SCENE_FORMAT.md.
#pragma once

#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "fluidx/solver.hpp"

namespace fx {

inline constexpr int kSceneFormatVersion = 1;

struct SceneInfo {
    std::string name = "Untitled";
    std::string category = "Liquids";
    std::string complexity = "basic";  // basic | intermediate | advanced
    std::string hardware = "laptop";   // laptop | workstation | gpu
    std::string description, instructions, expected;
    std::vector<std::string> assumptions, references;
};

struct Scene {
    SceneInfo info;
    std::string solver = "sph";
    std::string backend = "cpu";
    double frame_dt = 1.0 / 60.0;
    double duration = 10;  // suggested run length (s)
    SceneSetup setup;
    std::string base_dir;  // for resolving relative mesh paths
};

// The JSON document is the editable source of truth (the editor, undo/redo and saving work
// on it); Scene is the validated, ready-to-simulate form derived from it.
// Throws std::runtime_error naming the offending field ("objects[2].center: ...").
Scene parse_scene(const nlohmann::json& j, const std::string& base_dir = ".");
// Parses JSON from an untrusted source. Nesting deeper than 64 levels is refused: copying or printing deeply nested
// values recurses and would overflow the stack. Throws std::runtime_error naming `what` on any error.
nlohmann::json parse_json_limited(const std::string& text, const std::string& what);
// Reads a scene file (size-limited) and checks its format tag and version.
nlohmann::json read_scene_json(const std::string& path);
Scene load_scene(const std::string& path);
// Atomic save: writes to a temporary file then renames it, so a crash never truncates the scene.
void write_scene_json(const nlohmann::json& j, const std::string& path);

}  // namespace fx
