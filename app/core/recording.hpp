// Replay files (.fxrec): the scene as it was when recording started, every parameter change with the frame
// it was applied before, state hashes to check that a replay is exact, and periodic checkpoints for seeking.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

namespace fx::app {

struct ParamEvent {
    std::uint64_t frame = 0;  // applied before advancing from this frame
    std::string key;
    double value = 0;
};

struct Recording {
    nlohmann::json scene;  // mesh paths made absolute, so the file works from anywhere
    std::string backend = "cpu";
    std::uint64_t frames = 0;
    std::vector<ParamEvent> events;
    std::vector<std::pair<std::uint64_t, std::uint64_t>> hashes;           // (frame, state hash)
    std::vector<std::pair<std::uint64_t, std::vector<char>>> checkpoints;  // (frame, solver state)
};

// Binary container: magic, JSON header, then the checkpoint blobs. Throws std::runtime_error on failure.
void save_recording(const std::string& path, const Recording& r);
Recording load_recording(const std::string& path);

// Copy of a scene document whose relative mesh paths ("path" of mesh objects) are resolved against base_dir.
nlohmann::json with_absolute_paths(nlohmann::json scene, const std::string& base_dir);

}  // namespace fx::app
