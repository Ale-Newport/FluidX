#include "app/core/recording.hpp"

#include "fluidx/scene/scene.hpp"

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>

namespace fx::app {

namespace {

constexpr char kMagic[8] = {'F', 'X', 'R', 'E', 'C', '\0', '\1', '\n'};

void put_u64(std::ostream& out, std::uint64_t v) {
    char b[8];
    for (int i = 0; i < 8; ++i) b[i] = static_cast<char>((v >> (8 * i)) & 0xFF);  // little-endian on every platform
    out.write(b, 8);
}

std::uint64_t get_u64(std::istream& in) {
    unsigned char b[8];
    if (!in.read(reinterpret_cast<char*>(b), 8)) throw std::runtime_error("replay file truncated");
    std::uint64_t v = 0;
    for (int i = 7; i >= 0; --i) v = (v << 8) | b[i];
    return v;
}

}  // namespace

void save_recording(const std::string& path, const Recording& r) {
    nlohmann::json h = {{"format", "fluidx-replay"},
                        {"version", 1},
                        {"scene", r.scene},
                        {"backend", r.backend},
                        {"frames", r.frames},
                        {"events", nlohmann::json::array()},
                        {"hashes", nlohmann::json::array()}};
    for (const ParamEvent& e : r.events) h["events"].push_back({e.frame, e.key, e.value});
    for (const auto& [frame, hash] : r.hashes) h["hashes"].push_back({frame, hash});
    const std::string header = h.dump();

    // Write next to the target and rename, so an interrupted save never leaves a half-written replay behind.
    const std::string tmp = path + ".tmp";
    {
        std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
        if (!out) throw std::runtime_error("cannot write " + path);
        out.write(kMagic, sizeof kMagic);
        put_u64(out, header.size());
        out.write(header.data(), static_cast<std::streamsize>(header.size()));
        put_u64(out, r.checkpoints.size());
        for (const auto& [frame, blob] : r.checkpoints) {
            put_u64(out, frame);
            put_u64(out, blob.size());
            out.write(blob.data(), static_cast<std::streamsize>(blob.size()));
        }
        if (!out.flush()) {
            out.close();
            std::error_code ec;
            std::filesystem::remove(tmp, ec);
            throw std::runtime_error("cannot write " + path);
        }
    }
    std::error_code ec;
    std::filesystem::rename(tmp, path, ec);
    if (ec) {
        std::filesystem::remove(tmp, ec);
        throw std::runtime_error("cannot write " + path);
    }
}

Recording load_recording(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::error_code ec;
    const std::uint64_t file_size = std::filesystem::file_size(path, ec);
    if (ec) throw std::runtime_error("cannot open " + path);
    // A length larger than what is left of the file is corruption: refuse it before allocating.
    auto check_length = [&](std::uint64_t n) {
        const auto pos = static_cast<std::uint64_t>(std::max<std::streamoff>(in.tellg(), 0));
        if (n > file_size - std::min(pos, file_size)) throw std::runtime_error("replay file truncated or corrupt");
    };
    char magic[8];
    if (!in.read(magic, 8) || std::memcmp(magic, kMagic, 8) != 0) throw std::runtime_error(path + " is not a FluidX replay file");
    const std::uint64_t n = get_u64(in);
    check_length(n);
    std::string header(n, '\0');
    if (!in.read(header.data(), static_cast<std::streamsize>(n))) throw std::runtime_error("replay file truncated");

    Recording r;
    try {
        nlohmann::json h = parse_json_limited(header, "replay header");
        if (h.value("format", std::string()) != "fluidx-replay") throw std::runtime_error("not a replay header");
        if (h.value("version", 0) != 1) throw std::runtime_error("unsupported replay version");
        r.scene = h.at("scene");
        r.backend = h.value("backend", std::string("cpu"));
        r.frames = h.value("frames", std::uint64_t(0));
        for (const auto& e : h.at("events"))
            r.events.push_back({e.at(0).get<std::uint64_t>(), e.at(1).get<std::string>(), e.at(2).get<double>()});
        for (const auto& e : h.at("hashes")) r.hashes.emplace_back(e.at(0).get<std::uint64_t>(), e.at(1).get<std::uint64_t>());
    } catch (const nlohmann::json::exception& e) {
        throw std::runtime_error(std::string("replay header invalid: ") + e.what());
    }
    const std::uint64_t count = get_u64(in);
    for (std::uint64_t i = 0; i < count; ++i) {
        const std::uint64_t frame = get_u64(in), size = get_u64(in);
        check_length(size);
        std::vector<char> blob(size);
        if (!in.read(blob.data(), static_cast<std::streamsize>(size))) throw std::runtime_error("replay file truncated");
        r.checkpoints.emplace_back(frame, std::move(blob));
    }
    return r;
}

nlohmann::json with_absolute_paths(nlohmann::json scene, const std::string& base_dir) {
    if (!scene.contains("objects") || !scene["objects"].is_array()) return scene;
    for (auto& o : scene["objects"]) {
        if (!o.is_object() || !o.contains("path") || !o["path"].is_string()) continue;
        std::filesystem::path p = o["path"].get<std::string>();
        if (p.is_relative() && !base_dir.empty()) o["path"] = (std::filesystem::path(base_dir) / p).lexically_normal().string();
    }
    return scene;
}

}  // namespace fx::app
