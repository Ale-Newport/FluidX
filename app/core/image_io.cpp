#include "app/core/image_io.hpp"

#include <algorithm>
#include <stdexcept>

#define STB_IMAGE_WRITE_IMPLEMENTATION
#include <stb_image_write.h>

namespace fx::app {

void write_png(const std::string& path, const std::vector<std::uint8_t>& rgba, int width, int height) {
    if (width <= 0 || height <= 0 || rgba.size() < static_cast<std::size_t>(width) * height * 4)
        throw std::invalid_argument("write_png: image size does not match the pixel buffer");
    if (!stbi_write_png(path.c_str(), width, height, 4, rgba.data(), width * 4)) throw std::runtime_error("cannot write " + path);
}

std::vector<std::uint8_t> encode_jpeg(const std::vector<std::uint8_t>& rgba, int width, int height, int quality) {
    if (width <= 0 || height <= 0 || rgba.size() < static_cast<std::size_t>(width) * height * 4)
        throw std::invalid_argument("encode_jpeg: image size does not match the pixel buffer");
    std::vector<std::uint8_t> out;
    auto sink = [](void* ctx, void* data, int size) {
        auto* v = static_cast<std::vector<std::uint8_t>*>(ctx);
        auto* b = static_cast<std::uint8_t*>(data);
        v->insert(v->end(), b, b + size);
    };
    if (!stbi_write_jpg_to_func(sink, &out, width, height, 4, rgba.data(), quality)) throw std::runtime_error("JPEG encoding failed");
    return out;
}

// ------------------------------------------------------------------ AVI (RIFF) with MJPEG frames
namespace {

void u32(std::ofstream& o, std::uint32_t v) {
    char b[4] = {static_cast<char>(v), static_cast<char>(v >> 8), static_cast<char>(v >> 16), static_cast<char>(v >> 24)};
    o.write(b, 4);
}
void u16(std::ofstream& o, std::uint16_t v) {
    char b[2] = {static_cast<char>(v), static_cast<char>(v >> 8)};
    o.write(b, 2);
}
void tag(std::ofstream& o, const char* fourcc) { o.write(fourcc, 4); }
void patch(std::ofstream& o, std::streamoff at, std::uint32_t v) {
    o.seekp(at);
    u32(o, v);
}

// Header field positions (fixed layout below).
constexpr std::streamoff kRiffSize = 4, kAvihFrames = 48, kAvihMaxBytes = 36, kAvihBuffer = 60, kStrhLength = 140, kStrhBuffer = 144,
                         kMoviSize = 216;

}  // namespace

AviWriter::AviWriter(const std::string& path, int width, int height, int fps) : out_(path, std::ios::binary | std::ios::trunc) {
    if (!out_) throw std::runtime_error("cannot write " + path);
    if (width <= 0 || height <= 0 || fps <= 0) throw std::invalid_argument("AviWriter: bad size or frame rate");
    const auto uw = static_cast<std::uint32_t>(width), uh = static_cast<std::uint32_t>(height);
    tag(out_, "RIFF");
    u32(out_, 0);  // patched
    tag(out_, "AVI ");
    tag(out_, "LIST");
    u32(out_, 192);  // hdrl: 4 + (8 + 56) + (12 + 8 + 56 + 8 + 40)
    tag(out_, "hdrl");
    tag(out_, "avih");
    u32(out_, 56);
    u32(out_, static_cast<std::uint32_t>(1000000 / fps));  // microseconds per frame
    u32(out_, 0);                                          // max bytes per second (patched)
    u32(out_, 0);                                          // padding granularity
    u32(out_, 0x10);                                       // AVIF_HASINDEX
    u32(out_, 0);                                          // total frames (patched)
    u32(out_, 0);                                          // initial frames
    u32(out_, 1);                                          // streams
    u32(out_, 0);                                          // suggested buffer size (patched)
    u32(out_, uw);
    u32(out_, uh);
    for (int i = 0; i < 4; ++i) u32(out_, 0);
    tag(out_, "LIST");
    u32(out_, 116);  // strl: 4 + (8 + 56) + (8 + 40)
    tag(out_, "strl");
    tag(out_, "strh");
    u32(out_, 56);
    tag(out_, "vids");
    tag(out_, "MJPG");
    u32(out_, 0);                                // flags
    u16(out_, 0);                                // priority
    u16(out_, 0);                                // language
    u32(out_, 0);                                // initial frames
    u32(out_, 1);                                // scale
    u32(out_, static_cast<std::uint32_t>(fps));  // rate: fps = rate / scale
    u32(out_, 0);                                // start
    u32(out_, 0);                                // length in frames (patched)
    u32(out_, 0);                                // suggested buffer size (patched)
    u32(out_, 0xFFFFFFFFu);                      // quality: default
    u32(out_, 0);                                // sample size: varies
    u16(out_, 0);
    u16(out_, 0);
    u16(out_, static_cast<std::uint16_t>(width));
    u16(out_, static_cast<std::uint16_t>(height));
    tag(out_, "strf");
    u32(out_, 40);  // BITMAPINFOHEADER
    u32(out_, 40);
    u32(out_, uw);
    u32(out_, uh);
    u16(out_, 1);
    u16(out_, 24);
    tag(out_, "MJPG");
    u32(out_, uw * uh * 3);
    for (int i = 0; i < 4; ++i) u32(out_, 0);
    tag(out_, "LIST");
    u32(out_, 0);  // movi size (patched)
    movi_ = out_.tellp();
    tag(out_, "movi");
    if (!out_) throw std::runtime_error("cannot write " + path);
}

AviWriter::~AviWriter() {
    try {
        close();
    } catch (...) {  // destructors must not throw; an unfinished file is all that is lost
    }
}

void AviWriter::add_frame(const std::vector<std::uint8_t>& jpeg) {
    if (!out_.is_open()) throw std::logic_error("AviWriter: already closed");
    // Offsets and sizes are 32-bit; many players also stop at 2 GB. Refuse before writing, so close() still works.
    const std::streamoff after = out_.tellp() + std::streamoff(8 + jpeg.size() + 1) + std::streamoff(16 * (index_.size() + 1) + 8);
    if (after > kMaxBytes) throw std::length_error("video reached the 2 GB AVI size limit");
    const auto size = static_cast<std::uint32_t>(jpeg.size());
    index_.emplace_back(static_cast<std::uint32_t>(out_.tellp() - movi_), size);
    tag(out_, "00dc");
    u32(out_, size);
    out_.write(reinterpret_cast<const char*>(jpeg.data()), static_cast<std::streamsize>(jpeg.size()));
    if (size % 2) out_.put('\0');  // chunks are word aligned
    max_frame_ = std::max(max_frame_, size);
    if (!out_) throw std::runtime_error("video write failed (disk full?)");
}

void AviWriter::close() {
    if (!out_.is_open()) return;
    const std::streamoff movi_end = out_.tellp();
    tag(out_, "idx1");
    u32(out_, static_cast<std::uint32_t>(index_.size() * 16));
    for (const auto& [offset, size] : index_) {
        tag(out_, "00dc");
        u32(out_, 0x10);  // AVIIF_KEYFRAME
        u32(out_, offset);
        u32(out_, size);
    }
    const std::streamoff end = out_.tellp();
    const auto frames = static_cast<std::uint32_t>(index_.size());
    patch(out_, kRiffSize, static_cast<std::uint32_t>(end - 8));
    patch(out_, kAvihFrames, frames);
    patch(out_, kAvihMaxBytes, max_frame_ * 60);
    patch(out_, kAvihBuffer, max_frame_ + 8);
    patch(out_, kStrhLength, frames);
    patch(out_, kStrhBuffer, max_frame_ + 8);
    patch(out_, kMoviSize, static_cast<std::uint32_t>(movi_end - movi_));
    const bool ok = static_cast<bool>(out_.flush());
    out_.close();
    if (!ok || out_.fail()) throw std::runtime_error("video write failed (disk full?)");
}

}  // namespace fx::app
