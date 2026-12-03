// Image files for screenshots and video frames (stb_image_write).
#pragma once

#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

namespace fx::app {

// rgba: width*height*4 bytes, top row first. Throws std::runtime_error if the file cannot be written.
void write_png(const std::string& path, const std::vector<std::uint8_t>& rgba, int width, int height);
// Baseline JPEG in memory (video frames); quality 1-100.
std::vector<std::uint8_t> encode_jpeg(const std::vector<std::uint8_t>& rgba, int width, int height, int quality = 90);

// Motion-JPEG AVI (plays in VLC, ffmpeg and most editors). Frames are JPEG images of the given size.
class AviWriter {
public:
    AviWriter(const std::string& path, int width, int height, int fps);  // throws if the file cannot be created
    ~AviWriter();                                                        // finishes the file if close() was not called
    AviWriter(const AviWriter&) = delete;
    AviWriter& operator=(const AviWriter&) = delete;
    void add_frame(const std::vector<std::uint8_t>& jpeg);
    void close();  // writes the index and the final sizes
    int frames() const { return static_cast<int>(index_.size()); }
    static constexpr std::streamoff kMaxBytes = 2'000'000'000;  // add_frame throws std::length_error beyond this

private:
    std::ofstream out_;

    std::uint32_t max_frame_ = 0;
    std::streamoff movi_ = 0;                                     // position of the 'movi' list type, where index offsets count from
    std::vector<std::pair<std::uint32_t, std::uint32_t>> index_;  // (offset, size)
};

}  // namespace fx::app
