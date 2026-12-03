// Image files for screenshots and video frames (stb_image_write).
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace fx::app {

// rgba: width*height*4 bytes, top row first. Throws std::runtime_error if the file cannot be written.
void write_png(const std::string& path, const std::vector<std::uint8_t>& rgba, int width, int height);
// Baseline JPEG in memory (video frames); quality 1-100.
std::vector<std::uint8_t> encode_jpeg(const std::vector<std::uint8_t>& rgba, int width, int height, int quality = 90);

}  // namespace fx::app
