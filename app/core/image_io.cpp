#include "app/core/image_io.hpp"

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

}  // namespace fx::app
