// Small OpenGL helpers: 4x4 matrices, shader programs, buffers and colour maps.
#pragma once

#include <glad/gl.h>

#include <array>
#include <string>
#include <vector>

#include "fluidx/core/vec.hpp"

namespace fx::app {

struct Mat4 {
    std::array<float, 16> m{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};  // column-major
    float& operator()(int r, int c) { return m[c * 4 + r]; }
    float operator()(int r, int c) const { return m[c * 4 + r]; }
    Mat4 operator*(const Mat4& o) const;
    Vec3 transform_point(const Vec3& p) const;  // with perspective divide
    Mat4 inverse() const;
    static Mat4 ortho(float l, float r, float b, float t, float n, float f);
    static Mat4 perspective(float fovy, float aspect, float n, float f);
    static Mat4 look_at(const Vec3& eye, const Vec3& target, const Vec3& up);
};

// Compiles and links; throws std::runtime_error with the driver's log on failure.
GLuint make_program(const char* vertex_src, const char* fragment_src);
GLint uniform(GLuint program, const char* name);

// Named colour maps (viridis, inferno, coolwarm, gray, ocean), each a 256-entry RGB table.
const std::vector<std::string>& colormap_names();
std::array<float, 3> colormap(const std::string& name, float t);
bool colormap_is_diverging(const std::string& name);

}  // namespace fx::app
