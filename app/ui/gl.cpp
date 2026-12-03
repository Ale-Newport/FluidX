#include "app/ui/gl.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace fx::app {

Mat4 Mat4::operator*(const Mat4& o) const {
    Mat4 r;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            float s = 0;
            for (int k = 0; k < 4; ++k) s += (*this)(i, k) * o(k, j);
            r(i, j) = s;
        }
    return r;
}

Vec3 Mat4::transform_point(const Vec3& p) const {
    float v[4];
    for (int i = 0; i < 4; ++i) v[i] = (*this)(i, 0) * p[0] + (*this)(i, 1) * p[1] + (*this)(i, 2) * p[2] + (*this)(i, 3);
    float w = std::abs(v[3]) > 1e-12f ? v[3] : 1e-12f;
    return {v[0] / w, v[1] / w, v[2] / w};
}

Mat4 Mat4::inverse() const {
    // Gauss-Jordan with partial pivoting; the matrices here are well conditioned view/projection products.
    double a[4][8];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 8; ++j) a[i][j] = j < 4 ? (*this)(i, j) : (i == j - 4 ? 1.0 : 0.0);
    for (int c = 0; c < 4; ++c) {
        int piv = c;
        for (int r = c + 1; r < 4; ++r)
            if (std::abs(a[r][c]) > std::abs(a[piv][c])) piv = r;
        std::swap(a[c], a[piv]);
        double d = a[c][c];
        if (std::abs(d) < 1e-300) return Mat4{};
        for (double& x : a[c]) x /= d;
        for (int r = 0; r < 4; ++r) {
            if (r == c) continue;
            double f = a[r][c];
            for (int j = 0; j < 8; ++j) a[r][j] -= f * a[c][j];
        }
    }
    Mat4 out;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) out(i, j) = static_cast<float>(a[i][j + 4]);
    return out;
}

Mat4 Mat4::ortho(float l, float r, float b, float t, float n, float f) {
    Mat4 o;
    o(0, 0) = 2 / (r - l);
    o(1, 1) = 2 / (t - b);
    o(2, 2) = -2 / (f - n);
    o(0, 3) = -(r + l) / (r - l);
    o(1, 3) = -(t + b) / (t - b);
    o(2, 3) = -(f + n) / (f - n);
    return o;
}

Mat4 Mat4::perspective(float fovy, float aspect, float n, float f) {
    Mat4 p;
    float t = 1 / std::tan(fovy / 2);
    p.m.fill(0);
    p(0, 0) = t / aspect;
    p(1, 1) = t;
    p(2, 2) = (f + n) / (n - f);
    p(2, 3) = 2 * f * n / (n - f);
    p(3, 2) = -1;
    return p;
}

Mat4 Mat4::look_at(const Vec3& eye, const Vec3& target, const Vec3& up) {
    auto unit = [](const Vec3& v) { return v / std::max(length(v), Real(1e-12)); };
    Vec3 f = unit(target - eye), s = unit(cross(f, up)), u = cross(s, f);
    Mat4 v;
    for (int i = 0; i < 3; ++i) {
        v(0, i) = s[i];
        v(1, i) = u[i];
        v(2, i) = -f[i];
    }
    v(0, 3) = -dot(s, eye);
    v(1, 3) = -dot(u, eye);
    v(2, 3) = dot(f, eye);
    return v;
}

namespace {
GLuint compile(GLenum type, const char* src) {
    GLuint s = glCreateShader(type);
    const char* sources[] = {"#version 330 core\n", src};
    glShaderSource(s, 2, sources, nullptr);
    glCompileShader(s);
    GLint ok = 0;
    glGetShaderiv(s, GL_COMPILE_STATUS, &ok);
    if (!ok) {
        char log[4096];
        glGetShaderInfoLog(s, sizeof log, nullptr, log);
        glDeleteShader(s);
        throw std::runtime_error(std::string("shader compile error: ") + log);
    }
    return s;
}
}  // namespace

GLuint make_program(const char* vertex_src, const char* fragment_src) {
    GLuint vs = compile(GL_VERTEX_SHADER, vertex_src), fs = compile(GL_FRAGMENT_SHADER, fragment_src);
    GLuint p = glCreateProgram();
    glAttachShader(p, vs);
    glAttachShader(p, fs);
    glLinkProgram(p);
    glDeleteShader(vs);
    glDeleteShader(fs);
    GLint ok = 0;
    glGetProgramiv(p, GL_LINK_STATUS, &ok);
    if (!ok) {
        char log[4096];
        glGetProgramInfoLog(p, sizeof log, nullptr, log);
        glDeleteProgram(p);
        throw std::runtime_error(std::string("shader link error: ") + log);
    }
    return p;
}

GLint uniform(GLuint program, const char* name) { return glGetUniformLocation(program, name); }

namespace {
using RGB = std::array<float, 3>;
struct Map {
    std::string name;
    std::vector<RGB> stops;  // evenly spaced, sRGB 0..255
    bool diverging;
};
const std::vector<Map>& maps() {
    // Control points sampled from the published maps (matplotlib viridis/inferno, Moreland's cool-warm).
    static const std::vector<Map> m = {
        {"viridis",
         {{68, 1, 84},
          {71, 45, 123},
          {59, 82, 139},
          {44, 114, 142},
          {33, 145, 140},
          {40, 174, 128},
          {94, 201, 98},
          {173, 220, 48},
          {253, 231, 37}},
         false},
        {"inferno",
         {{0, 0, 4},
          {31, 12, 72},
          {85, 15, 109},
          {136, 34, 106},
          {186, 54, 85},
          {227, 89, 51},
          {249, 142, 9},
          {248, 201, 50},
          {252, 255, 164}},
         false},
        {"coolwarm",
         {{59, 76, 192},
          {98, 130, 234},
          {141, 176, 254},
          {184, 208, 249},
          {221, 221, 221},
          {245, 196, 173},
          {244, 154, 123},
          {222, 96, 77},
          {180, 4, 38}},
         true},
        {"ocean", {{18, 56, 120}, {22, 92, 165}, {44, 140, 200}, {110, 190, 225}, {205, 235, 248}}, false},
        {"gray", {{0, 0, 0}, {255, 255, 255}}, false},
    };
    return m;
}
const Map& find(const std::string& name) {
    for (const Map& m : maps())
        if (m.name == name) return m;
    return maps()[0];
}
}  // namespace

const std::vector<std::string>& colormap_names() {
    static const std::vector<std::string> names = [] {
        std::vector<std::string> n;
        for (const Map& m : maps()) n.push_back(m.name);
        return n;
    }();
    return names;
}

RGB colormap(const std::string& name, float t) {
    const Map& m = find(name);
    if (!(t >= 0)) t = 0;  // also NaN
    t = std::min(t, 1.0f) * static_cast<float>(m.stops.size() - 1);
    std::size_t i = std::min(static_cast<std::size_t>(t), m.stops.size() - 2);
    float f = t - static_cast<float>(i);
    RGB c;
    for (int k = 0; k < 3; ++k) c[k] = ((1 - f) * m.stops[i][k] + f * m.stops[i + 1][k]) / 255.0f;
    return c;
}

bool colormap_is_diverging(const std::string& name) { return find(name).diverging; }

}  // namespace fx::app
