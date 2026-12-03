#include "app/ui/renderer.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <numbers>

namespace fx::app {

namespace {

Vec3 unit(const Vec3& v) {
    Real l = length(v);
    return l > 0 ? v / l : Vec3{0, 0, 1};
}

constexpr float kNoData = 1e30f;  // uploaded in place of NaN/inf; shaders discard it

// ------------------------------------------------------------------ shaders
const char* kQuadVS = R"(
layout(location = 0) in vec2 a_uv;
uniform mat4 u_vp;
uniform vec4 u_rect;
out vec2 v_uv;
void main() {
    v_uv = a_uv;
    gl_Position = u_vp * vec4(mix(u_rect.x, u_rect.z, a_uv.x), mix(u_rect.y, u_rect.w, a_uv.y), 0.0, 1.0);
})";

const char* kField2dFS = R"(
in vec2 v_uv;
uniform sampler2D u_field;
uniform sampler2D u_mask;
uniform sampler2D u_cmap;
uniform vec2 u_range;
uniform int u_use_mask;
out vec4 o_color;
void main() {
    float v = texture(u_field, v_uv).r;
    if (v > 1e29) discard;
    if (u_use_mask == 1 && texture(u_mask, v_uv).r > 0.0) discard;
    float t = clamp((v - u_range.x) / max(u_range.y - u_range.x, 1e-30), 0.0, 1.0);
    o_color = vec4(texture(u_cmap, vec2(t, 0.5)).rgb, 1.0);
})";

const char* kSdfFS = R"(
in vec2 v_uv;
uniform sampler2D u_sdf;
out vec4 o_color;
void main() {
    float d = texture(u_sdf, v_uv).r;
    float w = max(fwidth(d), 1e-6);
    float alpha = clamp(0.5 - d / w, 0.0, 1.0);
    if (alpha <= 0.0) discard;
    float edge = clamp(1.0 - abs(d) / (1.5 * w), 0.0, 1.0);
    o_color = vec4(mix(vec3(0.40, 0.43, 0.48), vec3(0.85, 0.87, 0.90), edge), alpha);
})";

const char* kPointsVS = R"(
layout(location = 0) in vec3 a_pos;
layout(location = 1) in float a_val;
uniform mat4 u_view;
uniform mat4 u_proj;
uniform float u_diameter;    // world units
uniform float u_proj_scale;  // pixels per world unit at distance 1 (3D) or per world unit (2D)
uniform int u_3d;
out float v_val;
void main() {
    vec4 p = u_view * vec4(a_pos, 1.0);
    gl_Position = u_proj * p;
    float px = u_3d == 1 ? u_diameter * u_proj_scale / max(-p.z, 1e-4) : u_diameter * u_proj_scale;
    gl_PointSize = max(px, 1.5);
    v_val = a_val;
})";

const char* kPointsFS = R"(
in float v_val;
uniform sampler2D u_cmap;
uniform vec2 u_range;
uniform int u_material;
uniform vec3 u_palette[32];
uniform int u_3d;
out vec4 o_color;
void main() {
    vec2 c = gl_PointCoord * 2.0 - 1.0;
    float r2 = dot(c, c);
    if (r2 > 1.0) discard;
    vec3 base = u_material == 1 ? u_palette[clamp(int(v_val + 0.5), 0, 31)]
                                : texture(u_cmap, vec2(clamp((v_val - u_range.x) / max(u_range.y - u_range.x, 1e-30), 0.0, 1.0), 0.5)).rgb;
    float z = sqrt(1.0 - r2);
    float shade = u_3d == 1 ? 0.35 + 0.65 * max(dot(vec3(c.x, -c.y, z), normalize(vec3(0.4, 0.6, 1.0))), 0.0)
                            : 0.82 + 0.18 * z;
    o_color = vec4(base * shade, 1.0);
})";

const char* kLinesVS = R"(
layout(location = 0) in vec3 a_pos;
uniform mat4 u_vp;
void main() { gl_Position = u_vp * vec4(a_pos, 1.0); })";

const char* kLinesFS = R"(
uniform vec4 u_color;
out vec4 o_color;
void main() { o_color = u_color; })";

const char* kMeshVS = R"(
layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec3 a_n;
uniform mat4 u_vp;
out vec3 v_n;
out vec3 v_p;
void main() { v_n = a_n; v_p = a_pos; gl_Position = u_vp * vec4(a_pos, 1.0); })";

const char* kMeshFS = R"(
in vec3 v_n;
in vec3 v_p;
uniform vec3 u_eye;
out vec4 o_color;
void main() {
    vec3 n = normalize(v_n);
    vec3 l = normalize(u_eye - v_p);
    float d = abs(dot(n, l));
    o_color = vec4(vec3(0.56, 0.58, 0.62) * (0.35 + 0.65 * d), 1.0);
})";

const char* kFullscreenVS = R"(
layout(location = 0) in vec2 a_uv;
out vec2 v_ndc;
void main() { v_ndc = a_uv * 2.0 - 1.0; gl_Position = vec4(v_ndc, 0.0, 1.0); })";

const char* kVolumeFS = R"(
in vec2 v_ndc;
uniform mat4 u_inv_vp;
uniform vec3 u_lo;
uniform vec3 u_hi;
uniform sampler3D u_vol;
uniform sampler2D u_cmap;
uniform vec2 u_range;
uniform float u_opacity;
uniform int u_diverging;
out vec4 o_color;
void main() {
    vec4 a = u_inv_vp * vec4(v_ndc, -1.0, 1.0);
    vec4 b = u_inv_vp * vec4(v_ndc, 1.0, 1.0);
    vec3 ro = a.xyz / a.w;
    vec3 rd = normalize(b.xyz / b.w - ro);
    vec3 inv = 1.0 / rd;
    vec3 t0 = (u_lo - ro) * inv, t1 = (u_hi - ro) * inv;
    vec3 tmin = min(t0, t1), tmax = max(t0, t1);
    float tn = max(max(tmin.x, tmin.y), max(tmin.z, 0.0));
    float tf = min(min(tmax.x, tmax.y), tmax.z);
    if (tf <= tn) discard;
    const int N = 256;
    float dt = length(u_hi - u_lo) / float(N);
    vec4 acc = vec4(0.0);
    for (int i = 0; i < N; ++i) {
        float t = tn + (float(i) + 0.5) * dt;
        if (t > tf || acc.a > 0.97) break;
        vec3 p = ro + rd * t;
        float v = texture(u_vol, (p - u_lo) / (u_hi - u_lo)).r;
        if (v > 1e29) continue;
        float s = clamp((v - u_range.x) / max(u_range.y - u_range.x, 1e-30), 0.0, 1.0);
        float w = u_diverging == 1 ? abs(s - 0.5) * 2.0 : s;
        float alpha = 1.0 - pow(1.0 - clamp(w * w * u_opacity, 0.0, 0.99), dt * 60.0 / length(u_hi - u_lo));
        vec3 c = texture(u_cmap, vec2(s, 0.5)).rgb;
        acc.rgb += (1.0 - acc.a) * alpha * c;
        acc.a += (1.0 - acc.a) * alpha;
    }
    if (acc.a < 0.003) discard;
    o_color = acc;  // premultiplied
})";

const char* kSliceVS = R"(
layout(location = 0) in vec2 a_uv;
uniform mat4 u_vp;
uniform vec3 u_lo;
uniform vec3 u_hi;
uniform int u_axis;
uniform float u_s;
out vec3 v_tex;
void main() {
    vec3 t = u_axis == 0 ? vec3(u_s, a_uv.x, a_uv.y) : (u_axis == 1 ? vec3(a_uv.x, u_s, a_uv.y) : vec3(a_uv.x, a_uv.y, u_s));
    v_tex = t;
    gl_Position = u_vp * vec4(mix(u_lo, u_hi, t), 1.0);
})";

const char* kSliceFS = R"(
in vec3 v_tex;
uniform sampler3D u_vol;
uniform sampler2D u_cmap;
uniform vec2 u_range;
out vec4 o_color;
void main() {
    float v = texture(u_vol, v_tex).r;
    if (v > 1e29) discard;
    float s = clamp((v - u_range.x) / max(u_range.y - u_range.x, 1e-30), 0.0, 1.0);
    o_color = vec4(texture(u_cmap, vec2(s, 0.5)).rgb, 1.0);
})";

std::vector<float> clean(const std::vector<Real>& v) {
    std::vector<float> out(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) out[i] = std::isfinite(v[i]) ? static_cast<float>(v[i]) : kNoData;
    return out;
}

void set_mat(GLuint p, const char* name, const Mat4& m) { glUniformMatrix4fv(uniform(p, name), 1, GL_FALSE, m.m.data()); }

void tex_params(GLenum target, GLint filter, GLint wrap) {
    glTexParameteri(target, GL_TEXTURE_MIN_FILTER, filter);
    glTexParameteri(target, GL_TEXTURE_MAG_FILTER, filter);
    glTexParameteri(target, GL_TEXTURE_WRAP_S, wrap);
    glTexParameteri(target, GL_TEXTURE_WRAP_T, wrap);
    if (target == GL_TEXTURE_3D) glTexParameteri(target, GL_TEXTURE_WRAP_R, wrap);
}

std::uint64_t fnv(std::uint64_t h, const void* data, std::size_t n) {
    const auto* b = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < n; ++i) h = (h ^ b[i]) * 1099511628211ull;
    return h;
}

std::uint64_t hash_solids(const std::vector<Shape>& solids) {
    std::uint64_t h = 1469598103934665603ull;
    for (const Shape& s : solids) {
        h = fnv(h, &s.kind, sizeof s.kind);
        h = fnv(h, &s.position, sizeof s.position);
        h = fnv(h, &s.rotation, sizeof s.rotation);
        h = fnv(h, &s.half_extents, sizeof s.half_extents);
        h = fnv(h, &s.radius, sizeof s.radius);
        const void* ptrs[] = {s.mesh.get(), s.heightfield.get()};
        h = fnv(h, ptrs, sizeof ptrs);
        if (!s.polygon.empty()) h = fnv(h, s.polygon.data(), s.polygon.size() * sizeof(Vec2));
    }
    return h;
}

void push_vertex(std::vector<float>& out, const Vec3& p, const Vec3& n) {
    out.insert(out.end(), {static_cast<float>(p[0]), static_cast<float>(p[1]), static_cast<float>(p[2]), static_cast<float>(n[0]),
                           static_cast<float>(n[1]), static_cast<float>(n[2])});
}

void push_tri(std::vector<float>& out, const Vec3& a, const Vec3& b, const Vec3& c) {
    Vec3 n = unit(cross(b - a, c - a));
    push_vertex(out, a, n);
    push_vertex(out, b, n);
    push_vertex(out, c, n);
}

}  // namespace

// ------------------------------------------------------------------ camera
void Camera::fit(const Vec3& lo, const Vec3& hi, int width, int height, int dimension) {
    dim = dimension;
    Vec3 c = (lo + hi) * Real(0.5), size = hi - lo;
    if (dim == 2) {
        center = c;
        zoom = 0.9f * std::min(width / std::max(static_cast<float>(size[0]), 1e-6f), height / std::max(static_cast<float>(size[1]), 1e-6f));
    } else {
        target = c;
        distance = 1.6f * static_cast<float>(length(size));
        yaw = 0.7f;
        pitch = 0.35f;
    }
}

Vec3 Camera::eye() const {
    return target + Vec3{std::cos(pitch) * std::sin(yaw), std::sin(pitch), std::cos(pitch) * std::cos(yaw)} * distance;
}

Mat4 Camera::view_proj(int width, int height) const {
    float aspect = static_cast<float>(width) / std::max(height, 1);
    if (dim == 2) {
        float hw = width / (2 * zoom), hh = height / (2 * zoom);
        return Mat4::ortho(center[0] - hw, center[0] + hw, center[1] - hh, center[1] + hh, -10, 10);
    }
    return Mat4::perspective(fov, aspect, distance * 0.01f, distance * 10) * Mat4::look_at(eye(), target, {0, 1, 0});
}

Vec2 Camera::to_screen(const Vec3& p, int width, int height) const {
    Vec3 n = view_proj(width, height).transform_point(p);
    return {(n[0] * 0.5f + 0.5f) * width, (0.5f - n[1] * 0.5f) * height};
}

Vec3 Camera::to_world(const Vec2& px, int width, int height) const {
    return {center[0] + (px[0] - width * 0.5f) / zoom, center[1] - (px[1] - height * 0.5f) / zoom, 0};
}

// ------------------------------------------------------------------ meshes for 3D solids
void append_shape_mesh(const Shape& s, std::vector<float>& out) {
    auto world = [&](const Vec3& local) { return s.position + s.rotation.rotate(local); };
    switch (s.kind) {
        case ShapeKind::Box: {
            const Vec3 e = s.half_extents;
            Vec3 c[8];
            for (int i = 0; i < 8; ++i) c[i] = world({(i & 1) ? e[0] : -e[0], (i & 2) ? e[1] : -e[1], (i & 4) ? e[2] : -e[2]});
            const int f[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
            for (const auto& q : f) {
                push_tri(out, c[q[0]], c[q[1]], c[q[2]]);
                push_tri(out, c[q[0]], c[q[2]], c[q[3]]);
            }
            break;
        }
        case ShapeKind::Sphere: {
            const int nu = 32, nv = 16;
            auto pt = [&](int i, int j) {
                double th = std::numbers::pi * j / nv, ph = 2 * std::numbers::pi * i / nu;
                Vec3 n{static_cast<Real>(std::sin(th) * std::cos(ph)), static_cast<Real>(std::cos(th)),
                       static_cast<Real>(std::sin(th) * std::sin(ph))};
                return n;
            };
            for (int j = 0; j < nv; ++j)
                for (int i = 0; i < nu; ++i) {
                    Vec3 n[4] = {pt(i, j), pt(i + 1, j), pt(i + 1, j + 1), pt(i, j + 1)};
                    int order[6] = {0, 2, 1, 0, 3, 2};
                    for (int k : order) push_vertex(out, s.position + n[k] * s.radius, n[k]);
                }
            break;
        }
        case ShapeKind::Mesh: {
            if (!s.mesh) break;
            for (const auto& t : s.mesh->triangles)
                push_tri(out, world(s.mesh->vertices[t[0]]), world(s.mesh->vertices[t[1]]), world(s.mesh->vertices[t[2]]));
            break;
        }
        case ShapeKind::Heightfield: {
            if (!s.heightfield) break;
            const Field<2>& f = s.heightfield->height;
            auto p = [&](int i, int k) { return Vec3{f.origin[0] + i * f.h, f.data[f.index({i, k})], f.origin[1] + k * f.h}; };
            for (int k = 0; k + 1 < f.n[1]; ++k)
                for (int i = 0; i + 1 < f.n[0]; ++i) {
                    push_tri(out, p(i, k), p(i, k + 1), p(i + 1, k));
                    push_tri(out, p(i + 1, k), p(i, k + 1), p(i + 1, k + 1));
                }
            break;
        }
        case ShapeKind::Polygon: {
            const auto& poly = s.polygon;
            if (poly.size() < 3) break;
            Real hz = s.half_extents[2];
            Vec2 cen{};
            for (const Vec2& v : poly) cen += v;
            cen /= static_cast<Real>(poly.size());
            for (std::size_t i = 0; i < poly.size(); ++i) {
                const Vec2 &a = poly[i], &b = poly[(i + 1) % poly.size()];
                Vec3 a0 = world({a[0], a[1], -hz}), a1 = world({a[0], a[1], hz}), b0 = world({b[0], b[1], -hz}),
                     b1 = world({b[0], b[1], hz});
                push_tri(out, a0, b0, b1);
                push_tri(out, a0, b1, a1);
                // Caps as a fan around the centroid (exact for star-shaped outlines such as airfoils).
                push_tri(out, world({cen[0], cen[1], hz}), a1, b1);
                push_tri(out, world({cen[0], cen[1], -hz}), b0, a0);
            }
            break;
        }
    }
}

// ------------------------------------------------------------------ renderer
Renderer::~Renderer() {
    if (!p_points_) return;  // never initialised (no context)
    GLuint textures[] = {color_, t_field_, t_mask_, t_field3d_, t_cmap_, t_pcmap_, t_sdf_};
    glDeleteTextures(7, textures);
    glDeleteRenderbuffers(1, &depth_);
    glDeleteFramebuffers(1, &fbo_);
    GLuint buffers[] = {quad_vbo_, vbo_, vbo2_};
    glDeleteBuffers(3, buffers);
    GLuint vaos[] = {quad_vao_, vao_};
    glDeleteVertexArrays(2, vaos);
    for (GLuint p : {p_field2d_, p_points_, p_lines_, p_mesh_, p_volume_, p_slice_, p_sdf_}) glDeleteProgram(p);
}

void Renderer::init() {
    p_field2d_ = make_program(kQuadVS, kField2dFS);
    p_sdf_ = make_program(kQuadVS, kSdfFS);
    p_points_ = make_program(kPointsVS, kPointsFS);
    p_lines_ = make_program(kLinesVS, kLinesFS);
    p_mesh_ = make_program(kMeshVS, kMeshFS);
    p_volume_ = make_program(kFullscreenVS, kVolumeFS);
    p_slice_ = make_program(kSliceVS, kSliceFS);

    const float quad[] = {0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 1};
    glGenVertexArrays(1, &quad_vao_);
    glGenBuffers(1, &quad_vbo_);
    glBindVertexArray(quad_vao_);
    glBindBuffer(GL_ARRAY_BUFFER, quad_vbo_);
    glBufferData(GL_ARRAY_BUFFER, sizeof quad, quad, GL_STATIC_DRAW);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, nullptr);

    glGenVertexArrays(1, &vao_);
    glGenBuffers(1, &vbo_);
    glGenBuffers(1, &vbo2_);
    glBindVertexArray(0);

    GLuint* texs[] = {&t_field_, &t_mask_, &t_field3d_, &t_cmap_, &t_pcmap_, &t_sdf_};
    for (GLuint* t : texs) glGenTextures(1, t);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glPixelStorei(GL_PACK_ALIGNMENT, 1);
    // The 2D field shader always has its mask sampler bound; give it storage until a scene supplies a mask.
    const float zero = 0;
    glBindTexture(GL_TEXTURE_2D, t_mask_);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, 1, 1, 0, GL_RED, GL_FLOAT, &zero);
    tex_params(GL_TEXTURE_2D, GL_NEAREST, GL_CLAMP_TO_EDGE);
}

void Renderer::ensure_target(int w, int h) {
    w = std::max(w, 1);
    h = std::max(h, 1);
    if (w == w_ && h == h_ && fbo_) return;
    if (!fbo_) {
        glGenFramebuffers(1, &fbo_);
        glGenTextures(1, &color_);
        glGenRenderbuffers(1, &depth_);
    }
    w_ = w;
    h_ = h;
    glBindTexture(GL_TEXTURE_2D, color_);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
    tex_params(GL_TEXTURE_2D, GL_LINEAR, GL_CLAMP_TO_EDGE);
    glBindRenderbuffer(GL_RENDERBUFFER, depth_);
    glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH_COMPONENT24, w, h);
    glBindFramebuffer(GL_FRAMEBUFFER, fbo_);
    glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, color_, 0);
    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, depth_);
}

void Renderer::upload_colormap(GLuint tex, const std::string& name) {
    std::vector<float> lut(256 * 3);
    for (int i = 0; i < 256; ++i) {
        auto c = colormap(name, i / 255.0f);
        for (int k = 0; k < 3; ++k) lut[i * 3 + k] = c[k];
    }
    glBindTexture(GL_TEXTURE_2D, tex);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB32F, 256, 1, 0, GL_RGB, GL_FLOAT, lut.data());
    tex_params(GL_TEXTURE_2D, GL_LINEAR, GL_CLAMP_TO_EDGE);
}

void Renderer::render(const Frame& f, const SceneSetup& setup, const ViewSettings& vs, const Camera& cam, int width, int height) {
    ensure_target(width, height);
    glBindFramebuffer(GL_FRAMEBUFFER, fbo_);
    glViewport(0, 0, w_, h_);
    glClearColor(0.105f, 0.118f, 0.137f, 1);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
    if (cmap_name_ != vs.colormap) upload_colormap(t_cmap_, cmap_name_ = vs.colormap);
    if (pcmap_name_ != vs.particle_colormap) upload_colormap(t_pcmap_, pcmap_name_ = vs.particle_colormap);

    const Mat4 vp = cam.view_proj(w_, h_);
    const FieldGrid* field = nullptr;
    const FieldGrid* mask = nullptr;
    for (const FieldGrid& g : f.fields) {
        if (g.name == vs.field) field = &g;
        if (!vs.mask_field.empty() && g.name == vs.mask_field) mask = &g;
    }

    if (f.dim == 2) {
        glDisable(GL_DEPTH_TEST);
        glEnable(GL_BLEND);
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
        if (vs.show_field && field) draw_field2d(*field, mask, vs, vp);
        if (vs.show_particles)
            for (const ParticleSet& p : f.particles) draw_particles(p, vs, cam, vp, 2);
        if (vs.show_solids) draw_solids2d(f.solids, setup, vp);
    } else {
        glEnable(GL_DEPTH_TEST);
        glDisable(GL_BLEND);
        if (vs.show_solids) draw_solids3d(f.solids, cam, vp);
        if (vs.show_particles)
            for (const ParticleSet& p : f.particles) draw_particles(p, vs, cam, vp, 3);
        if (vs.show_field && field) draw_field3d(*field, vs, cam, vp);
    }

    glDisable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    if (vs.show_streamlines && !f.streamlines.empty()) {
        std::vector<float> seg;
        for (const auto& line : f.streamlines)
            for (std::size_t i = 0; i + 1 < line.size(); ++i)
                for (const Vec3* p : {&line[i], &line[i + 1]}) seg.insert(seg.end(), {(*p)[0], (*p)[1], (*p)[2]});
        draw_lines(seg, {1, 1, 1, 0.85f}, vp, GL_LINES);
    }
    if (vs.show_domain) {
        const Vec3 &lo = setup.domain_min, &hi = setup.domain_max;
        std::vector<float> box;
        if (f.dim == 2) {
            box = {lo[0], lo[1], 0, hi[0], lo[1], 0, hi[0], lo[1], 0, hi[0], hi[1], 0,
                   hi[0], hi[1], 0, lo[0], hi[1], 0, lo[0], hi[1], 0, lo[0], lo[1], 0};
        } else {
            for (int e = 0; e < 12; ++e) {  // the 12 edges of the box
                int axis = e / 4, a = (axis + 1) % 3, b = (axis + 2) % 3;
                for (int end = 0; end < 2; ++end) {
                    Vec3 p;
                    p[axis] = end ? hi[axis] : lo[axis];
                    p[a] = (e & 1) ? hi[a] : lo[a];
                    p[b] = (e & 2) ? hi[b] : lo[b];
                    box.insert(box.end(), {p[0], p[1], p[2]});
                }
            }
        }
        draw_lines(box, {0.55f, 0.6f, 0.68f, 0.8f}, vp, GL_LINES);
    }
    glBindVertexArray(0);
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
}

void Renderer::draw_field2d(const FieldGrid& g, const FieldGrid* mask, const ViewSettings& vs, const Mat4& vp) {
    if (g.data.empty()) return;
    // Snapshots are immutable, so the data pointer identifies the content.
    if (field_key_ != g.data.data()) {
        auto data = clean(g.data);
        glBindTexture(GL_TEXTURE_2D, t_field_);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, g.n[0], g.n[1], 0, GL_RED, GL_FLOAT, data.data());
        tex_params(GL_TEXTURE_2D, GL_LINEAR, GL_CLAMP_TO_EDGE);
        field_key_ = g.data.data();
    }
    bool use_mask = mask && mask->n == g.n && !mask->data.empty();
    if (use_mask && mask_key_ != mask->data.data()) {
        auto data = clean(mask->data);
        glBindTexture(GL_TEXTURE_2D, t_mask_);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, mask->n[0], mask->n[1], 0, GL_RED, GL_FLOAT, data.data());
        tex_params(GL_TEXTURE_2D, GL_LINEAR, GL_CLAMP_TO_EDGE);
        mask_key_ = mask->data.data();
    }
    glUseProgram(p_field2d_);
    set_mat(p_field2d_, "u_vp", vp);
    float x0 = g.origin[0] - g.h / 2, y0 = g.origin[1] - g.h / 2;
    glUniform4f(uniform(p_field2d_, "u_rect"), x0, y0, x0 + g.n[0] * g.h, y0 + g.n[1] * g.h);
    glUniform2f(uniform(p_field2d_, "u_range"), vs.lo, vs.hi);
    glUniform1i(uniform(p_field2d_, "u_use_mask"), use_mask ? 1 : 0);
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, t_field_);
    glUniform1i(uniform(p_field2d_, "u_field"), 0);
    glActiveTexture(GL_TEXTURE1);
    glBindTexture(GL_TEXTURE_2D, t_mask_);
    glUniform1i(uniform(p_field2d_, "u_mask"), 1);
    glActiveTexture(GL_TEXTURE2);
    glBindTexture(GL_TEXTURE_2D, t_cmap_);
    glUniform1i(uniform(p_field2d_, "u_cmap"), 2);
    glBindVertexArray(quad_vao_);
    glDrawArrays(GL_TRIANGLES, 0, 6);
    glActiveTexture(GL_TEXTURE0);
}

void Renderer::draw_field3d(const FieldGrid& g, const ViewSettings& vs, const Camera& cam, const Mat4& vp) {
    if (g.data.empty()) return;
    if (field3d_key_ != g.data.data()) {
        auto data = clean(g.data);
        glBindTexture(GL_TEXTURE_3D, t_field3d_);
        glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, g.n[0], g.n[1], g.n[2], 0, GL_RED, GL_FLOAT, data.data());
        tex_params(GL_TEXTURE_3D, GL_LINEAR, GL_CLAMP_TO_EDGE);
        field3d_key_ = g.data.data();
    }
    float lo[3], hi[3];
    for (int a = 0; a < 3; ++a) {
        lo[a] = g.origin[a] - g.h / 2;
        hi[a] = lo[a] + g.n[a] * g.h;
    }
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_3D, t_field3d_);
    glActiveTexture(GL_TEXTURE1);
    glBindTexture(GL_TEXTURE_2D, t_cmap_);
    glActiveTexture(GL_TEXTURE0);
    if (vs.volume) {
        glDisable(GL_DEPTH_TEST);
        glEnable(GL_BLEND);
        glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
        glUseProgram(p_volume_);
        set_mat(p_volume_, "u_inv_vp", vp.inverse());
        glUniform3fv(uniform(p_volume_, "u_lo"), 1, lo);
        glUniform3fv(uniform(p_volume_, "u_hi"), 1, hi);
        glUniform1i(uniform(p_volume_, "u_vol"), 0);
        glUniform1i(uniform(p_volume_, "u_cmap"), 1);
        glUniform2f(uniform(p_volume_, "u_range"), vs.lo, vs.hi);
        glUniform1f(uniform(p_volume_, "u_opacity"), vs.opacity);
        glUniform1i(uniform(p_volume_, "u_diverging"), colormap_is_diverging(vs.colormap) ? 1 : 0);
        glBindVertexArray(quad_vao_);
        glDrawArrays(GL_TRIANGLES, 0, 6);
        glEnable(GL_DEPTH_TEST);
        glDisable(GL_BLEND);
    } else {
        glUseProgram(p_slice_);
        set_mat(p_slice_, "u_vp", vp);
        glUniform3fv(uniform(p_slice_, "u_lo"), 1, lo);
        glUniform3fv(uniform(p_slice_, "u_hi"), 1, hi);
        glUniform1i(uniform(p_slice_, "u_axis"), std::clamp(vs.slice_axis, 0, 2));
        glUniform1f(uniform(p_slice_, "u_s"), std::clamp(vs.slice, 0.0f, 1.0f));
        glUniform1i(uniform(p_slice_, "u_vol"), 0);
        glUniform1i(uniform(p_slice_, "u_cmap"), 1);
        glUniform2f(uniform(p_slice_, "u_range"), vs.lo, vs.hi);
        glBindVertexArray(quad_vao_);
        glDrawArrays(GL_TRIANGLES, 0, 6);
    }
    (void)cam;
}

void Renderer::draw_particles(const ParticleSet& p, const ViewSettings& vs, const Camera& cam, const Mat4& vp, int dim) {
    std::size_t n = p.count();
    if (n == 0) return;
    const std::vector<Real>* channel = nullptr;
    for (std::size_t k = 0; k < p.scalar_names.size(); ++k)
        if (p.scalar_names[k] == vs.particle_channel) channel = &p.scalars[k];
    bool material = !channel && !p.material.empty() && !p.palette.empty();
    std::vector<float> data(n * 4);
    for (std::size_t i = 0; i < n; ++i) {
        for (int a = 0; a < 3; ++a) data[i * 4 + a] = a < p.dim ? static_cast<float>(p.positions[i * p.dim + a]) : 0.0f;
        data[i * 4 + 3] = channel ? static_cast<float>((*channel)[i]) : material ? p.material[i] : 0.0f;
    }
    glBindVertexArray(vao_);
    glBindBuffer(GL_ARRAY_BUFFER, vbo_);
    glBufferData(GL_ARRAY_BUFFER, static_cast<GLsizeiptr>(data.size() * sizeof(float)), data.data(), GL_STREAM_DRAW);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 16, nullptr);
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 1, GL_FLOAT, GL_FALSE, 16, reinterpret_cast<void*>(12));

    glEnable(GL_PROGRAM_POINT_SIZE);
    glUseProgram(p_points_);
    Mat4 view, proj = vp;
    float scale = cam.zoom;
    if (dim == 3) {
        view = Mat4::look_at(cam.eye(), cam.target, {0, 1, 0});
        proj = Mat4::perspective(cam.fov, static_cast<float>(w_) / std::max(h_, 1), cam.distance * 0.01f, cam.distance * 10);
        scale = h_ / (2 * std::tan(cam.fov / 2));
    }
    set_mat(p_points_, "u_view", view);
    set_mat(p_points_, "u_proj", proj);
    glUniform1f(uniform(p_points_, "u_diameter"), 2 * p.radius * vs.point_scale);
    glUniform1f(uniform(p_points_, "u_proj_scale"), scale);
    glUniform1i(uniform(p_points_, "u_3d"), dim == 3 ? 1 : 0);
    glUniform1i(uniform(p_points_, "u_material"), material ? 1 : 0);
    glUniform2f(uniform(p_points_, "u_range"), vs.particle_lo, vs.particle_hi);
    std::vector<float> pal(32 * 3, 0.7f);
    for (std::size_t i = 0; i < p.palette.size() && i < 32; ++i)
        for (int k = 0; k < 3; ++k) pal[i * 3 + k] = p.palette[i][k];
    glUniform3fv(uniform(p_points_, "u_palette"), 32, pal.data());
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, t_pcmap_);
    glUniform1i(uniform(p_points_, "u_cmap"), 0);
    glDrawArrays(GL_POINTS, 0, static_cast<GLsizei>(n));
    glDisableVertexAttribArray(1);
}

void Renderer::draw_solids2d(const std::vector<Shape>& solids, const SceneSetup& st, const Mat4& vp) {
    if (solids.empty()) return;
    std::uint64_t h = hash_solids(solids);
    if (h != solids_hash_) {
        // Rasterise the distance to the nearest solid over the domain (plus a margin); the shader antialiases the edge.
        Vec3 lo = st.domain_min, hi = st.domain_max, size = hi - lo;
        lo = lo - size * Real(0.05);
        hi = hi + size * Real(0.05);
        size = hi - lo;
        int nx = 640, ny = std::max(8, static_cast<int>(nx * size[1] / size[0]));
        if (ny > 640) {
            ny = 640;
            nx = std::max(8, static_cast<int>(ny * size[0] / size[1]));
        }
        std::vector<float> d(static_cast<std::size_t>(nx) * ny);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                Vec2 p{lo[0] + (i + Real(0.5)) * size[0] / nx, lo[1] + (j + Real(0.5)) * size[1] / ny};
                Real best = 1e30f;
                for (const Shape& s : solids) best = std::min(best, s.sdf2(p));
                d[static_cast<std::size_t>(j) * nx + i] = static_cast<float>(best);
            }
        glBindTexture(GL_TEXTURE_2D, t_sdf_);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, nx, ny, 0, GL_RED, GL_FLOAT, d.data());
        tex_params(GL_TEXTURE_2D, GL_LINEAR, GL_CLAMP_TO_EDGE);
        sdf_rect_ = {static_cast<float>(lo[0]), static_cast<float>(lo[1]), static_cast<float>(hi[0]), static_cast<float>(hi[1])};
        solids_hash_ = h;
    }
    glUseProgram(p_sdf_);
    set_mat(p_sdf_, "u_vp", vp);
    glUniform4f(uniform(p_sdf_, "u_rect"), sdf_rect_[0], sdf_rect_[1], sdf_rect_[2], sdf_rect_[3]);
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, t_sdf_);
    glUniform1i(uniform(p_sdf_, "u_sdf"), 0);
    glBindVertexArray(quad_vao_);
    glDrawArrays(GL_TRIANGLES, 0, 6);
}

void Renderer::draw_solids3d(const std::vector<Shape>& solids, const Camera& cam, const Mat4& vp) {
    if (solids.empty()) return;
    std::uint64_t h = hash_solids(solids);
    if (h != solid_mesh_hash_) {
        solid_mesh_.clear();
        for (const Shape& s : solids) append_shape_mesh(s, solid_mesh_);
        glBindBuffer(GL_ARRAY_BUFFER, vbo2_);
        glBufferData(GL_ARRAY_BUFFER, static_cast<GLsizeiptr>(solid_mesh_.size() * sizeof(float)), solid_mesh_.data(), GL_DYNAMIC_DRAW);
        solid_mesh_hash_ = h;
    }
    if (solid_mesh_.empty()) return;
    glBindVertexArray(vao_);
    glBindBuffer(GL_ARRAY_BUFFER, vbo2_);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 24, nullptr);
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 24, reinterpret_cast<void*>(12));
    glUseProgram(p_mesh_);
    set_mat(p_mesh_, "u_vp", vp);
    Vec3 e = cam.eye();
    glUniform3f(uniform(p_mesh_, "u_eye"), e[0], e[1], e[2]);
    glDrawArrays(GL_TRIANGLES, 0, static_cast<GLsizei>(solid_mesh_.size() / 6));
    glDisableVertexAttribArray(1);
}

void Renderer::draw_lines(const std::vector<float>& xyz, const std::array<float, 4>& color, const Mat4& vp, GLenum mode) {
    if (xyz.empty()) return;
    glBindVertexArray(vao_);
    glBindBuffer(GL_ARRAY_BUFFER, vbo_);
    glBufferData(GL_ARRAY_BUFFER, static_cast<GLsizeiptr>(xyz.size() * sizeof(float)), xyz.data(), GL_STREAM_DRAW);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 12, nullptr);
    glUseProgram(p_lines_);
    set_mat(p_lines_, "u_vp", vp);
    glUniform4fv(uniform(p_lines_, "u_color"), 1, color.data());
    glDrawArrays(mode, 0, static_cast<GLsizei>(xyz.size() / 3));
}

std::vector<std::uint8_t> Renderer::read_rgba() const {
    std::vector<std::uint8_t> px(static_cast<std::size_t>(w_) * h_ * 4), out(px.size());
    if (!fbo_) return {};
    glBindFramebuffer(GL_FRAMEBUFFER, fbo_);
    glReadPixels(0, 0, w_, h_, GL_RGBA, GL_UNSIGNED_BYTE, px.data());
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
    std::size_t row = static_cast<std::size_t>(w_) * 4;
    for (int y = 0; y < h_; ++y) std::memcpy(&out[y * row], &px[(h_ - 1 - y) * row], row);
    return out;
}

}  // namespace fx::app
