// Draws a simulation frame into an offscreen framebuffer: particles, scalar fields (2D maps,
// 3D volumes or slices), solids, streamlines and the domain. OpenGL 3.3 core; rendering only.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "app/core/sim_runner.hpp"
#include "app/ui/gl.hpp"

namespace fx::app {

struct Camera {
    int dim = 2;
    // 2D: world point at the image centre and pixels per metre.
    Vec3 center{};
    float zoom = 400;
    // 3D: orbit around target.
    Vec3 target{};
    float distance = 3, yaw = 0.7f, pitch = 0.35f, fov = 0.8f;

    void fit(const Vec3& lo, const Vec3& hi, int width, int height, int dimension);
    Vec3 eye() const;
    Mat4 view_proj(int width, int height) const;
    // Pixel coordinates (origin top-left) of a world point, and back (2D only).
    Vec2 to_screen(const Vec3& p, int width, int height) const;
    Vec3 to_world(const Vec2& px, int width, int height) const;
};

struct ViewSettings {
    std::string field;  // field to show ("" = none)
    std::string colormap = "viridis";
    float lo = 0, hi = 1;          // value range mapped to the colour map
    std::string particle_channel;  // scalar to colour particles by ("" = material colours)
    std::string particle_colormap = "ocean";
    float particle_lo = 0, particle_hi = 1;
    float point_scale = 1;
    bool show_particles = true, show_field = true, show_solids = true, show_streamlines = true, show_domain = true;
    std::string mask_field;  // e.g. "level set": draw the field only where this is negative (liquid)
    // 3D fields
    bool volume = true;  // false: a slice
    float opacity = 0.6f;
    int slice_axis = 2;
    float slice = 0.5f;  // fraction along the axis
};

class Renderer {
public:
    Renderer() = default;
    ~Renderer();
    Renderer(const Renderer&) = delete;
    Renderer& operator=(const Renderer&) = delete;

    void init();  // needs a current GL context; throws on shader errors
    void render(const Frame& f, const SceneSetup& setup, const ViewSettings& vs, const Camera& cam, int width, int height);
    GLuint texture() const { return color_; }
    int width() const { return w_; }
    int height() const { return h_; }
    // RGBA8 pixels of the last render, top row first.
    std::vector<std::uint8_t> read_rgba() const;

private:
    void ensure_target(int w, int h);
    void upload_colormap(GLuint tex, const std::string& name);
    void draw_field2d(const FieldGrid& g, const FieldGrid* mask, const ViewSettings& vs, const Mat4& vp);
    void draw_field3d(const FieldGrid& g, const ViewSettings& vs, const Camera& cam, const Mat4& vp);
    void draw_particles(const ParticleSet& p, const ViewSettings& vs, const Camera& cam, const Mat4& vp, int dim);
    void draw_solids2d(const std::vector<Shape>& solids, const SceneSetup& st, const Mat4& vp);
    void draw_solids3d(const std::vector<Shape>& solids, const Camera& cam, const Mat4& vp);
    void draw_lines(const std::vector<float>& xyz, const std::array<float, 4>& color, const Mat4& vp, GLenum mode);

    GLuint fbo_ = 0, color_ = 0, depth_ = 0;
    int w_ = 0, h_ = 0;
    GLuint quad_vao_ = 0, quad_vbo_ = 0, vao_ = 0, vbo_ = 0, vbo2_ = 0;
    GLuint p_field2d_ = 0, p_points_ = 0, p_lines_ = 0, p_mesh_ = 0, p_volume_ = 0, p_slice_ = 0, p_sdf_ = 0;
    GLuint t_field_ = 0, t_mask_ = 0, t_field3d_ = 0, t_cmap_ = 0, t_pcmap_ = 0, t_sdf_ = 0;
    std::string cmap_name_, pcmap_name_;
    // Caches keyed on content so unchanged data is not re-uploaded every UI frame.
    const void* field_key_ = nullptr;
    const void* mask_key_ = nullptr;
    const void* field3d_key_ = nullptr;
    std::uint64_t solids_hash_ = 0;
    std::array<float, 4> sdf_rect_{};  // world x0, y0, x1, y1 of the solid distance texture
    std::vector<float> solid_mesh_;    // xyz + normal per vertex
    std::uint64_t solid_mesh_hash_ = 1;
};

// Triangulated surface of a solid for 3D drawing: 6 floats per vertex (position, normal).
void append_shape_mesh(const Shape& s, std::vector<float>& out);

}  // namespace fx::app
