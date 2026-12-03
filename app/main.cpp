// fluidx-lab: the desktop laboratory (GLFW window, Dear ImGui interface, OpenGL rendering).
#include <glad/gl.h>
// glad must come before GLFW
#include <GLFW/glfw3.h>
#include <imgui.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>
#include <implot.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include "app/ui/lab.hpp"

namespace {

const char* kUsage = R"(FluidX laboratory

Usage: fluidx-lab [scene.json] [options]
  --backend B     cpu (default) or metal (lattice Boltzmann scenes on Apple GPUs)
  --play          start running immediately
  --scenes DIR    folder shown in the experiment gallery
  --size WxH      initial window size in points (default 1600x960)
  --output DIR    where screenshots, videos, exports and replays go (default ~/FluidX)

Scripted capture (documentation, smoke tests):
  --frames N      advance N frames after opening the scene
  --screenshot F  then save the whole window as a PNG
  --record-video F  record those frames of the window as an MJPEG AVI
  --quit          then exit
)";

std::vector<std::string> g_dropped;

void load_font(ImGuiIO& io, float pixel_scale) {
    // A system UI font where one is available; ImGui's built-in bitmap font otherwise.
    const char* candidates[] = {"/System/Library/Fonts/SFNS.ttf", "/System/Library/Fonts/Supplemental/Arial.ttf",
                                "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/TTF/DejaVuSans.ttf",
                                "C:\\Windows\\Fonts\\segoeui.ttf"};
    for (const char* path : candidates) {
        std::error_code ec;
        if (!std::filesystem::exists(path, ec)) continue;
        if (io.Fonts->AddFontFromFileTTF(path, 15.0f * pixel_scale)) {
            io.FontGlobalScale = 1.0f / pixel_scale;  // rasterised at native resolution, laid out in points
            return;
        }
    }
    io.Fonts->AddFontDefault();
}

void style() {
    ImGui::StyleColorsDark();
    ImGuiStyle& s = ImGui::GetStyle();
    s.WindowRounding = 0;
    s.FrameRounding = 4;
    s.GrabRounding = 4;
    s.TabRounding = 4;
    s.ChildRounding = 6;
    s.FramePadding = {8, 4};
    s.ItemSpacing = {8, 6};
    ImVec4* c = s.Colors;
    c[ImGuiCol_WindowBg] = {0.09f, 0.10f, 0.12f, 1};
    c[ImGuiCol_ChildBg] = {0.12f, 0.13f, 0.15f, 1};
    c[ImGuiCol_FrameBg] = {0.16f, 0.18f, 0.21f, 1};
    c[ImGuiCol_Button] = {0.18f, 0.35f, 0.55f, 1};
    c[ImGuiCol_ButtonHovered] = {0.24f, 0.45f, 0.70f, 1};
    c[ImGuiCol_Header] = {0.18f, 0.35f, 0.55f, 0.7f};
    c[ImGuiCol_Tab] = {0.14f, 0.16f, 0.19f, 1};
    c[ImGuiCol_TabSelected] = {0.18f, 0.35f, 0.55f, 1};
    c[ImGuiCol_TitleBgActive] = {0.12f, 0.14f, 0.17f, 1};
}

}  // namespace

int main(int argc, char** argv) {
    fx::app::LabOptions opt;
    int width = 1600, height = 960, script_frames = 0;
    std::string screenshot, video;
    bool quit_after = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= argc) {
                std::cerr << a << " needs a value\n" << kUsage;
                std::exit(2);
            }
            return argv[++i];
        };
        if (a == "--help" || a == "-h") {
            std::cout << kUsage;
            return 0;
        } else if (a == "--backend")
            opt.backend = value();
        else if (a == "--play")
            opt.play = true;
        else if (a == "--frames")
            script_frames = std::max(0, std::atoi(value().c_str()));
        else if (a == "--screenshot")
            screenshot = value();
        else if (a == "--record-video")
            video = value();
        else if (a == "--output")
            opt.output_dir = value();
        else if (a == "--quit")
            quit_after = true;
        else if (a == "--scenes")
            opt.scenes_dir = value();
        else if (a == "--size") {
            std::string v = value();
            if (std::sscanf(v.c_str(), "%dx%d", &width, &height) != 2 || width < 320 || height < 240) {
                std::cerr << "--size expects WxH, e.g. 1600x960\n";
                return 2;
            }
        } else if (!a.empty() && a[0] != '-')
            opt.scene = a;
        else {
            std::cerr << "unknown option " << a << "\n" << kUsage;
            return 2;
        }
    }
    std::error_code ec;
    opt.exe_dir = std::filesystem::absolute(argv[0], ec).parent_path().string();

    glfwSetErrorCallback([](int code, const char* msg) { std::fprintf(stderr, "GLFW error %d: %s\n", code, msg); });
    if (!glfwInit()) return 1;
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
    GLFWwindow* window = glfwCreateWindow(width, height, "FluidX", nullptr, nullptr);
    if (!window) {
        std::fprintf(stderr, "Could not create an OpenGL 3.3 window. FluidX needs a GPU driver with OpenGL 3.3 core.\n");
        glfwTerminate();
        return 1;
    }
    glfwMakeContextCurrent(window);
    glfwSwapInterval(1);
    if (!gladLoadGL(glfwGetProcAddress)) {
        std::fprintf(stderr, "Could not load OpenGL functions\n");
        return 1;
    }
    glfwSetDropCallback(window, [](GLFWwindow*, int count, const char** paths) {
        for (int i = 0; i < count; ++i) g_dropped.emplace_back(paths[i]);
    });

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImPlot::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;  // fixed layout: nothing to persist
    float xscale = 1, yscale = 1;
    glfwGetWindowContentScale(window, &xscale, &yscale);
    int fbw = 0, ww = 0, tmp = 0;
    glfwGetFramebufferSize(window, &fbw, &tmp);
    glfwGetWindowSize(window, &ww, &tmp);
    float pixel_scale = ww > 0 ? static_cast<float>(fbw) / ww : 1.0f;  // 2 on Retina
    load_font(io, std::max(pixel_scale, 1.0f));
    if (pixel_scale <= 1.0f && xscale > 1.0f) {  // Windows/Linux HiDPI: scale the whole UI
        ImGui::GetStyle().ScaleAllSizes(xscale);
        io.FontGlobalScale = xscale;
    }
    style();
    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL3_Init("#version 330 core");

    int status = 0;
    {
        fx::app::Lab lab(opt);
        try {
            lab.init(window);
        } catch (const std::exception& e) {
            std::fprintf(stderr, "FluidX could not start: %s\n", e.what());
            status = 1;
        }
        const bool scripted = script_frames > 0 || !screenshot.empty() || !video.empty() || quit_after;
        int stage = 0, settle = 0;
        if (!video.empty()) lab.start_video(video);
        if (scripted && script_frames > 0) lab.step_frames(script_frames);
        while (status == 0 && !glfwWindowShouldClose(window) && !lab.quit_requested()) {
            if (lab.animating())
                glfwPollEvents();
            else
                glfwWaitEventsTimeout(0.05);  // idle: wake for input or to show a frame that finished stepping
            if (!g_dropped.empty()) {
                lab.drop_files(g_dropped);
                g_dropped.clear();
            }
            ImGui_ImplOpenGL3_NewFrame();
            ImGui_ImplGlfw_NewFrame();
            ImGui::NewFrame();
            lab.frame();
            ImGui::Render();
            int w = 0, h = 0;
            glfwGetFramebufferSize(window, &w, &h);
            glViewport(0, 0, w, h);
            glClearColor(0.09f, 0.10f, 0.12f, 1);
            glClear(GL_COLOR_BUFFER_BIT);
            ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
            lab.after_render(w, h);
            // Scripted capture: once the frames are done, let the UI settle (ranges, layout), then save the window.
            if (scripted && stage == 0 && lab.idle() && ++settle >= 30) {
                stage = 1;
                if (!screenshot.empty()) lab.request_screenshot(screenshot);
            } else if (scripted && stage == 1) {  // the screenshot was taken by after_render above
                stage = 2;
                lab.stop_video();
                for (const std::string& f : {screenshot, video}) {
                    if (f.empty()) continue;
                    std::error_code fe;
                    if (std::filesystem::exists(f, fe)) {
                        std::printf("saved %s\n", f.c_str());
                    } else {
                        std::fprintf(stderr, "could not write %s\n", f.c_str());
                        status = 1;
                    }
                }
                if (quit_after) break;
            }
            glfwSwapBuffers(window);
        }
    }
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImPlot::DestroyContext();
    ImGui::DestroyContext();
    glfwDestroyWindow(window);
    glfwTerminate();
    return status;
}
