# Installing and building

## macOS app (Apple Silicon)

Download `FluidX-<version>-macos-arm64.zip` from the
[releases page](https://github.com/Ale-Newport/FluidX/releases) and check it against `SHA256SUMS.txt`:

```bash
shasum -a 256 -c SHA256SUMS.txt --ignore-missing
```

Unzip it and move `FluidX.app` to Applications. The app is ad-hoc signed but not notarized, because notarization
needs a paid Apple developer account. Gatekeeper therefore blocks the first launch. Right-click the app, choose
Open, and confirm. Or clear the quarantine flag:

```bash
xattr -dr com.apple.quarantine /Applications/FluidX.app
```

The bundle contains the laboratory, the command-line runner (`FluidX.app/Contents/MacOS/fluidx-cli`), the scenes
and the prefabs. Requires macOS 13 or later.

## Building from source

Requirements: CMake 3.24 or later, Ninja, a C++20 compiler (Apple clang 15+, GCC 12+, MSVC 2022), and Python 3.9 or
later for the bindings. Every other dependency (GLFW, Dear ImGui, ImPlot, nlohmann/json, Catch2, pybind11, cgltf,
stb) is fetched at configure time at a pinned version.

```bash
git clone https://github.com/Ale-Newport/FluidX.git
cd FluidX
cmake --preset release
cmake --build --preset release
ctest --preset release
```

The binaries are `build/release/fluidx` (CLI) and `build/release/fluidx-lab` (laboratory).

| preset | builds |
|---|---|
| `release` | core, CLI, laboratory, Python module, tests |
| `headless` | core, CLI and tests, without the GUI (servers, CI) |
| `debug` | debug build of the core, CLI and tests |
| `asan` | Address and UndefinedBehavior sanitizers |
| `tsan` | Thread sanitizer |

CMake options: `FLUIDX_BUILD_APP`, `FLUIDX_BUILD_PYTHON`, `FLUIDX_BUILD_TESTS`, `FLUIDX_METAL` (on by default on
Apple platforms) and `FLUIDX_WERROR`.

### macOS

Install the Xcode Command Line Tools (`xcode-select --install`), then CMake and Ninja, for example with
`pip install cmake ninja` or Homebrew. Build with Apple clang, the default `c++`. Homebrew LLVM can fail on Apple's
Metal headers.

To build the app bundle from a release build:

```bash
packaging/macos/make_app.sh build/release dist
```

### Linux

The laboratory needs OpenGL 3.3 and the X11 or Wayland development headers. On Debian or Ubuntu:

```bash
sudo apt-get install build-essential ninja-build libgl1-mesa-dev xorg-dev libwayland-dev libxkbcommon-dev
```

The `headless` preset needs none of these.

### Windows

Use Visual Studio 2022 with the "Desktop development with C++" workload. Open an x64 Native Tools prompt and run
the same preset commands. Metal is not available, so every solver uses the CPU backend.

## Python

```bash
pip install .
```

See [PYTHON.md](PYTHON.md) for the API and the notebooks.
