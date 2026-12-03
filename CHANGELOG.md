# Changelog

All notable changes to FluidX are recorded here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project uses [Semantic Versioning](https://semver.org/). Until 1.0, minor versions may change the scene
format or the Python API. Such changes are listed under "Changed", and the scene format version goes up when old
files need converting.

## [Unreleased]

## [0.1.0] - 2026-12-04

First public release.

### Added

- Engine (C++20) with a common solver interface, deterministic checkpoints and state hashes, and a CPU backend
  parallelised over a thread pool.
- Solvers: weakly compressible SPH with heat conduction and temperature-dependent viscosity. Position Based Fluids
  with XPBD soft bodies, shape-matched rigid bodies and granular contact. PIC/FLIP/APIC. A level-set Eulerian
  liquid. Smoke and fire with Boussinesq buoyancy, heat diffusion and one-step combustion. MLS-MPM with elastic,
  snow, sand and fluid materials. Lattice Boltzmann D2Q9/D3Q19 with drag, lift and Strouhal measurement.
  Compressible Euler with MUSCL-Hancock and HLLC.
- Two-way rigid-body coupling for SPH, PBF and MPM.
- Metal compute backend for the lattice Boltzmann solver on Apple GPUs.
- Versioned JSON scene format with field-level error messages. 25 bundled scenes, plus prefabs.
- Mesh import (OBJ, STL ASCII and binary, glTF and GLB) with validation and size limits.
- Desktop laboratory (GLFW, Dear ImGui, ImPlot, OpenGL): experiment gallery, scene editor with undo/redo, material
  library, prefabs, inspector, charts, probes, streamlines, volume rendering, screenshots, MJPEG video, CSV/VTK/JSON
  export, and replays with state-hash verification and seeking.
- `fluidx` command-line runner: `list`, `info`, `run` and `bench`.
- Python bindings (`import fluidx`) with NumPy arrays, and three example notebooks.
- Validation suite: hydrostatic pressure, Poiseuille, Couette and square-duct flow, free fall, buoyancy, heat
  diffusion, the Martin & Moyce dam break, the Sod shock tube and the Schäfer–Turek cylinder at Re 20 and 100.
- Benchmark and validation scripts (`bench/`). Measured results are in `docs/`.
- macOS app bundle, and release archives for macOS, Linux and Windows with SHA-256 checksums.

[Unreleased]: https://github.com/Ale-Newport/FluidX/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/Ale-Newport/FluidX/releases/tag/v0.1.0
