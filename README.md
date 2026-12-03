# FluidX

[![CI](https://github.com/Ale-Newport/FluidX/actions/workflows/ci.yml/badge.svg)](https://github.com/Ale-Newport/FluidX/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

FluidX is a physics and fluid simulation laboratory. It has a C++20 engine with eight solvers, a desktop app for
building and measuring experiments, a command-line runner and Python bindings. It is built for Apple Silicon first
(with a Metal compute backend) and also builds and runs on Linux and Windows.

![The FluidX laboratory running the cylinder vortex street, a dam break and a forest fire](docs/media/fluidx.gif)

*Recorded from the laboratory itself with `fluidx-lab --record-video`.*

## What it does

- **Eight solvers, written from the papers**: weakly compressible SPH, Position Based Fluids with XPBD soft bodies
  and grains, PIC/FLIP/APIC, a level-set Eulerian liquid, smoke and fire with heat transfer and combustion, MLS-MPM
  for elastic, snow and sand materials, a lattice Boltzmann wind tunnel, and a compressible Euler solver. Rigid
  bodies couple two-way with SPH, PBF and MPM. See [docs/SOLVERS.md](docs/SOLVERS.md).
- **Measured, not just pretty**: hydrostatic pressure, Poiseuille, Couette and duct flow, free fall, buoyancy, heat
  diffusion, the Martin & Moyce dam break, the Sod shock tube and the Schäfer–Turek cylinder are checked in the test
  suite on every push. See [docs/VALIDATION.md](docs/VALIDATION.md).
- **A laboratory, not a demo**: an experiment gallery, a scene editor with undo/redo, a material library, mesh
  import (OBJ, STL, glTF), prefabs, probes, charts, streamlines, volume rendering, screenshots, video, CSV/VTK/JSON
  export and exact replays. See [docs/LAB.md](docs/LAB.md).
- **Scriptable**: `fluidx run` and `fluidx bench` run headless, and `import fluidx` drives everything from Python
  with NumPy arrays. See [docs/PYTHON.md](docs/PYTHON.md).
- **25 ready-made experiments**, from a dam break and a vortex street to a tsunami hitting a town, a forest fire, an
  hourglass, lava down a volcano and a tornado-like vortex.

## Quick start

macOS (Apple Silicon): download the app from the [releases page](https://github.com/Ale-Newport/FluidX/releases).

From source, on macOS, Linux or Windows (CMake 3.24 or later, Ninja, a C++20 compiler):

```bash
cmake --preset release
cmake --build --preset release
ctest --preset release
```

```bash
./build/release/fluidx-lab                                   # experiment gallery
./build/release/fluidx-lab scenes/dam_break_2d.json --play
./build/release/fluidx run scenes/cylinder_vortex_street_2d.json --out results/ --backend metal
./build/release/fluidx bench scenes/smoke_plume_2d.json
```

```python
import fluidx

sim = fluidx.Simulation(fluidx.Scene.load("scenes/cylinder_vortex_street_2d.json"))
for _ in range(400):
    sim.advance()
print(sim.diagnostics()["Strouhal number"])   # ~0.30, Schäfer & Turek 1996: 0.295-0.305
```

Full instructions, including the Linux packages and the unsigned-app note for macOS:
[docs/INSTALL.md](docs/INSTALL.md).

## Experiments

| category | scenes |
|---|---|
| Liquids | dam break (2D; 3D against a box, after Kleefsman), Eulerian dam break, APIC pouring, tsunami on a town, lava flow |
| Aerodynamics | cylinder vortex street (Re 100), NACA 0012 airfoil, sphere wake (3D), Poiseuille channel |
| Gases & fire | smoke plume, forest fire, Rayleigh–Bénard convection, tornado-like vortex (3D) |
| Compressible | Sod shock tube, blast wave in a street, Kelvin–Helmholtz, Rayleigh–Taylor |
| Solids & granular | sand column collapse, sand pile (PBF), snow avalanche, hourglass, jelly cubes (3D) |
| Coupling | crates and jelly in water (MPM), jelly blocks and a crate splashing (PBF) |

Every scene states what it simulates, what you should see, its assumptions and its references. `fluidx list scenes`
prints the catalogue. Scenes are plain JSON ([docs/SCENE_FORMAT.md](docs/SCENE_FORMAT.md)).

## Performance

On an Apple M2 Max (12 CPU cores, 38 GPU cores), the 2D cylinder benchmark at 82 cells across the channel runs at
about 130 frames per second on Metal, six times faster than on the CPU. Every scene's timing, the CPU/GPU comparison and thread scaling are in
[docs/BENCHMARKS.md](docs/BENCHMARKS.md), with the script that produced them.

## Related work

FluidX stands on a lot of published work, which is cited in [docs/SOLVERS.md](docs/SOLVERS.md). These open
projects cover overlapping ground and are worth knowing:

- [FluidX3D](https://github.com/ProjectPhysX/FluidX3D) (Moritz Lehmann): a very fast GPU lattice Boltzmann CFD
  code in OpenCL. Despite the similar name, FluidX is an unrelated project and shares no code with it. FluidX's LBM
  solver is one of eight methods. It is much smaller and slower, and it is written independently. It does borrow
  one published idea from FluidX3D's papers: storing shifted populations in single precision.
- [Mantaflow](http://mantaflow.com/): a grid-based fluid framework with Python scenes, used in Blender.
- [Taichi](https://github.com/taichi-dev/taichi): a language for high-performance simulation. Its MLS-MPM examples
  (Hu et al. 2018) describe the method FluidX's MPM solver implements.
- [OpenFOAM](https://www.openfoam.com/): the standard open-source finite-volume CFD toolbox, for engineering-grade
  meshes and turbulence models.
- [DualSPHysics](https://dual.sphysics.org/): a GPU SPH code for coastal and hydraulic engineering.
- [Project Chrono](https://projectchrono.org/): multibody dynamics with granular and fluid–solid interaction.

FluidX does not replace any of them. It is a laboratory: many methods behind one interface, quick to set up, with
the measurements on screen and the validation in the open. Its solvers are its own code. Third-party libraries are
used only for windows, the interface, file formats, tests and bindings ([third_party/README.md](third_party/README.md)).

## Contributing

Bug reports, scenes and validation cases are welcome. Read [CONTRIBUTING.md](CONTRIBUTING.md) first, and report
security issues as described in [SECURITY.md](SECURITY.md).

## License

MIT, see [LICENSE](LICENSE).
