---
title: FluidX
---

FluidX is a physics and fluid simulation laboratory. It has a C++20 engine with eight solvers, a desktop app for
building and measuring experiments, a command-line runner and Python bindings. It is built for Apple Silicon first
(with a Metal backend) and also runs on Linux and Windows. It is open source under the MIT license.

![The FluidX laboratory](media/fluidx.gif)

[Download](https://github.com/Ale-Newport/FluidX/releases) ·
[Source](https://github.com/Ale-Newport/FluidX) ·
[Discussions](https://github.com/Ale-Newport/FluidX/discussions)

## Documentation

- [Installing and building](INSTALL.md): the macOS app, building on macOS, Linux and Windows, the Python module.
- [The laboratory](LAB.md): gallery, editor, probes, charts, capture and replays.
- [Solvers](SOLVERS.md): the eight methods, their equations, limits and references.
- [Scene format](SCENE_FORMAT.md): writing experiments as JSON.
- [Python API](PYTHON.md): driving simulations from Python and the notebooks.
- [Validation](VALIDATION.md): each solver against analytic solutions and experiments, with measured numbers.
- [Benchmarks](BENCHMARKS.md): timings on named hardware, CPU against Metal, thread scaling.

## Methods

| method | for |
|---|---|
| SPH | splashing liquids, dam breaks, lava with temperature-dependent viscosity |
| Position Based Fluids | liquids with rigid and soft bodies and grains, interactively |
| PIC / FLIP / APIC | detailed free-surface liquids |
| Eulerian level set | smooth liquid surfaces |
| Smoke and fire | buoyant plumes, convection, combustion |
| MPM | sand, snow, jelly, two-way coupled rigid bodies |
| Lattice Boltzmann | wind tunnel: drag, lift and vortex shedding |
| Compressible Euler | shocks, blast waves, shear instabilities |
