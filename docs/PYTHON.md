# Python API

The `fluidx` package wraps the C++ engine with pybind11. Every solver, scene and backend in the desktop app is
available from Python. Particles and fields come back as NumPy arrays, which are copies: changing them does not
change the simulation.

## Install

From a checkout (needs CMake ≥ 3.24, a C++20 compiler and Python ≥ 3.9):

```bash
pip install .
```

Or use the in-tree build without installing:

```bash
cmake --preset release && cmake --build --preset release
export PYTHONPATH=$PWD/build/release/python
```

On macOS, build with Apple clang (the default `c++`). Homebrew LLVM can fail to compile Apple's Metal headers
against the Command Line Tools SDK.

## Quick tour

```python
import fluidx

scene = fluidx.Scene.load("scenes/dam_break_2d.json")
sim = fluidx.Simulation(scene)          # backend="metal" for the LBM solver on Apple silicon
for _ in range(60):
    sim.advance()                       # one frame (scene.frame_dt); sim.advance(0.01) for a custom step
d = sim.diagnostics()                   # dict: "kinetic energy [J]", "time [s]", "warnings", ...
p = sim.particles()[0]                  # dict: positions (N x dim float32), velocities, scalars, radius
f = sim.fields()                        # dict of grids: data indexed [z][y][x] (2D: [y][x]), spacing, origin
```

| Call | What it does |
| --- | --- |
| `fluidx.methods()` | Solver catalogue: id, name, category, dims, summary |
| `fluidx.materials()` | Material library (density, viscosity, Young's modulus, ...) |
| `fluidx.set_threads(n)` | Worker threads (0 = all cores) |
| `Scene.load(path)` | Load and validate a scene file |
| `Scene.read_dict(path)` / `Scene.from_dict(d, base_dir)` | Edit the raw JSON in Python, then validate it |
| `Simulation(scene, backend="cpu")` | Build the solver; `backend="metal"` where available |
| `sim.advance(dt=None)` | Advance; releases the GIL so other threads keep running |
| `sim.params()` / `sim.set_param(key, value)` | Inspect and change parameters; returns `"applied"` or `"needs restart"` |
| `sim.save_checkpoint()` / `sim.load_checkpoint(b)` | Exact state as bytes; resuming is bit-identical |
| `sim.state_hash()` | Hash of the full state, for determinism checks |
| `sim.velocity_at(x, y, z=0)` | Velocity probe at a point |
| `sim.export(dir, frame, ["csv", "json", "vtk"])` | Write the frame in the export formats; returns the file paths |
| `fluidx.run(scene, frames=None, duration=None, backend="cpu", callback=None)` | Run a scene and return the diagnostics of every frame |

Errors are Python exceptions. A bad scene raises `RuntimeError` naming the offending field
(for example `solver.type: unknown method 'nope'`). `set_param` raises `KeyError` for an unknown key and
`ValueError` for a value out of range.

## Notebooks

`examples/notebooks/` contains:

- `01_quickstart.ipynb`: dam break with particles, energy bookkeeping, parameters and checkpoints.
- `02_cylinder_vortex_shedding.ipynb`: the Schäfer–Turek 2D-2 benchmark. On an M-series GPU it gives St = 0.300
  (reference 0.295–0.305).
- `03_sand_collapse_sweep.ipynb`: MPM granular collapse runout against floor friction, compared with Lube et al. (2005).

## Tests

```bash
cmake --build --preset release && ctest --preset release -R python_bindings
```
