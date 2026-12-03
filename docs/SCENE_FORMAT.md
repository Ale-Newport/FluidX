# Scene format

A scene is one JSON file. The CLI, the Python API and the laboratory all read it, and the laboratory's editor
writes it. Units are SI. The bundled scenes in `scenes/` are working examples of every feature below.

```json
{
  "format": "fluidx-scene",
  "version": 1,
  "name": "Dam break (2D)",
  "category": "Liquids",
  "description": "A water column collapses under gravity ...",
  "frame_dt": 0.0166667,
  "duration": 3,
  "solver": {"type": "sph", "dim": 2, "resolution": 0.01, "gravity": [0, -9.81]},
  "domain": {"min": [0, 0], "max": [1.6, 0.8]},
  "objects": [
    {"name": "water column", "role": "fluid", "material": "water", "shape": "box", "center": [0.15, 0.3], "size": [0.3, 0.6]}
  ]
}
```

Errors name the field that caused them, for example `objects[2].center: expected [x, y] or [x, y, z]`. Files larger
than 64 MiB are refused. Saving writes a temporary file and renames it, so a crash never leaves a truncated scene.

## Top level

| key | type | default | meaning |
|---|---|---|---|
| `format` | string | required | must be `"fluidx-scene"` |
| `version` | int | required | format version; this build reads 1 |
| `name`, `category`, `description` | string | | shown in the gallery |
| `complexity` | string | `basic` | `basic`, `intermediate` or `advanced` |
| `hardware` | string | `laptop` | `laptop`, `workstation` or `gpu`: what runs it comfortably |
| `instructions`, `expected` | string | | what to try, and what the result should look like |
| `assumptions`, `references` | list of strings | | simplifications made, and sources |
| `frame_dt` | number | 1/60 | simulated seconds per output frame |
| `duration` | number | 10 | suggested run length in seconds |
| `solver` | object | required | see below |
| `domain` | object | required | `min` and `max` corners, `[x, y]` or `[x, y, z]` |
| `objects` | list | `[]` | see below; at most 10000 |
| `display` | object | | how the laboratory shows the scene; ignored elsewhere |

## Solver

| key | default | meaning |
|---|---|---|
| `type` | `sph` | `sph`, `pbf`, `flip`, `eulerian`, `smoke`, `mpm`, `lbm` or `euler` ([SOLVERS.md](SOLVERS.md)) |
| `dim` | 2 | 2 or 3 |
| `resolution` | 0.02 | particle spacing or grid cell size in metres; at most 20000 cells per axis |
| `gravity` | `[0, -9.81, 0]` | m/s² |
| `backend` | `cpu` | `cpu`, or `metal` for LBM on Apple GPUs |
| `seed` | 1 | random seed (jitter, noise) |
| `transfer` | `flip` | FLIP family only: `pic`, `flip` or `apic` |
| `params` | `{}` | solver settings as numbers (booleans become 1 or 0) |

`fluidx info scene.json` lists the adjustable parameters of a scene's solver, with units, ranges, and whether they
can change while it runs. A key in `params` that the solver does not read is an error that lists the valid keys.

## Objects

| key | default | meaning |
|---|---|---|
| `name` | `objects[i]` | label |
| `role` | `fluid` | `fluid`, `obstacle`, `rigid`, `soft`, `emitter`, `sink`, `heater` or `fuel` |
| `material` | `water` (`concrete` for obstacles) | one of the built-in materials below |
| `shape` | `box` | `box`, `sphere`, `polygon`, `naca`, `mesh` or `terrain` |
| `center` | origin | position |
| `rotation` | `[0, 0, 0]` | Euler angles in degrees, applied x, then y, then z; 2D uses z |
| `velocity`, `angular_velocity` | zero | initial velocity (m/s, rad/s), or prescribed for kinematic obstacles and emitters |
| `temperature` | the material's | K |
| `rate` | 1 | emitter strength: inflow speed in m/s, or injection rate in 1/s |
| `density` | 0 | rigid bodies: kg/m³; 0 uses the material's |
| `kinematic` | false | obstacle that moves at `velocity` regardless of forces |

Shapes:

- `box`: `size` (full edge lengths).
- `sphere`: `radius`; a disc in 2D.
- `polygon` (2D): `points`, a list of 3 to 100000 `[x, y]` relative to `center`; `depth` when extruded in 3D.
- `naca`: `code` (four-digit NACA, e.g. `"0012"`), `chord`, `angle_of_attack` in degrees (nose up).
- `mesh`: `path` (OBJ, STL ASCII or binary, glTF or GLB, relative to the scene file), `size` (the mesh is scaled
  to fit a cube of that size), `sdf_resolution` (8 to 256, default 64). Imports are validated, and broken or
  oversized meshes are refused with a message.
- `terrain`: a procedural height field between `min` and `max`, with `base`, `amplitude`, `seed`, `resolution`,
  and an optional volcano made of `cone_height`, `cone_radius` and `crater_radius`.

Which roles a method supports: every method takes fluids (or gas regions), obstacles and emitters. Rigid bodies
need `sph`, `pbf` or `mpm`. Soft bodies need `pbf` or `mpm`. Heaters and fuel need `smoke`, or `sph` for heat
conduction. When an object is not supported by the chosen method, the solver says so in its warnings rather than
silently dropping it.

### Materials

`water`, `seawater`, `oil`, `honey`, `lava`, `mud`, `sand`, `snow`, `rubber`, `jelly`, `wood`, `ice`, `steel`,
`concrete`, `air`. Each one sets density, viscosity, surface tension, elastic moduli, friction angle, heat
capacity, conductivity, initial temperature and display colour. The laboratory's Materials tab shows the values.

## Display

Optional hints for the laboratory. Every key can be left out.

| key | example | meaning |
|---|---|---|
| `field` | `"vorticity"` | grid field shown in the viewport |
| `colormap` | `"coolwarm"` | `viridis`, `inferno`, `coolwarm`, `ocean`, ... |
| `range` | `[-50, 50]` | fixed colour range for the field (otherwise automatic) |
| `mask` | `"level set"` | field whose negative region masks the field view |
| `particles` | `"speed"` | particle colour channel; `""` uses material colours |
| `particle_colormap`, `particle_range` | | as `colormap` and `range`, for particles |
| `charts` | `["drag coefficient"]` | diagnostics plotted when the scene opens |
| `probes` | `[[0.5, 0.2]]` | probe points placed when the scene opens |
| `streamlines` | `[[0.05, 0.2]]` | streamline seed points |

## Prefabs

A prefab is a reusable group of objects. Its file holds `"format": "fluidx-prefab"`, `"version": 1`, a `name` and
an `objects` list with centres relative to the prefab's origin. The laboratory inserts a prefab at the view centre
(Edit, Insert prefab, or drag the file onto the window). Bundled prefabs are in `prefabs/`; prefabs saved from
the editor go to `~/FluidX/prefabs`.

## Replays

The laboratory records runs to `.fxrec` files. A recording holds the scene as it was when recording started, every
parameter change with the frame it was applied at, a state hash every 10 frames and a solver checkpoint every 100
frames. Opening the file replays the run and checks each hash. The format is a magic string, a JSON header and the
checkpoint blobs (`app/core/recording.hpp`).
