# The laboratory

`fluidx-lab` is the desktop application, built with GLFW, Dear ImGui and ImPlot on OpenGL 3.3. OpenGL only draws:
the simulation runs on the CPU backend or on Metal. The simulation runs on a worker thread and hands immutable
frame snapshots to the interface, so the window stays responsive during heavy steps.

```bash
fluidx-lab                                   # opens the experiment gallery
fluidx-lab scenes/dam_break_2d.json --play   # opens a scene and runs it
fluidx-lab scenes/sphere_wake_3d.json --backend metal
```

## Window

- **Gallery** (G): every scene in the scenes folder, by category, with its description, complexity and the
  hardware it needs. The filter box matches name, method and description.
- **Left panel**: *About* gives the scene's description, instructions, expected result, assumptions and references.
  *Objects* lists the scene's objects with an inspector for the selected one. *Materials* is the material library;
  *Assign* applies a material to the selected object.
- **Viewport**: 2D fields and particles, or a 3D view with particles, volume rendering of fields and
  obstacles. 2D: drag to pan, scroll to zoom. 3D: drag to orbit, right-drag to pan, scroll to zoom. F fits the view.
- **Right panel**: solver parameters (live ones apply at once, the rest on reset), view settings (field, colour
  map, range, particle channel) and diagnostics.
- **Bottom panel**: *Charts* plots any diagnostic over time. *Probes* holds point probes and streamlines. *Log*
  shows warnings and messages.

## Editing scenes

Select an object by clicking it in the viewport or in the Objects tab. Drag to move it. The inspector edits shape,
role, material, temperature, velocity and the emitter rate. Edits go into the scene document, the single source of
truth, so every edit can be undone (Ctrl+Z, Ctrl+Shift+Z). An edit applies at once while the simulation is paused at
frame 0; otherwise a banner asks you to reset (R) to apply it.

- **Add objects**: in the Objects tab pick the Box or Sphere tool, a role and a material, then click in the
  viewport. Duplicate and Delete act on the selection.
- **Import a mesh**: drag an OBJ, STL or glTF/GLB file onto the window; it becomes an obstacle.
- **Prefabs**: Edit, Insert prefab, or drag a prefab `.json` onto the window. *Save as prefab* in the Objects
  tab saves the selected object to `~/FluidX/prefabs`.
- **Files**: File, New scene, Open scene, Save (Ctrl+S), Save as, Revert to saved. The laboratory asks before
  discarding unsaved changes.

The format is described in [SCENE_FORMAT.md](SCENE_FORMAT.md).

## Measuring

- **Probes**: in the Probes tab, choose *Add probe* and click in a 2D view, or type a position. Each probe records
  the field values at its point every frame, and the tab plots the chosen quantity.
- **Streamlines**: choose *Seed line* and click to place seeds, or *Rake* for a line of seeds. They are retraced as
  the flow changes, including while paused.
- **Diagnostics**: each solver reports quantities such as kinetic energy, volume, density error and substeps.
  LBM also reports drag and lift coefficients and the Strouhal number.

## Capture

Everything goes to `~/FluidX/<kind>/` by default (change it with `--output DIR`).

| action | key / menu | output |
|---|---|---|
| screenshot | P, or Capture, Save screenshot | PNG of the window |
| video | V, or Capture, Record video | MJPEG AVI. Each frame is stepped and then captured, so the video plays at the simulation's frame rate however slow the step is |
| export frame | Capture, Export frame | particles as CSV, particles and fields as VTK (ParaView), diagnostics as JSON |
| export series | Capture, Export time series | `diagnostics.csv` and `probes.csv` for the whole run |
| record replay | Capture, Record replay | `.fxrec` with the scene, parameter changes, state hashes and checkpoints |

**Replays**: open a `.fxrec` file (Capture, Open replay, or drag it onto the window). The run plays back with every
parameter change at its recorded frame, and the toolbar shows whether each state hash matched. The seek slider jumps
to the nearest checkpoint and runs forward from there. A replay on the same build and machine reproduces the
run exactly, and the test suite checks this. A hash mismatch means the run diverged, for example on another build.

## Keys

| key | action |
|---|---|
| Space | play / pause |
| . or Right arrow | one frame |
| R | reset |
| F | fit view |
| G | gallery |
| P | screenshot |
| V | start / stop video |
| Ctrl+Z, Ctrl+Shift+Z | undo, redo |
| Ctrl+S | save |
| Delete or Backspace | delete the selected object |
| Esc | cancel probe or seed placement |
| Ctrl+Q | quit |

On macOS, Cmd works wherever Ctrl is listed.

## Scripted capture

The documentation images and the CI smoke test run the laboratory without interaction:

```bash
fluidx-lab scenes/dam_break_2d.json --frames 120 --screenshot dam.png --quit
fluidx-lab scenes/cylinder_vortex_street_2d.json --frames 300 --record-video wake.avi --quit
```
