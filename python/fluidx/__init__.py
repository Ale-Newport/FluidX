"""FluidX: physics and fluid simulation from Python.

    import fluidx
    sim = fluidx.Simulation(fluidx.Scene.load("scenes/dam_break_2d.json"))
    for _ in range(60):
        sim.advance()
    print(sim.diagnostics()["kinetic energy [J]"])

Particles and fields come back as NumPy arrays (copies). See docs/PYTHON.md.
"""

from ._fluidx import (
    SCENE_FORMAT_VERSION,
    Scene,
    Simulation,
    __version__,
    materials,
    methods,
    set_threads,
    threads,
)

__all__ = [
    "SCENE_FORMAT_VERSION",
    "Scene",
    "Simulation",
    "__version__",
    "materials",
    "methods",
    "run",
    "set_threads",
    "threads",
]


def run(scene, frames=None, duration=None, backend="cpu", callback=None):
    """Run a scene (a Scene or a path) and return its diagnostics per frame as a list of dicts.

    frames / duration default to the scene's suggested duration. callback(sim, frame) is called
    after every frame; return False from it to stop early.
    """
    if isinstance(scene, str):
        scene = Scene.load(scene)
    sim = Simulation(scene, backend)
    if frames is None:
        frames = max(1, round((duration if duration is not None else scene.duration) / scene.frame_dt))
    history = []
    for frame in range(frames):
        sim.advance()
        history.append(sim.diagnostics())
        if callback is not None and callback(sim, frame) is False:
            break
    return history
