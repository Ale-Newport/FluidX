"""Tests for the Python bindings (run with pytest; needs the built _fluidx module on PYTHONPATH)."""

import json
import math
import pathlib

import numpy as np
import pytest

import fluidx

SCENES = pathlib.Path(__file__).resolve().parents[2] / "scenes"


def test_catalogue():
    ids = {m["id"] for m in fluidx.methods()}
    assert {"sph", "pbf", "flip", "eulerian", "smoke", "mpm", "lbm", "euler"} <= ids
    assert any(m["name"] == "water" for m in fluidx.materials())


def test_dam_break_runs_and_returns_arrays():
    scene = fluidx.Scene.load(str(SCENES / "dam_break_2d.json"))
    sim = fluidx.Simulation(scene)
    for _ in range(5):
        sim.advance()
    assert sim.time == pytest.approx(5 * scene.frame_dt)
    p = sim.particles()[0]
    assert p["positions"].shape[1] == 2
    assert p["positions"].dtype == np.float32
    assert np.isfinite(p["positions"]).all()
    d = sim.diagnostics()
    assert d["mass [kg]"] > 0 and isinstance(d["warnings"], list)


def test_fields_are_shaped_y_x():
    sim = fluidx.Simulation(fluidx.Scene.load(str(SCENES / "cylinder_vortex_street_2d.json")))
    sim.advance(0.01)
    speed = sim.fields()["speed"]
    assert speed["data"].ndim == 2
    assert speed["data"].shape == (82, 440)  # 0.41 x 2.2 m at 5 mm
    assert speed["spacing"] == pytest.approx(0.005)


def test_edit_scene_dict_and_params():
    raw = fluidx.Scene.read_dict(str(SCENES / "dam_break_2d.json"))
    raw["solver"]["resolution"] = 0.04
    scene = fluidx.Scene.from_dict(json.loads(json.dumps(raw)), str(SCENES))
    sim = fluidx.Simulation(scene)
    keys = {p["key"] for p in sim.params()}
    assert keys
    key = next(p for p in sim.params() if p["live"])["key"]
    value = next(p for p in sim.params() if p["key"] == key)["value"]
    assert sim.set_param(key, value) == "applied"
    with pytest.raises(KeyError):
        sim.set_param("no_such_parameter", 1.0)


def test_checkpoint_round_trip_is_exact():
    scene = fluidx.Scene.load(str(SCENES / "sand_column_collapse_2d.json"))
    a = fluidx.Simulation(scene)
    a.advance()
    snapshot = a.save_checkpoint()
    b = fluidx.Simulation(scene)
    b.load_checkpoint(snapshot)
    a.advance()
    b.advance()
    assert a.state_hash() == b.state_hash()


def test_advance_rejects_infinite_steps():
    sim = fluidx.Simulation(fluidx.Scene.load(str(SCENES / "dam_break_2d.json")))
    for bad in (float("inf"), float("nan"), 0.0, -1.0):
        with pytest.raises(ValueError):
            sim.advance(bad)
    assert sim.time == 0


def test_reading_while_another_thread_advances_is_safe():
    import threading

    sim = fluidx.Simulation(fluidx.Scene.load(str(SCENES / "dam_break_2d.json")))
    worker = threading.Thread(target=lambda: [sim.advance() for _ in range(20)])
    worker.start()
    reads = 0
    while worker.is_alive():
        p = sim.particles()[0]
        assert p["positions"].shape[0] == p["velocities"].shape[0]
        sim.diagnostics()
        reads += 1
    worker.join()
    assert reads > 0 and sim.time > 0


def test_bad_scene_reports_the_field():
    with pytest.raises(RuntimeError, match="solver"):
        fluidx.Scene.from_dict(
            {"format": "fluidx-scene", "version": 1, "solver": {"type": "nope"}, "domain": {"min": [0, 0], "max": [1, 1]}}
        )


def test_run_helper_and_velocity_probe(tmp_path):
    history = fluidx.run(str(SCENES / "smoke_plume_2d.json"), frames=3)
    assert len(history) == 3 and history[-1]["time [s]"] > 0
    sim = fluidx.Simulation(fluidx.Scene.load(str(SCENES / "smoke_plume_2d.json")))
    sim.advance()
    u = sim.velocity_at(0.5, 0.5)
    assert len(u) == 3 and all(math.isfinite(c) for c in u)
    files = sim.export(str(tmp_path), 0, ["csv", "vtk"])
    assert files and all(pathlib.Path(f).exists() for f in files)
