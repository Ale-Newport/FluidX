"""Runs the bundled validation scenes and compares them with reference data.

    PYTHONPATH=build/release/python python bench/validate.py [--quick]

Prints a Markdown report (the source of the numbers in docs/VALIDATION.md). The unit tests check the same
quantities with tolerances; this script reports the values themselves. Takes a few minutes on a laptop.
"""

import math
import pathlib
import sys

import numpy as np

import fluidx

ROOT = pathlib.Path(__file__).resolve().parent.parent
SCENES = ROOT / "scenes"


def load(name):
    scene = fluidx.Scene.load(str(SCENES / name))
    return scene, fluidx.Simulation(scene)


def dam_break():
    """Surge front of the 2D dam break against Martin & Moyce (1952), column aspect ratio n^2 = 2."""
    scene, sim = load("dam_break_2d.json")
    a, g = 0.3, 9.81
    # (T, Z) read from Martin & Moyce's plot for n^2 = 2, T = t sqrt(2 g / a), Z = front / a.
    reference = [(1.43, 1.67), (1.83, 2.11), (2.20, 2.56), (2.51, 3.00), (2.81, 3.44)]
    rows, t = [], 0.0
    for T_ref, Z_ref in reference:
        t_ref = T_ref * math.sqrt(a / (2 * g))
        while t + 1e-9 < t_ref:
            sim.advance(min(scene.frame_dt, t_ref - t))
            t = sim.diagnostics()["time [s]"]
        x = np.asarray(sim.particles()[0]["positions"]).reshape(-1, 2)
        near_floor = x[x[:, 1] < 0.1 * a, 0]
        Z = np.percentile(near_floor, 99.5) / a  # robust to the odd splashed particle
        rows.append((T_ref, Z_ref, Z))
    print("### Dam break surge front (SPH, `dam_break_2d`)\n")
    print("| T = t sqrt(2g/a) | Z measured (Martin & Moyce) | Z FluidX | difference |")
    print("|---:|---:|---:|---:|")
    for T, Zr, Z in rows:
        print(f"| {T:.2f} | {Zr:.2f} | {Z:.2f} | {100 * (Z - Zr) / Zr:+.0f} % |")
    print()


def poiseuille():
    """Developed channel profile against u(y) = 6 U y (H - y) / H^2."""
    _, sim = load("poiseuille_channel_2d.json")
    for _ in range(300):
        sim.advance()
    H, U = 0.1, 0.05
    print("### Plane Poiseuille flow (LBM, `poiseuille_channel_2d`, Re = 50, t = 15 s)\n")
    print("| x [m] | centreline u [m/s] (exact 0.0750) | max deviation from the parabola |")
    print("|---:|---:|---:|")
    for x in (0.05, 0.3, 0.6, 0.9):
        ys = [H * k / 20 for k in range(1, 20)]
        u = [sim.velocity_at(x, y)[0] for y in ys]
        exact = [6 * U * y * (H - y) / H**2 for y in ys]
        err = max(abs(p - q) for p, q in zip(u, exact)) / (1.5 * U)
        print(f"| {x:.2f} | {u[9]:.4f} | {100 * err:.1f} % |")
    print()


def cylinder(seconds):
    """Schafer & Turek 2D-2: Strouhal number and maximum drag coefficient at Re = 100."""
    scene, sim = load("cylinder_vortex_street_2d.json")
    cd_max, st = 0.0, 0.0
    for _ in range(round(seconds / scene.frame_dt)):
        sim.advance()
        d = sim.diagnostics()
        if d["time [s]"] > seconds / 2:  # skip the start-up transient
            cd_max = max(cd_max, d["drag coefficient"])
        st = d["Strouhal number"]
    print(f"### Cylinder wake (LBM, `cylinder_vortex_street_2d`, Re = 100, {seconds:.0f} s)\n")
    print("| quantity | FluidX | Schafer & Turek (1996) |")
    print("|---|---:|---:|")
    print(f"| Strouhal number | {st:.3f} | 0.295 - 0.305 |")
    print(f"| max drag coefficient | {cd_max:.2f} | 3.22 - 3.24 |")
    print()


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    dam_break()
    poiseuille()
    cylinder(4.0 if quick else 8.0)
