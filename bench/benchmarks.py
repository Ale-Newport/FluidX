"""Times every bundled scene with `fluidx bench` and prints a Markdown report (the source of docs/BENCHMARKS.md).

    python bench/benchmarks.py [path/to/fluidx] [--frames N] [--repeat N]

Three tables: every scene on the CPU backend, CPU against Metal where a solver has a Metal path, and thread
scaling for one particle and one grid solver. Run it on an idle machine on mains power, and say which machine.
"""

import argparse
import json
import os
import pathlib
import platform
import subprocess

ROOT = pathlib.Path(__file__).resolve().parent.parent


def bench(exe, scene, frames, repeat, backend="cpu", threads=None):
    cmd = [exe, "bench", str(ROOT / "scenes" / scene), "--frames", str(frames), "--repeat", str(repeat),
           "--backend", backend, "--quiet"]
    if threads:
        cmd += ["--threads", str(threads)]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return json.loads(out.strip().splitlines()[-1])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("exe", nargs="?", default=str(ROOT / "build/release/fluidx"))
    p.add_argument("--frames", type=int, default=30)
    p.add_argument("--repeat", type=int, default=3)
    a = p.parse_args()

    print(f"Machine: {platform.machine()}, {os.cpu_count()} logical cores, {platform.system()} {platform.release()}; "
          f"{a.frames} frames per run, median of {a.repeat} runs after one warm-up.\n")

    print("### Every scene (CPU backend, all cores)\n")
    print("| scene | method | elements | ms / frame | frames / s |")
    print("|---|---|---:|---:|---:|")
    for scene in sorted(p.name for p in (ROOT / "scenes").glob("*.json")):
        r = bench(a.exe, scene, a.frames, a.repeat)
        print(f"| `{scene[:-5]}` | {r['method']} | {r['elements'] or '-'} | "
              f"{1000 * r['median_s'] / a.frames:.1f} | {r['frames_per_s']:.1f} |")
    print()

    print("### CPU against Metal\n")
    print("| scene | CPU frames / s | Metal frames / s | speed-up |")
    print("|---|---:|---:|---:|")
    for scene in ("cylinder_vortex_street_2d.json", "airfoil_naca0012_2d.json", "sphere_wake_3d.json"):
        cpu = bench(a.exe, scene, a.frames, a.repeat)
        gpu = bench(a.exe, scene, a.frames, a.repeat, backend="metal")
        if gpu["backend"] != "metal":
            continue  # no Metal on this machine
        print(f"| `{scene[:-5]}` | {cpu['frames_per_s']:.1f} | {gpu['frames_per_s']:.1f} | "
              f"{gpu['frames_per_s'] / cpu['frames_per_s']:.1f}x |")
    print()

    print("### Thread scaling (CPU)\n")
    cores = os.cpu_count() or 1
    counts = [n for n in (1, 2, 4, 8, 12, 16) if n <= cores]
    print("| scene | " + " | ".join(f"{n} thr." for n in counts) + " |")
    print("|---|" + "---:|" * len(counts))
    for scene in ("dam_break_2d.json", "smoke_plume_2d.json"):
        fps = [bench(a.exe, scene, a.frames, a.repeat, threads=n)["frames_per_s"] for n in counts]
        print(f"| `{scene[:-5]}` frames / s | " + " | ".join(f"{f:.1f}" for f in fps) + " |")
        print(f"| speed-up | " + " | ".join(f"{f / fps[0]:.1f}x" for f in fps) + " |")
    print()


if __name__ == "__main__":
    main()
