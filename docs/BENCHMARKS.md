# Benchmarks

Measured with `bench/benchmarks.py`, which calls `fluidx bench` for every bundled scene. Each run is 30 frames at the
scene's own resolution and frame step, after one warm-up run. The table gives the median of three runs. To reproduce:

```bash
cmake --preset release && cmake --build --preset release
python bench/benchmarks.py > my-results.md
```

## Hardware

| | |
|---|---|
| machine | MacBook Pro 16-inch, 2023 (Mac14,6) |
| chip | Apple M2 Max: 12-core CPU (8 performance, 4 efficiency), 38-core GPU |
| memory | 64 GB |
| OS | macOS 27.2 |
| build | `release` preset, Apple clang, FluidX 0.1.0 |
| conditions | mains power, no other heavy work running |

## Every scene (CPU backend, all cores)

| scene | method | elements | ms / frame | frames / s |
|---|---|---:|---:|---:|
| `airfoil_naca0012_2d` | Lattice Boltzmann D2Q9 | - | 76.6 | 13.1 |
| `blast_wave_city_2d` | Compressible Euler (MUSCL-Hancock + HLLC) | - | 101.7 | 9.8 |
| `cylinder_vortex_street_2d` | Lattice Boltzmann D2Q9 | - | 45.2 | 22.1 |
| `dam_break_2d` | SPH (weakly compressible) | 1800 | 79.6 | 12.6 |
| `dam_break_obstacle_3d` | SPH (weakly compressible) | 10500 | 172.2 | 5.8 |
| `dam_break_obstacle_eulerian_2d` | Eulerian level-set liquid | - | 26.9 | 37.2 |
| `floating_crates_2d` | MPM (MLS, elastic / snow / sand / fluid) | 14171 | 18.0 | 55.4 |
| `forest_fire_2d` | Smoke and fire (Boussinesq) | - | 11.8 | 84.7 |
| `hourglass_sand_2d` | MPM (MLS, elastic / snow / sand / fluid) | 29952 | 216.1 | 4.6 |
| `jelly_cubes_3d` | MPM (MLS, elastic / snow / sand / fluid) | 9200 | 34.2 | 29.3 |
| `kelvin_helmholtz_2d` | Compressible Euler (MUSCL-Hancock + HLLC) | - | 28.7 | 34.9 |
| `lava_flow_volcano_2d` | SPH (weakly compressible) | 144 | 5.4 | 183.5 |
| `poiseuille_channel_2d` | Lattice Boltzmann D2Q9 | - | 7.6 | 131.5 |
| `pouring_apic_2d` | APIC (affine particle-in-cell) | 1408 | 8.1 | 123.4 |
| `rayleigh_benard_2d` | Smoke and fire (Boussinesq) | - | 7.3 | 137.8 |
| `rayleigh_taylor_2d` | Compressible Euler (MUSCL-Hancock + HLLC) | - | 59.9 | 16.7 |
| `sand_column_collapse_2d` | MPM (MLS, elastic / snow / sand / fluid) | 4389 | 26.4 | 37.9 |
| `sand_pile_pbf_2d` | PBF (position based fluids + XPBD solids) | 640 | 1.8 | 564.6 |
| `smoke_plume_2d` | Smoke and fire (Boussinesq) | - | 56.2 | 17.8 |
| `snow_avalanche_2d` | MPM (MLS, elastic / snow / sand / fluid) | 841 | 10.8 | 92.6 |
| `sod_shock_tube_2d` | Compressible Euler (MUSCL-Hancock + HLLC) | - | 2.7 | 370.4 |
| `soft_body_splash_2d` | PBF (position based fluids + XPBD solids) | 4160 | 47.6 | 21.0 |
| `sphere_wake_3d` | Lattice Boltzmann D3Q19 | - | 983.7 | 1.0 |
| `tornado_vortex_3d` | Smoke and fire (Boussinesq) | - | 151.3 | 6.6 |
| `tsunami_city_2d` | APIC (affine particle-in-cell) | 7920 | 21.8 | 45.9 |

## CPU against Metal

| scene | CPU frames / s | Metal frames / s | speed-up |
|---|---:|---:|---:|
| `cylinder_vortex_street_2d` | 21.6 | 132.2 | 6.1x |
| `airfoil_naca0012_2d` | 13.6 | 98.6 | 7.3x |
| `sphere_wake_3d` | 1.0 | 24.8 | 24.3x |

## Thread scaling (CPU)

| scene | 1 thr. | 2 thr. | 4 thr. | 8 thr. | 12 thr. |
|---|---:|---:|---:|---:|---:|
| `dam_break_2d` frames / s | 5.6 | 10.4 | 13.4 | 14.3 | 12.6 |
| speed-up | 1.0x | 1.8x | 2.4x | 2.5x | 2.2x |
| `smoke_plume_2d` frames / s | 15.8 | 19.0 | 20.3 | 19.6 | 17.2 |
| speed-up | 1.0x | 1.2x | 1.3x | 1.2x | 1.1x |

## Reading the numbers

- **Elements** is the particle count when the run starts. Scenes with emitters (lava, pouring, the tsunami) grow
  as they run. A dash marks a grid method; its cost follows the cell count, which is the domain size divided by
  `resolution`.
- **The scenes are tuned to look right, not to run fast.** 20 of the 25 run at about 10 frames per second or more
  on the CPU, which is comfortable to watch in the laboratory. The 3D scenes and the hourglass (30000 MPM
  particles) are slower. The 3D wind tunnel (`sphere_wake_3d`) is meant for Metal, where it runs 24 times faster.
- **Metal** pays off more as the grid grows: 6–7× on the 2D wind tunnels, 24× on the 3D one. In 2D a frame is
  short enough that dispatch overhead and copying results back for display take a large share of the time.
- **Thread scaling is modest** on these scenes. The 2D dam break has only 1800 particles, so beyond four threads
  the work per thread is too small to pay for synchronisation. The smoke plume spends most of its time in the
  pressure solve, and the MIC(0)-preconditioned conjugate gradient is largely sequential (each preconditioner
  sweep depends on the previous cell). On this chip, the four efficiency cores also slow the 12-thread runs, since
  every substep waits for the slowest thread. Larger scenes scale better. A parallel preconditioner (red-black or
  multigrid) is the obvious next step for the grid solvers.

These are measurements of this build on this machine. Results on other hardware are welcome as pull requests to
this file, provided they say which machine and which commit produced them.
