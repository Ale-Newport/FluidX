# Validation

Every solver is checked against analytic solutions or published measurements. The checks are part of the test
suite and run on every push, on macOS, Linux and Windows:

```bash
ctest --preset release                                 # everything
./build/release/tests/fluidx_tests "[validation]"      # only the validation cases
PYTHONPATH=build/release/python python bench/validate.py   # measured values behind the tables below
```

The tests assert tolerances. `bench/validate.py` prints the measured numbers, which are recorded below for the
bundled scenes. Those numbers were measured on an Apple M2 Max (CPU backend, release build).

## Summary

| case | method | reference | test (`tests/`) | tolerance asserted |
|---|---|---|---|---|
| Hydrostatic pressure | SPH | p = ρ g d | `test_sph.cpp` "SPH hydrostatic pressure matches rho g depth" | 10 % on the depth-binned mean, density error < 1.5 % |
| Hydrostatic pressure | FLIP, Eulerian | p = ρ g d | `test_grid_liquids.cpp` "Grid liquids reproduce hydrostatic pressure" | 5 % |
| Poiseuille flow | LBM D2Q9 | u(y) = 4 u_max y (H − y) / H² | `test_lbm.cpp` "LBM Poiseuille flow matches the parabolic profile" | 1 % of u_max |
| Square-duct flow | LBM D3Q19 | analytic Fourier series | `test_lbm.cpp` "LBM D3Q19 square-duct flow ..." | 1 % of the peak |
| Couette flow | LBM | linear profile | `test_lbm.cpp` "LBM Couette flow is linear ..." | 1 % of the wall speed |
| Free fall | rigid body | y₀ − g t² / 2 | `test_sph.cpp` "Rigid body free fall follows y0 - g t^2 / 2" | 1 % |
| Free fall then rebound | MPM elastic | y₀ − g t² / 2 | `test_mpm.cpp` "MPM elastic block falls freely, then rebounds" | 5 mm before contact |
| Buoyancy | SPH + rigid | Archimedes | `test_sph.cpp` "SPH buoyancy: light box floats half submerged, dense box sinks" | 2 cm of the waterline |
| Buoyancy | PBF + rigid | Archimedes | `test_pbf.cpp` "PBF light rigid box floats at the waterline" | within the expected band |
| Buoyancy | MPM + rigid | Archimedes | `test_mpm.cpp` "MPM rigid bodies float or sink by density ..." | 6 cm |
| Heat diffusion | smoke (thermal) | Fourier series | `test_smoke.cpp` "Heat diffusion matches the analytic Fourier series" | 3 % of the amplitude |
| Dam break, surge front | SPH | Martin & Moyce (1952) | `test_sph.cpp` "SPH dam break surge front follows Martin & Moyce" | −5 % to +15 % |
| Dam break, volume | FLIP, Eulerian | conservation | `test_grid_liquids.cpp` "Dam break keeps the liquid's volume" | half a cell along the free surface |
| Sod shock tube | compressible Euler | exact Riemann solution | `test_euler.cpp` "Sod shock tube matches the exact Riemann solution" | L1 density error < 0.004 |
| Cylinder, Re = 20 | LBM | Schäfer & Turek (1996) 2D-1 | `test_lbm.cpp` "LBM cylinder at Re = 20 ..." | C_D within 3 % of 5.58 |
| Cylinder, Re = 100 | LBM | Schäfer & Turek (1996) 2D-2 | `test_lbm.cpp` "LBM cylinder at Re = 100 ..." | St within 0.015 of 0.30, max C_D within 5 % |
| Water at rest | PBF | incompressible, still | `test_pbf.cpp` "PBF water at rest stays incompressible and still" | density error < 4 % |
| Granular collapse | MPM sand | qualitative (Lube et al. 2005) | `test_mpm.cpp` "MPM sand column collapses into a pile, water spreads" | runout band, comes to rest |

## Dam break surge front

Scene `dam_break_2d`: a 0.3 m × 0.6 m water column (n² = 2), SPH with 1 cm particles. The front is the 99.5th
percentile of the particle x positions within 3 cm of the floor, so a single splashed particle does not count.

| T = t √(2g/a) | Z measured (Martin & Moyce) | Z FluidX | difference |
|---:|---:|---:|---:|
| 1.43 | 1.67 | 1.90 | +13 % |
| 1.83 | 2.11 | 2.34 | +11 % |
| 2.20 | 2.56 | 2.77 | +8 % |
| 2.51 | 3.00 | 3.18 | +6 % |
| 2.81 | 3.44 | 3.59 | +4 % |

The simulated front runs ahead of the experiment, and the gap closes as the front settles. Numerical studies of
this case, SPH and grid alike, report the same lead. The usual explanation is that the experimental gate took time
to lift, and the simulation has no gate.

## Plane Poiseuille flow

Scene `poiseuille_channel_2d`: LBM, a 0.1 m channel, mean inflow 0.05 m/s, Re = 50, 5 mm cells, after 15 s.

| x [m] | centreline u [m/s] (exact 0.0750) | max deviation from the parabola |
|---:|---:|---:|
| 0.05 | 0.0582 | 22.4 % |
| 0.30 | 0.0741 | 1.1 % |
| 0.60 | 0.0758 | 1.4 % |
| 0.90 | 0.0771 | 2.9 % |

The inlet is uniform, so the profile develops over the entrance length L ≈ 0.05 Re H = 0.25 m. Past it the
parabola holds to about 1 %. Near the constant-pressure outlet the deviation grows to 3 %. The unit test drives a
channel with a body force instead, so the flow is developed everywhere, and asserts 1 %.

## Cylinder wake

Scene `cylinder_vortex_street_2d`: the Schäfer & Turek 2D-2 benchmark (D = 0.1 m, channel 2.2 m × 0.41 m,
parabolic inflow with mean 1 m/s, Re = 100), LBM with 5 mm cells, over 8 s.

| quantity | FluidX | Schäfer & Turek (1996) |
|---|---:|---:|
| Strouhal number | 0.300 | 0.295 – 0.305 |
| max drag coefficient | 3.31 | 3.22 – 3.24 |

The drag is 2.5 % high at this resolution (20 cells across the cylinder). The unit test runs the same geometry and resolution.

## What is not validated

- PBF is a position-based method. Its stiffness depends on the iteration count, so it is checked for stability,
  incompressibility and buoyancy only, not against pressure data.
- The combustion model is a one-step visual model and is not compared with flame measurements.
- MPM snow and sand are checked qualitatively (the pile forms, the runout stays in a band, everything comes to
  rest). They are not matched to measured runout curves.
- Two-way coupling is checked through buoyancy and free fall, not through impact forces.

## References

- Martin, J. C. & Moyce, W. J. (1952). An experimental study of the collapse of liquid columns on a rigid horizontal
  plane. Phil. Trans. R. Soc. A 244, 312–324.
- Schäfer, M. & Turek, S. (1996). Benchmark computations of laminar flow around a cylinder. Notes on Numerical Fluid
  Mechanics 52, 547–566.
- Sod, G. A. (1978). A survey of several finite difference methods for systems of nonlinear hyperbolic conservation
  laws. J. Comput. Phys. 27, 1–31.
- Lube, G. et al. (2005). Collapses of two-dimensional granular columns. Phys. Rev. E 72, 041301.
