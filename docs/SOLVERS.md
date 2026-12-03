# Solvers

FluidX has eight simulation methods. Each one is written from the cited papers and textbooks. The code is in
`src/fluidx/solvers/`, and every source file names its section here. Units are SI throughout (m, s, kg, K, Pa).

| id | method | dims | bodies | typical use |
|---|---|---|---|---|
| `sph` | weakly compressible SPH | 2D, 3D | rigid (two-way) | splashing liquids, dam breaks, lava |
| `pbf` | Position Based Fluids, unified particles | 2D, 3D | rigid, soft (XPBD), grains | interactive liquids with bodies and sand |
| `flip` | PIC / FLIP / APIC | 2D, 3D | static obstacles | detailed free-surface liquid |
| `eulerian` | level-set liquid | 2D, 3D | static obstacles | smooth free surfaces |
| `smoke` | incompressible gas, heat, combustion | 2D, 3D | static obstacles | smoke, fire, convection |
| `mpm` | MLS-MPM | 2D, 3D | rigid (two-way), elastic, snow, sand | granular flow, soft bodies, avalanches |
| `lbm` | lattice Boltzmann D2Q9 / D3Q19 | 2D, 3D | static obstacles | wind tunnel, drag, lift, Strouhal |
| `euler` | compressible Euler, finite volume | 2D, 3D | static obstacles | shocks, blast waves, shear instabilities |

Every solver has the same interface (`fx::Solver` in `src/fluidx/solver.hpp`): `advance(frame_dt)` takes as many
substeps as its stability limit needs, then particles, fields, diagnostics, live parameters, serialization and a
state hash. `fluidx info <scene>` lists a scene's adjustable parameters with their units and ranges. A
`solver.params` key that the chosen solver never reads is an error, which catches typos.

## SPH

Weakly compressible SPH (Becker & Teschner 2007). Densities come from the kernel sum
ρᵢ = Σⱼ mⱼ W(xᵢ − xⱼ, h) (number-density form for multiple fluids, Solenthaler & Pajarola 2008). Pressure comes
from the Tait equation of state

  pᵢ = ρ₀ c² / γ · ((ρᵢ / ρ₀)^γ − 1),  γ = `eos_exponent` (7), c = `sound_speed` (10 × the reference speed).

The momentum equation is the symmetric pressure gradient plus Morris et al. (1997) laminar viscosity and optional
Monaghan artificial viscosity α (`artificial_viscosity`). Surface tension uses the cohesion kernel of Akinci et al.
(2013). Walls, obstacles and rigid bodies are sampled as boundary particles (Akinci et al. 2012); the force they
receive is applied back to rigid bodies, which makes the coupling two-way. Heat conduction follows Cleary &
Monaghan (1999), and viscosity can rise as the fluid cools, μ(T) = μ₀ exp(b (T₀ − T)), capped at 10⁴ μ₀, where b is
`viscosity_temperature_coeff`.

Time step: Δt = CFL · h / (c + |v|max). With c = 10 |v|max the density error stays near 1 %.

Limits: the fluid is slightly compressible and the free surface is one particle thick. Air is not simulated.

## PBF

Position Based Fluids (Macklin & Müller 2013) in a unified particle solver (Macklin et al. 2014). Each fluid
particle carries the density constraint Cᵢ = ρᵢ / ρ₀ − 1, solved by Jacobi iterations (`iterations`) with
constraint-force-mixing relaxation ε (`relaxation`) and the tensile-instability correction s_corr. Rigid bodies are
shape-matched particle clusters (Müller et al. 2005). Soft bodies are XPBD lattice springs (Macklin et al. 2016)
that break when stretched past `fracture_strain`. Grains use contact constraints with Coulomb friction
(`granular_friction`). Fluid–solid contacts are mass-weighted, so every interaction conserves momentum.

Limits: stiffness depends on the iteration count and the substeps. PBF trades accuracy for stability and is not a
validated pressure solver.

## PIC / FLIP / APIC

Hybrid particle-grid liquid. Particles carry velocity and transfer it to a staggered MAC grid. The grid adds
gravity, then the pressure projection solves ∇·(Δt/ρ ∇p) = ∇·u* with a MIC(0)-preconditioned conjugate gradient
(Bridson 2015, ch. 5). The free surface uses ghost-fluid boundary conditions. Particles get their velocity back by:

- **PIC**: interpolating the new grid velocity (very dissipative);
- **FLIP**: adding the grid velocity change (Zhu & Bridson 2005), blended with PIC by `flip_ratio`;
- **APIC**: storing an affine matrix per particle (Jiang et al. 2015), which conserves angular momentum without
  FLIP noise.

Choose the transfer with `"transfer": "pic" | "flip" | "apic"`. Time step: CFL on the grid velocity.

## Eulerian level-set liquid

The liquid is the region φ < 0 of a signed distance field on the MAC grid (Osher & Sethian 1988; Foster & Fedkiw
2001, without marker particles). Velocity and φ are advected semi-Lagrangian with an RK2 backtrace. The pressure
projection is the same as FLIP's. φ is redistanced by fast sweeping (Zhao 2005). Advection loses volume, so a global
correction shifts φ each step to restore the initial volume (`volume_correction`).

Limits: thin sheets and droplets smaller than about two cells disappear.

## Smoke and fire

Incompressible gas on a MAC grid with Boussinesq buoyancy, an upward acceleration

  a = B |g| (T − T₀) / T₀ − w s,

where T₀ is the ambient temperature, B is `buoyancy` (1 = ideal gas), s is the smoke density and w is
`smoke_weight`. Smoke, temperature and water mist are advected
semi-Lagrangian or with MacCormack (Selle et al. 2008; `maccormack`). Vorticity confinement (Fedkiw, Stam & Jensen
2001) puts back small-scale swirl. Heat diffusion ∂T/∂t = κ ∇²T is implicit (backward Euler, conjugate gradient).

Combustion is a one-step model for static fuel (wood, vegetation). Fuel hotter than `ignition_temperature` burns at
`burn_rate`, limited by the fuel left. Burning releases `heat_release`, emits soot and adds a divergence source for
gas expansion. Water mist absorbs heat and smothers burning. A gas burner is modelled as a hot emitter.

Heaters hold a fixed temperature. They drive Rayleigh–Bénard convection in `rayleigh_benard_2d`.

## MPM

Moving Least Squares MPM (Hu et al. 2018) with quadratic B-splines and APIC transfers. Each particle carries a
deformation gradient F. Its stress comes from the material model:

- **elastic**: fixed-corotated hyperelasticity, ψ = μ Σ(σᵢ − 1)² + λ/2 (J − 1)² (Stomakhin et al. 2012);
- **snow**: fixed-corotated with clamped singular values and hardening ξ (Stomakhin et al. 2013);
- **sand**: Hencky strain with a Drucker–Prager return mapping on the friction angle (Klar et al. 2016);
- **fluid**: weakly compressible pressure on J with Newtonian viscosity.

Rigid bodies couple two-way through the grid. A grid node inside a body takes the body's velocity, with
no-penetration and Coulomb friction, and the momentum change goes back into the body. Time step: CFL on the grid
velocity and the elastic wave speed.

Limits: fluid–sand mixing has no pore-pressure model, so mixtures blend rather than separate.

## LBM

Lattice Boltzmann wind tunnel, D2Q9 in 2D and D3Q19 in 3D. Collision is regularized BGK, with relaxation time

  τ = 1/2 + 3 ν Δt / Δx²,

and an optional Smagorinsky subgrid model (`smagorinsky`) that raises τ locally in turbulent cells. Body forces use
Guo forcing. Obstacles use interpolated (Bouzidi) bounce-back. The inlet is a moving-wall velocity condition and the
outlet holds a constant pressure. Side walls can be free-slip, no-slip or periodic.

The time step comes from `lattice_velocity`: the fastest prescribed speed moves that many cells per step. The
default 0.1 gives a lattice Mach number of about 0.17. Forces on obstacles come from momentum exchange. They give
C_D = 2F_x / (ρ U² D) and C_L, and the Strouhal number St = f D / U comes from zero crossings of the lift signal.

Populations are stored shifted (f − w) in single precision, so small deviations from rest stay accurate. FluidX3D
uses the same idea; FluidX implements it independently. A Metal compute backend
(`src/fluidx/backends/metal/lbm_metal.mm`) runs the same scheme on Apple GPUs (`--backend metal`).

The solver warns when τ is close to 1/2 (unstable without a subgrid model) or above 2 (walls drift), and when the
Mach number goes above 0.4.

## Compressible Euler

Finite-volume solution of the Euler equations for an ideal gas, p = (γ − 1) ρ e (γ = `gamma`). Reconstruction is
MUSCL-Hancock (van Leer 1979; Toro 2009, ch. 14) on primitive variables with a monotonized-central limiter,
dimensionally unsplit. Face fluxes come from the HLLC Riemann solver (Toro, Spruce & Speares 1994). Gravity enters
as a source term, which drives Rayleigh–Taylor. Walls reflect, sides can be outflow or periodic, and obstacles are
staircase solids. Time step: Δt = CFL · Δx / max(|u| + a).

## Rigid bodies

Shared by SPH, PBF and MPM (`rigid.hpp`). Bodies carry surface sample points where the fluid solvers apply forces.
Contacts with static solids, walls and other bodies are resolved with sequential impulses. 2D bodies move in xy
and rotate about z.

## References

- Akinci, N. et al. (2012). Versatile rigid-fluid coupling for incompressible SPH. ACM TOG 31(4).
- Akinci, N., Akinci, G. & Teschner, M. (2013). Versatile surface tension and adhesion for SPH fluids. ACM TOG 32(6).
- Becker, M. & Teschner, M. (2007). Weakly compressible SPH for free surface flows. SCA.
- Bouzidi, M., Firdaouss, M. & Lallemand, P. (2001). Momentum transfer of a Boltzmann-lattice fluid with boundaries. Phys. Fluids 13.
- Bridson, R. (2015). Fluid Simulation for Computer Graphics, 2nd ed. CRC Press.
- Cleary, P. W. & Monaghan, J. J. (1999). Conduction modelling using SPH. J. Comput. Phys. 148.
- Fedkiw, R., Stam, J. & Jensen, H. W. (2001). Visual simulation of smoke. SIGGRAPH.
- Foster, N. & Fedkiw, R. (2001). Practical animation of liquids. SIGGRAPH.
- Guo, Z., Zheng, C. & Shi, B. (2002). Discrete lattice effects on the forcing term in the LBM. Phys. Rev. E 65.
- Hu, Y. et al. (2018). A moving least squares material point method with displacement discontinuity and two-way rigid body coupling. ACM TOG 37(4).
- Jiang, C. et al. (2015). The affine particle-in-cell method. ACM TOG 34(4).
- Klár, G. et al. (2016). Drucker-Prager elastoplasticity for sand animation. ACM TOG 35(4).
- Macklin, M. & Müller, M. (2013). Position based fluids. ACM TOG 32(4).
- Macklin, M. et al. (2014). Unified particle physics for real-time applications. ACM TOG 33(4).
- Macklin, M., Müller, M. & Chentanez, N. (2016). XPBD: position-based simulation of compliant constrained dynamics. MIG.
- Morris, J. P., Fox, P. J. & Zhu, Y. (1997). Modeling low Reynolds number incompressible flows using SPH. J. Comput. Phys. 136.
- Müller, M. et al. (2005). Meshless deformations based on shape matching. ACM TOG 24(3).
- Osher, S. & Sethian, J. A. (1988). Fronts propagating with curvature-dependent speed. J. Comput. Phys. 79.
- Selle, A. et al. (2008). An unconditionally stable MacCormack method. J. Sci. Comput. 35.
- Solenthaler, B. & Pajarola, R. (2008). Density contrast SPH interfaces. SCA.
- Stomakhin, A. et al. (2013). A material point method for snow simulation. ACM TOG 32(4).
- Toro, E. F. (2009). Riemann Solvers and Numerical Methods for Fluid Dynamics, 3rd ed. Springer.
- Toro, E. F., Spruce, M. & Speares, W. (1994). Restoration of the contact surface in the HLL Riemann solver. Shock Waves 4.
- van Leer, B. (1979). Towards the ultimate conservative difference scheme V. J. Comput. Phys. 32.
- Zhao, H. (2005). A fast sweeping method for Eikonal equations. Math. Comp. 74.
- Zhu, Y. & Bridson, R. (2005). Animating sand as a fluid. ACM TOG 24(3).
