// Lattice Boltzmann building blocks shared by the CPU solver and the Metal backend.
#pragma once

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

#include "fluidx/core/grid.hpp"
#include "fluidx/core/vec.hpp"

namespace fx {

template <int D>
struct Lattice;

template <>
struct Lattice<2> {  // D2Q9
    static constexpr int Q = 9;
    static constexpr int c[9][2] = {{0, 0}, {1, 0}, {0, 1}, {-1, 0}, {0, -1}, {1, 1}, {-1, 1}, {-1, -1}, {1, -1}};
    static constexpr double w[9] = {4.0 / 9, 1.0 / 9, 1.0 / 9, 1.0 / 9, 1.0 / 9, 1.0 / 36, 1.0 / 36, 1.0 / 36, 1.0 / 36};
    static constexpr int opp[9] = {0, 3, 4, 1, 2, 7, 8, 5, 6};
    static double equilibrium(int q, double rho, const Vec<2>& u) {
        double cu = c[q][0] * u[0] + c[q][1] * u[1], uu = u[0] * u[0] + u[1] * u[1];
        return w[q] * rho * (1 + 3 * cu + 4.5 * cu * cu - 1.5 * uu);
    }
};

template <>
struct Lattice<3> {  // D3Q19
    static constexpr int Q = 19;
    static constexpr int c[19][3] = {{0, 0, 0},  {1, 0, 0},   {-1, 0, 0}, {0, 1, 0},   {0, -1, 0}, {0, 0, 1},   {0, 0, -1},
                                     {1, 1, 0},  {-1, -1, 0}, {1, 0, 1},  {-1, 0, -1}, {0, 1, 1},  {0, -1, -1}, {1, -1, 0},
                                     {-1, 1, 0}, {1, 0, -1},  {-1, 0, 1}, {0, 1, -1},  {0, -1, 1}};
    static constexpr double w[19] = {1.0 / 3,  1.0 / 18, 1.0 / 18, 1.0 / 18, 1.0 / 18, 1.0 / 18, 1.0 / 18, 1.0 / 36, 1.0 / 36, 1.0 / 36,
                                     1.0 / 36, 1.0 / 36, 1.0 / 36, 1.0 / 36, 1.0 / 36, 1.0 / 36, 1.0 / 36, 1.0 / 36, 1.0 / 36};
    static constexpr int opp[19] = {0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17};
    static double equilibrium(int q, double rho, const Vec<3>& u) {
        double cu = c[q][0] * u[0] + c[q][1] * u[1] + c[q][2] * u[2], uu = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
        return w[q] * rho * (1 + 3 * cu + 4.5 * cu * cu - 1.5 * uu);
    }
};

// Everything a step needs besides the populations, in lattice units.
template <int D>
struct LatticeSetup {
    IVec<D> n{};
    std::size_t cells = 0;
    std::vector<std::uint8_t> solid;  // 0 fluid, k + 1 obstacle k
    std::vector<double> inlet;        // inlet x-velocity per transverse row (row = cell index / n[0])
    int boundary_x = 0;               // 0 inlet/outlet, 1 periodic
    int walls = 0;                    // 0 free-slip, 1 no-slip, 2 periodic
    double tau0 = 0.6, smagorinsky = 0, inflow = 0;
    int sponge = 0;                 // outlet sponge: tau ramps up to 1 over the last `sponge` columns (wind tunnel only)
    std::array<double, D> force{};  // body acceleration
};

// A lattice link from fluid cell `cell` whose upstream neighbour (cell - c_q) is solid.
struct WallLink {
    std::uint32_t cell = 0;
    std::uint8_t q = 0, owner = 0;    // direction arriving at `cell`; obstacle index + 1
    float qw = 0.5f;                  // fluid fraction of the link (Bouzidi)
    std::int64_t behind = -1;         // fluid cell at cell + c_q, or -1
    std::array<float, 3> wall_u{};    // wall velocity, lattice units
    std::array<float, 3> momentum{};  // momentum given to the wall during the last step
};

// One time step on the CPU: pull streaming with boundary conditions, interpolated bounce-back on the wall
// links, then regularized BGK collision with Guo forcing and Smagorinsky. f holds post-collision populations (shifted
// by -w) and is updated in place; f_in is scratch; rho and u (lattice units) receive the macroscopic state.
template <int D>
void lbm_step_cpu(const LatticeSetup<D>& lat, std::vector<WallLink>& links, std::vector<float>& f, std::vector<float>& f_in,
                  std::vector<float>& rho, std::vector<float>& u);

// GPU implementation of the same step (Metal on Apple platforms).
template <int D>
class LbmKernels {
public:
    virtual ~LbmKernels() = default;
    // Copies the setup, wall links and populations to the device (again after a checkpoint load).
    virtual void upload(const LatticeSetup<D>& lat, const std::vector<WallLink>& links, const std::vector<float>& f) = 0;
    virtual void step(int count) = 0;  // `count` time steps in one submission
    virtual void download(std::vector<float>& f) = 0;
    virtual void download_macroscopic(std::vector<float>& rho, std::vector<float>& u) = 0;
    virtual void download_links(std::vector<WallLink>& links) = 0;
    virtual void set_smagorinsky(double cs) = 0;
};

// Throws std::runtime_error when Metal is unavailable (non-Apple build or no GPU).
template <int D>
std::unique_ptr<LbmKernels<D>> make_metal_lbm_kernels();

}  // namespace fx
