// Metal compute backend for the lattice Boltzmann solver. The three kernels mirror lbm_step_cpu exactly
// (pull streaming with boundaries, Bouzidi wall links, regularized BGK collision) in single precision; the
// shader source is compiled at run time so no offline Metal toolchain is needed.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <stdexcept>
#include <string>

#include "fluidx/solvers/lbm.hpp"

namespace fx {
namespace {

const char* kShader = R"MSL(
#include <metal_stdlib>
using namespace metal;

#if DIM == 2
#define Q 9
constant int CX[9] = {0, 1, 0, -1, 0, 1, -1, -1, 1};
constant int CY[9] = {0, 0, 1, 0, -1, 1, 1, -1, -1};
constant int CZ[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
constant float W[9] = {4.0/9, 1.0/9, 1.0/9, 1.0/9, 1.0/9, 1.0/36, 1.0/36, 1.0/36, 1.0/36};
constant int OPP[9] = {0, 3, 4, 1, 2, 7, 8, 5, 6};
#else
#define Q 19
constant int CX[19] = {0, 1, -1, 0, 0, 0, 0, 1, -1, 1, -1, 0, 0, 1, -1, 1, -1, 0, 0};
constant int CY[19] = {0, 0, 0, 1, -1, 0, 0, 1, -1, 0, 0, 1, -1, -1, 1, 0, 0, 1, -1};
constant int CZ[19] = {0, 0, 0, 0, 0, 1, -1, 0, 0, 1, -1, 1, -1, 0, 0, -1, 1, -1, 1};
constant float W[19] = {1.0/3, 1.0/18, 1.0/18, 1.0/18, 1.0/18, 1.0/18, 1.0/18, 1.0/36, 1.0/36, 1.0/36,
                        1.0/36, 1.0/36, 1.0/36, 1.0/36, 1.0/36, 1.0/36, 1.0/36, 1.0/36, 1.0/36};
constant int OPP[19] = {0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17};
#endif

struct Params {
    int n[3];
    uint cells;
    int boundary_x, walls, sponge, nlinks;
    float tau0, smagorinsky;
    float force[3];
};

struct Link {
    uint cell, q, owner;
    float qw;
    int behind;
    float wall_u[3];
    float momentum[3];
};

inline int cdir(int q, int d) { return d == 0 ? CX[q] : (d == 1 ? CY[q] : CZ[q]); }

inline float feq(int q, float rho, thread const float* u) {
    float cu = 0, uu = 0;
    for (int d = 0; d < DIM; ++d) { cu += cdir(q, d) * u[d]; uu += u[d] * u[d]; }
    return W[q] * rho * (1 + 3 * cu + 4.5f * cu * cu - 1.5f * uu);
}

kernel void stream(device const float* f [[buffer(0)]], device float* f_in [[buffer(1)]],
                   device const uchar* solid [[buffer(2)]], device const float* inlet [[buffer(3)]],
                   device const float* u [[buffer(4)]], device const int* mirror [[buffer(5)]],
                   constant Params& p [[buffer(6)]], uint i [[thread_position_in_grid]]) {
    if (i >= p.cells || solid[i]) return;
    const uint N = p.cells;
    int c[3] = {0, 0, 0};
    uint rem = i;
    for (int d = 0; d < DIM; ++d) { c[d] = int(rem % uint(p.n[d])); rem /= uint(p.n[d]); }
    for (int q = 0; q < Q; ++q) {
        int qs = q, s[3] = {0, 0, 0};
        bool done = false;
        for (int d = 0; d < DIM && !done; ++d) {
            s[d] = c[d] - cdir(q, d);
            if (s[d] >= 0 && s[d] < p.n[d]) continue;
            if (d == 0) {
                if (p.boundary_x == 1) {
                    s[0] = (s[0] + p.n[0]) % p.n[0];
                } else if (s[0] < 0) {
                    float uin = inlet[i / uint(p.n[0])];
                    f_in[q * N + i] = f[OPP[q] * N + i] + 6 * W[q] * CX[q] * uin;
                    done = true;
                } else {
                    float uo[3] = {0, 0, 0};
                    for (int k = 0; k < DIM; ++k) uo[k] = u[i * DIM + k];
                    f_in[q * N + i] = feq(q, 1.0f, uo) - W[q];
                    done = true;
                }
            } else if (p.walls == 2) {
                s[d] = (s[d] + p.n[d]) % p.n[d];
            } else if (p.walls == 1) {
                f_in[q * N + i] = f[OPP[q] * N + i];
                done = true;
            } else {
                qs = mirror[d * Q + qs];
                s[d] = c[d];
            }
        }
        if (done) continue;
        uint j = uint(s[0]);
        if (DIM > 1) j += uint(s[1]) * uint(p.n[0]);
        if (DIM > 2) j += uint(s[2]) * uint(p.n[0]) * uint(p.n[1]);
        f_in[q * N + i] = solid[j] ? f[OPP[q] * N + i] : f[qs * N + j];
    }
}

kernel void links(device const float* f [[buffer(0)]], device float* f_in [[buffer(1)]],
                  device Link* links [[buffer(2)]], constant Params& p [[buffer(3)]],
                  uint k [[thread_position_in_grid]]) {
    if (k >= uint(p.nlinks)) return;
    const uint N = p.cells;
    device Link& l = links[k];
    const int q = int(l.q), qb = OPP[q];
    const uint i = l.cell;
    float out = f[qb * N + i] + W[qb], fq;
    if (l.qw < 0.5f) {
        fq = l.behind >= 0 ? 2 * l.qw * out + (1 - 2 * l.qw) * (f[qb * N + uint(l.behind)] + W[qb]) : out;
    } else {
        fq = out / (2 * l.qw) + (2 * l.qw - 1) / (2 * l.qw) * (f[q * N + i] + W[q]);
    }
    float cu = 0;
    for (int d = 0; d < DIM; ++d) cu += cdir(q, d) * l.wall_u[d];
    fq += 6 * W[q] * cu;
    f_in[q * N + i] = fq - W[q];
    for (int d = 0; d < DIM; ++d) l.momentum[d] = cdir(qb, d) * (out + fq);
}

kernel void collide(device const float* f_in [[buffer(0)]], device float* f [[buffer(1)]],
                    device const uchar* solid [[buffer(2)]], device float* rho [[buffer(3)]],
                    device float* u [[buffer(4)]], constant Params& p [[buffer(5)]],
                    uint i [[thread_position_in_grid]]) {
    if (i >= p.cells || solid[i]) return;
    const uint N = p.cells;
    float fi[Q], r = 1, j[3] = {0, 0, 0};
    for (int q = 0; q < Q; ++q) {
        fi[q] = f_in[q * N + i];
        r += fi[q];
        for (int d = 0; d < DIM; ++d) j[d] += cdir(q, d) * fi[q];
    }
    float v[3] = {0, 0, 0};
    for (int d = 0; d < DIM; ++d) v[d] = j[d] / r + p.force[d] / 2;
    float fe[Q], pi[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, mom[3] = {0, 0, 0};
    for (int q = 0; q < Q; ++q) {
        fe[q] = feq(q, r, v) - W[q];
        for (int a = 0; a < DIM; ++a) {
            mom[a] += cdir(q, a) * (fi[q] - fe[q]);
            for (int b = 0; b < DIM; ++b) pi[a][b] += cdir(q, a) * cdir(q, b) * (fi[q] - fe[q]);
        }
    }
    float tau = p.tau0;
    int into = int(i % uint(p.n[0])) - (p.n[0] - p.sponge);
    if (into > 0) {
        float ramp = float(into) / p.sponge;
        tau = max(tau, p.tau0 + (1 - p.tau0) * ramp * ramp);
    }
    if (p.smagorinsky > 0) {
        float qn = 0;
        for (int a = 0; a < DIM; ++a)
            for (int b = 0; b < DIM; ++b) qn += pi[a][b] * pi[a][b];
        float cs2 = p.smagorinsky * p.smagorinsky;
        tau = 0.5f * (tau + sqrt(tau * tau + 18 * M_SQRT2_F * cs2 * sqrt(qn) / r));
    }
    const float omega = 1 / tau;
    for (int q = 0; q < Q; ++q) {
        float cu = 0, fterm = 0, reg = 0;
        for (int d = 0; d < DIM; ++d) cu += cdir(q, d) * v[d];
        for (int d = 0; d < DIM; ++d) fterm += (3 * (cdir(q, d) - v[d]) + 9 * cu * cdir(q, d)) * p.force[d] * r;
        for (int a = 0; a < DIM; ++a) {
            reg += 3 * cdir(q, a) * mom[a];
            for (int b = 0; b < DIM; ++b) reg += 4.5f * (cdir(q, a) * cdir(q, b) - (a == b ? 1.0f / 3 : 0.0f)) * pi[a][b];
        }
        f[q * N + i] = fe[q] + (1 - omega) * W[q] * reg + (1 - omega / 2) * W[q] * fterm;
    }
    rho[i] = r;
    for (int d = 0; d < DIM; ++d) u[i * DIM + d] = v[d];
}
)MSL";

struct GpuParams {
    int n[3];
    std::uint32_t cells;
    int boundary_x, walls, sponge, nlinks;
    float tau0, smagorinsky;
    float force[3];
};

struct GpuLink {
    std::uint32_t cell, q, owner;
    float qw;
    std::int32_t behind;
    float wall_u[3];
    float momentum[3];
};
static_assert(sizeof(GpuLink) == 44, "must match the Link struct in the shader");

template <int D>
class MetalLbm final : public LbmKernels<D> {
public:
    MetalLbm() {
        device_ = MTLCreateSystemDefaultDevice();
        if (!device_) throw std::runtime_error("no Metal device available");
        queue_ = [device_ newCommandQueue];
        MTLCompileOptions* opts = [MTLCompileOptions new];
        opts.preprocessorMacros = @{@"DIM" : @(D)};
        // No fast-math reassociation: closer parity with the CPU path.
        if (@available(macOS 15.0, *)) {
            opts.mathMode = MTLMathModeSafe;
        } else {
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
            opts.fastMathEnabled = NO;
#pragma clang diagnostic pop
        }
        NSError* err = nil;
        id<MTLLibrary> lib = [device_ newLibraryWithSource:[NSString stringWithUTF8String:kShader] options:opts error:&err];
        if (!lib) throw std::runtime_error(std::string("Metal shader compilation failed: ") + err.localizedDescription.UTF8String);
        stream_ = pipeline(lib, @"stream");
        links_ = pipeline(lib, @"links");
        collide_ = pipeline(lib, @"collide");
    }

    void upload(const LatticeSetup<D>& lat, const std::vector<WallLink>& links, const std::vector<float>& f) override {
        cells_ = lat.cells;
        params_ = {};
        for (int d = 0; d < D; ++d) params_.n[d] = lat.n[d];
        params_.n[2] = D == 3 ? lat.n[D - 1] : 1;
        params_.cells = static_cast<std::uint32_t>(lat.cells);
        params_.boundary_x = lat.boundary_x;
        params_.walls = lat.walls;
        params_.sponge = lat.sponge;
        params_.nlinks = static_cast<int>(links.size());
        params_.tau0 = static_cast<float>(lat.tau0);
        params_.smagorinsky = static_cast<float>(lat.smagorinsky);
        for (int d = 0; d < D; ++d) params_.force[d] = static_cast<float>(lat.force[d]);
        constexpr int Q = Lattice<D>::Q;
        std::vector<int> mirror(3 * Q, 0);
        for (int d = 0; d < D; ++d)
            for (int q = 0; q < Q; ++q)
                for (int r = 0; r < Q; ++r) {
                    bool same = true;
                    for (int k = 0; k < D; ++k) same &= Lattice<D>::c[r][k] == (k == d ? -Lattice<D>::c[q][k] : Lattice<D>::c[q][k]);
                    if (same) mirror[d * Q + q] = r;
                }
        std::vector<float> inlet(lat.inlet.begin(), lat.inlet.end());
        std::vector<GpuLink> gl(links.size());
        for (std::size_t k = 0; k < links.size(); ++k) {
            const WallLink& l = links[k];
            gl[k] = {l.cell, l.q, l.owner, l.qw, static_cast<std::int32_t>(l.behind), {l.wall_u[0], l.wall_u[1], l.wall_u[2]}, {0, 0, 0}};
        }
        f_ = buffer(f.data(), f.size() * sizeof(float));
        f_in_ = buffer(f.data(), f.size() * sizeof(float));
        solid_ = buffer(lat.solid.data(), lat.solid.size());
        inlet_ = buffer(inlet.data(), inlet.size() * sizeof(float));
        mirror_ = buffer(mirror.data(), mirror.size() * sizeof(int));
        links_buf_ = buffer(gl.data(), std::max<std::size_t>(1, gl.size()) * sizeof(GpuLink));
        rho_ = buffer(nullptr, lat.cells * sizeof(float));
        u_ = buffer(nullptr, lat.cells * D * sizeof(float));
        // Initial macroscopic state from the populations (outlet and probes read u before the first collide).
        float* rp = static_cast<float*>(rho_.contents);
        float* up = static_cast<float*>(u_.contents);
        for (std::size_t i = 0; i < lat.cells; ++i) {
            double r = 1, j[3] = {0, 0, 0};
            for (int q = 0; q < Q; ++q) {
                r += f[q * lat.cells + i];
                for (int d = 0; d < D; ++d) j[d] += Lattice<D>::c[q][d] * f[q * lat.cells + i];
            }
            rp[i] = static_cast<float>(r);
            for (int d = 0; d < D; ++d) up[i * D + d] = static_cast<float>(j[d] / r);
        }
    }

    void step(int count) override {
        id<MTLCommandBuffer> cb = [queue_ commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        for (int s = 0; s < count; ++s) {
            if (s > 0) [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
            encode_step(enc);
        }
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        if (cb.error) throw std::runtime_error(std::string("Metal command failed: ") + cb.error.localizedDescription.UTF8String);
    }

    void encode_step(id<MTLComputeCommandEncoder> enc) {
        [enc setComputePipelineState:stream_];
        [enc setBuffer:f_ offset:0 atIndex:0];
        [enc setBuffer:f_in_ offset:0 atIndex:1];
        [enc setBuffer:solid_ offset:0 atIndex:2];
        [enc setBuffer:inlet_ offset:0 atIndex:3];
        [enc setBuffer:u_ offset:0 atIndex:4];
        [enc setBuffer:mirror_ offset:0 atIndex:5];
        [enc setBytes:&params_ length:sizeof(params_) atIndex:6];
        dispatch(enc, stream_, cells_);
        if (params_.nlinks > 0) {
            [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
            [enc setComputePipelineState:links_];
            [enc setBuffer:f_ offset:0 atIndex:0];
            [enc setBuffer:f_in_ offset:0 atIndex:1];
            [enc setBuffer:links_buf_ offset:0 atIndex:2];
            [enc setBytes:&params_ length:sizeof(params_) atIndex:3];
            dispatch(enc, links_, static_cast<std::size_t>(params_.nlinks));
        }
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
        [enc setComputePipelineState:collide_];
        [enc setBuffer:f_in_ offset:0 atIndex:0];
        [enc setBuffer:f_ offset:0 atIndex:1];
        [enc setBuffer:solid_ offset:0 atIndex:2];
        [enc setBuffer:rho_ offset:0 atIndex:3];
        [enc setBuffer:u_ offset:0 atIndex:4];
        [enc setBytes:&params_ length:sizeof(params_) atIndex:5];
        dispatch(enc, collide_, cells_);
    }

    void download(std::vector<float>& f) override { copy_out(f_, f, f.size()); }
    void download_macroscopic(std::vector<float>& rho, std::vector<float>& u) override {
        copy_out(rho_, rho, rho.size());
        copy_out(u_, u, u.size());
    }
    void download_links(std::vector<WallLink>& links) override {
        const GpuLink* gl = static_cast<const GpuLink*>(links_buf_.contents);
        for (std::size_t k = 0; k < links.size(); ++k)
            for (int d = 0; d < 3; ++d) links[k].momentum[d] = gl[k].momentum[d];
    }
    void set_smagorinsky(double cs) override { params_.smagorinsky = static_cast<float>(cs); }

private:
    id<MTLDevice> device_ = nil;
    id<MTLCommandQueue> queue_ = nil;
    id<MTLComputePipelineState> stream_ = nil, links_ = nil, collide_ = nil;
    id<MTLBuffer> f_ = nil, f_in_ = nil, solid_ = nil, inlet_ = nil, mirror_ = nil, links_buf_ = nil, rho_ = nil, u_ = nil;
    GpuParams params_{};
    std::size_t cells_ = 0;

    id<MTLComputePipelineState> pipeline(id<MTLLibrary> lib, NSString* name) {
        NSError* err = nil;
        id<MTLComputePipelineState> p = [device_ newComputePipelineStateWithFunction:[lib newFunctionWithName:name] error:&err];
        if (!p) throw std::runtime_error(std::string("Metal pipeline failed: ") + err.localizedDescription.UTF8String);
        return p;
    }
    // Shared storage: Apple GPUs use unified memory, so the CPU reads results without a blit.
    id<MTLBuffer> buffer(const void* data, std::size_t bytes) {
        bytes = std::max<std::size_t>(bytes, 4);
        id<MTLBuffer> b = data ? [device_ newBufferWithBytes:data length:bytes options:MTLResourceStorageModeShared]
                               : [device_ newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        if (!b) throw std::runtime_error("Metal buffer allocation failed (" + std::to_string(bytes) + " bytes)");
        return b;
    }
    static void copy_out(id<MTLBuffer> b, std::vector<float>& dst, std::size_t n) {
        const float* src = static_cast<const float*>(b.contents);
        std::copy(src, src + n, dst.begin());
    }
    static void dispatch(id<MTLComputeCommandEncoder> enc, id<MTLComputePipelineState> p, std::size_t count) {
        NSUInteger w = std::min<NSUInteger>(p.maxTotalThreadsPerThreadgroup, 256);
        [enc dispatchThreads:MTLSizeMake(count, 1, 1) threadsPerThreadgroup:MTLSizeMake(w, 1, 1)];
    }
};

}  // namespace

template <int D>
std::unique_ptr<LbmKernels<D>> make_metal_lbm_kernels() {
    @autoreleasepool {
        return std::make_unique<MetalLbm<D>>();
    }
}
template std::unique_ptr<LbmKernels<2>> make_metal_lbm_kernels<2>();
template std::unique_ptr<LbmKernels<3>> make_metal_lbm_kernels<3>();

}  // namespace fx
