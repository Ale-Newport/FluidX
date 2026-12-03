// Small deterministic PRNG (SplitMix64). Same seed -> same sequence on every platform,
// unlike std::uniform_real_distribution whose output is implementation-defined.
#pragma once

#include <cstddef>
#include <cstdint>

namespace fx {

class Rng {
public:
    explicit Rng(std::uint64_t seed = 1) : s_(seed) {}
    std::uint64_t next() {
        std::uint64_t z = (s_ += 0x9E3779B97F4A7C15ull);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return z ^ (z >> 31);
    }
    double uniform() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }  // [0, 1)
    double uniform(double a, double b) { return a + (b - a) * uniform(); }

private:
    std::uint64_t s_;
};

// Stable 64-bit FNV-1a hash over raw bytes; used for determinism checks and file checksums.
inline std::uint64_t fnv1a(const void* data, std::size_t bytes, std::uint64_t h = 1469598103934665603ull) {
    const auto* p = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < bytes; ++i) {
        h ^= p[i];
        h *= 1099511628211ull;
    }
    return h;
}

}  // namespace fx
