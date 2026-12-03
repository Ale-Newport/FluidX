// Uniform-grid neighbor search built with a counting sort (O(N), deterministic).
// Cell size equals the interaction radius, so a query visits 3^D cells.
#pragma once

#include <algorithm>
#include <cstdint>
#include <vector>

#include "fluidx/core/grid.hpp"
#include "fluidx/core/parallel.hpp"
#include "fluidx/core/vec.hpp"

namespace fx {

template <int D>
class NeighborGrid {
public:
    void build(const std::vector<Vec<D>>& pos, Real radius, const Vec<D>& lo, const Vec<D>& hi) {
        radius_ = radius;
        lo_ = lo;
        std::size_t cells = 1;
        for (int d = 0; d < D; ++d) {
            n_[d] = std::max(1, static_cast<int>(std::ceil((hi[d] - lo[d]) / radius)) + 1);
            cells *= static_cast<std::size_t>(n_[d]);
        }
        if (cells > kMaxGridSamples) throw std::length_error("neighbor grid too fine for the domain");
        start_.assign(cells + 1, 0);
        cell_of_.resize(pos.size());
        parallel_for(0, pos.size(), [&](std::size_t i) { cell_of_[i] = static_cast<std::uint32_t>(cell_index(cell_coord(pos[i]))); });
        for (std::uint32_t c : cell_of_) ++start_[c + 1];
        for (std::size_t c = 0; c < cells; ++c) start_[c + 1] += start_[c];
        sorted_.resize(pos.size());
        std::vector<std::uint32_t> fill(start_.begin(), start_.end() - 1);
        for (std::size_t i = 0; i < pos.size(); ++i) sorted_[fill[cell_of_[i]]++] = static_cast<std::uint32_t>(i);
    }

    // fn(j) for every particle j in the 3^D cells around p (includes p itself if indexed).
    template <class F>
    void for_each_candidate(const Vec<D>& p, F&& fn) const {
        IVec<D> c = cell_coord(p);
        IVec<D> o{};
        for (int k = 0; k < kStencil; ++k) {
            int r = k;
            bool ok = true;
            for (int d = 0; d < D; ++d) {
                o[d] = c[d] + (r % 3) - 1;
                r /= 3;
                if (o[d] < 0 || o[d] >= n_[d]) {
                    ok = false;
                    break;
                }
            }
            if (!ok) continue;
            std::size_t ci = cell_index(o);
            for (std::uint32_t s = start_[ci]; s < start_[ci + 1]; ++s) fn(sorted_[s]);
        }
    }

    // Particle indices ordered by cell: iterating in this order improves cache locality.
    const std::vector<std::uint32_t>& sorted() const { return sorted_; }

private:
    static constexpr int kStencil = D == 2 ? 9 : 27;

    IVec<D> cell_coord(const Vec<D>& p) const {
        IVec<D> c{};
        for (int d = 0; d < D; ++d) c[d] = std::clamp(static_cast<int>(std::floor((p[d] - lo_[d]) / radius_)), 0, n_[d] - 1);
        return c;
    }
    std::size_t cell_index(const IVec<D>& c) const {
        std::size_t i = static_cast<std::size_t>(c[D - 1]);
        for (int d = D - 2; d >= 0; --d) i = i * static_cast<std::size_t>(n_[d]) + static_cast<std::size_t>(c[d]);
        return i;
    }

    Real radius_ = 1;
    Vec<D> lo_{};
    IVec<D> n_{};
    std::vector<std::uint32_t> start_, cell_of_, sorted_;
};

}  // namespace fx
