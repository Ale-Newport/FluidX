// Deterministic data-parallel loops on a persistent thread pool.
//
// Work is split into fixed chunks that depend only on the range and the chunk
// size, never on the number of threads, so reductions give bit-identical
// results on every machine and every run.
#pragma once

#include <cstddef>
#include <functional>
#include <vector>

namespace fx {

// Number of worker threads (including the caller). Defaults to hardware concurrency.
int thread_count();
// Override the worker count; 1 runs everything serially, 0 restores the hardware default.
void set_thread_count(int n);

// Runs fn(chunk_begin, chunk_end) over [begin, end) split into chunks of `grain` items.
void parallel_chunks(std::size_t begin, std::size_t end, std::size_t grain, const std::function<void(std::size_t, std::size_t)>& fn);

template <class F>
void parallel_for(std::size_t begin, std::size_t end, F&& fn, std::size_t grain = 1024) {
    parallel_chunks(begin, end, grain, [&](std::size_t b, std::size_t e) {
        for (std::size_t i = b; i < e; ++i) fn(i);
    });
}

// Deterministic sum: per-chunk partial sums are combined in chunk order.
template <class T, class F>
T parallel_sum(std::size_t begin, std::size_t end, F&& fn, std::size_t grain = 4096) {
    if (end <= begin) return T{};
    const std::size_t chunks = (end - begin + grain - 1) / grain;
    std::vector<T> partial(chunks, T{});
    parallel_chunks(begin, end, grain, [&](std::size_t b, std::size_t e) {
        T s{};
        for (std::size_t i = b; i < e; ++i) s += fn(i);
        partial[(b - begin) / grain] = s;
    });
    T total{};
    for (const T& p : partial) total += p;
    return total;
}

template <class T, class F>
T parallel_max(std::size_t begin, std::size_t end, T init, F&& fn, std::size_t grain = 4096) {
    if (end <= begin) return init;
    const std::size_t chunks = (end - begin + grain - 1) / grain;
    std::vector<T> partial(chunks, init);
    parallel_chunks(begin, end, grain, [&](std::size_t b, std::size_t e) {
        T m = init;
        for (std::size_t i = b; i < e; ++i) {
            T x = fn(i);
            if (x > m) m = x;
        }
        partial[(b - begin) / grain] = m;
    });
    T m = init;
    for (const T& p : partial)
        if (p > m) m = p;
    return m;
}

}  // namespace fx
