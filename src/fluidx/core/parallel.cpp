#include "fluidx/core/parallel.hpp"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <thread>

namespace fx {
namespace {

// A fork-join pool: the caller publishes a job, workers and the caller pull
// chunk indices from an atomic counter until the job is drained.
class Pool {
public:
    explicit Pool(int n) { start(n); }
    ~Pool() { stop(); }

    int size() const { return static_cast<int>(workers_.size()) + 1; }

    void resize(int n) {
        std::lock_guard<std::mutex> run(run_mutex_);
        stop();
        start(n);
    }

    void run(std::size_t chunks, const std::function<void(std::size_t)>& job) {
        if (chunks == 0) return;
        if (workers_.empty() || chunks == 1) {
            for (std::size_t c = 0; c < chunks; ++c) job(c);
            return;
        }
        std::lock_guard<std::mutex> run(run_mutex_);  // one parallel region at a time
        {
            std::lock_guard<std::mutex> lk(m_);
            job_ = &job;
            chunks_ = chunks;
            next_.store(0);
            active_.store(static_cast<int>(workers_.size()));
            generation_.fetch_add(1, std::memory_order_release);
        }
        cv_.notify_all();
        drain();
        // Workers finish within microseconds for typical loops: spin before sleeping.
        for (int spin = 0; active_.load(std::memory_order_acquire) != 0; ++spin) {
            if (spin > 4000) {
                std::unique_lock<std::mutex> lk(m_);
                done_cv_.wait(lk, [&] { return active_.load() == 0; });
                break;
            }
            std::this_thread::yield();
        }
        job_ = nullptr;
    }

private:
    void drain() {
        for (;;) {
            std::size_t c = next_.fetch_add(1);
            if (c >= chunks_) break;
            (*job_)(c);
        }
    }

    void start(int n) {
        quit_ = false;
        quit_flag_.store(false);
        for (int i = 1; i < std::max(1, n); ++i) {
            workers_.emplace_back([this] {
                std::uint64_t seen = 0;
                for (;;) {
                    // Brief spin catches back-to-back parallel loops without a futex round trip.
                    for (int spin = 0; spin < 2000 && generation_.load(std::memory_order_acquire) == seen && !quit_flag_.load(); ++spin)
                        std::this_thread::yield();
                    {
                        std::unique_lock<std::mutex> lk(m_);
                        cv_.wait(lk, [&] { return quit_ || generation_.load() != seen; });
                        if (quit_) return;
                        seen = generation_.load();
                    }
                    drain();
                    if (active_.fetch_sub(1, std::memory_order_acq_rel) == 1) {
                        std::lock_guard<std::mutex> lk(m_);
                        done_cv_.notify_one();
                    }
                }
            });
        }
    }

    void stop() {
        {
            std::lock_guard<std::mutex> lk(m_);
            quit_ = true;
            quit_flag_.store(true);
        }
        cv_.notify_all();
        for (auto& w : workers_) w.join();
        workers_.clear();
    }

    std::vector<std::thread> workers_;
    std::mutex m_, run_mutex_;
    std::condition_variable cv_, done_cv_;
    const std::function<void(std::size_t)>* job_ = nullptr;
    std::size_t chunks_ = 0;
    std::atomic<std::size_t> next_{0};
    std::atomic<int> active_{0};
    std::atomic<std::uint64_t> generation_{0};
    bool quit_ = false;
    std::atomic<bool> quit_flag_{false};
};

Pool& pool() {
    static Pool p(static_cast<int>(std::max(1u, std::thread::hardware_concurrency())));
    return p;
}

thread_local bool in_parallel_region = false;

}  // namespace

int thread_count() { return pool().size(); }
void set_thread_count(int n) { pool().resize(n > 0 ? n : static_cast<int>(std::max(1u, std::thread::hardware_concurrency()))); }

void parallel_chunks(std::size_t begin, std::size_t end, std::size_t grain, const std::function<void(std::size_t, std::size_t)>& fn) {
    if (end <= begin) return;
    grain = std::max<std::size_t>(1, grain);
    const std::size_t chunks = (end - begin + grain - 1) / grain;
    auto body = [&](std::size_t c) {
        std::size_t b = begin + c * grain;
        fn(b, std::min(end, b + grain));
    };
    // Nested parallel loops run serially on the calling worker (no deadlock, same chunking).
    if (in_parallel_region) {
        for (std::size_t c = 0; c < chunks; ++c) body(c);
        return;
    }
    in_parallel_region = true;
    std::function<void(std::size_t)> job = [&](std::size_t c) {
        bool prev = in_parallel_region;
        in_parallel_region = true;
        body(c);
        in_parallel_region = prev;
    };
    pool().run(chunks, job);
    in_parallel_region = false;
}

}  // namespace fx
