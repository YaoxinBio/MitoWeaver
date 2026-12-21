#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <exception>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

// Each task owns its result slot. Shared inputs must remain immutable until join.
// Propagate worker failures only after all workers have stopped.
template <typename Function>
void parallel_work(size_t count, int requested_threads, Function fn) {
    const size_t threads = std::min(count, static_cast<size_t>(std::max(1, requested_threads)));
    if (threads <= 1) {
        for (size_t i = 0; i < count; ++i) fn(i);
        return;
    }
    std::atomic<size_t> next{0};
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    std::mutex error_mutex;
    auto worker = [&] {
        try {
            while (!failed.load(std::memory_order_relaxed)) {
                const size_t i = next.fetch_add(1, std::memory_order_relaxed);
                if (i >= count) break;
                fn(i);
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(error_mutex);
            if (!error) error = std::current_exception();
            failed.store(true, std::memory_order_relaxed);
        }
    };
    std::vector<std::thread> pool;
    try {
        for (size_t i = 1; i < threads; ++i) pool.emplace_back(worker);
    } catch (...) {
        failed.store(true, std::memory_order_relaxed);
        for (auto &t : pool) t.join();
        throw;
    }
    worker();
    for (auto &t : pool) t.join();
    if (error) std::rethrow_exception(error);
}

// Technical progress only: no graph counts, sequences, read IDs or result values.
class WorkProgress {
    std::string phase_;
    size_t total_;
    std::atomic<size_t> completed_{0};
    std::mutex mutex_;
    unsigned reported_ = 0;
    std::chrono::steady_clock::time_point started_ = std::chrono::steady_clock::now();
  public:
    WorkProgress(std::string phase, size_t total, int threads) : phase_(std::move(phase)), total_(total) {
        std::cerr << "[mw-build progress] phase=" << phase_ << " percent=0 threads=" << threads << '\n';
    }
    void advance(size_t n = 1) {
        const size_t done = completed_.fetch_add(n, std::memory_order_relaxed) + n;
        const unsigned percent = total_ ? static_cast<unsigned>(100.0L * done / total_) : 100;
        std::lock_guard<std::mutex> lock(mutex_);
        if (percent <= reported_) return;
        reported_ = percent;
        const auto seconds = std::chrono::duration_cast<std::chrono::seconds>(
            std::chrono::steady_clock::now() - started_).count();
        std::cerr << "[mw-build progress] phase=" << phase_ << " percent=" << percent
                  << " elapsed_seconds=" << seconds << '\n';
    }
};
