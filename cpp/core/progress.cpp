// Process-wide progress record: see progress.hpp.
#include "core/progress.hpp"

#include <atomic>
#include <chrono>
#include <mutex>

namespace wolfsymb::progress {

namespace {

std::mutex g_mu;
std::string g_op, g_unit;
std::atomic<uint64_t> g_done{0}, g_total{0}, g_partial{0}, g_serial{0};
std::atomic<bool> g_active{false};
std::chrono::steady_clock::time_point g_start;

}  // namespace

void begin(const char* op, const char* unit, uint64_t total) {
    std::lock_guard<std::mutex> lock(g_mu);
    g_op = op;
    g_unit = unit;
    g_done.store(0, std::memory_order_relaxed);
    g_total.store(total, std::memory_order_relaxed);
    g_partial.store(0, std::memory_order_relaxed);
    g_start = std::chrono::steady_clock::now();
    g_serial.fetch_add(1, std::memory_order_relaxed);
    g_active.store(true, std::memory_order_release);
}

void advance(uint64_t n) { g_done.fetch_add(n, std::memory_order_relaxed); }
void add_total(uint64_t n) { g_total.fetch_add(n, std::memory_order_relaxed); }
void partial(uint64_t n) { g_partial.store(n, std::memory_order_relaxed); }
void end() { g_active.store(false, std::memory_order_release); }

Snapshot snapshot() {
    Snapshot s;
    std::lock_guard<std::mutex> lock(g_mu);
    s.op = g_op;
    s.unit = g_unit;
    s.done = g_done.load(std::memory_order_relaxed);
    s.total = g_total.load(std::memory_order_relaxed);
    s.partial = g_partial.load(std::memory_order_relaxed);
    s.serial = g_serial.load(std::memory_order_relaxed);
    s.active = g_active.load(std::memory_order_acquire);
    if (!s.op.empty())
        s.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - g_start).count();
    return s;
}

}  // namespace wolfsymb::progress
