#include "core/deadline.hpp"

#include <algorithm>
#include <atomic>

#include "core/error.hpp"

namespace wolfsymb {

namespace {

std::atomic<uint64_t> g_interrupt_epoch{0};

struct ThreadDeadline {
    bool active = false;
    Clock::time_point at;
    uint64_t epoch = 0;  // interrupt epoch when the deadline was set
};

thread_local ThreadDeadline t_deadline;
thread_local int t_scope_depth = 0;        // nesting of InterruptScope
thread_local uint64_t t_scope_epoch = 0;   // interrupt epoch when the outermost scope began

}  // namespace

void set_deadline(double seconds) {
    if (seconds <= 0) {
        clear_deadline();
        return;
    }
    t_deadline.active = true;
    t_deadline.at = Clock::now() + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds));
    t_deadline.epoch = g_interrupt_epoch.load(std::memory_order_relaxed);
}

void clear_deadline() { t_deadline.active = false; }

double deadline_remaining() {
    if (!t_deadline.active) return -1;
    return std::chrono::duration<double>(t_deadline.at - Clock::now()).count();
}

void interrupt_all() { g_interrupt_epoch.fetch_add(1, std::memory_order_relaxed); }

InterruptScope::InterruptScope() {
    check_abort();
    if (t_scope_depth++ == 0) t_scope_epoch = g_interrupt_epoch.load(std::memory_order_relaxed);
}

InterruptScope::~InterruptScope() { --t_scope_depth; }

CancelToken cancel_token() {
    CancelToken t;
    t.seconds = t_deadline.active ? std::max(0.0, deadline_remaining()) : -1;  // 0: already expired
    t.deadline_epoch = t_deadline.epoch;
    t.scoped = t_scope_depth > 0;
    t.scope_epoch = t_scope_epoch;
    t.abort = capture_abort_state();
    return t;
}

WorkerScope::WorkerScope(const CancelToken& token) : scoped_(token.scoped), saved_abort_(capture_abort_state()) {
    restore_abort_state(token.abort);
    if (token.seconds > 0) {
        set_deadline(token.seconds);
        t_deadline.epoch = token.deadline_epoch;  // an interrupt before the worker started still counts
    } else if (token.seconds == 0) {
        set_deadline(1e-9);
    }
    if (scoped_ && t_scope_depth++ == 0) t_scope_epoch = token.scope_epoch;
}

WorkerScope::~WorkerScope() {
    restore_abort_state(std::move(saved_abort_));
    if (scoped_) --t_scope_depth;
    clear_deadline();
}

void check_deadline() {
    check_abort();
    if (!t_deadline.active) {
        if (t_scope_depth > 0 && g_interrupt_epoch.load(std::memory_order_relaxed) != t_scope_epoch)
            throw TimeBudgetExceeded("operation interrupted");
        return;
    }
    if (g_interrupt_epoch.load(std::memory_order_relaxed) != t_deadline.epoch)
        throw TimeBudgetExceeded("operation interrupted");
    // Checks sit between substantial steps (often single large FLINT calls),
    // so the clock is read every time (about 25 ns).
    if (Clock::now() >= t_deadline.at)
        throw TimeBudgetExceeded("time budget exceeded");
}

ScopedDeadline::ScopedDeadline(double seconds)
    : had_(t_deadline.active), saved_(t_deadline.at), saved_epoch_(t_deadline.epoch) {
    if (seconds > 0) {
        auto at = Clock::now() + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds));
        // A nested scope can only shorten the deadline.
        if (!t_deadline.active || at < t_deadline.at) {
            t_deadline.at = at;
            t_deadline.active = true;
            if (!had_) t_deadline.epoch = g_interrupt_epoch.load(std::memory_order_relaxed);
        }
    }
}

ScopedDeadline::~ScopedDeadline() {
    t_deadline.active = had_;
    t_deadline.at = saved_;
    t_deadline.epoch = saved_epoch_;
}

}  // namespace wolfsymb
