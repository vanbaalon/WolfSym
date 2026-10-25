// Cooperative time budgets and interruption.
//
// A deadline is per thread; kernel loops call check_deadline() at bounded
// intervals and throw TimeBudgetExceeded when it has passed or when
// interrupt_all() was called after the operation started. A single FLINT
// call (one large multiplication or factorisation) is not interrupted.
#pragma once

#include <chrono>
#include <cstdint>
#include "core/abort.hpp"

namespace wolfsymb {

using Clock = std::chrono::steady_clock;

// Sets (seconds > 0) or clears (seconds <= 0) this thread's deadline.
void set_deadline(double seconds);
void clear_deadline();
// Seconds left on this thread's deadline, or a negative number if none is set.
double deadline_remaining();

// Interrupts every operation running in any thread (they observe it at their
// next check). Operations started afterwards are not affected.
void interrupt_all();

// Throws TimeBudgetExceeded if this thread's deadline has passed or an
// interrupt arrived since the deadline (or the last reset) was set.
void check_deadline();

// Marks a kernel operation (bindings wrap every GIL-releasing call): interrupt_all()
// stops operations that started before it, also when no deadline is set.
class InterruptScope {
public:
    InterruptScope();
    ~InterruptScope();
    InterruptScope(const InterruptScope&) = delete;
};

// The calling thread's cancellation state (remaining deadline, interrupt epochs), for
// worker threads: a WorkerScope built from it makes the worker stop on the same deadline
// and on interrupt_all() exactly like its parent.
struct CancelToken {
    double seconds = -1;        // remaining deadline (< 0: none)
    uint64_t deadline_epoch = 0;
    bool scoped = false;        // the parent is inside an InterruptScope
    uint64_t scope_epoch = 0;
    AbortState abort;
};
CancelToken cancel_token();

class WorkerScope {
public:
    explicit WorkerScope(const CancelToken& token);
    ~WorkerScope();
    WorkerScope(const WorkerScope&) = delete;

private:
    bool scoped_;
    AbortState saved_abort_;
};

// Sets a deadline for a scope and restores the previous one on exit.
class ScopedDeadline {
public:
    explicit ScopedDeadline(double seconds);
    ~ScopedDeadline();
    ScopedDeadline(const ScopedDeadline&) = delete;
    ScopedDeadline& operator=(const ScopedDeadline&) = delete;

private:
    bool had_;
    Clock::time_point saved_;
    uint64_t saved_epoch_;
};

}  // namespace wolfsymb
