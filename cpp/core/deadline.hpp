// Cooperative time budgets and interruption.
//
// A deadline is per thread; kernel loops call check_deadline() at bounded
// intervals and throw TimeBudgetExceeded when it has passed or when
// interrupt_all() was called after the operation started. A single FLINT
// call (one large multiplication or factorisation) is not interrupted.
#pragma once

#include <chrono>
#include <cstdint>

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
