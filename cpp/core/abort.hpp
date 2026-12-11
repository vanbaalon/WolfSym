// Request-scoped cooperative abort. Flags are one-shot and never reset while in use.
#pragma once
#include <atomic>
#include <memory>
#include <thread>
#include <vector>

namespace wolfsymb {
using AbortFlag = std::shared_ptr<std::atomic<bool>>;
using AbortState = std::vector<AbortFlag>;
class AbortController {
public:
    AbortController() : flag_(std::make_shared<std::atomic<bool>>(false)) {}
    bool abort() noexcept { return !flag_->exchange(true, std::memory_order_relaxed); }
    bool requested() const noexcept { return flag_->load(std::memory_order_relaxed); }
    AbortFlag flag() const { return flag_; }
private:
    AbortFlag flag_;
};
// Pause (open-items plan E2): set_pause(true) makes every kernel loop stop at its next cancellation point
// (check_abort, check_deadline) and wait until set_pause(false) or an abort of its scope. The wait goes through a
// hook the bindings install, which releases the Python GIL while waiting (a loop may run with it held).
void set_pause(bool on);
bool pause_requested();
int paused_threads();
using PauseWaitHook = void (*)(void (*wait)());
void set_pause_wait_hook(PauseWaitHook hook);
void pause_point();

AbortState capture_abort_state();
void restore_abort_state(AbortState state);
void check_abort();
bool abort_current();
class AbortScope {
public:
    explicit AbortScope(const AbortController& controller);
    ~AbortScope();
    void close();
    AbortScope(const AbortScope&) = delete;
private:
    std::thread::id owner_;
    size_t depth_;
    AbortFlag flag_;
    bool active_ = true;
};
}  // namespace wolfsymb
