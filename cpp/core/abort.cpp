#include <chrono>
#include "core/abort.hpp"
#include "core/error.hpp"
#include <stdexcept>

namespace wolfsymb {
namespace {
thread_local AbortState state;
std::atomic<bool> g_pause{false};
std::atomic<int> g_paused{0};
std::atomic<PauseWaitHook> g_hook{nullptr};

bool aborted_now() {
    for (const auto& flag : state)
        if (flag->load(std::memory_order_relaxed)) return true;
    return false;
}

void wait_loop() {
    g_paused.fetch_add(1, std::memory_order_relaxed);
    while (g_pause.load(std::memory_order_acquire) && !aborted_now())
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    g_paused.fetch_sub(1, std::memory_order_relaxed);
}
}  // namespace

void set_pause(bool on) { g_pause.store(on, std::memory_order_release); }
bool pause_requested() { return g_pause.load(std::memory_order_relaxed); }
int paused_threads() { return g_paused.load(std::memory_order_relaxed); }
void set_pause_wait_hook(PauseWaitHook hook) { g_hook.store(hook); }
void pause_point() {
    if (!g_pause.load(std::memory_order_relaxed)) return;   // one relaxed load: the cost when not paused
    PauseWaitHook h = g_hook.load();
    if (h) h(&wait_loop);
    else wait_loop();
}
AbortState capture_abort_state() { return state; }
void restore_abort_state(AbortState saved) { state = std::move(saved); }
void check_abort() {
    pause_point();
    for (const auto& flag : state)
        if (flag->load(std::memory_order_relaxed)) throw OperationAborted("calculation aborted; session context retained");
}
bool abort_current() {
    if (state.empty()) return false;
    state.back()->store(true, std::memory_order_relaxed);
    check_abort();
    return true;
}
AbortScope::AbortScope(const AbortController& controller)
    : owner_(std::this_thread::get_id()), depth_(state.size()), flag_(controller.flag()) {
    state.push_back(flag_);
}
void AbortScope::close() {
    if (!active_) return;
    if (owner_ != std::this_thread::get_id() || state.size() != depth_ + 1 || state.back() != flag_)
        throw std::logic_error("abort scopes must close on their owning thread in reverse order");
    state.pop_back();
    active_ = false;
}
AbortScope::~AbortScope() {
    // Python's public context manager closes explicitly; C++ stack scopes are LIFO.
    // Never corrupt another thread's state if a low-level scope is misused.
    if (active_ && owner_ == std::this_thread::get_id() && state.size() == depth_ + 1 && state.back() == flag_)
        state.pop_back();
}
}  // namespace wolfsymb
