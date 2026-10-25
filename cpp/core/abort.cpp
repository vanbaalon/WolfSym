#include "core/abort.hpp"
#include "core/error.hpp"
#include <stdexcept>

namespace wolfsymb {
namespace { thread_local AbortState state; }
AbortState capture_abort_state() { return state; }
void restore_abort_state(AbortState saved) { state = std::move(saved); }
void check_abort() {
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
