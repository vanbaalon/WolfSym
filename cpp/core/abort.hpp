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
