// Runs a cleanup on scope exit, also when an exception (a deadline, an interrupt,
// a domain error) unwinds the stack: pairs with raw FLINT *_init calls.
//
//     fmpq_mpoly_factor_t fac;
//     fmpq_mpoly_factor_init(fac, ctx);
//     auto done = scope_exit([&] { fmpq_mpoly_factor_clear(fac, ctx); });
#pragma once

#include <utility>

namespace wolfsymb {

template <class F>
class ScopeExit {
public:
    explicit ScopeExit(F f) : f_(std::move(f)) {}
    ScopeExit(ScopeExit&& o) noexcept : f_(std::move(o.f_)), active_(o.active_) { o.active_ = false; }
    ScopeExit(const ScopeExit&) = delete;
    ~ScopeExit() {
        if (active_) f_();
    }
    void release() { active_ = false; }

private:
    F f_;
    bool active_ = true;
};

template <class F>
ScopeExit<F> scope_exit(F f) {
    return ScopeExit<F>(std::move(f));
}

}  // namespace wolfsymb
