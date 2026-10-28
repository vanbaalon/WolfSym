// Internal: the self-check switch of the fast polynomial -> Expr back-conversions (not a public header).
#pragma once

#include <atomic>
#include <cstdlib>

namespace wolfsymb::poly_detail {

// Self-check of the fast back-conversions (Space::to_expr_fast and the expander's builder): every
// output is compared with the canonical build and a mismatch raises E_INTERNAL. On in debug and
// sanitizer builds, otherwise off unless WOLFSYMB_VERIFY_FAST_BUILD=1 is set at load time; tests
// switch it with set_verify_fast_build.
inline std::atomic<bool>& verify_fast_build_flag() {
#ifdef NDEBUG
    static std::atomic<bool> flag{[] {
        const char* v = std::getenv("WOLFSYMB_VERIFY_FAST_BUILD");
        return v && *v && *v != '0';
    }()};
#else
    static std::atomic<bool> flag{true};
#endif
    return flag;
}
inline bool verify_fast_build() { return verify_fast_build_flag().load(std::memory_order_relaxed); }
inline void set_verify_fast_build(bool on) { verify_fast_build_flag().store(on, std::memory_order_relaxed); }

}  // namespace wolfsymb::poly_detail
