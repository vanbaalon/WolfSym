#include "expr/traits.hpp"

#include <array>
#include <mutex>

namespace wolfsymb {

namespace {
std::array<HeadTraits, 6> g_traits{};
std::array<bool, 6> g_set{};
}  // namespace

void register_head_traits(Special s, const HeadTraits& t) {
    g_traits[(size_t)s] = t;
    g_set[(size_t)s] = true;
}

const HeadTraits* head_traits(Special s) {
    static std::once_flag once;
    std::call_once(once, register_builtin_head_traits);
    return g_set[(size_t)s] ? &g_traits[(size_t)s] : nullptr;
}

}  // namespace wolfsymb
