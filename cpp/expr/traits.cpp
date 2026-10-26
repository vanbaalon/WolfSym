#include "expr/traits.hpp"

#include <array>
#include <mutex>

namespace wolfsymb {

namespace {
// Indexed by Special (every value must fit: PFQRegularized is the last one).
constexpr size_t kSlots = (size_t)Special::PFQRegularized + 1;
std::array<HeadTraits, kSlots> g_traits{};
std::array<bool, kSlots> g_set{};
}  // namespace

void register_head_traits(Special s, const HeadTraits& t) {
    if ((size_t)s >= kSlots) return;
    g_traits[(size_t)s] = t;
    g_set[(size_t)s] = true;
}

const HeadTraits* head_traits(Special s) {
    static std::once_flag once;
    std::call_once(once, register_builtin_head_traits);
    if ((size_t)s >= kSlots) return nullptr;
    return g_set[(size_t)s] ? &g_traits[(size_t)s] : nullptr;
}

}  // namespace wolfsymb
