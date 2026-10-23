// Seedless, address-free 64-bit hashing (PLAN-V4 §3.1 rule 4, §4.1).
// Hashes depend only on content, so they are identical across runs and machines.
#pragma once

#include <cstdint>
#include <string_view>

namespace wolfsymb {

constexpr uint64_t kHashSeed = 0x9E3779B97F4A7C15ull;

inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xBF58476D1CE4E5B9ull;
    x ^= x >> 27;
    x *= 0x94D049BB133111EBull;
    x ^= x >> 31;
    return x;
}

inline uint64_t hash_combine(uint64_t h, uint64_t v) {
    return mix64(h ^ (v + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2)));
}

inline uint64_t hash_bytes(std::string_view s) {
    uint64_t h = 0xCBF29CE484222325ull;  // FNV-1a, then finalised
    for (unsigned char c : s) {
        h ^= c;
        h *= 0x100000001B3ull;
    }
    return mix64(h);
}

}  // namespace wolfsymb
