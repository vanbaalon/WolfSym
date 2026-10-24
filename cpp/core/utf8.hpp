#pragma once
// Unicode letters in identifiers (FacetIR §4.2.1): Latin-1 and Latin Extended-A letters and Greek
// letters, UTF-8 encoded. π is not among them: it is the constant pi.

#include <cstddef>
#include <cstdint>
#include <string>

namespace wolfsymb {

// ASCII classification that does not depend on the C locale (std::isalpha may accept bytes > 127).
inline bool ascii_alpha(char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); }
inline bool ascii_digit(char c) { return c >= '0' && c <= '9'; }

// The code point at s[i] and its length in bytes (0 when s[i] does not start a valid 2- or 3-byte
// sequence; ASCII is not decoded here).
inline size_t utf8_decode(const std::string& s, size_t i, uint32_t& cp) {
    const auto b = [&](size_t k) { return (unsigned char)s[i + k]; };
    if (i >= s.size() || b(0) < 0xC0) return 0;
    if (b(0) < 0xE0) {
        if (i + 1 >= s.size() || (b(1) & 0xC0) != 0x80) return 0;
        cp = ((b(0) & 0x1Fu) << 6) | (b(1) & 0x3Fu);
        return 2;
    }
    if (b(0) < 0xF0) {
        if (i + 2 >= s.size() || (b(1) & 0xC0) != 0x80 || (b(2) & 0xC0) != 0x80) return 0;
        cp = ((b(0) & 0x0Fu) << 12) | ((b(1) & 0x3Fu) << 6) | (b(2) & 0x3Fu);
        return 3;
    }
    return 0;
}

inline bool unicode_identifier_letter(uint32_t cp) {
    if (cp == 0x03C0) return false;                                         // π: the constant pi
    if (cp >= 0x00C0 && cp <= 0x00FF) return cp != 0x00D7 && cp != 0x00F7;  // Latin-1 letters (not × ÷)
    if (cp >= 0x0100 && cp <= 0x017F) return true;                          // Latin Extended-A
    if (cp >= 0x0391 && cp <= 0x03A9) return cp != 0x03A2;                  // Greek capitals
    if (cp >= 0x03B1 && cp <= 0x03C9) return true;                          // Greek small letters
    return cp >= 0x03D0 && cp <= 0x03F5;                                    // ϑ ϕ ϖ ϵ ... variants
}

// Length in bytes of the identifier letter at s[i] when it is a non-ASCII one, else 0.
inline size_t utf8_letter_len(const std::string& s, size_t i) {
    uint32_t cp = 0;
    size_t n = utf8_decode(s, i, cp);
    return n && unicode_identifier_letter(cp) ? n : 0;
}

}  // namespace wolfsymb
