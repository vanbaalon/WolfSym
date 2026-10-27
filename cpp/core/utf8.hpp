#pragma once
// Unicode letters in identifiers (FacetIR §4.2.1), UTF-8 encoded: Latin-1, Latin Extended-A/B and
// Additional, Greek and Coptic, Cyrillic, the letterlike symbols (ℓ ℋ ℒ ℏ ℵ ...) and the mathematical
// alphanumeric alphabets (𝐱 𝓛 𝔤 ...). π is not among them: it is the constant pi. After the first
// letter an identifier may also contain combining marks (x̄, v⃗) and subscripts (x₁, vₓ).

#include <cstddef>
#include <cstdint>
#include <algorithm>
#include <string>
#include <vector>

#include "core/utf8_nfc.hpp"

namespace wolfsymb {

// ASCII classification that does not depend on the C locale (std::isalpha may accept bytes > 127).
inline bool ascii_alpha(char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); }
inline bool ascii_digit(char c) { return c >= '0' && c <= '9'; }

// The code point at s[i] and its length in bytes (0 when s[i] does not start a valid 2-, 3- or 4-byte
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
    if (b(0) < 0xF8) {
        if (i + 3 >= s.size() || (b(1) & 0xC0) != 0x80 || (b(2) & 0xC0) != 0x80 || (b(3) & 0xC0) != 0x80) return 0;
        cp = ((b(0) & 0x07u) << 18) | ((b(1) & 0x3Fu) << 12) | ((b(2) & 0x3Fu) << 6) | (b(3) & 0x3Fu);
        return 4;
    }
    return 0;
}

inline bool unicode_identifier_letter(uint32_t cp) {
    if (cp == 0x03C0) return false;                                         // π: the constant pi
    if (cp >= 0x00C0 && cp <= 0x00FF) return cp != 0x00D7 && cp != 0x00F7;  // Latin-1 letters (not × ÷)
    if (cp >= 0x0100 && cp <= 0x024F) return true;                          // Latin Extended-A and -B
    if (cp >= 0x1E00 && cp <= 0x1EFF) return true;                          // Latin Extended Additional (ṗ ẋ)
    if (cp >= 0x0386 && cp <= 0x03FF)                                       // Greek and Coptic letters
        return cp != 0x0387 && cp != 0x03A2 && cp != 0x03F6 && (cp >= 0x0388 || cp == 0x0386);
    if (cp >= 0x0400 && cp <= 0x04FF) return true;                          // Cyrillic
    switch (cp) {                                                           // letterlike symbols
        case 0x2107: case 0x2113: case 0x2118: case 0x2128: case 0x212C: case 0x212D:
        case 0x2130: case 0x2131: case 0x2133: case 0x2134:
            return true;
        default: break;
    }
    if (cp >= 0x210A && cp <= 0x2112) return true;                          // ℊ ℋ ℌ ℍ ℎ ℏ ℐ ℑ ℒ
    if (cp >= 0x2135 && cp <= 0x2138) return true;                          // ℵ ℶ ℷ ℸ
    return cp >= 0x1D400 && cp <= 0x1D7CB;                                  // 𝐱 𝑥 𝒙 𝓛 𝔤 𝕏 𝛼 ...
}

// Combining marks and subscripts: allowed inside an identifier after its first letter.
inline bool unicode_identifier_continuation(uint32_t cp) {
    return (cp >= 0x0300 && cp <= 0x036F)      // combining diacritics: x̄ x̂ ẍ
           || (cp >= 0x20D0 && cp <= 0x20F0)   // combining marks for symbols: v⃗
           || (cp >= 0x2080 && cp <= 0x2089)   // subscript digits: x₁
           || (cp >= 0x2090 && cp <= 0x209C)   // subscript letters: vₓ, tₙ
           || (cp >= 0x1D62 && cp <= 0x1D6A);  // subscript i r u v β γ ρ φ χ
}

// Length in bytes of the identifier letter at s[i] when it is a non-ASCII one, else 0.
inline size_t utf8_letter_len(const std::string& s, size_t i) {
    uint32_t cp = 0;
    size_t n = utf8_decode(s, i, cp);
    return n && unicode_identifier_letter(cp) ? n : 0;
}

// Length of a non-ASCII character that may continue an identifier (a letter, mark or subscript), else 0.
inline size_t utf8_continuation_len(const std::string& s, size_t i) {
    uint32_t cp = 0;
    size_t n = utf8_decode(s, i, cp);
    return n && (unicode_identifier_letter(cp) || unicode_identifier_continuation(cp)) ? n : 0;
}

inline void utf8_append(std::string& out, uint32_t cp) {
    if (cp < 0x80) out.push_back((char)cp);
    else if (cp < 0x800) { out.push_back((char)(0xC0 | cp >> 6)); out.push_back((char)(0x80 | (cp & 0x3F))); }
    else if (cp < 0x10000) {
        out.push_back((char)(0xE0 | cp >> 12)); out.push_back((char)(0x80 | ((cp >> 6) & 0x3F)));
        out.push_back((char)(0x80 | (cp & 0x3F)));
    } else {
        out.push_back((char)(0xF0 | cp >> 18)); out.push_back((char)(0x80 | ((cp >> 12) & 0x3F)));
        out.push_back((char)(0x80 | ((cp >> 6) & 0x3F))); out.push_back((char)(0x80 | (cp & 0x3F)));
    }
}

// An identifier in NFC: a base letter followed by a combining mark is replaced by the precomposed letter
// (e + U+0301 -> é, also stacked: e + ^ + acute -> ế) for the letters of unicode_identifier_letter. Marks with
// no precomposed form (x̄, v⃗) stay as typed. Pure ASCII and mark-free text is returned unchanged.
inline std::string utf8_nfc_identifier(const std::string& s) {
    bool has_mark = false;
    for (size_t i = 0; i + 1 < s.size(); ++i)
        if ((unsigned char)s[i] == 0xCC || (unsigned char)s[i] == 0xCD) { has_mark = true; break; }
    if (!has_mark) return s;
    std::vector<uint32_t> cps;
    for (size_t i = 0; i < s.size();) {
        uint32_t cp = (unsigned char)s[i];
        size_t n = cp < 0x80 ? 1 : utf8_decode(s, i, cp);
        if (!n) { cp = (unsigned char)s[i]; n = 1; }
        if (!cps.empty() && cp >= 0x300 && cp <= 0x36F) {
            const NfcPair* e = std::lower_bound(std::begin(kNfcPairs), std::end(kNfcPairs), NfcPair{cps.back(), cp, 0},
                [](const NfcPair& a, const NfcPair& b) { return a.base != b.base ? a.base < b.base : a.mark < b.mark; });
            if (e != std::end(kNfcPairs) && e->base == cps.back() && e->mark == cp) { cps.back() = e->composed; i += n; continue; }
        }
        cps.push_back(cp);
        i += n;
    }
    std::string out;
    for (uint32_t cp : cps) utf8_append(out, cp);
    return out;
}

}  // namespace wolfsymb
