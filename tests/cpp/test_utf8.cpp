// Unicode identifiers: NFC composition of base letter + combining mark, and the Mathematica printer's
// Subscript[...] form for names ending in subscript characters.
#include <catch2/catch_test_macros.hpp>

#include "core/utf8.hpp"
#include "expr/expr.hpp"
#include "io/lower.hpp"

using namespace wolfsymb;

TEST_CASE("utf8_nfc_identifier composes base letters with combining marks", "[utf8]") {
    CHECK(utf8_nfc_identifier("e\xCC\x81") == "\xC3\xA9");                       // e + U+0301 -> é
    CHECK(utf8_nfc_identifier("a\xCC\x84x") == "\xC4\x81x");                     // a + macron -> ā, then x
    CHECK(utf8_nfc_identifier("e\xCC\x82\xCC\x81") == "\xE1\xBA\xBF");           // e + ^ + acute -> ế (stacked)
    CHECK(utf8_nfc_identifier("\xCE\xB1\xCC\x81") == "\xCE\xAC");                // α + tonos -> ά
    CHECK(utf8_nfc_identifier("x\xCC\x84") == "x\xCC\x84");                      // x̄ has no precomposed form
    CHECK(utf8_nfc_identifier("\xC3\xA9") == "\xC3\xA9");                        // already NFC
    CHECK(utf8_nfc_identifier("abc1") == "abc1");
}

TEST_CASE("Mathematica printer spells subscript names with Subscript", "[utf8]") {
    ReadOptions o;
    o.ctx = Context::default_context();
    auto parse = [&](const char* t) { return parse_text(t, "surface", o); };
    CHECK(to_mathematica(parse("x\xE2\x82\x81")) == "Subscript[x, 1]");
    CHECK(to_mathematica(parse("x\xE2\x82\x81\xE2\x82\x82")) == "Subscript[x, 12]");
    CHECK(to_mathematica(parse("v\xE2\x82\x93")) == "Subscript[v, x]");
    CHECK(to_mathematica(parse("\xCE\xB1\xE2\x82\x81")) == "Subscript[\xCE\xB1, 1]");
}
