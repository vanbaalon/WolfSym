// Data codecs (cpp/io/data.hpp): JSON strictness and positions, JSON Lines blocks, CBOR and MessagePack round trips.
#include <catch2/catch_test_macros.hpp>

#include <cstring>

#include "io/data.hpp"

using namespace wolfsymb::dataio;

TEST_CASE("json: values, kinds and spans", "[dataio]") {
    std::string in = R"({"a": [1, -2.5e3, "x\n\u00e9"], "b": 123456789012345678901234567890, "c": null})";
    Tape t = parse_json(in);
    REQUIRE(t.items[0].kind == Kind::Object);
    REQUIRE(t.items[0].a == 3);
    REQUIRE(t.items[0].end == t.items.size());
    REQUIRE(t.items[2].kind == Kind::Array);
    REQUIRE(t.items[3].kind == Kind::Int);
    REQUIRE((int64_t)t.items[3].a == 1);
    REQUIRE(t.items[4].kind == Kind::Number);
    REQUIRE(t.text(t.items[4]) == "-2.5e3");
    REQUIRE(t.items[5].kind == Kind::String);
    REQUIRE(t.text(t.items[5]) == "x\n\xC3\xA9");
    REQUIRE(t.items[7].kind == Kind::BigInt);
}

TEST_CASE("json: strict errors with line and column", "[dataio]") {
    for (const char* bad : {"[1,]", "01", "[1] 2", "\"\\ud800\"", "{\"a\" 1}", "[\"\x01\"]", "\"\xff\"", "nul"}) {
        bool threw = false;
        try { parse_json(bad); } catch (const DataError& e) { threw = true; REQUIRE(e.code() == "E_IO_PARSE"); }
        REQUIRE(threw);
    }
    try {
        parse_json("[1,\n  2,\n  }");
        FAIL("accepted");
    } catch (const DataError& e) {
        REQUIRE(e.line == 3);
        REQUIRE(e.column == 3);
        REQUIRE(e.offset == 11);
    }
    JsonReadOptions lenient;
    lenient.lenient = true;
    REQUIRE(parse_json("// c\n[1, NaN,]", lenient).items[0].a == 2);
    JsonReadOptions shallow;
    shallow.limits.max_depth = 3;
    REQUIRE_THROWS_AS(parse_json("[[[[1]]]]", shallow), DataError);
}

TEST_CASE("json lines: blocks in parallel give every record", "[dataio]") {
    std::string in;
    for (int i = 0; i < 200000; ++i) in += "{\"i\":" + std::to_string(i) + "}\n";
    auto blocks = parse_json_lines(in, {}, 8);
    size_t n = 0;
    for (auto& b : blocks) n += b.items[0].a;
    REQUIRE(n == 200000);
    REQUIRE(blocks.size() > 1);
}

TEST_CASE("cbor and msgpack: write then read", "[dataio]") {
    for (int k = 0; k < 2; ++k) {
        auto w = k == 0 ? cbor_writer() : msgpack_writer();
        w->begin_array(5);
        w->int64(-1000000);
        w->float64(0.1);
        w->string("abc");
        w->boolean(true);
        w->begin_object(1);
        w->string("k");
        w->null();
        w->end_object();
        w->end_array();
        std::string out = w->take();
        Tape t = k == 0 ? parse_cbor(out) : parse_msgpack(out);
        REQUIRE(t.items[0].a == 5);
        REQUIRE((int64_t)t.items[1].a == -1000000);
        double d;
        std::memcpy(&d, &t.items[2].a, 8);
        REQUIRE(d == 0.1);
        REQUIRE(t.text(t.items[3]) == "abc");
        REQUIRE(t.items[4].kind == Kind::True);
        REQUIRE(t.items[5].kind == Kind::Object);
    }
    auto w = cbor_writer();
    w->rational("1", "3");
    Tape t = parse_cbor(w->take());
    REQUIRE(t.items[0].kind == Kind::Rational);
    REQUIRE(t.text(t.items[0]) == "1/3");
    REQUIRE(decimal_to_rational("-1.250e2") == std::make_pair(std::string("-125"), std::string("1")));
    REQUIRE(decimal_to_rational("0.001") == std::make_pair(std::string("1"), std::string("1000")));
    REQUIRE(format_double(1.0) == "1.0");
    REQUIRE(format_double(0.1) == "0.1");
}
