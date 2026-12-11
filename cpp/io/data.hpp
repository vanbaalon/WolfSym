// Data import and export (docs_external/development/data-io-plan.md, IO0/IO1): one in-memory form for the
// decoded document (a "tape"), the error type with positions, and the writer interface shared by the formats.
//
// A tape lists the values in document order. A container is followed by its children (an object by its
// key/value pairs) and records the index one past its subtree, so a reader can skip it in O(1). Strings and
// number texts point into the input when they need no change, else into the tape's arena. Nothing here
// touches Python: bindings/dataio.cpp turns tapes into Python values and Python values into writer calls.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "core/error.hpp"

namespace wolfsymb::dataio {

enum class Kind : uint8_t {
    Null,
    Undefined,  // (unused; CBOR undefined is the simple value 23)
    Simple,     // a: a CBOR simple value other than false, true, null (23 = undefined)
    False,
    True,
    Int,       // a: the int64 value
    BigInt,    // text: decimal digits with optional '-' (does not fit int64)
    Float,     // a: the double's bits (binary formats, JSON NaN/Infinity in lenient mode)
    Number,    // text: a JSON number with a fraction or exponent, exactly as written ("-1.25e-3")
    Rational,  // text: "p/q" in lowest terms with q > 1 (CBOR tags 5 and 30)
    String,    // text: UTF-8
    Bytes,     // text: raw bytes
    Array,     // a: element count, end: index one past the subtree
    Object,    // a: pair count, end: index one past the subtree; children alternate key, value
    Tag,       // a: the tag number (CBOR) or the extension type (MessagePack, as int64), end; one child
    Ext,       // text: MessagePack extension payload; a: type code (int8 as int64)
};

struct Item {
    Kind kind;
    bool in_arena = false;  // text lives in the arena (else in the input)
    uint64_t a = 0;
    uint64_t end = 0;       // containers and tags
    uint64_t off = 0, len = 0;
};

struct Tape {
    std::vector<Item> items;
    std::string arena;
    std::string_view input;

    std::string_view text(const Item& it) const {
        return it.in_arena ? std::string_view(arena).substr(it.off, it.len) : input.substr(it.off, it.len);
    }
    size_t next(size_t i) const {  // index of the value after item i and its subtree
        const Item& it = items[i];
        return (it.kind == Kind::Array || it.kind == Kind::Object || it.kind == Kind::Tag) ? it.end : i + 1;
    }
};

// E_IO_PARSE / E_IO_LIMIT / E_IO_TYPE / E_IO_FORMAT with the byte offset (and line, column for text formats).
class DataError : public Error {
public:
    DataError(std::string cls, std::string code, const std::string& msg, int64_t offset = -1, int64_t line = -1,
              int64_t column = -1)
        : Error(std::move(cls), std::move(code), msg), offset(offset), line(line), column(column) {}
    int64_t offset, line, column;
};
DataError parse_error(std::string_view format, std::string_view input, size_t offset, const std::string& what,
                      bool text_positions = true);
DataError limit_error(const std::string& what, int64_t offset = -1);
DataError type_error(const std::string& what);

struct ReadLimits {
    size_t max_depth = 10000;
    size_t max_elements = 0;  // 0: none
};

struct JsonReadOptions {
    ReadLimits limits;
    bool lenient = false;  // comments, trailing commas, NaN/Infinity (not RFC 8259)
};

// RFC 8259 JSON (one value, surrounded by whitespace; a leading UTF-8 BOM is skipped), validated as I-JSON
// text: UTF-8 only, no lone surrogates in \u escapes.
Tape parse_json(std::string_view input, const JsonReadOptions& opts = {});
// JSON Lines: one value per line ("\n" or "\r\n"); whitespace-only lines are skipped. The result is a tape whose
// first item is an array of the records. threads > 1 parses blocks of lines in parallel.
std::vector<Tape> parse_json_lines(std::string_view input, const JsonReadOptions& opts = {}, int threads = 1);

// CBOR (RFC 8949): definite and indefinite lengths; tags 2/3 (bignums), 4 (decimal fractions), 5 (bigfloats),
// 30 (rationals), 55799 (self-describe, dropped) and the RFC 8746 typed arrays (64-87) are decoded; other tags
// stay Tag items. A sequence of several items (RFC 8742) is read when sequence is true (an array of them).
Tape parse_cbor(std::string_view input, const ReadLimits& limits = {}, bool sequence = false);
// MessagePack (the msgpack spec, 2017 revision with str8/bin and the timestamp extension kept as Ext).
Tape parse_msgpack(std::string_view input, const ReadLimits& limits = {}, bool sequence = false);

// ---------------------------------------------------------------- writers

class Emitter {
public:
    virtual ~Emitter() = default;
    virtual void null() = 0;
    virtual void boolean(bool v) = 0;
    virtual void int64(int64_t v) = 0;
    virtual void bigint(std::string_view decimal) = 0;       // "-123..." beyond int64
    virtual void float64(double v) = 0;
    virtual void decimal(std::string_view json_number) = 0;  // an exact decimal number in JSON syntax
    virtual void rational(std::string_view num, std::string_view den) = 0;
    virtual void string(std::string_view utf8) = 0;
    virtual void bytes(std::string_view data) = 0;
    virtual void begin_array(size_t n) = 0;
    virtual void end_array() = 0;
    virtual void begin_object(size_t n) = 0;  // then n pairs: key value key value ...
    virtual void end_object() = 0;
    virtual void tag(uint64_t number) = 0;    // applies to the next value
    virtual void simple(uint8_t value) = 0;   // CBOR simple values (23 = undefined)
    virtual void ext(int8_t type, std::string_view data) = 0;
    virtual std::string take() = 0;
};

struct JsonWriteOptions {
    int indent = -1;           // < 0: compact
    bool ensure_ascii = false;
    bool allow_nonfinite = false;  // NaN/Infinity literals (not JSON); else an E_IO_TYPE error
};
std::unique_ptr<Emitter> json_writer(const JsonWriteOptions& opts = {});
std::unique_ptr<Emitter> cbor_writer();
std::unique_ptr<Emitter> msgpack_writer();

// Helpers shared by the codecs.
bool valid_utf8(std::string_view s, size_t* bad = nullptr);
// "-12.5e3" -> exact numerator and denominator as decimal strings (denominator "1" for an integer value);
// |exponent| above max_exponent is an E_IO_LIMIT error.
std::pair<std::string, std::string> decimal_to_rational(std::string_view number, long max_exponent = 100000);
// Shortest decimal that reads back as v, with ".0" added to integral values (Python's repr).
std::string format_double(double v);

}  // namespace wolfsymb::dataio
