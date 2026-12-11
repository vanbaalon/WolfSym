// Array formats (data-io plan IO3): NumPy .npy headers, Matrix Market, and the Wolfram Exchange Format (WXF).
//
// NPY (NumPy format 1.0, 2.0, 3.0): the magic "\x93NUMPY", the version, the header length (2 bytes in 1.0, 4 in 2.0
// and 3.0) and a Python dict literal {'descr': ..., 'fortran_order': ..., 'shape': (...), } padded with spaces to a
// multiple of 64 bytes and ending in "\n" (3.0 allows UTF-8). The header is parsed by a small literal parser (no
// evaluation); the data that follows is the array in C or Fortran order, read by numpy or by the Python fallback.
//
// Matrix Market (NIST, 1996 format): the banner %%MatrixMarket matrix coordinate|array
// real|double|integer|complex|pattern general|symmetric|skew-symmetric|hermitian, comment lines (%), the size line
// and the entries (1-based in coordinate form; column-major, lower triangle only for symmetric kinds, in array form).
//
// WXF (Wolfram Exchange Format, version 8): "8:" then one expression; tokens f (function), C/j/i/L (8-64-bit
// integers), r (Real64), I (big integer), R (big real), S (string), B (byte array), s (symbol), A (association)
// with - and : rules, 0xC1 packed and 0xC2 numeric arrays; lengths are varints (7 bits per byte, little end
// first). The compressed form "8C:" (zlib) is handled by the Python wrapper.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

#include "io/data.hpp"

namespace wolfsymb::dataio {

// ---------------------------------------------------------------- NPY

struct NpyHeader {
    int major = 1, minor = 0;
    std::string descr;            // '<f8', '|b1', '>i4', '<U10', ...
    bool fortran = false;
    std::vector<uint64_t> shape;
    uint64_t data_offset = 0;     // bytes before the array data
};
NpyHeader parse_npy_header(std::string_view file);
// The header bytes numpy writes (the same text, padding and version choice as numpy.lib.format): version 1.0
// when the header fits 65535 bytes, else 2.0; 3.0 when the dict text is not ASCII.
std::string npy_header(const std::string& descr, bool fortran, const std::vector<uint64_t>& shape);

// ---------------------------------------------------------------- Matrix Market

struct MatrixMarket {
    std::string format;    // coordinate | array
    std::string field;     // real | integer | complex | pattern  ("double" is read as real)
    std::string symmetry;  // general | symmetric | skew-symmetric | hermitian
    uint64_t rows = 0, cols = 0, entries = 0;
    std::vector<int64_t> row, col;            // 0-based, coordinate form (in file order)
    std::vector<double> re, im;               // real / complex values (doubles)
    std::vector<std::string_view> text_re, text_im;   // the value texts as written (for exact reading)
    std::vector<int64_t> ints;                // integer field
    std::vector<std::string_view> bigints;    // integer values beyond int64 (index in `big_at`)
    std::vector<size_t> big_at;
    std::vector<std::string> comments;
};
MatrixMarket parse_matrix_market(std::string_view input, bool keep_text, const ReadLimits& limits = {});

// ---------------------------------------------------------------- WXF

enum class WxfKind : uint8_t {
    Function, Integer, BigInteger, Real, BigReal, String, Bytes, Symbol, Association, Rule, RuleDelayed,
    PackedArray, NumericArray
};

struct WxfNode {
    WxfKind kind;
    int64_t i = 0;                 // Integer
    double r = 0;                  // Real
    std::string_view text;         // BigInteger, BigReal, String, Bytes, Symbol; array data (raw, little end)
    uint8_t elem = 0;              // array element type code
    std::vector<uint64_t> dims;    // array dimensions
    std::vector<uint32_t> kids;    // Function: head then args; Association: rules; Rule: key, value
};

struct WxfTree {
    std::vector<WxfNode> nodes;    // node 0 is the root
};
WxfTree parse_wxf(std::string_view input, const ReadLimits& limits = {});
size_t wxf_elem_size(uint8_t code);   // 0 for an unknown code

// FullForm text <-> WXF, for expressions: wxf_from_fullform parses Mathematica FullForm (heads with brackets,
// integers, reals with *^ and precision marks, strings, symbols with contexts) and encodes it; fullform_of_wxf
// writes the subtree at `node` as FullForm text.
// With `context` (such as "Global`"), a symbol without a context that is not in `system` gets that context, as
// Mathematica's parser would give it: BinaryDeserialize reads a bare symbol name in System`.
std::string wxf_from_fullform(std::string_view fullform, const std::string& context = "",
                              const std::unordered_set<std::string>* system = nullptr);
std::string fullform_of_wxf(const WxfTree& t, uint32_t node);

// A WXF writer driven by the bindings (header "8:" first).
class WxfWriter {
public:
    WxfWriter() { out_ = "8:"; }
    void function(size_t nargs) { out_.push_back('f'); varint(nargs); }   // then the head, then the args
    void integer(int64_t v);
    void big_integer(std::string_view decimal) { token('I', decimal); }
    void real(double v);
    void big_real(std::string_view text) { token('R', text); }
    void string(std::string_view s) { token('S', s); }
    void bytes(std::string_view b) { token('B', b); }
    void symbol(std::string_view name) { token('s', name); }
    void association(size_t n) { out_.push_back('A'); varint(n); }
    void rule(bool delayed = false) { out_.push_back(delayed ? ':' : '-'); }
    // packed (0xC1) or numeric (0xC2) array: element type code, dimensions, raw little-endian data
    void array(bool packed, uint8_t elem, const std::vector<uint64_t>& dims, std::string_view data);
    void raw(std::string_view encoded) { out_.append(encoded); }   // a pre-encoded expression (without "8:")
    std::string take() { return std::move(out_); }

private:
    void varint(uint64_t v);
    void token(char t, std::string_view s) { out_.push_back(t); varint(s.size()); out_.append(s); }
    std::string out_;
};

}  // namespace wolfsymb::dataio
