// CSV (RFC 4180), TSV and whitespace-separated tables (data-io plan IO2).
//
// Tokenizing follows RFC 4180: fields separated by the delimiter, records by CRLF, LF or CR; a field in double
// quotes may hold delimiters, line breaks and doubled quotes (""). A UTF-8 BOM is skipped. Blank lines are skipped;
// lines starting with a comment character (none for CSV, "#%" for whitespace tables by default) are skipped.
// Lenient by default like most readers: a bare quote inside an unquoted field is literal, text after a closing
// quote joins the field; strict turns both into E_IO_PARSE errors. An unterminated quoted field is always an
// error, with the position of its opening quote.
//
// Column types are inferred over the whole column (all rows but a header): integer (optional sign, no leading
// zero: 007 stays text), real (decimals, exponents e/E and Fortran d/D, inf, nan), boolean (true/false in any
// case), else string; empty cells (and cells equal to `missing`) are null in typed columns and "" in string
// columns. Integers mixed with reals give real. The first row is a header when every cell in it is text and some
// column below it is typed (header = 1 or 0 forces the choice).
#pragma once

#include <string>
#include <string_view>
#include <vector>

#include "io/data.hpp"

namespace wolfsymb::dataio {

struct CsvOptions {
    char delimiter = ',';
    char quote = '"';
    bool whitespace = false;     // fields separated by runs of spaces and tabs
    std::string comment;         // characters that start a comment line
    int header = -1;             // -1 detect, 0 none, 1 the first row
    std::string output = "rows"; // rows (header row first, as written) | records | columns | array (data only)
    bool types_string = false;   // every cell a string (no inference)
    bool strict = false;
    bool skip_blank = true;
    size_t skip_rows = 0;        // lines skipped before reading (after blank and comment lines)
    std::string missing;         // a cell text that means null, e.g. "NA"
    ReadLimits limits;
};

struct CsvTable {
    Tape tape;
    size_t rows = 0, min_width = 0, max_width = 0;
    bool header = false;
    std::vector<std::string> types;   // per column: integer, real, boolean, string, empty
    std::vector<size_t> ragged;       // line numbers of the first rows whose width differs from the widest
};

CsvTable read_table(std::string_view input, const CsvOptions& opts, const char* format);

// A table of numbers only (no quotes, no empty cells, every row the same width), parsed in parallel without a
// tape: false when the input is not such a table (the caller falls back to read_table).
struct NumericTable {
    std::vector<double> values;   // row-major
    size_t rows = 0, cols = 0;
    bool integers = true;         // every cell an integer of at most 2^53 in magnitude
    std::vector<std::string> header;
};
bool read_numeric_table(std::string_view input, const CsvOptions& opts, int threads, NumericTable& out);

}  // namespace wolfsymb::dataio
