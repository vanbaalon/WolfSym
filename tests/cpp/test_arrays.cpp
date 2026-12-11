// NPY headers, Matrix Market and WXF (cpp/io/arrays, data-io plan IO3); CSV tables (cpp/io/csv, IO2).
#include <catch2/catch_test_macros.hpp>

#include "io/arrays.hpp"
#include "io/csv.hpp"

using namespace wolfsymb::dataio;

TEST_CASE("wxf: FullForm round trip", "[wxf]") {
    std::string w = wxf_from_fullform("f[1]");
    CHECK(w == std::string("8:f\x01s\x01" "fC\x01", 9));
    WxfTree t = parse_wxf(w);
    REQUIRE(t.nodes.size() == 3);
    CHECK(fullform_of_wxf(t, 0) == "f[1]");
    std::string src = "Plus[1, Times[2, x], f[\"s\\\"q\", 1.5, -3, 123456789012345678901234567890, Derivative[1][g][y], 2.5`30.]]";
    std::string w2 = wxf_from_fullform(src);   // the tree points into the encoded bytes
    WxfTree t2 = parse_wxf(w2);
    CHECK(fullform_of_wxf(t2, 0) == "Plus[1, Times[2, x], f[\"s\\\"q\", 1.5, -3, 123456789012345678901234567890, Derivative[1][g][y], 2.5`30.]]");
}

TEST_CASE("wxf: packed arrays and associations", "[wxf]") {
    WxfWriter w;
    w.association(1);
    w.rule();
    w.string("a");
    int64_t data[] = {1, 2, 3, 4};
    w.array(true, 3, {2, 2}, std::string_view((const char*)data, sizeof data));
    std::string enc = w.take();
    WxfTree t = parse_wxf(enc);
    CHECK(fullform_of_wxf(t, 0) == "Association[Rule[\"a\", List[List[1, 2], List[3, 4]]]]");
    CHECK_THROWS(parse_wxf(std::string("8:f\x05", 4)));
}

TEST_CASE("npy: header text matches numpy", "[npy]") {
    std::string h = npy_header("<f8", false, {3, 4});
    CHECK(h.size() % 64 == 0);
    NpyHeader p = parse_npy_header(h);
    CHECK(p.descr == "<f8");
    CHECK(p.shape == std::vector<uint64_t>{3, 4});
    CHECK(p.data_offset == h.size());
    CHECK(parse_npy_header(npy_header("|b1", true, {5})).fortran);
    CHECK_THROWS(parse_npy_header(npy_header("|O", false, {2})));
}

TEST_CASE("matrix market: coordinate and array", "[mtx]") {
    MatrixMarket m = parse_matrix_market("%%MatrixMarket matrix coordinate real symmetric\n% c\n3 3 2\n1 1 1.5\n3 2 -2e3\n", false);
    CHECK(m.rows == 3);
    CHECK(m.row == std::vector<int64_t>{0, 2});
    CHECK(m.re[1] == -2000.0);
    MatrixMarket a = parse_matrix_market("%%MatrixMarket matrix array integer general\n2 2\n1\n2\n3\n4\n", false);
    CHECK(a.ints == std::vector<int64_t>{1, 2, 3, 4});
    CHECK(a.col == std::vector<int64_t>{0, 0, 1, 1});
    CHECK_THROWS(parse_matrix_market("%%MatrixMarket matrix coordinate real general\n2 2 1\n3 1 1\n", false));
}

TEST_CASE("csv: RFC 4180 quoting and types", "[csv]") {
    CsvOptions o;
    CsvTable t = read_table("a,b\r\n1,\"x\"\"y\"\r\n2,\"multi\nline\"\r\n", o, "CSV");
    CHECK(t.header);
    CHECK(t.rows == 3);
    CHECK(t.types == std::vector<std::string>{"integer", "string"});
    CHECK_THROWS(read_table("a\n\"open\n", o, "CSV"));
    NumericTable nt;
    CHECK(read_numeric_table("x,y\n1,2.5\n3,4d2\n", o, 1, nt));
    CHECK(nt.header == std::vector<std::string>{"x", "y"});
    CHECK(nt.values == std::vector<double>{1, 2.5, 3, 400});
}
