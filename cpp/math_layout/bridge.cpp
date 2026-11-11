// Standalone ABI shared by ctypes and WebAssembly. No symbolic kernel state.
#include "line_breaker.h"
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <algorithm>

namespace {
std::string quote(const std::string& s) {
    std::string out = "\"";
    for (unsigned char c : s) {
        if (c == '"' || c == '\\') { out += '\\'; out += c; }
        else if (c == '\n') out += "\\n";
        else if (c == '\r') out += "\\r";
        else if (c == '\t') out += "\\t";
        else if (c < 32) out += ' ';
        else out += c;
    }
    return out + '"';
}
char* copy(const std::string& s) {
    auto p = static_cast<char*>(std::malloc(s.size() + 1));
    if (p) std::memcpy(p, s.c_str(), s.size() + 1);
    return p;
}
void validate(std::string_view s) {
    if (s.size() > 65536) throw std::runtime_error("Math layout exceeds 64 KiB");
    int depth = 0, operators = 0, environments = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s.substr(i, 7) == "\\begin{" && ++environments > 64)
            throw std::runtime_error("Math layout environment nesting exceeds 64");
        if (s.substr(i, 5) == "\\end{" && --environments < 0)
            throw std::runtime_error("Unbalanced LaTeX environments");
        if (s[i] == '\\' && i + 1 < s.size()) {
            if (s[i+1] == '{' || s[i+1] == '}' || s[i+1] == '\\') { ++i; continue; }
        }
        if (s[i] == '{' && ++depth > 64) throw std::runtime_error("Math layout nesting exceeds 64");
        if (s[i] == '}' && --depth < 0) throw std::runtime_error("Unbalanced LaTeX braces");
        if ((s[i] == '+' || s[i] == '-' || s[i] == ',' || s[i] == '=' || s[i] == '\\') && ++operators > 4096)
            throw std::runtime_error("Math layout has too many tokens");
    }
    if (depth) throw std::runtime_error("Unbalanced LaTeX braces");
    if (environments) throw std::runtime_error("Unbalanced LaTeX environments");
}

// BTL's box converter pages matrices before the line breaker. WolfSymb already
// has LaTeX, so preserve the existing environment and split only outer rows.
wolfsymb::math_layout::LineBreakResult pageEnvironment(std::string_view s, int rows) {
    using wolfsymb::math_layout::LineBreakResult;
    const auto begin = s.find("\\begin{");
    if (rows <= 0 || begin == std::string_view::npos || begin > 24) return {};
    const auto nameEnd = s.find('}', begin + 7);
    if (nameEnd == std::string_view::npos) return {};
    const auto name = s.substr(begin + 7, nameEnd - begin - 7);
    const std::string allowed = "|matrix|pmatrix|bmatrix|Bmatrix|vmatrix|Vmatrix|aligned|gathered|cases|";
    if (allowed.find("|" + std::string(name) + "|") == std::string::npos) return {};
    // Only an outer environment, optionally with a left/right delimiter pair.
    auto prefix = s.substr(0, begin);
    if (!prefix.empty() && prefix.substr(0, 5) != "\\left") return {};
    const std::string endTag = "\\end{" + std::string(name) + "}";
    const auto end = s.rfind(endTag);
    if (end == std::string_view::npos) return {};
    auto suffix = s.substr(end + endTag.size());
    if (!suffix.empty() && suffix.substr(0, 6) != "\\right") return {};
    const auto body = s.substr(nameEnd + 1, end - nameEnd - 1);
    std::vector<std::string_view> lines;
    int braces = 0, envs = 0;
    size_t start = 0;
    for (size_t i = 0; i < body.size(); ++i) {
        if (body[i] == '\\' && i + 1 < body.size()) {
            if (body.substr(i, 7) == "\\begin{") ++envs;
            else if (body.substr(i, 5) == "\\end{") --envs;
            if (body[i+1] == '\\') {
                if (braces == 0 && envs == 0) { lines.push_back(body.substr(start, i-start)); start = i+2; }
                ++i; continue;
            }
            if (body[i+1] == '{' || body[i+1] == '}') { ++i; continue; }
        }
        if (body[i] == '{') ++braces;
        if (body[i] == '}') --braces;
    }
    if (start < body.size()) lines.push_back(body.substr(start));
    if (lines.size() <= static_cast<size_t>(rows)) return {};
    LineBreakResult result;
    for (size_t startRow = 0; startRow < lines.size(); startRow += rows) {
        std::string page(s.substr(0, nameEnd + 1));
        for (size_t r = startRow; r < std::min(lines.size(), startRow + rows); ++r) {
            if (r > startRow) page += " \\\\ ";
            page += lines[r];
        }
        page += s.substr(end);
        result.pages.push_back(std::move(page));
    }
    result.totalPages = static_cast<int>(result.pages.size());
    result.result = result.pages.front();
    return result;
}
}
#ifdef _WIN32
#define LAYOUT_API __declspec(dllexport)
#else
#define LAYOUT_API
#endif
extern "C" {
LAYOUT_API char* wolfsymb_layout(const char* input, double width, int rows) {
    try {
        if (!input || !std::isfinite(width) || width < 4 || width > 10000 || rows < 0 || rows > 1000)
            throw std::runtime_error("Invalid math layout width or page size");
        validate(input);
        wolfsymb::math_layout::LineBreakOptions opts;
        opts.pageWidth = width;
        opts.maxRows = rows;
        opts.allPages = true;
        auto r = pageEnvironment(input, rows);
        if (r.pages.empty()) r = wolfsymb::math_layout::lineBreakLatex(input, opts);
        std::string json = "{\"result\":" + quote(r.result) + ",\"totalPages\":" + std::to_string(r.totalPages) + ",\"pages\":[";
        if (r.pages.empty()) json += quote(r.result);
        else for (size_t i = 0; i < r.pages.size(); ++i) { if(i) json += ','; json += quote(r.pages[i]); }
        return copy(json + "]}");
    } catch (const std::exception& e) {
        return copy("{\"error\":" + quote(e.what()) + "}");
    }
}
LAYOUT_API void wolfsymb_layout_free(void* p) { std::free(p); }
}
