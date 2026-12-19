// LibraryLink bridge: Mathematica calls WolfSymb in-process (V1 §5.9).
//
// wolfsymb_run(text) evaluates Mathematica InputForm through the kernel
// entry point (Series, Limit, Expand, Together, Cancel, Factor, D, N,
// Normal, SeriesCoefficient) and returns InputForm text; errors come back as
// $Failed["WolfSymb", code, message], an abort as $Aborted. wolfsymb_version() returns the version.
#include <string>

#include "core/abort.hpp"
#include "core/error.hpp"
#include "io/kernel.hpp"
#include "io/series_io.hpp"
// Last: WolframLibrary.h defines True and False as macros, which would rename the kernel's Builtin::True/False.
#include "WolframLibrary.h"

using namespace wolfsymb;

namespace {

thread_local std::string g_result;  // must outlive the call: Mathematica copies it afterwards

std::string quote(const std::string& s) {
    std::string out = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') out += '\\';
        out += c;
    }
    return out + "\"";
}

std::string format(const RunResult& r) {
    switch (r.kind) {
        case RunResult::Kind::Expression: return to_mathematica(r.expr);
        case RunResult::Kind::Series: return print_series(r.series, "mathematica");
        case RunResult::Kind::Limit:
            switch (r.limit.kind) {
                case LimitKind::Finite: return to_mathematica(r.limit.value);
                case LimitKind::PlusInfinity: return "Infinity";
                case LimitKind::MinusInfinity: return "-Infinity";
                case LimitKind::ComplexInfinity: return "ComplexInfinity";
                case LimitKind::Indeterminate: return "Indeterminate";
                default: return "Limit[$Failed]";
            }
        case RunResult::Kind::Numeric: {
            std::string re = r.numeric.real.empty() ? "0" : r.numeric.real;
            std::string out = re + "`" + std::to_string(r.numeric.digits);
            if (!r.numeric.imag.empty() && r.numeric.imag != "0")
                out = "Complex[" + out + ", " + r.numeric.imag + "`" + std::to_string(r.numeric.digits) + "]";
            return out;
        }
    }
    return "$Failed";
}

}  // namespace

extern "C" {

DLLEXPORT mint WolframLibrary_getVersion() { return WolframLibraryVersion; }
DLLEXPORT int WolframLibrary_initialize(WolframLibraryData) { return LIBRARY_NO_ERROR; }
DLLEXPORT void WolframLibrary_uninitialize(WolframLibraryData) {}

DLLEXPORT int wolfsymb_run(WolframLibraryData lib, mint argc, MArgument* args, MArgument res) {
    if (argc != 1) return LIBRARY_FUNCTION_ERROR;
    char* in = MArgument_getUTF8String(args[0]);
    std::string text(in);
    lib->UTF8String_disown(in);
    try {
        // The Abort key and TimeConstrained: the kernel only reports them when asked, on this thread.
        AbortPollScope poll([](void* d) { return static_cast<WolframLibraryData>(d)->AbortQ() != 0; }, lib);
        ReadOptions o;
        o.ctx = Context::default_context();
        g_result = format(run_text(text, "mathematica", o));
    } catch (const OperationAborted&) {
        g_result = "$Aborted";
    } catch (const Error& e) {
        g_result = "$Failed[\"WolfSymb\", " + quote(e.code()) + ", " + quote(e.what()) + "]";
    } catch (const std::exception& e) {
        g_result = "$Failed[\"WolfSymb\", \"E_INTERNAL\", " + quote(e.what()) + "]";
    }
    MArgument_setUTF8String(res, const_cast<char*>(g_result.c_str()));
    return LIBRARY_NO_ERROR;
}

DLLEXPORT int wolfsymb_version(WolframLibraryData, mint, MArgument*, MArgument res) {
    g_result = WOLFSYMB_VERSION;
    MArgument_setUTF8String(res, const_cast<char*>(g_result.c_str()));
    return LIBRARY_NO_ERROR;
}

}  // extern "C"
