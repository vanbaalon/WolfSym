#include "codegen/codegen.hpp"

#include <cstdio>
#include <sstream>

#include <flint/arb.h>

#include "core/deadline.hpp"
#include "expr/ops.hpp"

namespace wolfsymb {

namespace {

// Correctly rounded double of an exact rational.
std::string dbl(const fmpq* q) {
    arb_t x;
    arb_init(x);
    arb_set_fmpq(x, q, 80);
    double d = arf_get_d(arb_midref(x), ARF_RND_NEAR);
    arb_clear(x);
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.17g", d);
    std::string s(buf);
    if (s.find_first_of(".eEn") == std::string::npos) s += ".0";
    return s;
}

class Generator {
public:
    Generator(const std::vector<Expr>& inputs, const CodegenOptions& o) : opt_(o) {
        for (size_t i = 0; i < inputs.size(); ++i) {
            if (inputs[i].kind() != Kind::Symbol) throw UnsupportedDomainError("codegen: inputs must be symbols");
            input_.emplace(inputs[i], i);
        }
        T_ = o.complex ? "double _Complex" : "double";
        if (o.target == "cuda" && o.complex) throw UnsupportedDomainError("codegen: complex CUDA output is not supported yet");
    }

    std::string literal(const Num& v) const {
        if (v.is_real()) return "(" + dbl(v.re()) + ")";
        if (!opt_.complex) throw UnsupportedDomainError("codegen: a non-real number needs complex=true");
        return "(" + dbl(v.re()) + " + " + dbl(v.im()) + "*I)";
    }

    // The value of a node: a literal, an input, or a temporary.
    std::string ref(const Expr& e) {
        if (e.kind() == Kind::Number) return literal(num_of(e));
        if (e.kind() == Kind::Constant) {
            switch (as<ConstantNode>(e).id) {
                case ConstantId::Pi: return "(3.141592653589793)";
                case ConstantId::EulerGamma: return "(0.5772156649015329)";
                default: return "(2.718281828459045)";
            }
        }
        auto it = input_.find(e);
        if (it != input_.end()) return "x" + std::to_string(it->second);
        auto jt = temp_.find(e);
        if (jt != temp_.end()) return jt->second;
        throw Error("InternalError", "E_INTERNAL", "codegen: node used before definition");
    }

    std::string fn(const char* real_name, const char* complex_name) const {
        return opt_.complex ? complex_name : real_name;
    }

    std::string power(const std::string& b, long n) {
        if (n == 0) return "(1.0)";
        bool inv = n < 0;
        unsigned long k = inv ? (unsigned long)(-n) : (unsigned long)n;
        // Binary powering with named temporaries.
        std::string result, base = b;
        while (k) {
            if (k & 1) result = result.empty() ? base : emit("(" + result + " * " + base + ")");
            k >>= 1;
            if (k) base = emit("(" + base + " * " + base + ")");
        }
        return inv ? emit("(1.0 / " + result + ")") : result;
    }

    std::string emit(const std::string& rhs) {
        std::string name = "t" + std::to_string(counter_++);
        body_ << "        const " << T_ << " " << name << " = " << rhs << ";\n";
        ++ops_;
        return name;
    }

    void define(const Expr& n) {
        if (n.kind() == Kind::Number || n.kind() == Kind::Constant || input_.count(n) || temp_.count(n)) return;
        std::string v;
        switch (n.kind()) {
            case Kind::Symbol:
                throw UnsupportedDomainError("codegen: free symbol '" + as<SymbolNode>(n).name + "' is not an input");
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                std::string s = a.constant.is_zero() ? "" : literal(a.constant);
                for (size_t i = 0; i < a.terms.size(); ++i) {
                    std::string t = ref(a.terms[i]);
                    const Num& c = a.coeffs[i];
                    if (!c.is_one()) t = (c.is_minus_one() ? "-" : literal(c) + " * ") + t;
                    s += s.empty() ? t : " + " + t;
                }
                v = emit("(" + s + ")");
                break;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                std::string s = m.coeff.is_one() ? "" : literal(m.coeff);
                for (const Expr& f : m.factors) s += (s.empty() ? "" : " * ") + ref(f);
                v = emit("(" + s + ")");
                break;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                std::string b = ref(p.base);
                if (is_integer_number(p.exp) && num_of(p.exp).fits_si() && std::labs(num_of(p.exp).get_si()) <= 64) {
                    v = power(b, num_of(p.exp).get_si());
                } else if (is_number(p.exp) && num_of(p.exp) == Num(1, 2)) {
                    v = emit(fn("sqrt", "csqrt") + "(" + b + ")");
                } else if (is_number(p.exp) && num_of(p.exp) == Num(-1, 2)) {
                    v = emit("(1.0 / " + fn("sqrt", "csqrt") + "(" + b + "))");
                } else {
                    v = emit(fn("pow", "cpow") + "(" + b + ", " + ref(p.exp) + ")");
                }
                break;
            }
            case Kind::Call: {
                auto& c = as<CallNode>(n);
                if (c.head->is_derivative() || c.head->builtin == Builtin::None)
                    throw UnsupportedDomainError("codegen: no numerical code for '" + c.head->name + "'");
                std::string a = ref(c.args[0]);
                // Projections, modulus, phase, atan2. Real code: re(x) = x, im(x) = 0, arg is 0 or pi and
                // NAN at 0. Complex code: creal/cimag/conj/cabs/carg; atan2 is NAN for non-real input.
                // C follows signed zeros (carg(-1 - 0i) = -pi), the exact kernel has none.
                if (c.head->builtin == Builtin::ATan2) {
                    std::string b = ref(c.args[1]);
                    // atan2(0, 0) is undefined: NAN, not C's 0
                    if (!opt_.complex) {
                        v = emit("((" + a + ") == 0 && (" + b + ") == 0 ? NAN : atan2(" + a + ", " + b + "))");
                    } else {
                        v = emit("((cimag(" + a + ") == 0 && cimag(" + b + ") == 0 && (creal(" + a + ") != 0 || creal(" + b +
                                 ") != 0)) ? (double _Complex)atan2(creal(" + a + "), creal(" + b + ")) : (double _Complex)NAN)");
                    }
                    break;
                }
                switch (c.head->builtin) {
                    case Builtin::Re: v = opt_.complex ? emit("(double _Complex)creal(" + a + ")") : a; break;
                    case Builtin::Im: v = opt_.complex ? emit("(double _Complex)cimag(" + a + ")") : emit("0.0"); break;
                    case Builtin::Conjugate: v = opt_.complex ? emit("conj(" + a + ")") : a; break;
                    case Builtin::Abs: v = opt_.complex ? emit("(double _Complex)cabs(" + a + ")") : emit("fabs(" + a + ")"); break;
                    case Builtin::Arg:
                        v = opt_.complex ? emit("((" + a + ") == 0 ? (double _Complex)NAN : (double _Complex)carg(" + a + "))")
                                         : emit("((" + a + ") > 0 ? 0.0 : (" + a + ") < 0 ? M_PI : NAN)");
                        break;
                    default: break;
                }
                if (!v.empty()) break;
                const char* rn = nullptr;
                const char* cn = nullptr;
                switch (c.head->builtin) {
                    case Builtin::Exp: rn = "exp"; cn = "cexp"; break;
                    case Builtin::Log: rn = "log"; cn = "clog"; break;
                    case Builtin::Sin: rn = "sin"; cn = "csin"; break;
                    case Builtin::Cos: rn = "cos"; cn = "ccos"; break;
                    case Builtin::Tan: rn = "tan"; cn = "ctan"; break;
                    case Builtin::Sinh: rn = "sinh"; cn = "csinh"; break;
                    case Builtin::Cosh: rn = "cosh"; cn = "ccosh"; break;
                    case Builtin::Tanh: rn = "tanh"; cn = "ctanh"; break;
                    case Builtin::ASin: rn = "asin"; cn = "casin"; break;
                    case Builtin::ACos: rn = "acos"; cn = "cacos"; break;
                    case Builtin::ATan: rn = "atan"; cn = "catan"; break;
                    case Builtin::ASinh: rn = "asinh"; cn = "casinh"; break;
                    case Builtin::ACosh: rn = "acosh"; cn = "cacosh"; break;
                    case Builtin::ATanh: rn = "atanh"; cn = "catanh"; break;
                    case Builtin::Gamma: rn = "tgamma"; cn = nullptr; break;
                    default: break;
                }
                if (!rn || (opt_.complex && !cn))
                    throw UnsupportedDomainError("codegen: no numerical code for '" + c.head->name + "'");
                v = emit(std::string(opt_.complex ? cn : rn) + "(" + a + ")");
                break;
            }
            default:
                throw UnsupportedDomainError("codegen: unsupported node");
        }
        temp_.emplace(n, v);
    }

    std::string generate(const std::vector<Expr>& outputs, size_t nin) {
        // One post-order over all outputs: shared nodes are defined once.
        ExprSet done;
        std::vector<Expr> order;
        for (const Expr& o : outputs)
            for (const Expr& n : postorder(o))
                if (done.insert(n).second) order.push_back(n);
        for (const Expr& n : order) {
            check_deadline();
            define(n);
        }
        std::ostringstream out;
        bool cuda = opt_.target == "cuda";
        size_t nout = outputs.size(), stride_in = nin * (opt_.complex ? 2 : 1), stride_out = nout * (opt_.complex ? 2 : 1);
        out << "// Generated by WolfSymb: " << ops_ << " operations, " << nin << " inputs, " << nout << " outputs.\n";
        if (cuda) {
            out << "extern \"C\" __global__ void " << opt_.name
                << "(const double* __restrict__ in, double* __restrict__ out, long n) {\n"
                << "    long k = (long)blockIdx.x * (long)blockDim.x + (long)threadIdx.x;\n"
                << "    if (k >= n) return;\n    {\n";
        } else {
            out << "#include <math.h>\n";
            if (opt_.complex) out << "#include <complex.h>\n";
            out << "void " << opt_.name << "(const double* restrict in, double* restrict out, long n) {\n"
                << "    for (long k = 0; k < n; ++k) {\n";
        }
        out << "        const double* p = in + k * " << stride_in << ";\n";
        out << "        double* q = out + k * " << stride_out << ";\n";
        for (size_t i = 0; i < nin; ++i) {
            if (opt_.complex)
                out << "        const " << T_ << " x" << i << " = p[" << 2 * i << "] + p[" << 2 * i + 1 << "] * I;\n";
            else
                out << "        const double x" << i << " = p[" << i << "];\n";
        }
        out << body_.str();
        for (size_t j = 0; j < nout; ++j) {
            std::string r = ref(outputs[j]);
            if (opt_.complex)
                out << "        q[" << 2 * j << "] = creal(" << r << "); q[" << 2 * j + 1 << "] = cimag(" << r << ");\n";
            else
                out << "        q[" << j << "] = " << r << ";\n";
        }
        out << "    }\n}\n";
        return out.str();
    }

    size_t ops() const { return ops_; }

private:
    const CodegenOptions& opt_;
    std::string T_;
    ExprMap<size_t> input_;
    ExprMap<std::string> temp_;
    std::ostringstream body_;
    size_t counter_ = 0, ops_ = 0;
};

}  // namespace

std::string generate_code(const std::vector<Expr>& outputs, const std::vector<Expr>& inputs, const CodegenOptions& options) {
    if (options.target != "c" && options.target != "cuda")
        throw UnsupportedDomainError("codegen: unknown target '" + options.target + "' (use c or cuda)");
    Generator g(inputs, options);
    return g.generate(outputs, inputs.size());
}

size_t codegen_operation_count(const std::vector<Expr>& outputs, const std::vector<Expr>& inputs) {
    CodegenOptions o;
    Generator g(inputs, o);
    g.generate(outputs, inputs.size());
    return g.ops();
}

}  // namespace wolfsymb
