#include "codegen/codegen.hpp"

#include <cstdio>
#include <cstdlib>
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
                case ConstantId::Catalan: return "(0.915965594177219)";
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

    // Predicates are doubles 1.0 / 0.0, NAN when undecided (a NAN operand, a non-real value in
    // complex code); piecewise and and/or/not evaluate their parts lazily in nested blocks.
    static bool is_logic(const Expr& n) {
        if (n.kind() != Kind::Call) return false;
        const Head* h = as<CallNode>(n).head;
        return h->special == Special::Piecewise || h->special == Special::And || h->special == Special::Or ||
               (!h->is_derivative() && h->builtin == Builtin::Not);
    }

    static std::vector<Expr> lazy_postorder(const Expr& root) {
        std::vector<Expr> out;
        ExprSet seen;
        std::vector<std::pair<Expr, bool>> stack{{root, false}};
        while (!stack.empty()) {
            auto [n, expanded] = stack.back();
            stack.pop_back();
            if (expanded) { out.push_back(n); continue; }
            if (!seen.insert(n).second) continue;
            stack.push_back({n, true});
            if (is_logic(n)) continue;
            std::vector<Expr> kids = children(n);
            for (auto it = kids.rbegin(); it != kids.rend(); ++it) stack.push_back({*it, false});
        }
        return out;
    }

    void define_all(const Expr& e) {
        for (const Expr& n : lazy_postorder(e)) define(n);
    }

    std::string emit_double(const std::string& rhs) {
        std::string name = "t" + std::to_string(counter_++);
        body_ << "        const double " << name << " = " << rhs << ";\n";
        ++ops_;
        return name;
    }

    std::string fresh_var(const char* type, const std::string& init) {
        std::string name = "t" + std::to_string(counter_++);
        body_ << "        " << type << " " << name << " = " << init << ";\n";
        return name;
    }

    // Real scalar helpers and min/max, computed in double (empty if c is not one). A NAN operand gives
    // NAN (fmin/fmax alone would drop it); complex code takes real input and is NAN otherwise.
    std::string scalar_helper(const CallNode& c) {
        auto real = [&](const Expr& e) {
            return opt_.complex ? emit_double("(cimag(" + ref(e) + ") == 0 ? creal(" + ref(e) + ") : NAN)") : ref(e);
        };
        if (c.head->special == Special::Min || c.head->special == Special::Max) {
            const char* f = c.head->special == Special::Min ? "fmin" : "fmax";
            std::string t = real(c.args[0]);
            for (size_t i = 1; i < c.args.size(); ++i) {
                std::string b = real(c.args[i]);
                t = emit_double("((isnan(" + t + ") || isnan(" + b + ")) ? NAN : " + f + "(" + t + ", " + b + "))");
            }
            return t;
        }
        const char* f = nullptr;
        switch (c.head->builtin) {
            case Builtin::Floor: f = "floor"; break;
            case Builtin::Ceil: f = "ceil"; break;
            case Builtin::Truncate: f = "trunc"; break;
            case Builtin::Round: f = "rint"; break;  // ties to even in the default rounding mode
            case Builtin::FractionalPart: {
                std::string x = real(c.args[0]);
                return emit_double("(" + x + " - trunc(" + x + "))");
            }
            case Builtin::Sign: {
                std::string x = real(c.args[0]);
                return emit_double("(" + x + " > 0 ? 1.0 : " + x + " < 0 ? -1.0 : " + x + " == 0 ? 0.0 : NAN)");
            }
            case Builtin::UnitStep: {
                std::string x = real(c.args[0]);
                return emit_double("(" + x + " >= 0 ? 1.0 : " + x + " < 0 ? 0.0 : NAN)");
            }
            default: return "";
        }
        return emit_double(std::string(f) + "(" + real(c.args[0]) + ")");
    }

    // target = value of e, computed inside a block (its temporaries are local to it).
    void assign_in_block(const std::string& target, const Expr& e) {
        auto saved = temp_;
        body_ << "        {\n";
        define_all(e);
        body_ << "        " << target << " = " << ref(e) << ";\n        }\n";
        temp_ = saved;
    }

    void emit_piecewise(const std::string& target, const std::vector<Expr>& a, size_t i) {
        auto saved = temp_;
        body_ << "        {\n";
        define_all(a[i + 1]);
        std::string c = ref(a[i + 1]);
        body_ << "        if (isnan(" << c << ")) " << target << " = NAN;\n        else if (" << c << " != 0)\n";
        assign_in_block(target, a[i]);
        body_ << "        else\n";
        if (i + 3 < a.size()) emit_piecewise(target, a, i + 2);
        else assign_in_block(target, a.back());
        body_ << "        }\n";
        temp_ = saved;
    }

    std::string compare_code(Builtin b, const std::string& x, const std::string& y) {
        const char* op = b == Builtin::Lt ? "<" : b == Builtin::Le ? "<=" : b == Builtin::Eq ? "==" : "!=";
        if (!opt_.complex)
            return "((isnan(" + x + ") || isnan(" + y + ")) ? NAN : ((" + x + ") " + op + " (" + y + ") ? 1.0 : 0.0))";
        if (b == Builtin::Eq || b == Builtin::Ne)
            return "((isnan(creal(" + x + ")) || isnan(cimag(" + x + ")) || isnan(creal(" + y + ")) || isnan(cimag(" + y +
                   "))) ? NAN : ((" + x + ") " + op + " (" + y + ") ? 1.0 : 0.0))";
        return "((cimag(" + x + ") != 0 || cimag(" + y + ") != 0 || isnan(creal(" + x + ")) || isnan(creal(" + y +
               "))) ? NAN : (creal(" + x + ") " + op + " creal(" + y + ") ? 1.0 : 0.0))";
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
                if (c.head->special == Special::Piecewise) {
                    v = fresh_var(T_.c_str(), opt_.complex ? "(double _Complex)NAN" : "NAN");
                    emit_piecewise(v, c.args, 0);
                    break;
                }
                if (c.head->special == Special::And || c.head->special == Special::Or) {
                    bool is_and = c.head->special == Special::And;
                    v = fresh_var("double", is_and ? "1.0" : "0.0");
                    for (const Expr& part : c.args) {
                        auto saved = temp_;
                        body_ << "        if (" << v << (is_and ? " != 0.0" : " != 1.0") << ") {\n";
                        define_all(part);
                        std::string t = ref(part);
                        body_ << "        if (" << t << (is_and ? " == 0.0) " : " == 1.0) ") << v << " = " << t
                              << "; else if (isnan(" << t << ")) " << v << " = NAN;\n        }\n";
                        temp_ = saved;
                    }
                    break;
                }
                if (!c.head->is_derivative()) {
                    switch (c.head->builtin) {
                        case Builtin::True: v = "1.0"; break;
                        case Builtin::False: v = "0.0"; break;
                        case Builtin::Not: {
                            define_all(c.args[0]);
                            std::string t = ref(c.args[0]);
                            v = emit_double("(isnan(" + t + ") ? NAN : (" + t + " != 0 ? 0.0 : 1.0))");
                            break;
                        }
                        case Builtin::Lt: case Builtin::Le: case Builtin::Eq: case Builtin::Ne:
                            v = emit_double(compare_code(c.head->builtin, ref(c.args[0]), ref(c.args[1])));
                            break;
                        default: break;
                    }
                    if (!v.empty()) break;
                    if ((c.head->builtin == Builtin::BesselJ || c.head->builtin == Builtin::BesselY) && !opt_.complex &&
                        is_integer_number(c.args[0]) && num_of(c.args[0]).fits_si() &&
                        std::labs(num_of(c.args[0]).get_si()) < 100000) {
                        // POSIX jn/yn: integer order only (other orders and complex code are unsupported)
                        long order = num_of(c.args[0]).get_si();
                        bool j = c.head->builtin == Builtin::BesselJ;
                        v = emit(std::string(j ? "jn(" : "yn(") + std::to_string(order) + ", " + ref(c.args[1]) + ")");
                        break;
                    }
                    if (std::string d = scalar_helper(c); !d.empty()) {
                        v = opt_.complex ? emit("(double _Complex)" + d) : d;
                        break;
                    }
                }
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
                    case Builtin::Sec: rn = "1.0/cos"; cn = "1.0/ccos"; break;
                    case Builtin::Csc: rn = "1.0/sin"; cn = "1.0/csin"; break;
                    case Builtin::Cot: rn = "1.0/tan"; cn = "1.0/ctan"; break;
                    case Builtin::Sech: rn = "1.0/cosh"; cn = "1.0/ccosh"; break;
                    case Builtin::Csch: rn = "1.0/sinh"; cn = "1.0/csinh"; break;
                    case Builtin::Coth: rn = "1.0/tanh"; cn = "1.0/ctanh"; break;
                    case Builtin::ASin: rn = "asin"; cn = "casin"; break;
                    case Builtin::ACos: rn = "acos"; cn = "cacos"; break;
                    case Builtin::ATan: rn = "atan"; cn = "catan"; break;
                    case Builtin::ASinh: rn = "asinh"; cn = "casinh"; break;
                    case Builtin::ACosh: rn = "acosh"; cn = "cacosh"; break;
                    case Builtin::ATanh: rn = "atanh"; cn = "catanh"; break;
                    case Builtin::Gamma: rn = "tgamma"; cn = nullptr; break;
                    case Builtin::Erf: rn = "erf"; cn = nullptr; break;
                    case Builtin::Erfc: rn = "erfc"; cn = nullptr; break;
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
            for (const Expr& n : lazy_postorder(o))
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
