"""Mathematica programs (InputForm text, e.g. the input cells of a notebook) to WolfSymb scripts.

    wolfsymb convert notebook.nb > script.ws      (or InputForm text: file.m)

The input is read by wolfsymb.mathematica (nothing is evaluated) and every statement is mapped to
FacetIR Surface syntax for the .ws interpreter: assignments and pattern definitions
(f[x_] := ... becomes f(x) := ..., memoised definitions f[n_] := f[n] = ... store their values with
setCase, as Mathematica does), Module/Block/With as block(local(...), ...), Table/Sum/Product/Do
as binder forms, Part with 1-based part(...), pure functions as lambdas, decimals as exact
fractions, Greek letters spelled out. Unsupported recognized built-ins and mathematical options
reject execution; convert_report retains their original syntax and source diagnostics. Arbitrary
user functions remain symbolic and are reported as partial, not mathematically validated.
"""

from __future__ import annotations

import json
import re
import sys
import unicodedata
from contextvars import ContextVar
from pathlib import Path
from fractions import Fraction

from . import _core
from .mathematica import parse_program

__all__ = ["convert_text", "convert_notebook", "convert_tree", "convert_report", "main"]

_REPORT = ContextVar("mathematica_conversion_report", default=None)
_SYSTEM = set(json.loads(Path(__file__).with_name("_mathematica_system_symbols.json").read_text())["symbols"])
_SYSTEM.update("NDSolveValue ParametricNDSolve DiracDelta FourierTransform InverseFourierTransform "
               "LaplaceTransform InverseLaplaceTransform HeunG MeijerG GegenbauerC DedekindEta".split())


def _string(value):
    return {"atom": "str", "value": value}


def _note(status, kind, head, message, tree):
    state = _REPORT.get()
    issue = {"status": status, "kind": kind, "head": head, "message": message, "input_tree": tree}
    if state is not None:
        issue["where"] = dict(state["where"])
        state["diagnostics"].append(issue)
    return issue


def _unsupported(head, tree, message, kind="function"):
    issue = _note("unsupported", kind, head, message, tree)
    return C("mmaUnsupported", _string(head), _string(json.dumps(issue, ensure_ascii=False)))


def S(name):
    return {"atom": "sym", "value": name}


def C(head, *args, attrs=None):
    t = {"head": head, "args": list(args)}
    if attrs:
        t["attrs"] = attrs
    return t


def I_(v):
    return {"atom": "int", "value": str(v)}


class Untranslatable(Exception):
    pass


# Mathematica head -> script head (same arguments)
_SAME = {
    "NumericQ": "numericQ",
    "Plus": "+", "Times": "*", "Power": "^", "Divide": "/", "List": "list", "Equal": "=", "Unequal": "!=",
    "Less": "<", "Greater": ">", "LessEqual": "<=", "GreaterEqual": ">=", "And": "&&", "Or": "||",
    "Rule": "mmaRule", "RuleDelayed": "mmaRuleDelayed", "ReplaceAll": "mmaReplaceAll", "ReplaceRepeated": "replaceRepeated", "SameQ": "=",
    "Simplify": "simplify", "FullSimplify": "fullSimplify", "Refine": "refine", "ComplexExpand": "complexExpand",
    "Element": "element", "Expand": "expand", "ExpandAll": "expand",
    "Factor": "factor", "Together": "together", "Apart": "apart", "Cancel": "cancel", "Collect": "collect",
    "Coefficient": "coefficient", "CoefficientList": "coefficientList", "PowerExpand": "powerExpand",
    "Numerator": "numerator", "Denominator": "denominator", "Variables": "variables",
    "TrigReduce": "trigReduce", "TrigExpand": "trigExpand", "TrigToExp": "trigToExp", "ExpToTrig": "expToTrig",
    "Normal": "normal", "Solve": "solve", "Length": "length", "First": "first", "Last": "last",
    "Rest": "rest", "Most": "most", "Join": "join", "Flatten": "flatten", "Transpose": "transpose",
    "Total": "total", "Range": "range", "Reverse": "reverse", "Sort": "sort", "Select": "select",
    "Append": "append", "Prepend": "prepend", "Take": "take", "Drop": "drop", "Map": "map",
    "Inverse": "inverse", "Det": "det", "IdentityMatrix": "identity", "DiagonalMatrix": "diagonalMatrix",
    "Dot": "dot", "Tr": "trace", "KroneckerDelta": "delta", "Signature": "signature", "Binomial": "binomial",
    "Factorial": "factorial", "Gamma": "gamma", "Zeta": "zeta", "PolyGamma": "polygamma",
    "Pochhammer": "pochhammer", "Sqrt": "sqrt", "Exp": "exp", "Log": "log", "Sin": "sin", "Cos": "cos",
    "Tan": "tan", "Sinh": "sinh", "Cosh": "cosh", "Tanh": "tanh", "ArcSin": "asin", "ArcCos": "acos",
    "ArcSinh": "asinh", "ArcCosh": "acosh", "ArcTanh": "atanh", "Abs": "abs", "Re": "mmaRe", "Im": "mmaIm", "Conjugate": "mmaConjugate", "Arg": "arg", "Piecewise": "piecewise", "Max": "max",
    "Min": "min", "Mod": "mod", "EvenQ": "evenQ", "OddQ": "oddQ", "N": "N", "Print": "mmaPrint",
    "Chop": "chop", "Rationalize": "rationalize", "Count": "count", "MemberQ": "memberQ",
    "FreeQ": "freeQ", "DeleteDuplicates": "deleteDuplicates", "Union": "union", "Complement": "complement",
    "Intersection": "intersection", "Subsets": "subsets", "Permutations": "permutations", "Tuples": "tuples",
    "Position": "position", "Dimensions": "dimensions", "Det": "det", "Eigenvalues": "eigenvalues",
    "Sign": "sign", "Floor": "floor",
    "Ceiling": "ceiling", "Round": "round", "IntegerPart": "truncate", "FractionalPart": "fractionalPart",
    "UnitStep": "unitStep", "Clip": "clip", "Erf": "erf", "Erfc": "erfc", "BesselJ": "besselJ",
    "BesselY": "besselY", "BesselI": "besselI", "BesselK": "besselK", "AiryAi": "airyAi", "AiryBi": "airyBi",
    "AiryAiPrime": "airyAiPrime", "AiryBiPrime": "airyBiPrime", "EllipticK": "ellipticK", "EllipticE": "ellipticE",
    "EllipticF": "ellipticF", "EllipticPi": "ellipticPi", "CarlsonRF": "carlsonRF", "CarlsonRD": "carlsonRD",
    "CarlsonRJ": "carlsonRJ", "CarlsonRC": "carlsonRC", "CarlsonRG": "carlsonRG", "JacobiSN": "jacobiSN",
    "JacobiCN": "jacobiCN", "JacobiDN": "jacobiDN", "JacobiAmplitude": "jacobiAmplitude",
    "ExpIntegralEi": "expIntegralEi", "ExpIntegralE": "expIntegralE", "Quotient": "quotient", "GCD": "gcd", "LCM": "lcm",
    "SinIntegral": "sinIntegral", "CosIntegral": "cosIntegral", "SinhIntegral": "sinhIntegral",
    "CoshIntegral": "coshIntegral", "LogIntegral": "logIntegral", "Erfi": "erfi", "FresnelS": "fresnelS",
    "FresnelC": "fresnelC", "PolyLog": "polyLog",
    "Sec": "sec", "Csc": "csc", "Cot": "cot", "Sech": "sech", "Csch": "csch", "Coth": "coth",
    "Hypergeometric0F1": "hypergeometric0F1", "Hypergeometric0F1Regularized": "hypergeometric0F1Regularized",
    "Hypergeometric1F1": "hypergeometric1F1", "Hypergeometric1F1Regularized": "hypergeometric1F1Regularized",
    "HypergeometricU": "hypergeometricU", "Hypergeometric2F1": "hypergeometric2F1",
    "Hypergeometric2F1Regularized": "hypergeometric2F1Regularized", "HypergeometricPFQ": "hypergeometricPFQ",
    "HypergeometricPFQRegularized": "hypergeometricPFQRegularized",
    "AppellF1": "appellF1", "AppellF2": "appellF2", "AppellF3": "appellF3", "AppellF4": "appellF4",
    "StringJoin": "stringJoin", "ToString": "toString", "LeafCount": "leafCount", "ByteCount": "byteCount",
    "StringLength": "stringLength", "ExpressionSize": "expressionSize", "Import": "readData", "Export": "writeData",
    "ImportString": "parseData", "ExportString": "formatData", "Not": "not", "Outer": "outer",
    "ConstantArray": "constantArray", "Array": "array", "Fold": "fold", "Nest": "nest",
    "NestList": "nestList", "Accumulate": "accumulate", "Differences": "differences", "Riffle": "riffle",
    "Partition": "partition", "Last": "last", "Thread": "thread", "Exponent": "exponent",
    "SeriesCoefficient": "seriesCoefficient", "Residue": "residue", "Eliminate": "eliminate", "GroebnerBasis": "groebnerBasis", "NSolve": "nsolve", "MatchQ": "matchQ", "Cases": "cases",
    "DeleteCases": "deleteCases", "Delete": "delete", "PadRight": "padRight", "PadLeft": "padLeft",
    "MapAt": "mapAt", "MapThread": "mapThread", "IntegerPartitions": "integerPartitions", "Reap": "reap",
    "Sow": "sow", "ExpandNumerator": "expandNumerator", "ArrayFlatten": "arrayFlatten",
    "MatrixExp": "matrixExp", "StringReplace": "stringReplace", "StringRiffle": "stringRiffle",
    "ParallelMap": "parallelMap",
}
# higher-order functions: which arguments are functions (built-in names there become lambdas)
_FUNCTION_ARGS = {"Map": [0], "ParallelMap": [0], "MapAt": [0], "Select": [1], "Fold": [0], "FoldList": [0], "Nest": [0],
                  "NestList": [0], "Array": [0], "Outer": [0], "Scan": [0], "SortBy": [1], "Composition": None,
                  "MapThread": [0], "Sort": [1], "Count": [], "MapIndexed": [0], "FixedPoint": [0]}
_SAME.update({"HarmonicNumber": "harmonicNumber", "HurwitzZeta": "hurwitzZeta", "BarnesG": "barnesG",
              "ProductLog": "productLog",
              "EllipticTheta": "ellipticTheta", "StieltjesGamma": "stieltjesGamma",
              "WhittakerW": "whittakerW", "ChebyshevT": "chebyshevT", "ChebyshevU": "chebyshevU",
              "GegenbauerC": "gegenbauerC", "FunctionExpand": "functionExpand"})
_SAME.update({"ParabolicCylinderD": "parabolicCylinderD", "GammaRegularized": "gammaRegularized"})   # W9-6 (kernel builtin)
_SAME.update({'FindRoot':'findRoot','Interpolation':'interpolation','Eigensystem':'eigensystem','Eigenvectors':'eigenvectors'})
_SAME.update({"LinearSolve": "linearSolve", "NullSpace": "nullSpace", "MatrixRank": "matrixRank",
              "RowReduce": "rowReduce", "CoefficientArrays": "coefficientArrays", "SparseArray": "sparseArray",
              "MatrixPower": "matrixPower", "LatticeReduce": "latticeReduce"})
_SAME.update({'LinearSystemValue':'linearSystemValue','LinearSystemSeries':'linearSystemSeries'})
# Mathematica compatibility for converted notebooks (python/wolfsymb/mmacompat.py)
_SAME.update({"HermiteDecomposition": "hermiteDecomposition"})
_SAME.update({"Association": "association", "Lookup": "lookup", "Key": "keyWrap", "AssociationThread": "associationThread",
              "KeyValueMap": "keyValueMap", "KeyExistsQ": "keyExistsQ", "KeySelect": "keySelect", "Keys": "keys",
              "Values": "values", "AssociationQ": "associationQ", "ArrayRules": "arrayRules", "BernoulliB": "bernoulliB",
              "CoefficientRules": "coefficientRules", "InterpolatingPolynomial": "interpolatingPolynomial",
              "ReplacePart": "replacePart", "UnitVector": "unitVector", "DeleteDuplicatesBy": "deleteDuplicatesBy",
              "Extract": "extract", "RotateLeft": "rotateLeft", "RotateRight": "rotateRight",
              "FindIntegerNullVector": "findIntegerNullVector", "PowerMod": "powerMod", "Head": "headOf",
              "UnsameQ": "!=", "TrueQ": "trueQ", "Span": "span",
              "LengthWhile": "lengthWhile", "TakeWhile": "takeWhile", "ArrayQ": "arrayQ", "ArrayDepth": "arrayDepth"})
_FUNCTION_ARGS.update({"KeyValueMap": [0], "KeySelect": [1], "DeleteDuplicatesBy": [1], "LengthWhile": [1],
                       "TakeWhile": [1]})
# Options are recognized only at option positions of the named operation. Rule
# data in ReplaceAll, lists and user functions must never be mistaken for options.
_OPTION_START = {h: 1 for h in ("Simplify", "FullSimplify", "Refine", "FunctionExpand", "ComplexExpand", "N")}
_OPTION_START.update({h: 2 for h in ("Integrate", "Sum", "Product", "Solve", "NSolve", "Reduce",
    "FindRoot", "Series", "Limit", "DSolve", "NDSolve", "NIntegrate", "GroebnerBasis", "Eliminate",
    "FindMinimum", "FindMaximum", "NMinimize", "ReplaceRepeated")})
_OPTION_START.update({h: 1 for h in ("LinearSolve", "NullSpace", "MatrixRank", "RowReduce", "LatticeReduce")})
_OPTION_START.update({"CoefficientArrays": 2, "MatrixPower": 2, "SparseArray": 2})
_OPTION_START['Interpolation']=1
_OPTION_START['FindFit']=4
_OPTION_CONTRACTS = {"FunctionExpand": {"Assumptions": "scoped_assumptions"}, "Simplify": {"Assumptions": "scoped_assumptions"},
                     "FullSimplify": {"Assumptions": "scoped_assumptions"},
                     "Refine": {"Assumptions": "scoped_assumptions"},
                     "Solve": {"Assumptions": "scoped_assumptions"},
                     "Integrate": {"Assumptions": "scoped_assumptions"},
                     "ReplaceRepeated": {"MaxIterations": "iteration_limit"}}
for _h in ("LinearSolve", "NullSpace", "MatrixRank", "RowReduce"):
    _OPTION_CONTRACTS[_h] = {"Modulus": "modulus"}
_OPTION_CONTRACTS['FindRoot']={name:'numeric_option' for name in ('WorkingPrecision','AccuracyGoal','PrecisionGoal','MaxIterations')}
_OPTION_CONTRACTS['Interpolation']={'InterpolationOrder':'numeric_option'}
_DISPLAY_OPTIONS = set("ImageSize PlotRange PlotStyle AxesLabel PlotLegends Frame Background PlotLabel "
                       "FrameLabel LabelStyle AxesStyle FrameStyle ImagePadding AspectRatio".split())
# wrappers that are the identity for a script (display, timing, messages)
_IDENTITY = {"MatrixForm", "TableForm", "Short", "Shallow", "Quiet", "Timing", "AbsoluteTiming", "Monitor",
             "Echo", "EchoFunction", "Evaluate", "Hold", "HoldForm", "Unevaluated", "TraditionalForm",
             "StandardForm", "InputForm", "FullForm", "Grid", "Column", "Row", "Style", "Framed", "Panel",
             "Labeled", "Tooltip", "Defer", "Activate", "Inactivate"}
_HELD = {"Hold", "HoldForm", "HoldComplete", "Unevaluated", "Evaluate", "Defer", "Activate", "Inactivate",
         "Inactive", "SetAttributes", "SetOptions", "OptionsPattern", "OptionValue", "UpSet", "UpSetDelayed",
         "Monitor", "EchoFunction"}
_IDENTITY -= _HELD | {"Timing", "AbsoluteTiming"}
# statements a script does not need (session management)
_SKIP = {"Needs", "Get", "SetDirectory", "Off", "On", "SetAttributes",
         "Protect", "Unprotect", "SetOptions", "ParallelNeeds", "LaunchKernels", "DistributeDefinitions",
         "SetSystemOptions", "Begin", "End", "BeginPackage", "EndPackage", "Attributes", "Options",
         "Notebook", "NotebookDirectory", "SaveDefinitions", "Save", "DumpSave",
         "PrintTemporary", "FileNameJoin", "CloseKernels", "Information", "Definition"}
_GRAPHICS = {"LogPlot", "LogLogPlot", "LogLinearPlot", "ListLogPlot",
             "ListLogLogPlot", "Graphics",
             "Graphics3D", "Legended", "ListPointPlot3D", "RegionPlot", "StreamPlot", "VectorPlot",
             "Histogram", "BarChart", "PieChart", "Manipulate", "Animate", "ArrayPlot", "MatrixPlot",
             "GraphPlot", "Graph", "ListDensityPlot", "ListContourPlot", "SmoothHistogram"}
_CONSTANTS = {"Pi": S("pi"), "I": S("I"), "Infinity": S("inf"), "True": S("true"), "False": S("false"),
              "EulerGamma": S("EulerGamma"), "Catalan": S("Catalan"), "E": C("exp", I_(1)),
              "Degree": C("/", S("pi"), I_(180))}

_GREEK = {}
for _ch in "αβγδεζηθικλμνξοπρστυφχψωϵϑϕϖϱςΓΔΘΛΞΠΣΥΦΨΩ":
    _n = unicodedata.name(_ch, "").lower()
    _w = _n.replace("greek small letter ", "").replace("greek capital letter ", "").replace("greek ", "")
    _w = _w.replace(" symbol", "").replace("final ", "").replace(" ", "")
    _GREEK[_ch] = _w.capitalize() if "capital" in _n else _w


_UNICODE_LETTER = r"[À-ÖØ-öø-ſΑ-ΡΣ-Ωα-ορ-ωϐ-ϵ]"      # as cpp/core/utf8.hpp (π excluded: the constant)


def ident(name: str) -> str:
    """A Mathematica symbol name as a WolfSymb identifier ([A-Za-z][A-Za-z0-9]*)."""
    out = []
    for ch in name:
        if ch.isascii() and (ch.isalnum()):
            out.append(ch)
        elif re.fullmatch(_UNICODE_LETTER, ch):
            out.append(ch)          # Greek and Latin letters are identifier letters (FacetIR §4.2.1)
        elif ch in _GREEK:
            out.append(_GREEK[ch])
        elif ch == "$":
            out.append("D")
        elif unicodedata.digit(ch, None) is not None:
            out.append(str(unicodedata.digit(ch)))      # superscript and subscript digits: x² -> x2
        else:
            nm = unicodedata.name(ch, "")
            styled = re.match(r"(?:MATHEMATICAL )?(?:BOLD )?(SCRIPT|DOUBLE-STRUCK|FRAKTUR|BLACK-LETTER) "
                              r"(CAPITAL|SMALL) ([A-Z])$", nm)
            if styled:      # 𝒜 -> scrA, ℝ -> dsR, 𝔤 -> frakg
                st, case, letter = styled.groups()
                out.append({"SCRIPT": "scr", "DOUBLE-STRUCK": "ds"}.get(st, "frak") +
                           (letter if case == "CAPITAL" else letter.lower()))
                continue
            out.append("".join(w.capitalize() for w in re.findall(r"[A-Za-z]+", nm))[:12] or "X")
    s = "".join(out) or "x"
    if not s[0].isalpha():
        s = "v" + s
    if s in ("I", "pi", "inf", "EulerGamma", "Catalan") or s in _reserved():
        s = s + "X"       # a notebook's own name that is a script word (eta, delta, sum, table, ...)
    return s


_RESERVED = []


def _reserved():
    """Script vocabulary that a notebook's names must not take over: built-in functions, special
    forms and variadic heads (Mathematica's built-ins are mapped explicitly, not through ident)."""
    if not _RESERVED:
        from .script import BUILTINS, SPECIAL
        _RESERVED.append(set(BUILTINS) | set(SPECIAL) | {"eta", "mzv", "hpl", "mpl", "svhpl", "svmpl", "zSum", "sSum", "sSumEven", "sSumOdd", "check", "lam", "binder",
                                                          "meta", "cond", "at", "subst", "lt", "le", "eq", "ne",
                                                          "and", "or", "true", "false", "re", "im", "arg",
                                                          "atan2", "conjugate", "abs"})
    return _RESERVED[0]


def _real(text: str):
    """A decimal literal as an exact fraction (the script language is exact)."""
    f = Fraction(text.replace("e", "E")) if "e" not in text else Fraction(float(text)).limit_denominator(10 ** 15)
    if f.denominator == 1:
        return I_(f.numerator)
    return {"atom": "rat", "value": f"{f.numerator}/{f.denominator}"}


# ---------------------------------------------------------------- expressions

def conv(t, ctx=None):
    """A Mathematica tree as a script tree."""
    if "atom" in t:
        kind, v = t["atom"], t["value"]
        if kind == "sym":
            if v.startswith("System`"):
                v = v[7:]
            if v in _CONSTANTS:
                return _CONSTANTS[v]
            if v == "Null":
                return S("Null")      # a value (statements that are only Null are dropped)
            return S(ident(v))
        if kind == "real":
            return _real(v)
        return dict(t)
    head, args = t["head"], t["args"]
    explicit_system = head.startswith("System`")
    if explicit_system:
        head = head[7:]
        t = {**t, "head": head}
    if head == "CoefficientRules" and 2 <= len(args) <= 3 and args[0].get("head") in ("Expand", "System`Expand") \
            and len(args[0]["args"]) == 1:
        # CoefficientRules expands by itself; expanding first only builds the large intermediate form
        # (terms over many denominators) that coefficientRules avoids by normalising before expanding.
        return conv({**t, "args": [args[0]["args"][0]] + args[1:]}, ctx)
    # Preserve numerical intent before ordinary N conversion exactifies real atoms.
    spectral = {"Eigenvalues":"numericEigenvalues", "Eigenvectors":"numericEigenvectors",
                "Eigensystem":"numericEigensystem", "MatrixExp":"numericMatrixExp"}
    def matrix_numeric_data(node):
        if node.get('atom') == 'real':return C('machineNumber', _real(node['value']))
        if node.get('head') == 'List':return C('list', *[matrix_numeric_data(x) for x in node['args']])
        def has_real(t):return t.get('atom')=='real' or any(has_real(x) for x in t.get('args',[]))
        if has_real(node):return C('machineNumber',conv(node))
        return conv(node)
    if head == 'MatrixRank' and len(args)==1:
        def has_real(t):return t.get('atom')=='real' or any(has_real(x) for x in t.get('args',[]))
        if has_real(args[0]):return C('numericalRank',matrix_numeric_data(args[0]))
    if head == 'N' and args and args[0].get('head', '').removeprefix('System`') in spectral:
        inner=args[0];name=inner['head'].removeprefix('System`');items=inner['args']
        if len(args)>2 or not items or len(items)>2 or any(x.get('head') in ('Rule','RuleDelayed') for x in items):
            return _unsupported(name,t,'unsupported numerical spectrum arguments/options','option')
        if name=='MatrixExp' and len(items)!=1:return _unsupported(name,t,'MatrixExp action on a vector is unsupported','evaluation')
        return C(spectral[name],matrix_numeric_data(items[0]),conv(args[1]) if len(args)==2 else {"atom":"int","value":"15"},*[conv(x) for x in items[1:]])
    if head in spectral:
        def exact_literal(t):
            if t.get('atom')=='int':return True
            if t.get('atom')=='sym':return t.get('value') in ('I','Pi','E')
            return t.get('head') in ('List','Plus','Times','Power','Rational') and all(exact_literal(x) for x in t.get('args',[]))
        if head in ('Eigensystem','Eigenvectors') and args and exact_literal(args[0]):
            return _unsupported(head,t,'exact eigensystems/eigenvectors are unsupported; request N[...,digits]','evaluation')
        if not args or len(args)>2 or any(x.get('head') in ('Rule','RuleDelayed') for x in args):
            return _unsupported(head,t,'unsupported matrix arguments/options','option')
        if head=='MatrixExp' and len(args)!=1:return _unsupported(head,t,'MatrixExp action on a vector is unsupported','evaluation')
        names={'Eigenvalues':'eigenvalues','Eigenvectors':'eigenvectors','Eigensystem':'eigensystem','MatrixExp':'matrixExp'}
        return C(names[head],matrix_numeric_data(args[0]),*[conv(x) for x in args[1:]])
    if head in ('Reduce','FindInstance'):
        maxargs=3 if head=='Reduce' else 4
        if not 3<=len(args)<=maxargs:
            return _unsupported(head,t,'an explicit Reals or Integers domain is required','option')
        domain=args[2].get('value','').removeprefix('System`') if len(args)>2 else 'Reals'
        if domain not in ('Reals','Integers') or head=='Reduce' and domain!='Reals':
            return _unsupported(head,t,'only univariate real Reduce and bounded integer/real FindInstance are supported','domain')
        if head=='Reduce': call=C('reduceReal',conv(args[0]),conv(args[1]))
        else: call=C('findInstance',conv(args[0]),conv(args[1]),{'atom':'str','value':domain.lower()},*[conv(a) for a in args[3:]])
        return _with_source_domain(head,args,call)
    if head=='FindFit':
        if len(args)<4 or args[2].get('head')!='List' or args[3].get('atom')!='sym':
            return _unsupported(head,t,'FindFit requires data, model, parameter list and one independent symbol','evaluation')
        options=[];seen=set();wp=15
        for opt in args[4:]:
            if opt.get('head')!='Rule' or opt['args'][0].get('value') not in ('WorkingPrecision','MaxIterations','AccuracyGoal') or opt['args'][1].get('atom')!='int':
                return _unsupported(head,t,'unsupported FindFit option','option')
            name=opt['args'][0]['value']
            if name in seen:return _unsupported(head,t,'duplicate FindFit option','option')
            seen.add(name);options.append(C('->',{'atom':'str','value':name},conv(opt['args'][1])))
            if name=='WorkingPrecision':wp=int(opt['args'][1]['value'])
        def contains_real(node):return node.get('atom')=='real' or any(contains_real(x) for x in node.get('args',[]))
        if wp>15 and contains_real(args[1]):return _unsupported(head,t,'high precision fit requires exact model parameters','precision')
        def numeric_data(node):
            if node.get('atom')=='real':return C('machineNumber',_real(node['value']))
            if node.get('head')=='List':return C('list',*[numeric_data(x) for x in node['args']])
            return conv(node)
        return _with_source_domain(head,args,C('findFit',numeric_data(args[0]),*[conv(x) for x in args[1:4]],*options))
    if head=='NMinimize':
        return _unsupported(head,t,'global optimization is unsupported; use multistartMinimum with explicit bounds, starts and seed for labeled local candidates','evaluation')
    if head in ('FindMinimum','FindMaximum'):
        if len(args)<2:return _unsupported(head,t,'starting points required','evaluation')
        specs=[];options=[];seen=set()
        for a in args[1:]:
            if a.get('head')=='List' and not options:
                specs.append(conv(a));continue
            if a.get('head')!='Rule' or a['args'][0].get('value') not in ('WorkingPrecision','AccuracyGoal','MaxIterations') or a['args'][1].get('atom')!='int':
                return _unsupported(head,t,'unsupported local minimization option','option')
            name=a['args'][0]['value']
            if name in seen:return _unsupported(head,t,'duplicate option','option')
            seen.add(name);options.append(C('->',{'atom':'str','value':name},conv(a['args'][1])))
        # Do not silently turn low-precision parameters into high-precision data.
        def has_real(node):return node.get('atom')=='real' or any(has_real(a) for a in node.get('args',[]))
        wp=next((int(a['args'][1]['value']) for a in args[1:] if a.get('head')=='Rule' and a['args'][0].get('value')=='WorkingPrecision'),15)
        if wp>15 and (has_real(args[0]) or any(a.get('head')=='List' and len(a['args'])==4 and any(has_real(b) for b in a['args'][2:]) for a in args[1:])):return _unsupported(head,t,'high precision requires exact objective and constraint parameters','precision')
        return _with_source_domain(head,args,C('findMaximum' if head=='FindMaximum' else 'findMinimum',conv(args[0]),*specs,*options))
    if head == 'NIntegrate':
        return nintegrate_(args)
    if head in ('NDSolve','NDSolveValue'):
        return ndsolve_(args,value=head=='NDSolveValue')
    if head in ("Timing", "AbsoluteTiming") and len(args) == 1:
        return C("timed", conv(args[0]))      # {seconds, value}
    if head in _HELD:
        return _unsupported(head, t, "held/evaluation-sensitive semantics are not implemented", "evaluation")
    if head in ("Get", "Needs", "ParallelNeeds"):
        return _unsupported(head, t, "package definitions are unavailable to WolfSymb", "dependency")
    if head == "Assuming" and len(args) != 2:
        return _unsupported(head, t, "Assuming requires conditions and a body", "evaluation")
    if head == "Call":
        return conv_apply(args[0], args[1:])
    if head in _IDENTITY:
        _note("partial", "presentation", head, "presentation/timing wrapper is not reproduced", t)
        return conv(args[0]) if args else C("void")
    if head in ("Plus", "Times") and len(args) == 1 and args[0].get("atom") == "sym" and _sequence_names \
            and args[0]["value"] in _sequence_names[-1]:
        # Plus[x] with a sequence parameter x: the sum (product) of its elements
        return C("total" if head == "Plus" else "timesList", C("list", S(ident(args[0]["value"]))))
    if head == "Plus":
        return plus(args)
    if head == "Power" and args[0].get("head", "").removeprefix("System`") == "O" and len(args) == 2:
        o = args[0]["args"]          # O[x]^n, O[x, x0]^n: the zero series with remainder O((x - x0)^n)
        return C("bigO", conv(o[0]), conv(args[1]), *[conv(a) for a in o[1:2]])
    if head == "LatticeReduce" and len(args) == 1:
        return C("latticeReduce", conv(args[0]), {"atom": "str", "value": "textbook"})   # Mathematica's basis
    if head == "SeriesCoefficient" and len(args) == 2 and args[1].get("head") != "List":
        return C("seriesCoefficientAt", conv(args[0]), conv(args[1]))   # the coefficient of a SeriesData
    if head == "O" and 1 <= len(args) <= 2:
        return C("bigO", conv(args[0]), I_(1), *[conv(a) for a in args[1:2]])
    if head == "Outer" and len(args) >= 3 and args[0].get("atom") == "sym" and \
            (args[0]["value"] in _SAME or args[0]["value"] in _SPECIAL):
        # Outer[Times, a, b]: f takes one argument per list
        params = [f"s{k}" for k in range(1, len(args))]
        body = conv({"head": args[0]["value"], "args": [S(q) for q in params]})
        lam = C("lam", *[C("binder", S(q), S("_")) for q in params], body)
        return C("outer", lam, *[conv(a) for a in args[1:]])
    if head == "Power" and args[0] == S("E"):
        return C("exp", conv(args[1]))
    if head in _OPTION_START:
        kept, opts = [], []
        for i, a in enumerate(args):
            option_head = a.get("head", "").removeprefix("System`")
            if i >= _OPTION_START[head] and option_head in ("Rule", "RuleDelayed"):
                opts.append({**a, "head": option_head})
            else:
                kept.append(a)
        if head in ("Simplify", "FullSimplify", "Refine") and len(kept) == 2:
            opts.append(C("Rule", S("Assumptions"), kept.pop()))
        if head in ('FindRoot','Interpolation'):
            names=[a['args'][0].get('value','').removeprefix('System`') for a in opts]
            if len(set(names))!=len(names) or any(a['head']!='Rule' or n not in _OPTION_CONTRACTS[head] for a,n in zip(opts,names)):
                return _unsupported(head,t,'unsupported or duplicate numerical option','option')
            if any(a['args'][1].get('atom')!='int' for a in opts):
                return _unsupported(head,t,'numeric options require explicit integers','option')
            options={n:int(a['args'][1]['value']) for a,n in zip(opts,names)}
            def has_real(node):
                return node.get('atom')=='real' or any(has_real(a) for a in node.get('args',[]))
            if head=='FindRoot' and options.get('WorkingPrecision',15)>15 and kept and has_real(kept[0]):
                return _unsupported(head,t,'machine literals in the equation cannot be promoted to high precision; supply exact parameters','precision')
            def numeric_data(node):
                if node.get('atom')=='real':return C('machineNumber',_real(node['value']))
                if node.get('head')=='List':return C('list',*[numeric_data(a) for a in node['args']])
                return conv(node)
            if head=='Interpolation':
                order=options.get('InterpolationOrder',3)
                if order not in (1,3):
                    return _unsupported(head,t,'Interpolation supports orders 1 and 3','option')
                if len(kept)!=1 or kept[0].get('head')!='List':
                    return _unsupported(head,t,'Interpolation requires explicit one-dimensional data rows','evaluation')
                rows=[]
                for row in kept[0]['args']:
                    fields=row.get('args',[]) if row.get('head')=='List' else []
                    if len(fields) not in ((2,) if order==1 else (2,3)):
                        return _unsupported(head,t,'unsupported interpolation data shape','evaluation')
                    knot=fields[0]
                    if knot.get('head')=='List':
                        if len(knot['args'])!=1:return _unsupported(head,t,'only one-dimensional interpolation is supported','evaluation')
                        knot=knot['args'][0]
                    elif len(fields)==3:
                        return _unsupported(head,t,'Hermite derivative data require singleton coordinate lists','evaluation')
                    rows.append(C('list',numeric_data(knot),*[numeric_data(a) for a in fields[1:]]))
                args_out=[C('list',*rows)]
            else:args_out=[conv(a) for a in kept]
            return C(_SAME[head],*args_out,*[C('->',S(n),conv(a['args'][1])) for a,n in zip(opts,names)])
        if opts:
            names = [a["args"][0].get("value", "<computed>").removeprefix("System`") for a in opts]
            if len(set(names)) != len(names):
                return _unsupported(head, t, "duplicate options are not supported", "option")
            for a, name in zip(opts, names):
                if a["head"] == "RuleDelayed" or name not in _OPTION_CONTRACTS.get(head, {}):
                    return _unsupported(head, t, f"option {name} is retained but unsupported for {head}", "option")
            for a, name in zip(opts, names):
                action = _OPTION_CONTRACTS.get(head, {}).get(name)
                value = a["args"][1]
                if action == "scoped_assumptions":
                    return C("assuming", conv(value), conv({"head": head, "args": kept}))
                if action == "modulus":
                    names_mod = {"LinearSolve": "linearSolveMod", "NullSpace": "nullSpaceMod",
                                 "MatrixRank": "matrixRankMod", "RowReduce": "rowReduceMod"}
                    if len(kept) != (2 if head == "LinearSolve" else 1):
                        return _unsupported(head, t, "unsupported matrix operation signature", "evaluation")
                    return C(names_mod[head], *[conv(a) for a in kept], conv(value))
                if action == "iteration_limit":
                    if value.get("atom") != "int" or not 0 <= int(value["value"]) <= 1000000:
                        return _unsupported(head, t, "MaxIterations requires an integer from 0 to 1000000", "option")
                    return C("replaceRepeated", *[conv(a) for a in kept], conv(value))
        args = kept
    if head == "ComplexExpand" and len(args) == 2:
        if args[1].get("head") != "List" or any(a.get("atom") != "sym" for a in args[1].get("args", [])):
            return _unsupported(head, t, "complex variables must be an explicit symbol list; patterns are unsupported", "evaluation")
    if head == "SparseArray":
        if len(args) not in (2, 3) or args[0].get("head") != "List" or args[1].get("head") != "List":
            return _unsupported(head, t, "requires explicit index-list rules and explicit dimensions", "evaluation")
        for rule in args[0]["args"]:
            if rule.get("head") != "Rule" or rule["args"][0].get("head") != "List" or any(
                    i.get("atom") != "int" for i in rule["args"][0]["args"]):
                return _unsupported(head, t, "only explicit integer indices are supported; patterns and delayed rules are unsupported", "evaluation")
    if head in {"LinearSolve", "NullSpace", "MatrixRank", "RowReduce", "CoefficientArrays", "MatrixPower", "LatticeReduce"}:
        arities = {"LinearSolve": (1, 2), "CoefficientArrays": (2,), "MatrixPower": (2,)}
        if len(args) not in arities.get(head, (1,)):
            return _unsupported(head, t, "unsupported matrix operation signature", "evaluation")
    if head in _FUNCTION_ARGS:
        positions = _FUNCTION_ARGS[head]
        args = [function_value(a) if positions is None or k in positions else a for k, a in enumerate(args)]
        if head == "Composition":
            return composition(args)
        args = [a if isinstance(a, _Converted) else a for a in args]
    if head in _SAME:
        return _with_source_domain(head, args, C(_SAME[head], *[_conv_arg(a) for a in args]))
    fn = _SPECIAL.get(head)
    if fn is not None:
        return _with_source_domain(head, args, fn(args))
    if head in _PLOTS:
        return plot_call(head, args)
    if head in _GRAPHICS:
        raise Untranslatable(f"graphics: {head}")
    if head in _SYSTEM or explicit_system:
        return _unsupported(head, t, "recognized System function has no computational converter implementation")
    _note("partial", "user_function", head, "user-defined or unknown function; computation depends on its definition", t)
    return C(ident(head), *[conv(a) for a in args])


def _source_restrictions(t):
    """Restrictions from source syntax before exact arithmetic cancels factors."""
    h, a = t.get("head", "").removeprefix("System`"), t.get("args", [])
    result = []
    if h == "Divide" and len(a) == 2:
        result.append(C("Unequal", a[1], I_(0)))
    if h == "Power" and len(a) == 2:
        def rational(t):
            if t.get("atom") == "int":
                return Fraction(t["value"])
            if t.get("head") == "Divide":
                left, right = (rational(x) for x in t["args"])
                return left / right if left is not None and right else None
            return None
        power = rational(a[1])
        if power is not None and power < 0:
            result.append(C("Unequal", a[0], I_(0)))
    if h == "Log" and len(a) == 1:
        result.append(C("Unequal", a[0], I_(0)))
    for x in a:
        result.extend(_source_restrictions(x))
    return list({json.dumps(x, sort_keys=True): x for x in result}.values())


def _with_source_domain(head, args, translated):
    if head not in ("Simplify", "FullSimplify", "Refine", "Solve", "Integrate", "LinearSolve", "NullSpace",
                    "MatrixRank", "RowReduce", "MatrixPower", "Inverse", "Det", "Reduce", "FindInstance", "FindMinimum", "FindMaximum", "FindFit") or not args:
        return translated
    operand = C("List", *args[:2]) if head == "LinearSolve" else args[1] if head == "FindFit" else args[0]
    restrictions = _source_restrictions(operand)
    def changes_scope(t):
        h = t.get("head", "").removeprefix("System`")
        return h in {"Set", "SetDelayed", "AddTo", "SubtractFrom", "TimesBy", "DivideBy", "Increment",
                     "Decrement", "PreIncrement", "PreDecrement", "Module", "With", "Block", "Function",
                     "Table", "Sum", "Product", "Integrate"} or any(changes_scope(a) for a in t.get("args", []))
    if restrictions and changes_scope(operand):
        return _unsupported(head, C(head, *args), "source-domain capture requires a pointwise expression without nested bindings or side effects", "domain")
    return C("withDomain", C("list", *[conv(c) for c in restrictions]), translated) if restrictions else translated


# plots with a script counterpart: same iterator form {x, a, b}; options mapped to the script's names
_PLOTS = {"Plot": "plot", "Plot3D": "plot3d", "ContourPlot": "contourPlot", "DensityPlot": "densityPlot",
          "ParametricPlot": "parametricPlot", "ListPlot": "listPlot", "ListLinePlot": "listPlot",
          "Show": "overlayPlot", "GraphicsGrid": "gridPlot"}
_PLOT_OPTIONS = {"PlotLabel": "title", "PlotPoints": "samples", "ImageSize": "width"}


def plot_call(head, args):
    """Plot[f, {x, a, b}, opts] -> plot(f, list(x, a, b), "title" -> ...); options without a script
    counterpart are reported as partial; unsupported calculation options reject conversion.
    Show[p, q] -> overlayPlot(list(p, q)); GraphicsGrid[{{p, q}}] -> gridPlot."""
    kept, opts = [], []
    for a in args:
        if a.get("head", "").removeprefix("System`") in ("Rule", "RuleDelayed") and a["args"][0].get("atom") == "sym":
            if a["head"].removeprefix("System`") == "RuleDelayed":
                return _unsupported(head, C(head, *args), "delayed plot options are unsupported", "option")
            name = a["args"][0]["value"].removeprefix("System`")
            if name == "AxesLabel" and a["args"][1].get("head") == "List" and len(a["args"][1]["args"]) == 2:
                opts += [C("->", {"atom": "str", "value": k}, _label(v))
                         for k, v in zip(("xlabel", "ylabel"), a["args"][1]["args"])]
            elif name == "PlotRange" and a["args"][1].get("head") == "List" and len(a["args"][1]["args"]) == 2 \
                    and all("head" not in v or v["head"] != "List" for v in a["args"][1]["args"]):
                opts.append(C("->", {"atom": "str", "value": "yrange"}, conv(a["args"][1])))
            elif name in _PLOT_OPTIONS:
                key = "resolution" if name == "PlotPoints" and head in ("Plot3D", "ContourPlot", "DensityPlot") \
                    else _PLOT_OPTIONS[name]
                opts.append(C("->", {"atom": "str", "value": key},
                              _label(a["args"][1]) if key == "title" else conv(a["args"][1])))
            elif name in _DISPLAY_OPTIONS:
                _note("partial", "presentation", head, f"display option {name} is not reproduced", a)
            else:
                return _unsupported(head, C(head, *args), f"plot option {name} is unsupported", "option")
            continue
        kept.append(a)
    target = _PLOTS[head]
    if head == "Show":
        return C(target, C("list", *[conv(a) for a in kept]), *opts)
    return C(target, *[conv(a) for a in kept], *opts)


def _label(t):
    """A plot label: strings stay, expressions become their InputForm text."""
    if t.get("atom") == "str":
        return t
    return {"atom": "str", "value": _core.facet_convert(json.dumps(conv(t)), "object", "surface")}


def _negative(a):
    """The magnitude of a negative term (a negative literal or -1 * x), else None."""
    if a.get("atom") in ("int", "real", "rat") and a["value"].startswith("-"):
        return {**a, "value": a["value"][1:]}
    if a.get("head") == "Times" and a["args"] and a["args"][0].get("atom") in ("int", "real", "rat") \
            and a["args"][0]["value"].startswith("-"):
        c = {**a["args"][0], "value": a["args"][0]["value"][1:]}
        rest = a["args"][1:]
        if c["value"] == "1":
            return rest[0] if len(rest) == 1 else {"head": "Times", "args": rest}
        return {"head": "Times", "args": [c] + rest}
    return None


def plus(args):
    """Plus with negative terms written as subtractions: a + b - c."""
    out = None
    for a in args:
        neg = _negative(a)
        if out is None:
            out = conv(a)
        elif neg is not None:
            out = C("-", out, conv(neg))
        else:
            out = C("+", out, conv(a))
    return out


class _Converted(dict):
    """A subtree already in script form (function values)."""


def _conv_arg(a):
    return a if isinstance(a, _Converted) else conv(a)


def function_value(a):
    """A function argument: a built-in name (Total, First) becomes s1 |-> total(s1)."""
    name = a.get("value", "")
    if a.get("atom") == "sym" and (name in _SAME or name in _SPECIAL or name in _SYSTEM or name.startswith("System`")):
        body = conv({"head": name, "args": [S("s1")]})
        return _Converted(C("lam", C("binder", S("s1"), S("_")), body))
    return a


def composition(fs):
    """Composition[f, g, h] -> s1 |-> f(g(h(s1)))."""
    body = S("s1")
    for f in reversed(fs):
        fc = f if isinstance(f, _Converted) else conv(f)
        if fc.get("atom") == "sym":
            body = C(fc["value"], body)
        else:
            body = C("apply", fc, body)
    return C("lam", C("binder", S("s1"), S("_")), body)


def conv_apply(h, args):
    """f[a][b] and derivatives: Derivative[n][f][x] -> diff(f(x), x, n)."""
    if h.get("head") == "Call" and h["args"][0].get("head") == "Derivative":
        f = h["args"][1]
        dargs = h["args"][0]["args"]
        if f == S("HypergeometricPFQ") and len(dargs) == 3 and len(args) == 3 and \
                all(d.get("head") == "List" for d in dargs[:2]) and all(a.get("head") == "List" for a in args[:2]):
            # Derivative[{m..}, {n..}, k][HypergeometricPFQ][{a..}, {b..}, z] (HG4 parameter derivatives)
            node = C("hypergeometricPFQDerivative", conv(dargs[0]), conv(dargs[1]), conv(args[0]), conv(args[1]),
                     conv(args[2]))
            k = int(dargs[2]["value"]) if dargs[2].get("atom") == "int" else None
            if k is None:
                raise Untranslatable("Derivative orders must be integers")
            if k == 0:
                return node
            if args[2].get("atom") != "sym":
                raise Untranslatable("a derivative at a point: write it with /.")
            return C("diff", node, *[conv(args[2])] * k)
        orders = [int(o["value"]) for o in dargs]
        if f.get("atom") == "sym" and len(args) == len(orders):
            name = _SAME.get(f["value"], ident(f["value"]))     # Hypergeometric2F1, AppellF1: the native heads
            call = C(name, *[conv(a) for a in args])
            plan = []
            for a, k in zip(args, orders):
                if k:
                    if a.get("atom") != "sym":
                        raise Untranslatable("a derivative at a point: write it with /.")
                    plan += [conv(a)] * k
            return C("diff", call, *plan) if plan else call
    if h.get("head") == "Subscript":
        inner = subscript_call(h)
        return C(inner["head"], *inner["args"], *[conv(a) for a in args])
    if h.get("head") == "Function":
        return C("apply", conv(h), *[conv(a) for a in args])
    if "head" in h and h["head"] not in ("Call", "Part", "Derivative") and h["head"] not in _SPECIAL:
        # a curried family f[a][b] is written f(a, b) everywhere (definitions and uses)
        inner = conv(h)
        if inner.get("head") and inner["head"] not in _SAME.values():
            return C(inner["head"], *inner["args"], *[conv(a) for a in args])
        if inner.get("head") and len(args) == 1:
            return C("apply", inner, conv(args[0]))      # Association[...][key], Lookup-style application
    if h.get("head") == "Call":
        inner = conv_apply(h["args"][0], h["args"][1:])
        if "head" in inner:
            return C(inner["head"], *inner["args"], *[conv(a) for a in args])
    raise Untranslatable("a compound head f[a][b]")


def subscript_call(t):
    """Subscript[a, i, ...] -> a(i, ...): an indexed symbol, the same for literal and symbolic
    indices (definitions Subscript[a, 1] = v become setCase(a(1), v))."""
    base = t["args"][0]
    if base.get("atom") != "sym":
        raise Untranslatable("a subscript of a compound expression")
    return C(ident(base["value"]), *[conv(x) for x in t["args"][1:]])


def subscript_name(t):
    parts = [t["args"][0]] + t["args"][1:]
    out = []
    for p in parts:
        if p.get("atom") in ("sym", "int"):
            out.append(ident(p["value"].lstrip("-")) if p["atom"] == "sym" else p["value"].replace("-", "m"))
        else:
            raise Untranslatable("a subscript that is not a name or a number")
    return "".join(out)


def iterator(spec, default_var="rep"):
    """Mathematica iterator {i, a, b}, {i, n}, {i, list}, {n} -> (name, domain tree)."""
    if spec.get("head") != "List":
        if spec.get("head") in ("Evaluate", "Sequence") or "Sequence" in json.dumps(spec):
            raise Untranslatable("an iterator must be a list {i, a, b}")
        return default_var, C("range", I_(1), conv(spec))      # Table[e, n]: n copies
    a = spec["args"]
    if len(a) == 1:
        return default_var, C("range", I_(1), conv(a[0]))
    var = a[0]
    if var.get("atom") != "sym":
        raise Untranslatable("an iterator variable must be a name")
    name = ident(var["value"])
    if len(a) == 2:
        if a[1].get("head") == "List":
            return name, conv(a[1])
        return name, C("range", I_(1), conv(a[1]))
    if len(a) == 3:
        return name, C("range", conv(a[1]), conv(a[2]))
    if len(a) == 4:
        return name, C("range", conv(a[1]), conv(a[2]), conv(a[3]))   # a list: range(a, b, step)
    raise Untranslatable("this iterator")


def binder_form(head, body, specs, outer=None):
    """table/sum/product/do over several iterators: the first iterator is outermost. With outer, the
    outermost iterator uses that head instead (ParallelTable -> parallelTable over the first iterator,
    table inside)."""
    out = conv(body)
    for k, spec in enumerate(reversed(specs)):
        name, dom = iterator(spec, f"rep{len(specs) - k}")
        if dom.get("head") == "range" and len(dom["args"]) == 3:
            dom = C("rangeList", *dom["args"])      # with a step: iterate over the list
        out = C(outer if outer and k == len(specs) - 1 else head, C("binder", S(name), dom), out)
    return out


def lhs_function(lhs):
    """The script form of a definition's left side: f[x_, y_] -> f(x, y); literals stay;
    f[x_] /; test -> cond(f(x), test) (a guarded definition); tests on parameters (x_?NumericQ,
    x_ /; x > 0) become guards too."""
    if lhs.get("head") in ("HoldPattern", "Verbatim"):
        return lhs_function(lhs["args"][0])
    if lhs.get("head") == "Condition":
        return C("cond", lhs_function(lhs["args"][0]), conv(lhs["args"][1]))
    guards = []
    _guards.append(guards)
    try:
        target = _lhs_target(lhs)
    finally:
        _guards.pop()
    if guards:
        test = guards[0] if len(guards) == 1 else C("and", *guards)
        return C("cond", target, test)
    return target


_guards = []


def _lhs_target(lhs):
    if lhs.get("atom") == "sym":
        return S(ident(lhs["value"]))
    if lhs.get("head") == "Subscript":
        base = lhs["args"][0]
        return C(ident(base["value"]), *[pattern_arg(a) for a in lhs["args"][1:]])
    if lhs.get("head") == "Call" and lhs["args"][0].get("head") == "Subscript":
        inner = lhs_function(lhs["args"][0])
        return C(inner["head"], *inner["args"], *[pattern_arg(a) for a in lhs["args"][1:]])
    if lhs.get("head") == "Call" and "head" in lhs["args"][0] and lhs["args"][0]["head"] != "Derivative" \
            and not (lhs["args"][0]["head"] == "Call" and lhs["args"][0]["args"][0].get("head") == "Derivative"):
        inner = _lhs_target(lhs["args"][0])       # f[a][b][c] := ... is f(a, b, c) := ...
        return C(inner["head"], *inner["args"], *[pattern_arg(a) for a in lhs["args"][1:]])
    if "head" in lhs and lhs["head"] not in ("Call", "Part"):
        return C(ident(lhs["head"]), *[pattern_arg(a) for a in lhs["args"]])
    raise Untranslatable("this left side of an assignment")


_anon = [0]


def pattern_arg(a):
    """A definition's parameter: x_ -> x, an unnamed _ -> a fresh name, {r_, s_} -> list(r, s)
    (a list pattern), a literal -> its value."""
    if a.get("head") == "Pattern":
        if a["args"][1].get("head") in ("BlankSequence", "BlankNullSequence") or (_meta_params and _meta_params[-1]):
            return conv(a)        # ?x... (a sequence clause), or ?x beside literal parameters
        name = ident(a["args"][0]["value"])
        blank = a["args"][1]
        if blank.get("head") == "Blank" and blank["args"] and _guards:
            # x_Integer: the definition applies to arguments with that head only (a guard, as x_?test)
            _guards[-1].append(C("headQ", S(name), {"atom": "str", "value": blank["args"][0]["value"]}))
        return S(name)
    if a.get("head") == "Optional":
        raise Untranslatable("optional arguments x_ : default")
    if a.get("head") in ("Condition", "PatternTest"):
        var = pattern_arg(a["args"][0])
        if _guards and var.get("atom") == "sym":
            t = a["args"][1]
            if a["head"] == "PatternTest":
                t = {"head": t["value"], "args": [{"atom": "sym", "value": a["args"][0]["args"][0]["value"]}]} \
                    if t.get("atom") == "sym" else {"head": "Call", "args": [t, a["args"][0]["args"][0]]}
            _guards[-1].append(conv(t))
        return var
    if a.get("head") == "Blank":
        _anon[0] += 1
        if a["args"] and _guards:
            _guards[-1].append(C("headQ", S(f"any{_anon[0]}"), {"atom": "str", "value": a["args"][0]["value"]}))
        return S(f"any{_anon[0]}")
    if a.get("head") in ("BlankSequence", "BlankNullSequence"):
        return conv(a)
    if a.get("head") == "List":
        return C("list", *[pattern_arg(x) for x in a["args"]])
    return conv(a)


_sequence_names = []      # the sequence parameters x__ of the definition being converted


def _seq_names(t):
    if not isinstance(t, dict) or "head" not in t:
        return set()
    if t["head"] == "Pattern" and t["args"][1].get("head") in ("BlankSequence", "BlankNullSequence"):
        return {t["args"][0]["value"]}
    return set().union(*[_seq_names(a) for a in t["args"]]) if t["args"] else set()


def assignment(args):
    lhs, rhs = args
    _sequence_names.append(_seq_names(lhs))
    try:
        return _assignment(lhs, rhs)
    finally:
        _sequence_names.pop()


def _top_args(lhs):
    """The arguments of a definition's left side (curried f[a][b] included)."""
    while lhs.get("head") in ("Condition", "HoldPattern", "Verbatim"):
        lhs = lhs["args"][0]
    if lhs.get("head") == "Call":
        return _top_args(lhs["args"][0]) + lhs["args"][1:]
    return lhs.get("args", []) if "head" in lhs and lhs["head"] not in ("Part", "List") else []


def _needs_metas(lhs) -> bool:
    """Literal symbols among the parameters (f[x_, n] := ...) or a repeated pattern name
    (f[i_, i_] := ...): the parameters are then written as pattern variables ?x."""
    args = _top_args(lhs)
    names = [a["args"][0]["value"] for a in args if a.get("head") == "Pattern"]
    return any(a.get("atom") == "sym" and a["value"] not in ("True", "False") for a in args) or \
        len(names) != len(set(names))


_meta_params = []


def _optional_split(lhs):
    """f[a_, b_ : d] -> (f[a_, b_], [(f[a_], f[a, d])]): the full definition and the shorter arities."""
    args = lhs.get("args", [])
    k = len(args)
    while k and args[k - 1].get("head") == "Optional" and len(args[k - 1]["args"]) == 2:
        k -= 1
    if k == len(args) or any(_has_optional(a) for a in args[:k]):
        return None
    full = [a["args"][0] if j >= k else a for j, a in enumerate(args)]
    names = [_strip_patterns(a) for a in full]
    defaults = [a["args"][1] for a in args[k:]]
    shorter = []
    for n in range(k, len(args)):
        short = {**lhs, "args": full[:n]}
        shorter.append((short, {"head": lhs["head"], "args": names[:n] + defaults[n - k:]}))
    return {**lhs, "args": full}, shorter


def _has_optional(t):
    return isinstance(t, dict) and "head" in t and (t["head"] == "Optional" or any(_has_optional(a) for a in t["args"]))


def _assignment(lhs, rhs):
    if isinstance(lhs.get("head"), str) and lhs["head"] not in ("Condition", "Part", "List") and \
            any(a.get("head") == "Optional" for a in lhs.get("args", [])):
        split = _optional_split(lhs)
        if split is not None:
            full, shorter = split
            return C("void", _assignment(full, rhs), *[_assignment(sl, sr) for sl, sr in shorter])
    # f[n_] := f[n] = rhs (memoisation) stays as written: the inner f[n] = ... becomes setCase, a value
    # for those arguments that is kept like Mathematica's DownValues (the automatic cache of script
    # functions is cleared by every global assignment and skips arguments it cannot key)
    if lhs.get("head") == "List" and rhs.get("head") == "List" and len(lhs["args"]) == len(rhs["args"]):
        # {a, b} = {1, 2} and {{f[x_], ...}} = {{...}}: element by element
        return C("void", *[_assignment(l, r) for l, r in zip(lhs["args"], rhs["args"])])
    if rhs.get("head") == "Condition" and _has_pattern(lhs):
        # f[x_] := rhs /; test is the guarded definition f[x_] /; test := rhs
        lhs, rhs = {"head": "Condition", "args": [lhs, rhs["args"][1]]}, rhs["args"][0]
    _meta_params.append(_needs_metas(lhs))
    try:
        return _assignment_target(lhs, rhs)
    finally:
        _meta_params.pop()


def _assignment_target(lhs, rhs):
    if lhs.get("head") == "Part" and lhs["args"][0].get("atom") == "sym":
        # m[[i, j]] = v
        return C("setPart", S(ident(lhs["args"][0]["value"])), *[conv(a) for a in lhs["args"][1:]], conv(rhs))
    target = lhs_function(lhs)
    if "head" in target and target["head"] != "cond" and not _has_pattern(lhs) and target["args"]:
        # f[a] = v with evaluated (non-pattern) arguments: a value for those arguments
        return C("setCase", target, conv(rhs))
    return C(":=", target, conv(rhs))


def _has_pattern(t):
    if not isinstance(t, dict) or "head" not in t:
        return False
    if t["head"] in ("Pattern", "Blank", "BlankSequence", "BlankNullSequence", "Optional"):
        return True
    return any(_has_pattern(a) for a in t["args"])


def _strip_patterns(t):
    if not isinstance(t, dict) or "head" not in t:
        return t
    if t["head"] == "Pattern":
        return t["args"][0]
    return {**t, "args": [_strip_patterns(a) for a in t["args"]]}


def compound(args):
    return C("block", *[conv(a) for a in args if a != S("Null")])


def scoping(args, head="block"):
    """Module/With[{a, b = v}, body] -> block(local(a, b := v), body) (lexical); Block is dynamic
    scoping and becomes dynamicBlock(local(...), body), which rebinds the globals while the body runs."""
    decls, body = args[0], args[1]
    locals_ = []
    for d in decls.get("args", []):
        if d.get("atom") == "sym":
            locals_.append(S(ident(d["value"])))
        elif d.get("head") in ("Set", "SetDelayed"):
            locals_.append(C(":=", S(ident(d["args"][0]["value"])), conv(d["args"][1])))
        else:
            raise Untranslatable("a local declaration")
    stmts = body["args"] if body.get("head") == "CompoundExpression" else [body]
    return C(head, C("local", *locals_), *[conv(a) for a in stmts if a != S("Null")])


def function(args):
    if len(args) == 1 and _has_slot_sequence(args[0]):
        # f[{##}] &: any number of arguments; ## is the list slotSeq, #k is sk
        return C("seqLam", conv(_replace_slots(_splice_slot_sequence(args[0]))))
    if len(args) == 1:
        body = args[0]
        n = _max_slot(body)
        params = [f"s{k}" for k in range(1, max(n, 1) + 1)]
        return C("lam", *[C("binder", S(p), S("_")) for p in params], conv(_replace_slots(body)))
    params, body = args[0], args[1]
    names = [params] if params.get("atom") == "sym" else params.get("args", [])
    return C("lam", *[C("binder", S(ident(p["value"])), S("_")) for p in names], conv(body))


def _has_slot_sequence(t):
    if not isinstance(t, dict) or "head" not in t or t["head"] == "Function":
        return False
    return t["head"] == "SlotSequence" or any(_has_slot_sequence(a) for a in t["args"])


def _splice_slot_sequence(t):
    """{a, ##, b} -> Join[{a}, slotSeq, {b}]; f[a, ##] -> Apply[f, Join[{a}, slotSeq]]."""
    if not isinstance(t, dict) or "head" not in t or t["head"] == "Function":
        return t
    args = [_splice_slot_sequence(a) for a in t["args"]]
    if not any(a.get("head") == "SlotSequence" for a in args):
        return {**t, "args": args}
    if any(a["args"] and a["args"][0] != I_(1) for a in args if a.get("head") == "SlotSequence"):
        raise Untranslatable("##n with n > 1 is not supported")
    parts, run = [], []
    for a in args:
        if a.get("head") == "SlotSequence":
            if run:
                parts.append({"head": "List", "args": run})
                run = []
            parts.append(S("slotSeq"))
        else:
            run.append(a)
    if run:
        parts.append({"head": "List", "args": run})
    joined = parts[0] if len(parts) == 1 else {"head": "Join", "args": parts}
    if t["head"] == "List":
        return joined
    return {"head": "Apply", "args": [S(t["head"]) if isinstance(t["head"], str) else t["head"], joined]}


def _max_slot(t):
    if not isinstance(t, dict) or "head" not in t:
        return 0
    if t["head"] == "Slot":
        return int(t["args"][0]["value"])
    if t["head"] == "Function":
        return 0
    return max([_max_slot(a) for a in t["args"]] + [0])


def _replace_slots(t):
    if not isinstance(t, dict) or "head" not in t:
        return t
    if t["head"] == "Slot":
        return S(f"s{t['args'][0]['value']}")
    if t["head"] == "Function":
        return t
    return {**t, "args": [_replace_slots(a) for a in t["args"]]}


def series(args):
    f, spec = args
    x, a, n = spec["args"]
    return C("series", C("binder", conv(x), C("approach", conv(a))), conv(f),
             attrs={"need": C("order", conv(n))})


def d(args):
    f, rest = args[0], args[1:]
    out = [conv(f)]
    for v in rest:
        if v.get("head") == "List" and len(v["args"]) == 2:
            n = v["args"][1]
            if n.get("atom") == "int":
                out += [conv(v["args"][0])] * int(n["value"])
            else:
                out += [conv(v["args"][0]), conv(n)]
        else:
            out.append(conv(v))
    return C("diff", *out)


def integrate(args):
    f, spec = args[0], args[1]
    if spec.get("head") == "List":
        x, a, b = spec["args"]
        return C("integrate", C("binder", conv(x), C("range", conv(a), conv(b))), conv(f))
    return C("integrate", conv(f), conv(spec))


def limit(args):
    f, rule = args[0], args[1]
    return C("lim", C("binder", conv(rule["args"][0]), C("approach", conv(rule["args"][1]))), conv(f))


def if_(args):
    return C("if", *[conv(a) for a in args])


def which(args):
    if not args:
        return C("void")
    cond, val = args[0], args[1]
    if cond == S("True"):
        return conv(val)
    return C("if", conv(cond), conv(val), which(args[2:]))


def for_(args):
    init, test, step, body = (list(args) + [S("Null")] * 4)[:4]
    return C("block", conv(init), C("while", conv(test), C("block", conv(body), conv(step))))


def increment(op):
    def f(args):
        x = conv(args[0])
        delta = conv(args[1]) if len(args) > 1 else I_(1)
        return C(":=", x, C(op, x, delta))
    return f


def post_increment(op):
    def f(args):
        x = conv(args[0])
        if x.get("atom") != "sym":
            return _unsupported("Increment" if op == "+" else "Decrement", args[0],
                                "post-increment currently requires a symbol target", "evaluation")
        old = S("mmaPostValue1" if x["value"] == "mmaPostValue" else "mmaPostValue")
        return C("block", C("local", C(":=", old, x)), C(":=", x, C(op, x, I_(1))), old)
    return f


def apply_(args):
    """f @@ list: the elements become the arguments (Plus @@ v is total(v))."""
    f, lst = args
    if f.get("atom") == "sym" and f["value"] in ("Plus", "Times"):
        return C("total" if f["value"] == "Plus" else "timesList", conv(lst))
    if f.get("atom") == "sym" and f["value"] in _SAME and _SAME[f["value"]].isidentifier():
        return C("applyList", S(_SAME[f["value"]]), conv(lst))
    return C("applyList", conv(f), conv(lst))


def polylog_(args):
    """PolyLog[s, z] -> polyLog(s, z) (the native head, Arb values); the Nielsen form PolyLog[n, p, z] stays."""
    if len(args) == 2:
        return C("polyLog", *[conv(a) for a in args])
    return C("PolyLog", *[conv(a) for a in args])


def clear(args):
    return C("clear", *[S(ident(a["value"])) for a in args if a.get("atom") == "sym"])


def part(args):
    if len(args) == 2 and args[1].get("head") == "Apply" and args[1]["args"][0] == S("Sequence") \
            and len(args[1]["args"]) == 2:
        return C("partAt", conv(args[0]), conv(args[1]["args"][1]))     # e[[Sequence @@ idx]]
    return C("part", *[conv(a) for a in args])


def silent(args):
    inner = conv(args[0])
    if inner.get("head") in (":=", "void", "block", "do", "while", "setCase", "clear", "setPart"):
        return inner
    return C("void", inner)


def subscript(args):
    return subscript_call(C("Subscript", *args))


def complex_(args):
    re_, im = (conv(a) for a in args)
    return C("+", re_, C("*", im, S("I")))


def dsolve(args):
    if len(args)!=3:raise Untranslatable('DSolve requires equations, functions and variable; options are unsupported')
    eq, f, variable = args
    if f.get('head')=='List':
        _note('partial','evaluation','DSolve','homogeneous first-order rational system; returns a solution object, not replacement rules',C('DSolve',*args))
        if variable.get('atom')!='sym':raise Untranslatable('DSolve independent variable must be a symbol')
        return C('dsolveLinear',conv(eq),conv(f),conv(variable))
    return C("dsolve", conv(eq), conv(f))


def ndsolve_(args,value=False):
    if len(args)<3 or args[2].get('head')!='List' or len(args[2]['args'])!=3:
        raise Untranslatable('NDSolve requires equations, functions and {t,start,end}')
    time=args[2]['args'][0]
    if time.get('atom')!='sym':raise Untranslatable('NDSolve independent variable must be a symbol')
    allowed={'WorkingPrecision','AccuracyGoal','PrecisionGoal','MaxSteps','MaxStepSize','Method'}
    options=[];seen=set();digits=15
    for opt in args[3:]:
        if opt.get('head')!='Rule' or opt['args'][0].get('value') not in allowed:raise Untranslatable('unsupported NDSolve option or EventLocator action; use WhenEvent[g==0,"StopIntegration"]')
        name=opt['args'][0]['value'];v=opt['args'][1]
        if name in seen:raise Untranslatable('duplicate NDSolve option')
        seen.add(name)
        if name=='WorkingPrecision':
            if v.get('atom')!='int':raise Untranslatable('WorkingPrecision requires an explicit integer')
            digits=int(v['value'])
        if name=='Method' and (v.get('atom')!='str' or v['value'] not in ('DOP853','Radau','BDF','Taylor','Exponential','auto','ExplicitRungeKutta','StiffnessSwitching')):
            raise Untranslatable('NDSolve Method/EventLocator actions outside the documented subset')
        options.append(C('->',S(name),conv(v)))
    def has_real(n):return n.get('atom')=='real' or any(has_real(a) for a in n.get('args',[]))
    if digits>15 and any(has_real(n) for n in args[:3]):raise Untranslatable('machine or precision-tagged literals cannot be promoted by NDSolve; use exact input')
    def lower(n):
        if n.get('head')=='Call':
            h=n['args'][0]
            if h.get('head')=='Call' and h['args'][0].get('head')=='Derivative':
                orders=h['args'][0]['args']
                if len(orders)==1 and orders[0].get('atom')=='int' and len(n['args'])==2 and n['args'][1]!=time:
                    call=C('Call',h,time)
                    return C('subst',conv(call),C('->',conv(time),conv(n['args'][1])))
        if n.get('head')=='WhenEvent':
            items=n['args']
            if len(items) not in (2,3) or items[1].get('atom')!='str' or items[1]['value']!='StopIntegration':raise Untranslatable('WhenEvent supports only StopIntegration with continuous scalar zero events')
            ev=items[0];direction=I_(0)
            if ev.get('head')=='Equal' and len(ev['args'])==2:ev=C('Plus',ev['args'][0],C('Times',I_(-1),ev['args'][1]))
            if ev.get('head') in ('Greater','Less','GreaterEqual','LessEqual','Or','And'):raise Untranslatable('Boolean event conditions are unsupported; use continuous zero functions')
            if len(items)==3:
                opt=items[2]
                if opt.get('head')!='Rule' or opt['args'][0].get('value')!='Direction':raise Untranslatable('unsupported WhenEvent option')
                direction=conv(opt['args'][1])
            return C('odeEvent',conv(ev),direction)
        if n.get('head') in ('List','Equal'):
            return C('list' if n['head']=='List' else '=',*[lower(a) for a in n['args']])
        return conv(n)
    return C('ndsolveValue' if value else 'ndsolve',lower(args[0]),conv(args[1]),conv(args[2]),*options)


def out_(args):
    return S("previousResult")


def condition(args):
    return C("cond", conv(args[0]), conv(args[1]))


def _meta(name, kind):
    return {"head": "meta", "args": [S(name)], "attrs": {"kind": S(kind)}}


def pattern(args):
    """x_ -> ?x, x__ -> ?x..., x___ -> ?x...?, x_h -> cond(?x, headQ(x, "h"))."""
    name, blank = ident(args[0]["value"]), args[1]
    kind = {"Blank": "one", "BlankSequence": "seq", "BlankNullSequence": "seq?"}.get(blank.get("head"))
    if kind is None:
        raise Untranslatable("a pattern that is not a blank")
    m = _meta(name, kind)
    if blank["args"]:
        return C("cond", m, C("headQ", S(name), {"atom": "str", "value": blank["args"][0]["value"]}))
    return m


def blank(args):
    if args:
        return C("cond", _meta("anon", "one"), C("headQ", S("anon"), {"atom": "str", "value": args[0]["value"]}))
    return _meta("_", "one")


def message(args):
    raise Untranslatable("a message definition")


_SPECIAL = {
    "Set": assignment, "SetDelayed": assignment, "CompoundExpression": compound,
    "Module": scoping, "Block": lambda a: scoping(a, "dynamicBlock"), "With": scoping, "Function": function,
    "Table": lambda a: binder_form("table", a[0], a[1:]), "Sum": lambda a: binder_form("sum", a[0], a[1:]),
    "ArcCot": lambda a: C("atan", C("/", I_(1), conv(a[0]))),
    # ArcTan[x, y] is atan2(y, x)
    "ArcTan": lambda a: C("atan2", conv(a[1]), conv(a[0])) if len(a) == 2 else C("atan", *[conv(x) for x in a]),
    "PolyLog": polylog_,
    "MapApply": lambda a: C("map", C("lam", C("binder", S("s1"), S("_")), apply_([a[0], S("s1")])), conv(a[1])),
    "ParallelTable": lambda a: binder_form("table", a[0], a[1:], outer="parallelTable"),
    "ParallelSum": lambda a: binder_form("sum", a[0], a[1:], outer="parallelSum"),
    "ParallelDo": lambda a: binder_form("do", a[0], a[1:]),
    "Product": lambda a: binder_form("product", a[0], a[1:]), "Do": lambda a: binder_form("do", a[0], a[1:]),
    "Series": series, "D": d, "Integrate": integrate, "Limit": limit, "If": if_, "Which": which,
    "While": lambda a: C("while", *[conv(x) for x in a]), "For": for_,
    "AddTo": increment("+"), "SubtractFrom": increment("-"), "TimesBy": increment("*"),
    "DivideBy": increment("/"),
    "AppendTo": lambda a: C(":=", conv(a[0]), C("append", conv(a[0]), conv(a[1]))),
    "PrependTo": lambda a: C(":=", conv(a[0]), C("prepend", conv(a[0]), conv(a[1]))),
    "Increment": post_increment("+"), "PreIncrement": increment("+"), "Decrement": post_increment("-"),
    "PreDecrement": increment("-"), "Apply": apply_, "Part": part, "Silent": silent, "Subscript": subscript,
    "Clear": lambda a: clear(a), "ClearAll": lambda a: clear(a), "Remove": lambda a: clear(a),
    "Unset": lambda a: clear(a), "Assuming": lambda a: C("assuming", *[conv(x) for x in a]),
    "Complex": complex_, "DSolve": dsolve, "Out": out_, "Condition": condition, "MessageName": message,
    "Pattern": pattern, "Blank": blank,
    "BlankSequence": lambda a: _meta("_", "seq") if not a else C("cond", _meta("_", "seq"), S("true")),
    "BlankNullSequence": lambda a: _meta("_", "seq?") if not a else C("cond", _meta("_", "seq?"), S("true")),
    "Return": lambda a: conv(a[0]) if a else C("void"),
}


# ---------------------------------------------------------------- programs

def convert_tree(t) -> str:
    """One statement as script text (raises Untranslatable)."""
    inner = t["args"][0] if t.get("head") == "Silent" else t
    if inner.get("head") in _SKIP - _HELD - {"Get", "Needs", "ParallelNeeds", "Import", "Export"}:
        _note("partial", "session", inner["head"], "session/display operation is omitted", inner)
        return ""
    if "head" in inner and inner["head"] in _GRAPHICS and inner["head"] not in _PLOTS:
        raise Untranslatable(f"graphics: {inner['head']}")
    tree = conv(t)
    if tree.get("head") == "void" and not tree["args"]:
        return ""
    return _core.facet_convert(json.dumps(tree), "object", "surface")


def convert_notebook(path: str, isolate: bool = False, *, mode: str = "strict", report: bool = False):
    """A .nb notebook (read directly, see wolfsymb.notebook) as a script (isolate: see convert_text)."""
    from .notebook import notebook_cells
    cells = []
    for kind, text in notebook_cells(path):
        if kind == "code":
            cells.append(text)     # one cell, blank lines inside it included
        else:
            cells.append(f"(* {kind if kind in ('Title', 'Subtitle', 'Chapter', 'Section', 'Subsection', 'Subsubsection') else 'Text'}: {text} *)")
    result = _convert_cells_report(cells, path, isolate, mode)
    return result if report else result["script"]


def convert_text(text: str, source: str = "", isolate: bool = False, *, mode: str = "strict") -> str:
    """InputForm program text (cells separated by blank lines; '(* ... *)' text cells become
    narration) as a script. With isolate, definitions declare what they read (@ uses(...) or
    @ isolated) where that keeps the meaning: every name they read is defined before them and not
    changed afterwards; the others stay late-binding with a comment saying why."""
    return convert_report(text, source, isolate, mode=mode)["script"]


def convert_report(text: str, source: str = "", isolate: bool = False, *, mode: str = "strict") -> dict:
    """Convert without evaluation, retaining source cells/trees and compatibility diagnostics.

    Strict scripts with unsupported input contain a single rejecting operation;
    no supported prefix is executed. Inert scripts always reject execution.
    Source locations identify the complete cell range and statement ordinal,
    rather than claiming an exact token offset after notebook box conversion.
    """
    # Blank lines separate top-level cells, never nested expressions or comments.
    cells, start, i, depth, comment, quoted = [], 0, 0, 0, 0, False
    while i < len(text):
        pair = text[i:i + 2]
        if quoted:
            if text[i] == "\\":
                i += 2
                continue
            if text[i] == '"':
                quoted = False
        elif comment:
            if pair == "(*":
                comment += 1
                i += 2
                continue
            if pair == "*)":
                comment -= 1
                i += 2
                continue
        elif pair == "(*":
            comment = 1
            i += 2
            continue
        elif text[i] == '"':
            quoted = True
        elif text[i] in "[{(":
            depth += 1
        elif text[i] in "]})":
            depth -= 1
        elif text[i] == "\n" and depth == 0:
            separator = re.match(r"\n[ \t\r]*\n(?:[ \t\r]*\n)*", text[i:])
            if separator:
                cells.append((text[start:i], text.count("\n", 0, start) + 1))
                i += separator.end()
                start = i
                continue
        i += 1
    cells.append((text[start:], text.count("\n", 0, start) + 1))
    return _convert_cells_report(cells, source, isolate, mode)


def _isolate(lines):
    """The --isolate pass over converted script lines (see convert_text)."""
    from .script import _destructuring, _free_names
    trees, events = [], {}            # events: name -> [(line, "set" | "clear")], nested statements too

    def target(lhs):
        if lhs.get("head") == "cond":
            lhs = lhs["args"][0]
        if lhs.get("atom") == "sym":
            return lhs["value"]
        if lhs.get("head") == "at":
            return target(lhs["args"][0]) if lhs["args"] else None
        return lhs.get("head")

    def record(t, i, top=True):
        """Assignments and clears; inside another statement (a block, loop or function body) they
        may or may not run, so they are 'nested' events: undecidable statically."""
        if not isinstance(t, dict) or "head" not in t:
            return
        h, a = t["head"], t["args"]
        if h == "local":
            return                  # block/dynamicBlock declarations: no global changes afterwards
        kind = "set" if top else "nested"
        if h == ":=" and a:
            n = target(a[0])
            if n:
                events.setdefault(n, []).append((i, kind))
            for x in a[1:]:
                record(x, i, False)
            return
        if h in ("setCase", "setPart") and a:
            n = target(a[0])
            if n:
                events.setdefault(n, []).append((i, kind))
        elif h == "clear":
            for x in a:
                if x.get("atom") == "sym":
                    events.setdefault(x["value"], []).append((i, "clear" if top else "nested"))
        for x in a:
            record(x, i, False)

    for i, line in enumerate(lines):
        tree = None
        if line.strip() and not line.startswith(("#", '"')):
            names, _ = _destructuring(line)
            if names:
                for n in names:
                    events.setdefault(n, []).append((i, "set"))
            else:
                try:
                    tree = json.loads(_core.facet_convert(line, "surface", "object"))
                except Exception:  # noqa: BLE001 - such a line is left as it is
                    tree = None
                record(tree, i)
        trees.append(tree)

    def bound_before(n, i):
        """n holds a value or definition when line i runs: its last event before i is an assignment."""
        before = [k for j, k in events.get(n, ()) if j < i]
        return bool(before) and before[-1] == "set"

    def definition(tree, i):
        """(name, names read that are bound then, dynamic) of a function definition line, else None."""
        if tree is None or tree.get("head") != ":=" or tree.get("attrs"):
            return None
        lhs, rhs = tree["args"]
        guard = None
        if lhs.get("head") == "cond":
            lhs, guard = lhs["args"]
        if "head" not in lhs or lhs["head"] == "at":
            return None                      # a value, not a function definition
        name = lhs["head"]
        params = _free_names(lhs, set()) - {name}
        reads = (_free_names(rhs, params) | (_free_names(guard, params) if guard else set())) - {name}
        return name, reads, '"dynamicBlock"' in json.dumps(rhs)

    defs = [definition(t, i) for i, t in enumerate(trees)]
    reads_of = {}
    for d in defs:
        if d is not None:
            reads_of.setdefault(d[0], set()).update(d[1])

    def closure(names):
        """The names read through the functions among them too (a snapshot freezes those as well)."""
        seen, stack = set(), list(names)
        while stack:
            n = stack.pop()
            if n not in seen:
                seen.add(n)
                stack.extend(reads_of.get(n, ()))
        return seen

    out = []
    for i, (line, d) in enumerate(zip(lines, defs)):
        if d is None:
            out.append(line)
            continue
        name, reads, dynamic = d
        if dynamic:
            out.append(f"{line}  # late-binding: dynamic scoping (Block) needs the functions it calls to read globals")
            continue
        late = sorted(n for n in closure(reads) - {name} if any(j > i for j, _ in events.get(n, ())))
        if late:
            out.append(f"{line}  # late-binding: {', '.join(late)} defined or changed later")
            continue
        unsure = sorted(n for n in closure(reads) - {name} if any(k == "nested" for _, k in events.get(n, ())))
        if unsure:
            out.append(f"{line}  # late-binding: {', '.join(unsure)} assigned inside other statements")
            continue
        imports = sorted(n for n in reads if bound_before(n, i))
        out.append(f"{line} @ uses({', '.join(imports)})" if imports else f"{line} @ isolated")
    return out


def _convert_cells(cells, source: str = "", isolate: bool = False) -> str:
    return _convert_cells_report(cells, source, isolate, "strict")["script"]


def _convert_cells_report(cells, source="", isolate=False, mode="strict"):
    if mode not in ("strict", "inert"):
        raise ValueError("conversion mode must be 'strict' or 'inert'")
    state = {"diagnostics": [], "where": {}}
    token = _REPORT.set(state)
    try:
        return _convert_cells_active(cells, source, isolate, mode, state)
    finally:
        _REPORT.reset(token)


def _convert_cells_active(cells, source, isolate, mode, state):
    lines = [f"# Converted from {source} by wolfsymb.convert (Mathematica InputForm -> .ws)." if source else
             "# Converted by wolfsymb.convert (Mathematica InputForm -> .ws)."]
    records, first_line = [], 1
    for cell_number, cell in enumerate(cells, 1):
        if isinstance(cell, tuple):
            cell, first_line = cell
        where = {"source": source, "cell": cell_number, "line_start": first_line,
                 "line_end": first_line + cell.count("\n"), "resolution": "cell",
                 "line_basis": "extracted_cells" if source.endswith(".nb") else "source_text"}
        first_line += cell.count("\n") + 2
        original_cell = cell
        cell = cell.strip()
        if not cell or cell == "Null":
            continue
        m = re.fullmatch(r"\(\*\s*(Title|Subtitle|Chapter|Section|Subsection|Subsubsection|Text):\s*(.*?)\s*\*\)", cell, re.S)
        if m:
            words = _narration(m.group(2))
            prefix = "== " if m.group(1) in ("Title", "Chapter", "Section") else ""
            lines.append(f'"{prefix}{words}"')
            continue
        try:
            stmts = parse_program(cell)
        except Exception as ex:
            state["where"] = where
            _note("unsupported", "syntax", "parse", str(ex), {"source_text": original_cell})
            records.append({"where": where, "source_text": original_cell, "parsed": False,
                            "status": "unsupported", "converted": None})
            lines.append(f"# not converted (syntax): {_one_line(cell)}  [{ex}]")
            continue
        for ordinal, st in enumerate([x for t in stmts for x in _split_statements(t)], 1):
            state["where"] = {**where, "statement": ordinal}
            before = len(state["diagnostics"])
            out = None
            try:
                out = convert_tree(st)
            except Untranslatable as ex:
                _note("unsupported", "conversion", st.get("head", "atom"), str(ex), st)
                lines.append(f"# not converted ({ex}): {_one_line(_show(st))}")
            except Exception as ex:  # noqa: BLE001 - recorded in the output
                _note("unsupported", "conversion", st.get("head", "atom"), f"{type(ex).__name__}: {ex}", st)
                lines.append(f"# not converted ({type(ex).__name__}: {ex}): {_one_line(_show(st))}")
            issues = state["diagnostics"][before:]
            status = "unsupported" if any(i["status"] == "unsupported" for i in issues) else "partial" if issues else "supported"
            records.append({"where": dict(state["where"]), "source_text": original_cell,
                            "input_tree": st, "parsed": True, "status": status, "converted": out})
            records[-1]["source_conditions"] = _source_restrictions(st)
            if out:
                lines.append(out)
    if isolate:
        lines = _isolate(lines)
    problems = [d for d in state["diagnostics"] if d["status"] == "unsupported"]
    status = "unsupported" if problems else "partial" if state["diagnostics"] else "supported"
    executable = not problems and mode == "strict"
    if not executable:
        reason = {"mode": mode, "diagnostics": problems,
                  "reason": "inert conversion" if mode == "inert" else "unsupported source semantics"}
        guard = _core.facet_convert(json.dumps(C("mmaUnsupported", _string("conversion"),
                                                _string(json.dumps(reason, ensure_ascii=False)))), "object", "surface")
        # Nothing after a rejected statement can execute even with --keep-going.
        lines = [lines[0], guard, "# Original source retained in convert_report(); conversion is not executable."]
    return {"schema": "wolfsymb-mathematica-compatibility/1", "mode": mode, "status": status,
            "executable": executable, "executed": False, "validated": False,
            "source": source, "diagnostics": state["diagnostics"], "statements": records,
            "script": "\n".join(lines) + "\n"}


_STATEMENT_HEADS = {"Set", "SetDelayed", "CompoundExpression", "Silent", "Clear", "ClearAll", "Print",
                    "Do", "For", "While", "Needs", "Get", "SetAttributes", "SetDirectory"}


def _split_statements(t):
    """Undo an extraction artefact: a multi-line input cell read as one expression becomes a product
    of its lines, e.g. Times[CompoundExpression[x = 1, Null], CompoundExpression[y = 2, Null]].
    Such a product (some factor is a statement) is split back into statements."""
    if t.get("head") == "Silent":
        inner = _split_statements(t["args"][0])
        return inner if len(inner) > 1 else [t]
    if t.get("head") == "Times" and any(a.get("head") in _STATEMENT_HEADS for a in t["args"]):
        out = []
        for a in t["args"]:
            out.extend(_split_statements(a))
        return out
    if t.get("head") == "CompoundExpression":
        args = t["args"]
        out = []
        for k, a in enumerate(args):
            if a == S("Null"):
                continue
            silent = k + 1 < len(args)
            for x in _split_statements(a):
                out.append({"head": "Silent", "args": [x]} if silent and x.get("head") != "Silent" else x)
        return out
    return [t]


def _narration(text: str) -> str:
    """Text for a script string: named characters as letters, no backslashes or double quotes."""
    from .mathematica import _greek_escape
    text = re.sub(r"\\\[([A-Za-z]+)\]", lambda m: _greek_escape(m.group(1)), text)
    text = text.replace("\\", "").replace('"', "'")
    return " ".join(text.split())


def _show(t):
    if "atom" in t:
        return t["value"]
    return f"{t['head']}[{', '.join(_show(a) for a in t['args'])}]"


def _one_line(s, limit=160):
    s = " ".join(s.split())
    return s if len(s) <= limit else s[:limit] + " ..."


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    isolate = "--isolate" in argv
    report = "--report" in argv
    mode = "inert" if "--inert" in argv else "strict"
    argv = [a for a in argv if a not in ("--isolate", "--report", "--inert")]
    if not argv:
        print("usage: wolfsymb convert [--isolate] [--report] [--inert] file.m", file=sys.stderr)
        return 2
    unsupported = False
    for path in argv:
        if path.endswith(".nb"):
            result = convert_notebook(path, isolate, mode=mode, report=True)
        else:
            with open(path, encoding="utf-8") as fh:
                result = convert_report(fh.read(), path, isolate, mode=mode)
        sys.stdout.write(json.dumps(result, ensure_ascii=False) + "\n" if report else result["script"])
        unsupported |= result["status"] == "unsupported"
    return 1 if unsupported else 0


def nintegrate_(args):
    if len(args)<2:raise Untranslatable('NIntegrate requires an integrand and iterators')
    specs=[];options=[];seen=set();digits=15
    allowed={'WorkingPrecision','AccuracyGoal','PrecisionGoal','MaxRecursion','Method','PrincipalValue'}
    for arg in args[1:]:
        if arg.get('head')=='List' and not options:
            if len(arg['args'])<3 or arg['args'][0].get('atom')!='sym':raise Untranslatable('NIntegrate iterator is {symbol,start,...,end}')
            specs.append(conv(arg));continue
        if arg.get('head')!='Rule' or arg['args'][0].get('value') not in allowed:raise Untranslatable('unsupported NIntegrate iterator or option')
        name=arg['args'][0]['value'];v=arg['args'][1]
        if name in seen:raise Untranslatable('duplicate NIntegrate option')
        seen.add(name)
        if name=='WorkingPrecision':
            if v.get('atom')!='int':raise Untranslatable('WorkingPrecision requires an explicit integer')
            digits=int(v['value'])
        if name=='Method' and (v.get('atom')!='str' or v['value'] not in ('auto','arb','gauss-kronrod','tanh-sinh','gauss-legendre','cubature','GaussKronrodRule','DoubleExponential','GaussLegendreRule','GlobalAdaptive','GenzMalik')):raise Untranslatable('NIntegrate Method is outside the documented subset')
        options.append(C('->',S(name),conv(v)))
    if not 1<=len(specs)<=3:raise Untranslatable('NIntegrate supports one to three iterators')
    def has_real(n):return n.get('atom')=='real' or any(has_real(a) for a in n.get('args',[]))
    if digits>15 and any(has_real(n) for n in args):raise Untranslatable('NIntegrate cannot promote approximate literals; use exact data')
    return C('nintegrate',conv(args[0]),*specs,*options)
