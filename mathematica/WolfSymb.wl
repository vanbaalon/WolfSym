(* ::Package:: *)
(* WolfSymb for Mathematica.

   Get["/path/to/WolfSymb/mathematica/WolfSymb.wl"]

   WIntegrate[x^2, {x, 0, 1}]                        1/3
   WSimplify[Sqrt[x^2], Assumptions -> x > 0]          x
   WSum[1/k^2, {k, 1, Infinity}]                       Pi^2/6
   WPlot[Sin[x], {x, 0, 2 Pi}]                         an offline WolfSymb figure
   WolfSymb[f[x_] := x^3; D[f[y], y]]                  any expression, evaluated by WolfSymb
   WolfSymbHelp["Integrate"]                           the WolfSymb usage card

   Every W-function is the Mathematica function of that name computed by WolfSymb: the arguments are
   evaluated by Mathematica as usual, the call is translated to WolfSymb (the Mathematica-to-.ws
   converter), evaluated in one persistent WolfSymb session and read back. WolfSymbFunctions[] lists them.
   Errors arrive as WolfSymb::err messages with the WolfSymb code, a hint and suggestions.

   The session runs `python -m wolfsymb mathematica-server`; $WolfSymbPython is the Python of a WolfSymb
   installation (default: .venv/bin/python next to this package, else python3).

   The LibraryLink functions WSSeries, WSLimit, WSTogether, WSCancel, WSFactor, WSExpand, WSD and
   WolfSymbRun call the C++ kernel directly (library WolfSymbLink, CMake preset librarylink). *)

BeginPackage["WolfSymb`"];

WolfSymb::usage = "WolfSymb[expr] evaluates expr (held, Mathematica syntax) in the WolfSymb session; WolfSymb[\"text\"] evaluates InputForm text.";
WolfSymbHelp::usage = "WolfSymbHelp[\"name\"] is the WolfSymb usage card of a function (Mathematica or WolfSymb name); WolfSymbHelp[\"name\", True] the full page.";
WolfSymbFunctions::usage = "WolfSymbFunctions[] lists the W-functions as {Mathematica name, WolfSymb name} pairs.";
WolfSymbStart::usage = "WolfSymbStart[] starts the WolfSymb session (done automatically); WolfSymbStart[python] uses that Python.";
WolfSymbStop::usage = "WolfSymbStop[] ends the WolfSymb session (definitions made in it are lost).";
$WolfSymbPython::usage = "The Python executable of the WolfSymb installation used by the session.";
WolfSymb::err = "WolfSymb `1`: `2`";
WolfSymb::hint = "hint: `1`";
WolfSymb::dym = "did you mean `1`?";
WolfSymb::msg = "WolfSymb message `1`: `2`";
WolfSymb::nostart = "The WolfSymb session could not start with `1`: `2`";

MZV::usage = "MZV[s1,...,sk] (WolfSymb`MZV) is the multiple zeta value Sum_{n1>...>nk>=1} Prod n_j^-s_j: s1 on the LARGEST summation index (index order \"LargestFirst\"). It is the one head every WolfSymb eta/MZV function returns, reduced or not, single or batch; depth one is Zeta[k] and even zetas are powers of Pi. N[MZV[...], p] evaluates it with Arb. A solver whose first index is the smallest (KonishiMZV[a1,...,ak] = MZV[ak,...,a1]) passes \"IndexOrder\" -> \"SmallestFirst\" and \"MZVHead\" -> KonishiMZV.";
ZetaSV::usage = "ZetaSV[s1,...,sk] (WolfSymb`ZetaSV) is the single-valued multiple zeta value sv(MZV[s1,...,sk]) (F. Brown): sv is a ring homomorphism with sv(Zeta[2]) = 0 and sv(Zeta[2n+1]) = 2 Zeta[2n+1]; s1 on the largest index (Brown's zeta_sv(3,5) is ZetaSV[5, 3]). WolfSymbFromZetaSV expands it, WolfSymbToZetaSV writes MZVs in it, WolfSymbZetaSVN and N evaluate it.";
FWord::usage = "FWord[a1,...,an] (WolfSymb`FWord) is a word in Brown's f-alphabet (letters odd >= 3; non-commutative, products are shuffles); F2 is f2. WolfSymbFAlphabet and WolfSymbFromFAlphabet convert.";
F2::usage = "F2 (WolfSymb`F2) is the letter f2 of Brown's f-alphabet, the image of Zeta[2].";
WolfSymbToZetaSV::usage = "WolfSymbToZetaSV[expr] writes expr (a polynomial in MZVs; weight-0 symbols allowed as coefficients) in the single-valued basis: products of ZetaSV[g] for the odd-weight Data Mine generators g. Not single-valued (e.g. Pi^2 or MZV[5, 3] alone): E_NOT_SINGLE_VALUED.";
WolfSymbFromZetaSV::usage = "WolfSymbFromZetaSV[expr] writes every ZetaSV[...] in expr in ordinary MZVs (Data Mine basis), expanded.";
WolfSymbZetaSVN::usage = "WolfSymbZetaSVN[expr, digits:30] evaluates expr containing ZetaSV[...] and MZVs numerically (Arb). N[ZetaSV[...], p] works too.";
WolfSymbSingleValuedQ::usage = "WolfSymbSingleValuedQ[expr] is True when expr lies in the algebra of single-valued MZVs.";
WolfSymbZetaDerivative::usage = "WolfSymbZetaDerivative[expr, r] is Brown's derivation d_r (r odd >= 3), the derivative with respect to Zeta[r]: the Zeta[r] component of the infinitesimal coaction, of weight (weight - r). Canonical for r <= 9; from r = 11 on it uses the Data Mine generators as the basis of the Lie coalgebra.";
WolfSymbZetaCoaction::usage = "WolfSymbZetaCoaction[expr, r] is the infinitesimal motivic coaction D_r(expr) (r odd >= 3) as Sum CircleTimes[h, X_h] over the weight-r Data Mine generators h (the left factor modulo products and Zeta[2]).";
WolfSymbFAlphabet::usage = "WolfSymbFAlphabet[expr] is Brown's f-alphabet image of expr: Sum c F2^k FWord[a1, ..., an], with Zeta[2n+1] -> FWord[2n+1] and Zeta[2] -> F2.";
WolfSymbFromFAlphabet::usage = "WolfSymbFromFAlphabet[f] maps an expression in F2 and FWord[...] back to MZVs (the inverse of WolfSymbFAlphabet).";
WolfSymb::rej = "WolfSymb refused `1`: `2` (fix: `3`)";
WolfSymb::zero = "WolfSymb: `1` refused request(s) replaced by zeros (\"OnReject\" -> \"Zero\"); WolfSymbStats[] counts them.";
WolfSymbEtaSmallU::usage = "WolfSymbEtaSmallU[{s1,...,sk}, m, n] is the list of Taylor coefficients [u^0..u^n] of eta(u + I m, s1..sk) = Sum_{n1>...>nk>=0} Prod (u + I n_j + I m)^-s_j, m >= 1 (s1 on the largest index; words starting with 1 are regularised by dropping Log[N], i.e. stuffle with Zeta[1] = EulerGamma). MZVs are reduced to the Data Mine basis (Zeta[k], Pi^(2k), MZV[s1,...]). Options (all eta/MZV functions): \"Reduce\" -> False (unreduced MZVs, no tables), \"IndexOrder\" -> \"LargestFirst\" | \"SmallestFirst\" (how input words are read), \"MZVHead\" -> f (f @@ word replaces MZV[word], word in that order), \"MaxWeight\" -> c (drop terms of MZV weight > c in the engine), \"AllowSlow\" -> True (permit building a missing reduction table), \"OnReject\" -> \"Failure\" (default: a Failure object with the code, word, shift, depth, weight, reason and fix of every refused item) | \"Partial\" (Failure objects in the refused slots only) | \"Zero\" (zeros, with a message and a counter) | \"Message\" ($Failed). A request is never answered by a number when it was refused.";
WolfSymbEtaSmallUBatch::usage = "WolfSymbEtaSmallUBatch[{{{s1,...}, m, n}, ...}] is WolfSymbEtaSmallU for many requests at once (the same options); with \"OnReject\" -> \"Partial\" or \"Zero\" the accepted items are still computed.";
WolfSymbEtaTaylorArray::usage = "WolfSymbEtaTaylorArray[{{{s1,...}, m, n}, ...}] gives the Laurent coefficients of eta(u + I m, s1..sk) at u = 0 through u^n for any integer m (poles included), as <|\"Valuation\" -> {v, ...}, \"Coefficients\" -> {{c_v, ..., c_n}, ...}, \"Items\" -> items, \"IndexOrder\" -> ..., \"MZV\" -> convention|>: dense arrays aligned with the items, one C++ packet per (word, shift). Same options as WolfSymbEtaSmallU.";
WolfSymbEtaLaurent::usage = "WolfSymbEtaLaurent[expr, n, u:Global`u] is the exact Laurent series of expr at u = 0 through u^n, expr built from rational functions of u, eta[u + I m, s1, ...], Exp, Log and integer powers: <|\"Valuation\" -> v, \"Coefficients\" -> {c_v, ..., c_n}, ...|>. Each eta factor is expanded only as deep as the poles of its co-factors require (WolfSymbEtaDepthPlan), products, quotients, Exp and Log are truncated series operations in C++, and \"MaxWeight\" -> c drops terms of MZV weight > c after every product. Options as WolfSymbEtaSmallU.";
WolfSymbEtaDepthPlan::usage = "WolfSymbEtaDepthPlan[expr, n, u:Global`u] is how deep each eta[u + I m, w] in expr must be expanded for the coefficient of u^n of expr: <|\"Entries\" -> {<|\"Word\", \"Shift\", \"Depth\" (highest power of u needed), \"Valuation\", \"Weight\" (MZV weight needed), \"WeightCapped\"|>, ...}, \"Exact\" -> True|False, \"MaxWeightNeeded\" -> w|>. \"Exact\" -> False flags a negative power of a sum containing eta, planned with an estimated valuation. \"MaxWeight\" -> c lowers the depth of eta[u + I, w] to c - |w|.";
WolfSymbZhukovsky::usage = "WolfSymbZhukovsky[{{v0, {c...}}, {v1, {c...}}, ...}, K] gives, for k = 0..K, the series {valuation, coefficients} in w of [h^k] Sum_r h^r f_r(w + h/w), where {v_r, {c...}} are the Laurent coefficients of f_r(w) from w^v_r (generalised binomials for negative powers; exact where every contributing f_r is known).";
WolfSymbEtaCheck::usage = "WolfSymbEtaCheck[{s1,...}, m, n, digits:30] checks the exact coefficients of eta(u + I m, s1..) through u^n against a Cauchy integral of eta evaluated with Arb; it returns the largest relative deviation (about 10^-digits when exact).";
WolfSymbZetaCheck::usage = "WolfSymbZetaCheck[{{s1,...}, ...}, digits:30] returns the largest |Zeta(w) - reduction(w)| over the words, both evaluated with Arb.";
WolfSymbZetaN::usage = "WolfSymbZetaN[expr, digits:30] evaluates expr numerically, every MZV and Zeta in it computed by WolfSymb (Arb) in one batch. N[MZV[...], p] uses the same evaluator.";
WolfSymbZetaReduceAll::usage = "WolfSymbZetaReduceAll[expr] reduces every MZV[...] and Zeta[k] in expr to the Data Mine basis in one request (the end of a \"Reduce\" -> False pipeline) and expands; options \"MaxWeight\", \"AllowSlow\", \"OnReject\".";
WolfSymbStats::usage = "WolfSymbStats[] is the association of counters of the eta/MZV layer: requests and seconds per op, refusals per code, table loads and builds (seconds per weight), the weight cap, the cached weights, \"fallbacks\" (always 0: nothing changes backend silently) and \"zero_substitutions\" (\"OnReject\" -> \"Zero\"). WolfSymbStats[\"Reset\"] clears them.";
WolfSymbSetMaxWeight::usage = "WolfSymbSetMaxWeight[w] sets the MZV weight cap of the session (20 by default, at most 30; the C++ kernel is its only source). Weights above the cached tables need \"AllowSlow\" -> True once (or `wolfsymb zeta-tables build w`).";
WolfSymbEtaLargeU::usage = "WolfSymbEtaLargeU[{s1,...,sk}, n] is the large-u series of eta(u, s1..sk) through u^-n (Euler-Maclaurin / Boole), as Normal + O[u, Infinity]-style truncation; Log[u] appears for words starting with 1.";
WolfSymbEtaN::usage = "WolfSymbEtaN[words, pts, digits:30] evaluates eta(u, s1..sk) at complex points pts to digits precision using parallel C++ Arb ball arithmetic.";
WolfSymbEtaCanonical::usage = "WolfSymbEtaCanonical[expr, u:Global`u] canonicalizes an expression in u and eta[u + shift, s1,...] using the C++ EtaAlgebra engine.";
WolfSymbEtaShift::usage = "WolfSymbEtaShift[expr, delta, u:Global`u] shifts u -> u + delta and canonicalizes in C++ EtaAlgebra.";
WolfSymbEtaDiff::usage = "WolfSymbEtaDiff[expr, n:1, u:Global`u] differentiates n times with respect to u in C++ EtaAlgebra.";
WolfSymbEtaSigma::usage = "WolfSymbEtaSigma[expr, convention:\"QSCWeakCoupling\", u:Global`u] applies the finite-difference inverse Sigma in C++ EtaAlgebra: Sigma[F](u + I) - Sigma[F](u) = F(u) (\"QSCWeakCoupling\") or Sigma[F](u) - Sigma[F](u + I) = F(u) (\"C1\"); the rational part of the result has no constant term at u = Infinity.";
WolfSymbEtaAnalyticSplit::usage = "WolfSymbEtaAnalyticSplit[expr, lineIm:0, u:Global`u] splits expr(u) = {fPlus(u), fMinus(u)} relative to Im[u] == lineIm in C++ EtaAlgebra.";
WolfSymbEtaHalfShiftR::usage = "WolfSymbEtaHalfShiftR[expr, lineIm:0, u:Global`u] applies the continuum NA shift-ladder operator (R f)(u) = fPlus(u + I/2) + fMinus(u - I/2) in C++ EtaAlgebra.";
WolfSymbZetaReduce::usage = "WolfSymbZetaReduce[{{s1,...},...}] reduces each multiple zeta value zeta(s1,...) (n1>...>nk>=1) to the Data Mine basis; a single word {s1,...} is also accepted. Divergent words (s1 = 1) are refused (E_ETA_DIVERGENT) unless \"Regularization\" -> \"Stuffle\" (Zeta[1] = T, T = EulerGamma by default: the eta convention) or \"Shuffle\" (Zeta[1] = T, T = 0 by default), with \"T\" -> value. Options as WolfSymbEtaSmallU.";
WolfSymbZetaBasis::usage = "WolfSymbZetaBasis[w] is the list of irreducible multiple zeta values {s1,...,sk} of weight at most w used by WolfSymbZetaReduce (Data Mine basis, s1 on the largest summation index).";
WolfSymbEtaReflect::usage = "WolfSymbEtaReflect[{s1,...,sk}, form:\"minus_u\"] rewrites eta[u, s1,...,sk] = Sum_{n1>...>nk>=0} Prod (u + I n_j)^-s_j (WolfSymb order: s1 on the LARGEST index; the Konishi solver's KonishiEta[{a1..ak},u] is eta[u, ak..a1]) as a linear combination of eta[-u, w] (form \"minus_u\", with powers of 1/u) or eta[I - u, w] (form \"minus_u_plus_i\", no powers of 1/u), times etaPeriodic[k, u] (k >= 1, at most one factor per term) with MZV coefficients (Zeta, Pi, MZV[...], EulerGamma for the regularised Zeta[1]). etaPeriodic[k, u] = Sum_{n in Integers} (u + I n)^-k = ((-1)^(k-1)/(k-1)!) D[Pi Coth[Pi u], {u, k-1}] (principal value at k = 1) is an inert head; KonishiPeriodic[k, u] is the same function. Words starting with 1 use the eta regularisation (Log[N] dropped, eta[u, 1] = I PolyGamma[-I u]). Depth one: eta[u, k] + (-1)^k eta[-u, k] == etaPeriodic[k, u] + u^-k. Total weights above the cap, or whose tables are not cached, are refused (E_ETA_WEIGHT, E_ETA_TABLES).";
WolfSymbRun::usage = "WolfSymbRun[expr] evaluates expr (Series, Limit, Expand, Together, Cancel, Factor, D, N, Normal, SeriesCoefficient) in the WolfSymb C++ kernel through LibraryLink; WolfSymbRun[\"text\"] sends InputForm text.";
WSSeries::usage = "WSSeries[f, {x, x0, n}] is Series computed by the WolfSymb C++ kernel (LibraryLink).";
WSLimit::usage = "WSLimit[f, x -> x0] is Limit computed by the WolfSymb C++ kernel (LibraryLink).";
WSTogether::usage = "WSTogether[e]: Together by the WolfSymb C++ kernel (LibraryLink).";
WSCancel::usage = "WSCancel[e]: Cancel by the WolfSymb C++ kernel (LibraryLink).";
WSFactor::usage = "WSFactor[e]: Factor by the WolfSymb C++ kernel (over Q, or Q(i) for non-real coefficients).";
WSExpand::usage = "WSExpand[e]: Expand by the WolfSymb C++ kernel (LibraryLink).";
WSD::usage = "WSD[f, x] or WSD[f, {x, n}]: derivatives by the WolfSymb C++ kernel (LibraryLink).";
WolfSymbVersion::usage = "WolfSymbVersion[] is the WolfSymb version (\"0.5.0\"): that of the LibraryLink library when it is built, else that of the WolfSymb session (Python bridge). WolfSymbVersion[\"All\"] gives both.";
$WolfSymbLibrary::usage = "Path of the WolfSymb LibraryLink library.";

Begin["`Private`"];

(* BEGIN GENERATED W-FUNCTIONS (tools/make_mathematica_package.py) *)
$wfunctions = {{"Abs", "abs"}, {"Accumulate", "accumulate"}, {"AiryAi", "airyAi"},
  {"AiryAiPrime", "airyAiPrime"}, {"AiryBi", "airyBi"}, {"AiryBiPrime", "airyBiPrime"}, {"Apart", "apart"},
  {"AppellF1", "appellF1"}, {"AppellF2", "appellF2"}, {"AppellF3", "appellF3"}, {"AppellF4", "appellF4"},
  {"Append", "append"}, {"ArcCos", "acos"}, {"ArcCosh", "acosh"}, {"ArcCot", "atan"}, {"ArcSin", "asin"},
  {"ArcSinh", "asinh"}, {"ArcTan", "atan2"}, {"ArcTanh", "atanh"}, {"Arg", "arg"}, {"Array", "array"},
  {"ArrayFlatten", "arrayFlatten"}, {"BarnesG", "barnesG"}, {"BesselI", "besselI"}, {"BesselJ", "besselJ"},
  {"BesselK", "besselK"}, {"BesselY", "besselY"}, {"Binomial", "binomial"}, {"Cancel", "cancel"},
  {"CarlsonRC", "carlsonRC"}, {"CarlsonRD", "carlsonRD"}, {"CarlsonRF", "carlsonRF"},
  {"CarlsonRG", "carlsonRG"}, {"CarlsonRJ", "carlsonRJ"}, {"Cases", "cases"}, {"Ceiling", "ceiling"},
  {"ChebyshevT", "chebyshevT"}, {"ChebyshevU", "chebyshevU"}, {"Chop", "chop"}, {"Clip", "clip"},
  {"Coefficient", "coefficient"}, {"CoefficientArrays", "coefficientArrays"},
  {"CoefficientList", "coefficientList"}, {"Collect", "collect"}, {"Complement", "complement"},
  {"ComplexExpand", "complexExpand"}, {"Conjugate", "mmaConjugate"}, {"ConstantArray", "constantArray"},
  {"ContourPlot", "contourPlot"}, {"Cos", "cos"}, {"CosIntegral", "cosIntegral"}, {"Cosh", "cosh"},
  {"CoshIntegral", "coshIntegral"}, {"Cot", "cot"}, {"Coth", "coth"}, {"Count", "count"}, {"Csc", "csc"},
  {"Csch", "csch"}, {"D", "diff"}, {"DSolve", "dsolve"}, {"Delete", "delete"},
  {"DeleteCases", "deleteCases"}, {"DeleteDuplicates", "deleteDuplicates"}, {"Denominator", "denominator"},
  {"DensityPlot", "densityPlot"}, {"Det", "det"}, {"DiagonalMatrix", "diagonalMatrix"},
  {"Differences", "differences"}, {"Dimensions", "dimensions"}, {"Dot", "dot"}, {"Drop", "drop"},
  {"Eigensystem", "eigensystem"}, {"Eigenvalues", "eigenvalues"}, {"Eigenvectors", "eigenvectors"},
  {"Eliminate", "eliminate"}, {"EllipticE", "ellipticE"}, {"EllipticF", "ellipticF"},
  {"EllipticK", "ellipticK"}, {"EllipticPi", "ellipticPi"}, {"EllipticTheta", "ellipticTheta"},
  {"Erf", "erf"}, {"Erfc", "erfc"}, {"Erfi", "erfi"}, {"EvenQ", "evenQ"}, {"Exp", "exp"},
  {"ExpIntegralE", "expIntegralE"}, {"ExpIntegralEi", "expIntegralEi"}, {"ExpToTrig", "expToTrig"},
  {"Expand", "expand"}, {"ExpandAll", "expand"}, {"ExpandNumerator", "expandNumerator"},
  {"Exponent", "exponent"}, {"Factor", "factor"}, {"Factorial", "factorial"}, {"FindMaximum", "findMaximum"},
  {"FindMinimum", "findMinimum"}, {"FindRoot", "findRoot"}, {"First", "first"}, {"Flatten", "flatten"},
  {"Floor", "floor"}, {"Fold", "fold"}, {"FractionalPart", "fractionalPart"}, {"FreeQ", "freeQ"},
  {"FresnelC", "fresnelC"}, {"FresnelS", "fresnelS"}, {"FullSimplify", "fullSimplify"},
  {"FunctionExpand", "functionExpand"}, {"GCD", "gcd"}, {"Gamma", "gamma"}, {"GegenbauerC", "gegenbauerC"},
  {"GraphicsGrid", "gridPlot"}, {"GroebnerBasis", "groebnerBasis"}, {"HarmonicNumber", "harmonicNumber"},
  {"HurwitzZeta", "hurwitzZeta"}, {"Hypergeometric0F1", "hypergeometric0F1"},
  {"Hypergeometric0F1Regularized", "hypergeometric0F1Regularized"},
  {"Hypergeometric1F1", "hypergeometric1F1"},
  {"Hypergeometric1F1Regularized", "hypergeometric1F1Regularized"},
  {"Hypergeometric2F1", "hypergeometric2F1"},
  {"Hypergeometric2F1Regularized", "hypergeometric2F1Regularized"},
  {"HypergeometricPFQ", "hypergeometricPFQ"},
  {"HypergeometricPFQRegularized", "hypergeometricPFQRegularized"}, {"HypergeometricU", "hypergeometricU"},
  {"IdentityMatrix", "identity"}, {"Im", "mmaIm"}, {"IntegerPart", "truncate"},
  {"IntegerPartitions", "integerPartitions"}, {"Integrate", "integrate"}, {"Intersection", "intersection"},
  {"Inverse", "inverse"}, {"JacobiAmplitude", "jacobiAmplitude"}, {"JacobiCN", "jacobiCN"},
  {"JacobiDN", "jacobiDN"}, {"JacobiSN", "jacobiSN"}, {"Join", "join"}, {"KroneckerDelta", "delta"},
  {"LCM", "lcm"}, {"Last", "last"}, {"LatticeReduce", "latticeReduce"}, {"Length", "length"},
  {"Limit", "lim"}, {"LinearSolve", "linearSolve"}, {"LinearSystemSeries", "linearSystemSeries"},
  {"LinearSystemValue", "linearSystemValue"}, {"ListLinePlot", "listPlot"}, {"ListPlot", "listPlot"},
  {"Log", "log"}, {"LogIntegral", "logIntegral"}, {"MapAt", "mapAt"}, {"MapThread", "mapThread"},
  {"MatchQ", "matchQ"}, {"MatrixExp", "matrixExp"}, {"MatrixForm", "="}, {"MatrixPower", "matrixPower"},
  {"MatrixRank", "matrixRank"}, {"Max", "max"}, {"MemberQ", "memberQ"}, {"Min", "min"}, {"Mod", "mod"},
  {"Most", "most"}, {"N", "N"}, {"NDSolve", "ndsolve"}, {"NDSolveValue", "ndsolveValue"},
  {"NIntegrate", "nintegrate"}, {"NSolve", "nsolve"}, {"Nest", "nest"}, {"NestList", "nestList"},
  {"Normal", "normal"}, {"NullSpace", "nullSpace"}, {"Numerator", "numerator"}, {"NumericQ", "numericQ"},
  {"OddQ", "oddQ"}, {"Outer", "outer"}, {"PadLeft", "padLeft"}, {"PadRight", "padRight"},
  {"ParametricPlot", "parametricPlot"}, {"Partition", "partition"}, {"Permutations", "permutations"},
  {"Piecewise", "piecewise"}, {"Plot", "plot"}, {"Plot3D", "plot3d"}, {"Pochhammer", "pochhammer"},
  {"PolyGamma", "polygamma"}, {"PolyLog", "polyLog"}, {"Position", "position"},
  {"PowerExpand", "powerExpand"}, {"Prepend", "prepend"}, {"Product", "product"}, {"Quotient", "quotient"},
  {"Range", "range"}, {"Rationalize", "rationalize"}, {"Re", "mmaRe"}, {"Reap", "reap"},
  {"Refine", "refine"}, {"Residue", "residue"}, {"Rest", "rest"}, {"Reverse", "reverse"},
  {"Riffle", "riffle"}, {"Round", "round"}, {"RowReduce", "rowReduce"}, {"Sec", "sec"}, {"Sech", "sech"},
  {"Series", "series"}, {"SeriesCoefficient", "seriesCoefficient"}, {"Show", "overlayPlot"},
  {"Sign", "sign"}, {"Signature", "signature"}, {"Simplify", "simplify"}, {"Sin", "sin"},
  {"SinIntegral", "sinIntegral"}, {"Sinh", "sinh"}, {"SinhIntegral", "sinhIntegral"}, {"Solve", "solve"},
  {"Sort", "sort"}, {"Sow", "sow"}, {"SparseArray", "sparseArray"}, {"Sqrt", "sqrt"},
  {"StieltjesGamma", "stieltjesGamma"}, {"StringJoin", "stringJoin"}, {"StringReplace", "stringReplace"},
  {"StringRiffle", "stringRiffle"}, {"Subsets", "subsets"}, {"Sum", "sum"}, {"Take", "take"}, {"Tan", "tan"},
  {"Tanh", "tanh"}, {"Thread", "thread"}, {"ToString", "toString"}, {"Together", "together"},
  {"Total", "total"}, {"Tr", "trace"}, {"Transpose", "transpose"}, {"TrigExpand", "trigExpand"},
  {"TrigReduce", "trigReduce"}, {"TrigToExp", "trigToExp"}, {"Tuples", "tuples"}, {"Union", "union"},
  {"UnitStep", "unitStep"}, {"Variables", "variables"}, {"WhittakerW", "whittakerW"}, {"Zeta", "zeta"}};
(* END GENERATED W-FUNCTIONS *)

$here = DirectoryName[$InputFileName];
Quiet@Get[FileNameJoin[{$here, "WolfViz.wl"}]];

If[!StringQ[$WolfSymbPython],
  $WolfSymbPython = SelectFirst[{ExpandFileName[FileNameJoin[{$here, "..", ".venv", "bin", "python"}]]}, FileExistsQ, "python3"]];
(* ExpandFileName resolves the ".." component: StartProcess of a path containing "mathematica/../.venv/bin/python" reports
   "Program not found" in a standalone kernel (wolframscript), although it works from the notebook front end. *)

$proc = None;
$id = 0;

running[] := MatchQ[$proc, _ProcessObject] && ProcessStatus[$proc] === "Running";

WolfSymbStart[python_String : $WolfSymbPython] := Module[{p, pong},
  If[running[], KillProcess[$proc]];
  $WolfSymbPython = python;
  p = Quiet@StartProcess[{python, "-m", "wolfsymb", "mathematica-server"}];
  If[!MatchQ[p, _ProcessObject], Message[WolfSymb::nostart, python, p]; Return[$Failed]];
  $proc = p;
  pong = request[<|"op" -> "ping"|>];
  If[!AssociationQ[pong] || !TrueQ[pong["ok"]],
    Message[WolfSymb::nostart, python, ReadString[ProcessConnection[p, "StandardError"], EndOfBuffer]];
    $proc = None; Return[$Failed]];
  pong["output"]];

(* ---------------------------------------------------------------- eta / MZV (computed in the C++ kernel) *)

$etaOptions = {"Reduce" -> True, "IndexOrder" -> "LargestFirst", "MZVHead" -> Automatic, "MaxWeight" -> None,
  "AllowSlow" -> False, "OnReject" -> "Failure"};
$etaStats = <|"zero_substitutions" -> 0, "failures_returned" -> 0|>;
$mzvConvention = "WolfSymb`MZV[s1,...,sk] = Sum_{n1>...>nk>=1} Prod n_j^-s_j (s1 on the largest index)";

etaOpts[f_, {opts___}] := AssociationMap[OptionValue[f, {opts}, #] &, Keys[$etaOptions]];
etaFields[o_Association] := DeleteMissing@<|"reduce" -> TrueQ[o["Reduce"]], "index_order" -> o["IndexOrder"],
  "allow_slow" -> TrueQ[o["AllowSlow"]], "max_weight" -> If[IntegerQ[o["MaxWeight"]], o["MaxWeight"], Missing[]]|>;
smallestFirst[o_] := o["IndexOrder"] === "SmallestFirst";
mzvMap[x_, o_Association] := If[o["MZVHead"] === Automatic, x,
  x /. MZV[s__] :> o["MZVHead"] @@ If[smallestFirst[o], Reverse[{s}], {s}]];
callerWord[w_List, o_] := If[smallestFirst[o], Reverse[w], w];

(* A refusal: a message, then a Failure object (or $Failed with "OnReject" -> "Message"). *)
etaFailure[e_Association, o_Association] := Module[{rej = Lookup[Lookup[e, "data", <||>], "rejected", {}], items},
  items = <|"Index" -> If[IntegerQ[#["index"]], #["index"] + 1, Missing[]], "Word" -> If[ListQ[#["word"]], callerWord[#["word"], o], Missing[]],
      "Shift" -> #["shift"], "Depth" -> #["depth"], "Weight" -> #["weight"], "Code" -> #["code"], "Reason" -> #["reason"],
      "Fix" -> #["fix"]|> & /@ rej;
  Message[WolfSymb::rej, e["code"], e["message"], Lookup[e, "hint", "see WolfSymbStats[] and the eta conventions page"] /. Null -> "-"];
  If[o["OnReject"] === "Message", Return[$Failed]];
  $etaStats["failures_returned"]++;
  Failure["WolfSymbRejected", <|"MessageTemplate" -> "WolfSymb refused the request: `Code`: `Message`",
    "MessageParameters" -> <|"Code" -> e["code"], "Message" -> e["message"]|>, "Code" -> e["code"], "Message" -> e["message"],
    "Rejected" -> items, "IndexOrder" -> o["IndexOrder"]|>]];

etaAnswer[r_, o_Association] := Which[
  !AssociationQ[r], Message[WolfSymb::err, "E_SESSION", "the WolfSymb session ended"]; $Failed,
  TrueQ[r["ok"]], mzvMap[ToExpression[r["output"], InputForm], o],
  True, etaFailure[r["error"], o]];
etaCall[assoc_Association, o_Association : Association[$etaOptions]] := etaAnswer[request[Join[assoc, etaFields[o]]], o];

(* Batches: with "OnReject" -> "Partial" or "Zero" the accepted items are computed, the refused ones become
   Failure objects or zeros. zeroOf[item] is the zero answer of one item. *)
etaBatch[assoc_Association, key_String, o_Association, zeroOf_, assemble_] := Module[{r, rej, bad, ok, part, out, f},
  r = request[Join[assoc, etaFields[o]]];
  If[!AssociationQ[r], Message[WolfSymb::err, "E_SESSION", "the WolfSymb session ended"]; Return[$Failed]];
  If[TrueQ[r["ok"]], Return[assemble[mzvMap[ToExpression[r["output"], InputForm], o]]]];
  rej = Lookup[Lookup[r["error"], "data", <||>], "rejected", {}];
  If[!MemberQ[{"Partial", "Zero"}, o["OnReject"]] || rej === {} || !AllTrue[rej, IntegerQ[#["index"]] &],
    Return[etaFailure[r["error"], o]]];
  bad = (#["index"] + 1) & /@ rej;
  ok = Complement[Range[Length[assoc[key]]], bad];
  f = etaFailure[r["error"], Append[o, "OnReject" -> "Failure"]];
  part = If[ok === {}, {}, Module[{q = request[Join[Append[assoc, key -> assoc[key][[ok]]], etaFields[o]]]},
    If[AssociationQ[q] && TrueQ[q["ok"]], mzvMap[ToExpression[q["output"], InputForm], o], Return[etaFailure[q["error"], o], Module]]]];
  out = ConstantArray[Null, Length[assoc[key]]];
  out[[ok]] = part;
  If[o["OnReject"] === "Zero",
    out[[bad]] = zeroOf /@ assoc[key][[bad]]; $etaStats["zero_substitutions"] += Length[bad];
    Message[WolfSymb::zero, Length[bad]],
    out[[bad]] = ConstantArray[f, Length[bad]]];
  assemble[out]];

Options[WolfSymbEtaSmallU] = Options[WolfSymbEtaSmallUBatch] = Options[WolfSymbEtaTaylorArray] =
  Options[WolfSymbEtaLaurent] = Options[WolfSymbEtaDepthPlan] = Options[WolfSymbZetaReduce] =
  Options[WolfSymbZetaBasis] = Options[WolfSymbEtaReflect] = Options[WolfSymbZhukovsky] =
  Options[WolfSymbEtaCheck] = Options[WolfSymbZetaReduceAll] = $etaOptions;
Options[WolfSymbZetaReduce] = Join[$etaOptions, {"Regularization" -> None, "T" -> Automatic}];

WolfSymbEtaSmallU[word_List, m_Integer : 1, n_Integer, opts : OptionsPattern[]] := With[{o = etaOpts[WolfSymbEtaSmallU, {opts}]},
  If[o["OnReject"] === "Zero" || o["OnReject"] === "Partial",
    First[etaBatch[<|"op" -> "eta_small_batch", "items" -> {{word, m, n}}|>, "items", o, ConstantArray[0, #[[3]] + 1] &, Identity]],
    etaCall[<|"op" -> "eta_small", "word" -> word, "shift" -> m, "order" -> n|>, o]]];
WolfSymbEtaSmallUBatch[items : {{_List, _Integer, _Integer} ..}, opts : OptionsPattern[]] :=
  etaBatch[<|"op" -> "eta_small_batch", "items" -> items|>, "items", etaOpts[WolfSymbEtaSmallUBatch, {opts}],
    ConstantArray[0, #[[3]] + 1] &, Identity];
WolfSymbEtaTaylorArray[items : {{_List, _Integer, _Integer} ..}, opts : OptionsPattern[]] :=
  With[{o = etaOpts[WolfSymbEtaTaylorArray, {opts}]},
    etaBatch[<|"op" -> "eta_taylor_array", "items" -> items|>, "items", o, {0, ConstantArray[0, #[[3]] + 1]} &,
      Function[rows, If[FailureQ[rows] || rows === $Failed, rows,
        <|"Valuation" -> If[ListQ[#], First[#], #] & /@ rows, "Coefficients" -> If[ListQ[#], Last[#], #] & /@ rows,
          "Items" -> items, "IndexOrder" -> o["IndexOrder"], "MZV" -> $mzvConvention|>]]]];
laurentAssoc[r_, o_, extra_ : <||>] := If[ListQ[r] && Length[r] == 2,
  Join[<|"Valuation" -> r[[1]], "Coefficients" -> r[[2]], "IndexOrder" -> o["IndexOrder"], "MZV" -> $mzvConvention|>, extra], r];
WolfSymbEtaLaurent[expr_, n_Integer, u_Symbol : Global`u, opts : OptionsPattern[]] := With[{o = etaOpts[WolfSymbEtaLaurent, {opts}]},
  laurentAssoc[etaCall[<|"op" -> "eta_laurent", "expr" -> exprText[expr], "order" -> n, "var" -> SymbolName[u]|>, o], o]];
WolfSymbEtaDepthPlan[expr_, n_Integer, u_Symbol : Global`u, opts : OptionsPattern[]] :=
  etaCall[<|"op" -> "eta_plan", "expr" -> exprText[expr], "order" -> n, "var" -> SymbolName[u]|>, etaOpts[WolfSymbEtaDepthPlan, {opts}]];
WolfSymbZhukovsky[series : {{_Integer, _List} ..}, kmax_Integer, opts : OptionsPattern[]] := With[{o = etaOpts[WolfSymbZhukovsky, {opts}]},
  Replace[etaCall[<|"op" -> "eta_zhukovsky", "series" -> ({#[[1]], exprText /@ #[[2]]} & /@ series), "kmax" -> kmax|>, o],
    r_List :> (laurentAssoc[#, o] & /@ r)]];
WolfSymbEtaCheck[word_List, m_Integer, n_Integer, digits_Integer : 30, opts : OptionsPattern[]] :=
  etaCall[<|"op" -> "eta_check", "word" -> word, "shift" -> m, "order" -> n, "digits" -> digits|>, etaOpts[WolfSymbEtaCheck, {opts}]];
WolfSymbZetaCheck[words : {__List}, digits_Integer : 30] := etaCall[<|"op" -> "zeta_check", "words" -> words, "digits" -> digits|>];
WolfSymbZetaN[expr_, digits_Integer : 30] := Module[{atoms, vals},
  atoms = DeleteDuplicates@Cases[{expr}, _MZV | Zeta[_Integer?Positive], Infinity];
  If[atoms === {}, Return[N[expr, digits]]];
  vals = etaCall[<|"op" -> "zeta_n", "exprs" -> (exprText /@ atoms), "digits" -> digits + 5|>];
  If[!ListQ[vals], Return[vals]];
  N[expr /. Dispatch[Thread[atoms -> vals]], digits]];
N[MZV[s__Integer], {p_, _}] := With[{d = If[p === MachinePrecision, 20, Ceiling[p] + 5]},
  With[{v = etaCall[<|"op" -> "zeta_n", "exprs" -> {exprText[MZV[s]]}, "digits" -> d|>]}, If[ListQ[v], N[First[v], p], $Failed]]];
WolfSymbZetaReduceAll[expr_, opts : OptionsPattern[]] := Module[{o = etaOpts[WolfSymbZetaReduceAll, {opts}], atoms, words, red},
  atoms = DeleteDuplicates@Cases[{expr}, MZV[__Integer] | Zeta[_Integer?(# >= 2 &)], Infinity];
  If[atoms === {}, Return[Expand[expr]]];
  words = Replace[atoms, {MZV[s__] :> {s}, Zeta[k_] :> {k}}, {1}];
  red = etaCall[<|"op" -> "zeta_reduce", "words" -> words|>, Append[o, "IndexOrder" -> "LargestFirst"]];
  If[!ListQ[red], Return[red]];
  mzvMap[Expand[expr /. Dispatch[Thread[atoms -> red]]], o]];
motivic[fn_String, expr_, extra_Association : <||>] :=
  etaCall[Join[<|"op" -> "zeta_motivic", "fn" -> fn, "expr" -> exprText[expr]|>, extra]];
WolfSymbToZetaSV[expr_] := motivic["to_sv", expr];
WolfSymbFromZetaSV[expr_] := motivic["expand", expr];
WolfSymbZetaSVN[expr_, digits_Integer : 30] := motivic["numeric", expr, <|"digits" -> digits|>];
N[ZetaSV[s__Integer], {p_, _}] := With[{d = If[p === MachinePrecision, 20, Ceiling[p] + 5]},
  With[{v = motivic["numeric", ZetaSV[s], <|"digits" -> d|>]}, If[NumberQ[v], N[v, p], $Failed]]];
WolfSymbSingleValuedQ[expr_] := TrueQ[motivic["is_sv", expr]];
WolfSymbZetaDerivative[expr_, r_Integer] := motivic["derivative", expr, <|"r" -> r|>];
WolfSymbZetaCoaction[expr_, r_Integer] := Replace[motivic["coaction", expr, <|"r" -> r|>],
  pairs_List :> Total[CircleTimes @@@ pairs]];
WolfSymbFAlphabet[expr_] := motivic["f_alphabet", expr];
WolfSymbFromFAlphabet[f_] := motivic["from_f", f];
WolfSymbStats[] := Replace[etaCall[<|"op" -> "eta_stats"|>], a_Association :> Join[a, $etaStats]];
WolfSymbStats["Reset"] := ($etaStats = <|"zero_substitutions" -> 0, "failures_returned" -> 0|>; etaCall[<|"op" -> "eta_stats_reset"|>]);
WolfSymbSetMaxWeight[w_Integer] := etaCall[<|"op" -> "zeta_set_max_weight", "weight" -> w|>];

WolfSymbEtaLargeU[word_List, n_Integer] := etaCall[<|"op" -> "eta_large", "word" -> word, "order" -> n|>];
WolfSymbEtaN[words : {{___Integer} ..}, pts_List, digits_Integer : 30] :=
  etaCall[<|"op" -> "eta_eval", "words" -> words, "points" -> (ToString[#, InputForm] & /@ pts), "digits" -> digits|>];
WolfSymbEtaN[word : {___Integer}, pts_List, digits_Integer : 30] :=
  Module[{r = WolfSymbEtaN[{word}, pts, digits]}, If[ListQ[r], First[r], r]];
WolfSymbEtaN[word : {___Integer}, pt : Except[_List], digits_Integer : 30] :=
  Module[{r = WolfSymbEtaN[{word}, {pt}, digits]}, If[ListQ[r], r[[1, 1]], r]];
(* WolfSymb`MZV and a stale Global`MZV both travel as MZV[...] *)
exprText[e_] := If[StringQ[e], e, StringReplace[ToString[e, InputForm], {"WolfSymb`MZV[" -> "MZV[", "Global`MZV[" -> "MZV[",
  RegularExpression["(?<![A-Za-z0-9`$])(WolfSymb`)?ZetaSV\\["] -> "zetaSV[", RegularExpression["(?<![A-Za-z0-9`$])(WolfSymb`)?FWord\\["] -> "fWord[",
  RegularExpression["(?<![A-Za-z0-9`$])(WolfSymb`)?F2(?![A-Za-z0-9`$])"] -> "f2"}]];
WolfSymbEtaCanonical[expr_, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_canonical", "expr" -> exprText[expr], "var" -> SymbolName[u]|>];
WolfSymbEtaShift[expr_, delta_, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_shift", "expr" -> exprText[expr], "delta" -> exprText[delta], "var" -> SymbolName[u]|>];
WolfSymbEtaDiff[expr_, n_Integer : 1, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_diff", "expr" -> exprText[expr], "n" -> n, "var" -> SymbolName[u]|>];
WolfSymbEtaSigma[expr_, convention_String : "QSCWeakCoupling", u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_sigma", "expr" -> exprText[expr], "convention" -> convention, "var" -> SymbolName[u]|>];
WolfSymbEtaAnalyticSplit[expr_, lineIm_ : 0, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_analytic_split", "expr" -> exprText[expr], "line_im" -> exprText[lineIm], "var" -> SymbolName[u]|>];
WolfSymbEtaHalfShiftR[expr_, lineIm_ : 0, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_half_shift_R", "expr" -> exprText[expr], "line_im" -> exprText[lineIm], "var" -> SymbolName[u]|>];
WolfSymbZetaReduce[words : {__List}, opts : OptionsPattern[]] := With[{o = etaOpts[WolfSymbZetaReduce, {opts}],
    reg = OptionValue[WolfSymbZetaReduce, {opts}, "Regularization"], t = OptionValue[WolfSymbZetaReduce, {opts}, "T"]},
  etaCall[DeleteMissing@<|"op" -> "zeta_reduce", "words" -> words,
    "regularization" -> If[StringQ[reg], ToLowerCase[reg], Missing[]], "T" -> If[t === Automatic, Missing[], exprText[t]]|>, o]];
WolfSymbZetaReduce[word : {__Integer}, opts : OptionsPattern[]] := Replace[WolfSymbZetaReduce[{word}, opts], {r_} :> r];
WolfSymbZetaBasis[w_Integer, opts : OptionsPattern[]] := etaCall[<|"op" -> "zeta_basis", "weight" -> w|>, etaOpts[WolfSymbZetaBasis, {opts}]];
WolfSymbEtaReflect[word : {__Integer}, form_String : "minus_u", u_Symbol : Global`u, opts : OptionsPattern[]] :=
  etaCall[<|"op" -> "eta_reflect", "word" -> word, "form" -> form, "var" -> SymbolName[u]|>, etaOpts[WolfSymbEtaReflect, {opts}]];

WolfSymbStop[] := (If[running[], Quiet@WriteLine[$proc, "{\"op\": \"quit\"}"]; Pause[0.1]; KillProcess[$proc]]; $proc = None;);

request[assoc_Association] := Module[{line},
  If[!running[] && assoc["op"] =!= "ping", If[WolfSymbStart[] === $Failed, Return[$Failed]]];
  $id++;
  WriteLine[$proc, ExportString[Append[assoc, "id" -> $id], "RawJSON", "Compact" -> True]];
  line = ReadLine[$proc];
  If[!StringQ[line], $proc = None; Return[$Failed]];
  ImportString[line, "RawJSON"]];

(* Symbols that are not WolfSymb identifiers (Module variables x$123, other contexts) travel under
   temporary names and are mapped back. *)
validName[s_Symbol] := StringMatchQ[SymbolName[s], RegularExpression["[A-Za-z][A-Za-z0-9]*"]] &&
  MemberQ[{"Global`", $Context}, Context[s]];
rename[held_Hold] := Module[{syms, tmp},
  syms = DeleteDuplicates@Cases[held, s_Symbol /; Context[s] =!= "System`" && !validName[s], {0, Infinity}, Heads -> True];
  tmp = Table[Symbol["Global`wsTmp" <> ToString[k] <> "z" <> ToString[$ModuleNumber]], {k, Length[syms]}];
  {held /. Thread[syms -> tmp], Thread[tmp -> syms]}];

report[r_Association] := (
  If[StringQ[r["printed"]] && r["printed"] =!= "", Print[r["printed"]]];
  Scan[Message[WolfSymb::msg, #["code"], #["message"]] &, Lookup[r, "messages", {}]]);

answer[r_, back_List] := Module[{e, v},
  If[!AssociationQ[r], Message[WolfSymb::err, "E_SESSION", "the WolfSymb session ended"]; Return[$Failed]];
  report[r];
  If[TrueQ[r["ok"]],
    v = ToExpression[r["output"], InputForm] /. back;
    Quiet[Remove @@ (ToString /@ back[[All, 1]])];
    v,
    e = r["error"];
    Message[WolfSymb::err, e["code"], First@StringSplit[e["message"], "\n"]];
    If[StringQ[Lookup[e, "hint", Null]], Message[WolfSymb::hint, e["hint"]]];
    If[Length[Lookup[e, "did_you_mean", {}]] > 0, Message[WolfSymb::dym, StringRiffle[e["did_you_mean"], " or "]]];
    $Failed]];

send[held_Hold] := Module[{h, back},
  {h, back} = rename[held];
  answer[request[<|"op" -> "eval", "input" -> StringTake[ToString[h, InputForm], {6, -2}]|>], back]];

SetAttributes[WolfSymb, HoldAll];
WolfSymb[s_String] := answer[request[<|"op" -> "eval", "input" -> s|>], {}];
WolfSymb[e_] := send[Hold[e]];

WolfSymbHelp[name_String, full_ : False] := Module[{r = request[<|"op" -> "help", "name" -> name, "full" -> TrueQ[full]|>]},
  If[AssociationQ[r] && TrueQ[r["ok"]], r["output"], Message[WolfSymb::err, "E_HELP", Lookup[Lookup[r, "error", <||>], "message", name]]; $Failed]];

WolfSymbFunctions[] := Select[$wfunctions, NameQ["System`" <> #[[1]]] &];

(* WIntegrate[args] is Integrate[args] computed by WolfSymb; the arguments are evaluated first. *)
Scan[
  With[{w = Symbol["WolfSymb`W" <> #[[1]]], m = Symbol["System`" <> #[[1]]], ws = #[[2]], name = #[[1]]},
    w[args___] := send[Hold[m[args]]];
    MessageName[w, "usage"] = "W" <> name <> "[...] is " <> name <> "[...] computed by WolfSymb (WolfSymb: " <> ws <>
      "). WolfSymbHelp[\"" <> name <> "\"] shows the WolfSymb card."] &,
  WolfSymbFunctions[]];

figure[dir_String] := If[NameQ["WolfViz`WolfVizFigure"], Symbol["WolfViz`WolfVizFigure"][dir],
  Hyperlink["WolfSymb figure", "file://" <> FileNameJoin[{dir, "figure.html"}]]];

(* ---------------------------------------------------------------- LibraryLink (C++ kernel) *)

If[!StringQ[$WolfSymbLibrary],
  $WolfSymbLibrary = SelectFirst[
    {FileNameJoin[{$here, "..", ".build", "native", "librarylink", "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}],
     FileNameJoin[{$here, "..", ".build", "legacy", "build-rel", "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}],
     FileNameJoin[{$here, "..", "build-rel", "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}],
     FileNameJoin[{$here, "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}]},
    FileExistsQ, $Failed]];

run := run = LibraryFunctionLoad[$WolfSymbLibrary, "wolfsymb_run", {"UTF8String"}, "UTF8String"];
version := version = LibraryFunctionLoad[$WolfSymbLibrary, "wolfsymb_version", {}, "UTF8String"];

result[s_String, back_List : {}] := Module[{r = ToExpression[s, InputForm]},
  r = r /. back;
  Quiet[Remove @@ (ToString /@ back[[All, 1]])];
  If[MatchQ[r, $Failed["WolfSymb", _, _]], Message[WolfSymb::err, r[[2]], r[[3]]]; $Failed, r]];

lsend[held_Hold] := Module[{h, back}, {h, back} = rename[held];
  result[run[StringTake[ToString[h, InputForm], {6, -2}]], back]];

SetAttributes[WolfSymbRun, HoldAll];
WolfSymbRun[s_String] := result[run[s]];
WolfSymbRun[e_] := lsend[Hold[e]];

call[head_String, args__] := With[{h = Symbol[head]}, lsend[Hold[h[args]]]];

WSSeries[f_, spec_List] := call["Series", f, spec];
WSLimit[f_, rule_Rule, opts___] := call["Limit", f, rule, opts];
WSTogether[e_] := call["Together", e];
WSCancel[e_] := call["Cancel", e];
WSFactor[e_] := call["Factor", e];
WSExpand[e_] := call["Expand", e];
WSD[f_, spec_] := call["D", f, spec];
libraryVersion[] := If[StringQ[$WolfSymbLibrary] && FileExistsQ[$WolfSymbLibrary], Quiet@Check[version[], Missing["NotBuilt"]], Missing["NotBuilt"]];
sessionVersion[] := Module[{r = request[<|"op" -> "ping"|>]}, If[AssociationQ[r] && TrueQ[r["ok"]], r["output"], Missing["NotStarted"]]];
WolfSymbVersion[] := Replace[libraryVersion[], _Missing :> sessionVersion[]];
WolfSymbVersion["All"] := <|"Library" -> libraryVersion[], "Session" -> sessionVersion[]|>;

End[];
EndPackage[];
