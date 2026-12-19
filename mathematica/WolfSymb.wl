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
WolfSymb::uneval = "`1` came back unevaluated from WolfSymb (`2`) and has definitions in this Mathematica session, which now evaluate it in Mathematica. Send the definitions to the session (WolfSymbLoad, WolfSymbDefinedQ), or use \"Strict\" -> True (or $WolfSymbStrict = True) to get $Failed instead.";
WolfSymb::strict = "`1` came back unevaluated from WolfSymb (`2`) and has definitions in this Mathematica session; with \"Strict\" -> True the result is $Failed instead of being evaluated by Mathematica.";
WolfSymb::aborted = "The WolfSymb request was cancelled; the session keeps its definitions and memo tables.";
WolfSymb::nofile = "Cannot read `1`.";
WolfSymbLoad::usage = "WolfSymbLoad[file] sends the Mathematica definitions in file to the WolfSymb session and returns the value of its last expression (as Get does). Option \"Strict\" as WolfSymb.";
WolfSymbDefinedQ::usage = "WolfSymbDefinedQ[f] (a symbol or a name) is True when the WolfSymb session has a definition or a value for f; WolfSymbDefinedQ[{f, g, ...}] tests several.";
WolfSymbDefinitions::usage = "WolfSymbDefinitions[] lists the session's global definitions as <|\"Name\", \"Kind\" (\"function\" or \"value\"), \"Rules\", \"Memo\" (values stored for given arguments, f[n_] := f[n] = ...)|>.";
WolfSymbSave::usage = "WolfSymbSave[file] writes the session's definitions, values and memo tables to file; WolfSymbRestore[file] loads them into a session (after a restart or a crash).";
WolfSymbRestore::usage = "WolfSymbRestore[file] loads the definitions, values and memo tables written by WolfSymbSave into the session (only files you wrote: the file is a Python pickle).";
WolfSymbTransfer::usage = "WolfSymbTransfer[f] or WolfSymbTransfer[{f, g, ...}] takes the definitions this Mathematica session has for the functions (DownValues, SubValues, OwnValues) and for every user function they use, converts them and sends them to the WolfSymb session: <|\"Symbols\", \"Definitions\", \"MemoValues\", \"Issues\" (heads WolfSymb does not translate, attributes and up-values it does not take), \"Sent\", \"Defined\"|>. Options: \"Dependencies\" -> True (follow the user functions used), \"MemoValues\" -> True (also values stored for given arguments, f[26] = ...), \"Send\" -> True (False: only report), \"Script\" -> file (also write the converted .ws script), \"Source\" -> file (also write the Mathematica text).";
WolfSymbMonitor::usage = "WolfSymbMonitor[file] makes the session write, every 2 seconds while it computes, a JSON status file: elapsed time, memory, where the computation is (\"where\": the statement, the user functions it is inside, the script operations, the library frames and the C++ operation) and the profile so far; an agent or a shell can read it while this kernel waits (cat file). Options \"Interval\" -> s, \"Profile\" -> True (sample a profile of every request every 10 ms: under 0.1% slower; WolfSymbLastProfile[] gives it). WolfSymbMonitor[None] stops writing; WolfSymbMonitor[] is the current setting.";
WolfSymbLastProfile::usage = "WolfSymbLastProfile[] is the sampled profile of the last request when profiling is on (WolfSymbMonitor[..., \"Profile\" -> True]): the fraction of samples per user function (innermost, and \"inclusive\"), per script operation, per library frame and per C++ operation.";
$WolfSymbStatusFile::usage = "$WolfSymbStatusFile (default None): a file the session writes its status to (see WolfSymbMonitor), set when the session starts.";
WolfSymbSession::usage = "WolfSymbSession[op, <|args|>] calls the session's side channel from Mathematica between calls (the same operations an agent or `wolfsymb session PID op` reaches while a call runs): \"definitions\", \"memo\" (<|\"name\" -> \"rho\"|>), \"describe\", \"terms\", \"value\" (<|\"expr\" -> \"QmackRules[26]\"|>), \"compare\" (<|\"a\", \"b\"|>), \"eval\", \"checkpoint\" (<|\"path\"|>), \"where\", \"stats\", \"profile\", \"tool\" (<|\"name\" -> \"spec\", \"arguments\" -> <|\"name\" -> \"Integrate\"|>|>), \"ops\". WolfSymbSessionPID[] is the process id to give an agent.";
WolfSymbSessionPID::usage = "WolfSymbSessionPID[] is the process id of the WolfSymb session (for `wolfsymb session PID ...` or the MCP tool session).";
WolfSymbLastStats::usage = "WolfSymbLastStats[] is the cost of the last WolfSymb request: <|\"wall_s\", \"cpu_s\", \"peak_rss\", \"rss_after\" (bytes)|>.";
WolfSymbRestart::usage = "WolfSymbRestart[] restarts the WolfSymb session and keeps its definitions, values and memo tables (saved to a temporary file and restored): a fresh process, the same state.";
WolfSymbStatus::usage = "WolfSymbStatus[] is the state of the WolfSymb session: <|\"busy\" (the id of the running request or Null), \"rss\", \"peak_rss\" (bytes), \"requests\", \"definitions\", and for a running request \"elapsed\", \"cpu\" and \"stack\" (the user functions it is in)|>.";
WolfSymbAnalog::usage = "WolfSymbAnalog[\"name\"] (or a symbol, or a list) is the WolfSymb counterpart of a Mathematica function: <|\"Mathematica\", \"WolfSymb\" (the WolfSymb name), \"Status\" (\"translated\": computed by WolfSymb, W<name> exists; \"structural\": evaluated by the session as in Mathematica; \"unsupported\": refused, \"Note\" says why; \"missing\": no counterpart, it stays unevaluated; \"unknown\": not a System symbol), \"Summary\", \"Note\", \"Suggestions\"|>.";
WolfSymbCheck::usage = "WolfSymbCheck[\"code\"] or WolfSymbCheck[File[file]] reports, without evaluating, how the WolfSymb session will take Mathematica input: <|\"Status\", \"Executable\", \"Heads\" -> {<|\"Head\", \"Status\", \"Kind\", \"Message\", \"Session\" (defined in the session)|>, ...}|> for every head that is not translated as is (user functions, unsupported functions). Use it before a long call to see which definitions the session lacks.";
$WolfSymbStrict::usage = "$WolfSymbStrict (default False): when True, a WolfSymb result that contains a function the session left unevaluated but this Mathematica session defines is $Failed (with WolfSymb::uneval) instead of being evaluated by Mathematica.";
$WolfSymbTransport::usage = "$WolfSymbTransport (default Automatic) is how results come back from the session: Automatic sends lists and arrays of integers with 2000 elements or more as WXF, Wolfram's binary format with packed arrays, read by BinaryDeserialize without parsing, and everything else as InputForm text (faster for symbolic expressions); \"WXF\" always uses WXF; \"Text\" always text. WXF replies over 1 MB travel in a temporary file.";
$WolfSymbHeartbeat::usage = "$WolfSymbHeartbeat (default 10) is the interval in seconds of progress reports from the session during a request (0: none). Each report sets $WolfSymbProgress and calls $WolfSymbProgressHandler; Print output of the session appears as it is printed.";
$WolfSymbProgress::usage = "$WolfSymbProgress is the last progress report of the running WolfSymb request: <|\"elapsed\", \"cpu\" (seconds), \"rss\", \"peak_rss\" (bytes), \"stack\" (the user functions it is in, outermost first)|>.";
$WolfSymbProgressHandler::usage = "$WolfSymbProgressHandler is a function applied to each progress report (an association, see $WolfSymbProgress), e.g. (WriteLine[\"log.txt\", #] &); Automatic shows a temporary progress line in a notebook and nothing in a script.";

MZV::usage = "MZV[s1,...,sk] (WolfSymb`MZV) is the multiple zeta value Sum_{n1>...>nk>=1} Prod n_j^-s_j: s1 on the LARGEST summation index (index order \"LargestFirst\"). It is the one head every WolfSymb eta/MZV function returns, reduced or not, single or batch; depth one is Zeta[k] and even zetas are powers of Pi. N[MZV[...], p] evaluates it with Arb. A solver whose first index is the smallest (KonishiMZV[a1,...,ak] = MZV[ak,...,a1]) passes \"IndexOrder\" -> \"SmallestFirst\" and \"MZVHead\" -> KonishiMZV.";
ZetaSV::usage = "ZetaSV[s1,...,sk] (WolfSymb`ZetaSV) is the single-valued multiple zeta value sv(MZV[s1,...,sk]) (F. Brown): sv is a ring homomorphism with sv(Zeta[2]) = 0 and sv(Zeta[2n+1]) = 2 Zeta[2n+1]; s1 on the largest index (Brown's zeta_sv(3,5) is ZetaSV[5, 3]). WolfSymbFromZetaSV expands it, WolfSymbToZetaSV writes MZVs in it, WolfSymbZetaSVN and N evaluate it.";
FWord::usage = "FWord[a1,...,an] (WolfSymb`FWord) is a word in Brown's f-alphabet (letters odd >= 3; non-commutative, products are shuffles); FTwo is f2. WolfSymbFAlphabet and WolfSymbFromFAlphabet convert.";
FTwo::usage = "FTwo (WolfSymb`FTwo) is the letter f2 of Brown's f-alphabet, the image of Zeta[2] (named FTwo so that it does not shadow a user's F2).";
WolfSymbToZetaSV::usage = "WolfSymbToZetaSV[expr] writes expr (a polynomial in MZVs; weight-0 symbols allowed as coefficients) in the single-valued basis: products of ZetaSV[g] for the odd-weight Data Mine generators g. Not single-valued (e.g. Pi^2 or MZV[5, 3] alone): E_NOT_SINGLE_VALUED.";
WolfSymbFromZetaSV::usage = "WolfSymbFromZetaSV[expr] writes every ZetaSV[...] in expr in ordinary MZVs (Data Mine basis), expanded.";
WolfSymbZetaSVN::usage = "WolfSymbZetaSVN[expr, digits:30] evaluates expr containing ZetaSV[...] and MZVs numerically (Arb). N[ZetaSV[...], p] works too.";
WolfSymbSingleValuedQ::usage = "WolfSymbSingleValuedQ[expr] is True when expr lies in the algebra of single-valued MZVs.";
WolfSymbZetaDerivative::usage = "WolfSymbZetaDerivative[expr, r] is Brown's derivation d_r (r odd >= 3), the derivative with respect to Zeta[r]: the Zeta[r] component of the infinitesimal coaction, of weight (weight - r). Canonical for r <= 9; from r = 11 on it uses the Data Mine generators as the basis of the Lie coalgebra.";
WolfSymbZetaCoaction::usage = "WolfSymbZetaCoaction[expr, r] is the infinitesimal motivic coaction D_r(expr) (r odd >= 3) as Sum CircleTimes[h, X_h] over the weight-r Data Mine generators h (the left factor modulo products and Zeta[2]).";
WolfSymbFAlphabet::usage = "WolfSymbFAlphabet[expr] is Brown's f-alphabet image of expr: Sum c FTwo^k FWord[a1, ..., an], with Zeta[2n+1] -> FWord[2n+1] and Zeta[2] -> FTwo.";
WolfSymbFromFAlphabet::usage = "WolfSymbFromFAlphabet[f] maps an expression in FTwo and FWord[...] back to MZVs (the inverse of WolfSymbFAlphabet).";
CT::usage = "CT[f1, f2] (WolfSymb`CT) is the coaction tensor f1 \[CircleTimes] f2 returned by WSCoaction (bilinear; f2 modulo I \[Pi]).";
SB::usage = "SB[l1, ..., ln] (WolfSymb`SB) is the symbol tensor l1 \[CircleTimes] ... \[CircleTimes] ln (Duhr's conventions: first entry = branch cuts, last entry = derivative).";
WSInt::usage = "WSInt[a1, ..., aN] (WolfSymb`WSInt) is the Feynman integral \[Integral] Prod d^d k / Prod D_b^a_b of a family given to WSIBPReduce.";
WSIBPReduce::usage = "WSIBPReduce[loop, external, propagators, kinematics, targets] reduces the integrals targets (index lists) of the family \[Integral] Prod d^d k / Prod D_b^a_b to master integrals: loop and external are lists of momentum symbols, propagators the N = L(L+1)/2 + L E denominators (irreducible numerators included, taken literally), kinematics rules such as p1^2 -> 0, p1 p2 -> s/2 for every pair of external momenta (rational numbers or linear forms in symbols; use a symbol for m^2). Result: <|\"Masters\" -> {WSInt[...], ...}, \"Rules\" -> {WSInt[target] -> ..., ...}, \"ZeroSectors\" -> ..., \"Stats\" -> ...|>, exact in d. Options \"Dimension\" -> d, \"MaxDots\", \"MaxNumerator\", \"Threads\". Laporta's algorithm over finite fields (Kira/FiniteFlow-style equation selection, Thiele reconstruction in d), Lee\[Dash]Pomeransky zero sectors, Pak symmetries.";
WSSectorZeroQ::usage = "WSSectorZeroQ[loop, external, propagators, kinematics, sector] is True when the sector (an index list, positive entries = propagators present) is scaleless (Lee\[Dash]Pomeransky criterion).";
WSSymanzik::usage = "WSSymanzik[loop, external, propagators, kinematics, {x1, ..., xN}] is {U, F}, the Symanzik polynomials of the family in the Feynman parameters.";
WSSymbol::usage = "WSSymbol[expr] is the symbol of expr (Log, PolyLog, G[{a1, ...}, y], HPL[{...}, x], products, sums) as Sum c SB[l1, ..., ln]; letters are irreducible polynomials, torsion and rational constants dropped (\"KeepConstants\" -> True keeps constants as prime letters), MZVs and Pi have symbol 0.";
WSAlphabet::usage = "WSAlphabet[s] is the list of letters of the symbol s.";
WSIntegrableQ::usage = "WSIntegrableQ[s] is True when the symbol s satisfies the integrability condition on every pair of adjacent entries.";
WSIntegrabilityFailures::usage = "WSIntegrabilityFailures[s] lists the positions p (1-based) where the integrability condition on entries p, p+1 fails.";
WSSymbolD::usage = "WSSymbolD[s, x] is the symbol of the x-derivative: Sum c D[Log[l_n], x] SB[l1, ..., l_(n-1)].";
WSLastEntries::usage = "WSLastEntries[s] is the {n-1, 1} coproduct {{last letter, symbol of weight n-1}, ...}.";
WSSymbolShuffle::usage = "WSSymbolShuffle[a, b] is the shuffle product of two symbols (the symbol of a product).";
WSCoaction::usage = "WSCoaction[f] is Goncharov's coaction of multiple polylogarithms as Sum c CT[f1, f2] (f2 modulo I \[Pi]); WSCoaction[f, k] keeps the component with second entries of weight k (k = 1: last entries as functions).";
WSLiftSymbol::usage = "WSLiftSymbol[symbol, {x1, x2, ...}] is a function whose symbol is the given one (modulo MZVs and \[Pi] times lower-weight functions), as multiple polylogarithms G[{a1, ..., an}, x1] ... in the fibration basis of the variable order (as PolyLogTools' FiberSymbol); the alphabet must be linearly reducible.";
WSIntegrableBasis::usage = "WSIntegrableBasis[letters, w] (or WSIntegrableBasis[letters, w, firstEntries]) is an exact basis of the integrable symbols of weight w, as sums of c SB[...]; options \"LastEntries\", \"Steinmann\" (pairs {a, b} never the first two entries) and \"Adjacency\" (pairs {a, b} never adjacent).";
WSIntegrableDimensions::usage = "WSIntegrableDimensions[letters, w] (or WSIntegrableDimensions[letters, w, firstEntries]) is the list of dimensions of the spaces of integrable symbols of weight 1..w over the letters (rational functions), with the first entries restricted; options \"LastEntries\", \"Steinmann\" (pairs {a, b} never the first two entries) and \"Adjacency\" (pairs {a, b} never adjacent anywhere); computed modulo 62-bit primes as in SymBuild.";
WSTwistedDlog::usage = "WSTwistedDlog[u, z] is \[Omega] = D[Log[u], z] for a twist u = Prod P_i^\[Gamma]_i.";
WSIntersectionNumber::usage = "WSIntersectionNumber[\[Omega], \[Phi]L, \[Phi]R, z] is the intersection number <\[Phi]L|\[Phi]R> of twisted cocycles (forms by their dz coefficient; Mastrolia\[Dash]Mizera normalisation, no 2 Pi I; poles rational in the parameters).";
WSIntersectionMatrix::usage = "WSIntersectionMatrix[\[Omega], left, right, z] is the matrix C_ij = <e_i|h_j>.";
WSIntersectionNumber2::usage = "WSIntersectionNumber2[u, \[Phi]L, \[Phi]R, {z1, z2}, {innerLeft, innerRight}] is the intersection number of two-variable forms (coefficients of dz1 \[Wedge] dz2) for the twist u, by recursive fibration with inner bases in z2.";
WSDecompose2::usage = "WSDecompose2[u, \[Phi], left, right, {z1, z2}, {innerLeft, innerRight}] is the decomposition of a two-variable form into the master forms left (dual basis right).";
WSDecompose::usage = "WSDecompose[\[Omega], \[Phi], left, right, z] is the list of coefficients c with \[Phi] = Sum c_i e_i in twisted cohomology (master decomposition).";
WSConnectionMatrix::usage = "WSConnectionMatrix[u, left, right, z, x] is \[CapitalOmega] with D[e_i, x] = Sum \[CapitalOmega]_ij e_j for the twist u(z, x).";
WSCountMasters::usage = "WSCountMasters[\[Omega], z] is the number of master integrals: the number of solutions of \[Omega] = 0.";
WSGaugeTransform::usage = "WSGaugeTransform[A, T, x] is Inverse[T].A.T - Inverse[T].D[T, x], the matrix of the system for J = Inverse[T].I.";
WSSingularPoints::usage = "WSSingularPoints[A, x] lists <|\"Point\", \"Rank\" (Poincar\[EAcute] rank), \"Residue\"|> for the finite singular points (rational in the parameters) and Infinity.";
WSFuchsianQ::usage = "WSFuchsianQ[A, x] is True when every singular point of D[I, x] = A.I, Infinity included, is a simple pole.";
WSEpsilonFormQ::usage = "WSEpsilonFormQ[A, eps] is True when A = eps S(x) with S free of eps.";
WSEpsilonFactor::usage = "WSEpsilonFactor[A, x, eps] is a constant gauge T(eps) with Inverse[T].A.T = eps S(x) (Lee's step for a Fuchsian system with normalised eigenvalues).";
WSSolveCanonical::usage = "WSSolveCanonical[A, x, eps, boundary, n] solves a canonical system D[I, x] = eps Sum M_i/(x - x_i) I through eps^n in Goncharov polylogarithms G[{...}, x] (HPLs when the letters are 0, \[PlusMinus]1); boundary[[k+1]] is the regularised value at x = 0 of the eps^k part.";
WSFuchsify::usage = "WSFuchsify[A, x] is {A', T} with A' = WSGaugeTransform[A, T, x] Fuchsian at every point (Lee's balances).";
WSNormalize::usage = "WSNormalize[A, x, eps] is {A', T} for a Fuchsian A with every residue eigenvalue in [-1/2, 1/2) at eps = 0.";
WSEpsilonForm::usage = "WSEpsilonForm[A, x, eps] is {A', T} with A' = eps S(x) in dlog form (Lee's algorithm: WSFuchsify, WSNormalize, WSEpsilonFactor).";
WSBalance::usage = "WSBalance[P, x1, x2, x] is the balance (1 - P) + (x - x2)/(x - x1) P for a projector P (x1 or x2 may be Infinity).";
WSBlockTriangular::usage = "WSBlockTriangular[A] is {P, sizes}: a permutation matrix P with WSGaugeTransform[A, P, x] block-lower-triangular and the block sizes.";
WSTransport::usage = "WSTransport[A, x, path, opts] is the certified transport matrix T with I(end) = T I(start) of D[I, x] = A I along the polygonal path {x0, x1, ...}; for several variables A = {A1, A2, ...}, x = {x, y, ...} and points {x0, y0}. Options: \"Digits\" (30), \"Initial\" (a matrix multiplied on the right). eps and other parameters must have numeric values.";
WSHPLShuffle::usage = "WSHPLShuffle[expr] writes products of HPLs with the same argument (and the Log[x], Log[1 \[PlusMinus] x] they multiply) as sums of HPLs by the shuffle product.";
WSHPLAtOne::usage = "WSHPLAtOne[{a1, ..., an}] is HPL[{a1, ..., an}, 1] in MZVs and alternating Euler sums, shuffle-regularised (H[0; 1] = H[1; 1] = 0).";
WSHPLTransform::usage = "WSHPLTransform[{a1, ..., an}, x, kind] is HPL[{a1, ..., an}, f[x]] as HPLs of x with MZV constants, for kind \"1-x\" (letters 0, 1), \"-x\" or \"(1-x)/(1+x)\".";
WSHPLSeries::usage = "WSHPLSeries[{a1, ..., an}, x, n] is the expansion of HPL[{a1, ..., an}, x] at x = 0 through x^n, with powers of Log[x].";
WSSVHPL::usage = "WSSVHPL[{a1, ..., an}, z] is Brown's single-valued HPL (letters 0, 1) as a sum of HPL[u, z] HPL[v, Conjugate[z]] with MZV coefficients (Dixon-Duhr-Pennington conventions). Options: \"Convention\" -> \"H\" (SVHPL, d/dz SVHPL[{1, w}, z] = SVHPL[w, z]/(1 - z)) or \"G\" (SVG = (-1)^#1 SVHPL, 1/(z - 1)); \"Conjugate\" -> zb (default Conjugate[z]).";
WSGraphPolynomial::usage = "WSGraphPolynomial[edges] is the first Symanzik polynomial psi = Sum over spanning trees of the product of the Schwinger parameters x1, x2, ... of the edges not in the tree (edges {u, v}, vertices from 1; option \"Variables\").";
WSSecondPolynomial::usage = "WSSecondPolynomial[edges, opts] is phi = Sum over spanning 2-forests of q^2 times the parameters not in the forest + psi Sum x_e m_e^2 (Euclidean signs, as HyperInt). Options \"Momenta\" -> {v -> p, ...}, \"Kinematics\" -> {p1^2 -> 0, p1 p2 -> s/2, ...}, \"Masses\" -> {m1, ...}, \"Variables\".";
WSForestPolynomial::usage = "WSForestPolynomial[edges, parts] is the spanning forest polynomial (Brown-Yeats): forests with one tree per part, each containing exactly its vertices.";
WSPolynomialReduction::usage = "WSPolynomialReduction[polys, vars] is Brown's polynomial reduction: the Association {eliminated variables} -> reduced polynomials (None when no variable can be eliminated linearly); \"Fubini\" -> False reduces along the given order only.";
WSLinearReducibleOrders::usage = "WSLinearReducibleOrders[polys, vars, n:1] lists up to n integration orders in which every step of the (Fubini) polynomial reduction is linear (n = 0: all).";
WSLyndonDecompose::usage = "WSLyndonDecompose[expr, order] writes every G and HPL as a polynomial, under the shuffle product, in G (HPL) of Lyndon words; order lists the letters from smallest (HPL default {0, 1, -1}).";
WSExtractZeroes::usage = "WSExtractZeroes[expr] shuffles the trailing zeros of every G and HPL out into powers of Log[z].";
WSGToClassical::usage = "WSGToClassical[expr] writes G[{a, ..., a}, z] = Log[1 - z/a]^n/n! and G[{0, ..., 0, a}, z] = -PolyLog[n, z/a] (and HPLs of these shapes).";
WSSymbolProductProjector::usage = "WSSymbolProductProjector[sym] is the product projector Pi = rho/n on a symbol (or the symbol of a function): it kills products.";
WSSymbolAntipode::usage = "WSSymbolAntipode[sym] maps SB[a1, ..., an] to (-1)^n SB[an, ..., a1].";
WSSymbolCobracket::usage = "WSSymbolCobracket[sym, p] is the cobracket component delta_{p, n-p} (p <= n - p) as Sum c CT[SB[...], SB[...]].";
WSClassicalQ::usage = "WSClassicalQ[f] tests whether the weight-n function (or symbol) f has delta_{p,n-p} = 0 for 2 <= p <= n - 2, the criterion for classical polylogarithms (a theorem at weight 4, conjectured beyond).";
WSHyperInt::usage = "WSHyperInt[f, {x1, x2, ...}] integrates f over (0, Infinity) in x1, then x2, ... by hyperlogarithms (HyperInt's algorithm: partial fractions, primitives, regularised limits, the fibration basis of the constants); \"Keep\" -> {y, ...} returns a function of y, ... in the fibration basis; \"Order\" -> \"Auto\" tries other linearly reducible orders; \"AllowDivergent\" -> True returns regularised values.";
WSFibrationBasis::usage = "WSFibrationBasis[expr, {x1, x2, ...}] writes logs, G, HPL and PolyLog of rational functions as Sum c G[w1, x1] G[w2, x2] ... with the letters of w_k free of x1..xk (exact, no numerical fit).";
WSGPrimitive::usage = "WSGPrimitive[expr, x] is a primitive in x of Sum R(x) G[w, x] (letters free of x).";
WSHyperIntEps::usage = "WSHyperIntEps[f, {x1, ...}, {eps, 0, n}] integrates f, a sum of products of powers P_i(x)^(a_i + b_i eps) (integer a_i) times functions of eps, over (0, Infinity)^n as a Laurent series in eps through eps^n: divergences are removed by partial integration (Panzer, arXiv:1401.4361), the rest is expanded and integrated as in WSHyperInt. Options \"Keep\", \"Order\" -> \"Given\".";
WSFindDivergences::usage = "WSFindDivergences[f, {x1, ...}, eps] lists the divergent scalings of a product of powers P_i^(a_i + b_i eps) as {{x_i -> 0 or Infinity, ...}, degree}; a scaling diverges for degree <= 0 at eps = 0.";
WSDimReg::usage = "WSDimReg[f, {x1, ...}, eps] gives {{prefactor, g}, ...} with the integral of f equal to the sum of prefactor(eps) times the integral of g, every g convergent at eps = 0 (partial integrations as HyperInt's dimregPartial).";
WSFeynmanIntegral::usage = "WSFeynmanIntegral[edges, {eps, 0, n}] expands the Euclidean Feynman integral of the graph (measure d^D k/Pi^(D/2) per loop, propagators 1/(q^2 + m^2)^nu) times Exp[L eps EulerGamma] through eps^n, for linearly reducible graphs. Options \"Momenta\", \"Kinematics\", \"Masses\" (as WSSecondPolynomial), \"Powers\", \"Dimension\" (default 4 - 2 eps), \"Normalization\". The kinematic symbols are positive.";
WSGSeries::usage = "WSGSeries[expr, x, n] expands every G[w, x] and HPL[w, x] with letters free of x at x = 0 through x^n, with powers of Log[x].";
WSGToLi::usage = "WSGToLi[expr] writes G without trailing zeros as PolyLog[n, z], Nielsen PolyLog[n, p, z] or MultiPolyLog[{m1, ..., mk}, {x1, ..., xk}] = Sum_{0 < n1 < ... < nk} x1^n1 ... xk^nk/(n1^m1 ... nk^mk); WSLiToG is the inverse.";
WSLiToG::usage = "WSLiToG[expr] writes Nielsen PolyLog[n, p, z] and MultiPolyLog[{m}, {x}] as G functions.";
WSCoproduct::usage = "WSCoproduct[f, {n1, ..., nk}] is the coproduct component Delta_{n1, ..., nk}(f) as Sum c CT[f1, ..., fk].";
WolfSymbCitations::usage = "WolfSymbCitations[expr] evaluates expr and returns <|\"Result\" -> value, \"Keys\" -> keys, \"BibTeX\" -> text|>: the papers whose algorithms WolfSymb ran for it (WolfSymb and FLINT always included in the BibTeX). WolfSymbCitations[] is the Association key -> uses of the session.";
WolfSymbBibTeX::usage = "WolfSymbBibTeX[keys] is the BibTeX text of the keys (WolfSymb and FLINT first); WolfSymbBibTeX[] that of every paper used in the session.";
WolfSymbCitationsReset::usage = "WolfSymbCitationsReset[] forgets the session's citation uses.";
WolfSymbRegisterCitations::usage = "WolfSymbRegisterCitations[bibtex] adds BibTeX entries (a package's own papers) and returns their keys.";
WolfSymbCite::usage = "WolfSymbCite[key] records that the running computation uses the paper key (for code built on WolfSymb).";
SVHPL::usage = "SVHPL[{a1, ..., an}, z] is Brown's single-valued HPL L_w(z) (letters 0, 1) as a first-class object: d/dz SVHPL[{a, w}, z] = f_a(z) SVHPL[w, z], f_0 = 1/z, f_1 = 1/(1 - z); holomorphic part HPL[w, z]. N evaluates it; WSSVHPL expands it.";
SVG::usage = "SVG[{a1, ..., an}, z] is the single-valued multiple polylogarithm (PolyLogTools' cG) with arbitrary constant letters: d/dz SVG[{a, w}, z] = SVG[w, z]/(z - a), SVG[{0, ..., 0}, z] = Log[Abs[z]^2]^n/n!. For letters 0, 1 it is (-1)^(number of 1s) SVHPL[{a1, ..., an}, z]. Normalisation: SVG[{a}, z] = Log[Abs[1 - z/a]^2] for a != 0 and SVG[{0}, z] = Log[Abs[z]^2], so Log[Abs[z - a]^2] = SVG[{a}, z] + SVG[{0}, a] = SVLog[z, a].";
SVLog::usage = "SVLog[u, a] = Log[Abs[u - a]^2] as a function of u: SVG[{a}, u] + SVG[{0}, a] (SVG[{0}, u] for a = 0). SVG[{a}, u] alone is Log[Abs[1 - u/a]^2]. Example: SVLog[u, z] gives SVG[{z}, u] + SVG[{0}, z].";
WSSVGExpand::usage = "WSSVGExpand[expr] writes every SVG/SVHPL as a sum of products G[u, z] G[v, Conjugate[z]]; the constants are single-valued values SVG[..., 1]. Option \"Conjugate\" -> zb.";
WSSVGD::usage = "WSSVGD[expr, z] is d/dz of Sum R(z, zbar) SVG[w, z] products, for arbitrary letters.";
WSSVGDBar::usage = "WSSVGDBar[expr, z] is d/dzbar of Sum R(z, zbar) SVG[w, z] products, for arbitrary letters.";
WSSVGConjugate::usage = "WSSVGConjugate[expr, z] is the complex conjugate of expr written in SVG[w, z] again.";
WSSVGShift::usage = "WSSVGShift[expr, z, c] rewrites SVG[w, z] in SVG[w', z - c] (c = Infinity: in SVG[w', 1/z]).";
WSSVGSeries::usage = "WSSVGSeries[expr, {z, c, n}] expands at z = c (or Infinity) through order n in z - c and in its conjugate, with powers of L = Log[Abs[z - c]^2] (option \"Log\" -> symbol).";
WSSVGIntegrate::usage = "WSSVGIntegrate[expr, z] is a single-valued primitive in z (PolyLogTools' cGIntegrate); WSSVGIntegrate[expr, Conjugate[z]] one in the conjugate variable.";
WSSVGPlaneIntegral::usage = "WSSVGPlaneIntegral[expr, z] is the integral of expr over the complex plane with d^2z/Pi, d^2z = dRe[z] dIm[z] (residue theorem for single-valued primitives, Schnetz arXiv:1302.6445). \"Regularization\" -> \"LogCutoff\" integrates over Abs[z - a] > eps at 0 and the singular points a and Abs[z] < 1/eps and drops the powers of Log[eps]; with \"Coefficients\" -> True the result is {finite part, coefficient of Log[eps], of Log[eps]^2, ...}, eps the radius (Log[eps], not Log[eps^2]), summed over all points: 1/(z Conjugate[z]) gives {0, -4}, -2 from 0 and -2 from Infinity. \"Coefficients\" -> \"PerPoint\" gives <|a -> {coefficient of Log[eps_a], of Log[eps_a]^2, ...}, ..., Infinity -> {...}|>, eps_a the radius at a alone. \"CutoffRadii\" -> <|a -> r_a, ...|> cuts out Abs[z - a] < eps r_a (Infinity -> r: Abs[z] > 1/(eps r)), r = 1 at the other points; \"LogCutoffRadii\" -> <|a -> k_a, ...|> is the same with k_a = Log[r_a^2], for instance built from SVG[w, x].";
WSSVGPlaneIntegralSV::usage = "WSSVGPlaneIntegralSV[expr, u, z] is the integral of expr over the complex u plane with d^2u/Pi as a function of the external point z, in SVG[w, z] with letters free of z. Options of WSSVGPlaneIntegral (\"Conjugate\" is that of u) and \"ExternalConjugate\" -> zb.";
WSSVGConvolveLog::usage = "WSSVGConvolveLog[rho, v, u] is the integral of Log[Abs[u - v]^2] rho(v) over the complex v plane with d^2v/Pi, a single-valued function of u in SVG[w, u]; D[C, u, Conjugate[u]] = rho. Prescription: that of WSSVGPlaneIntegral with \"LogCutoff\", the finite part of the integral over Abs[v - a] > eps r_a at 0 and the singular points a of rho and Abs[v] < 1/(eps r) (options \"CutoffRadii\", \"LogCutoffRadii\"). The constants are in SVG[w, z], z the only symbol in the letters or option \"External\" -> z.";
WSSVGRegularValue::usage = "WSSVGRegularValue[expr, u, a] is the constant term of expr at u = a (or Infinity) with Log[Abs[u - a]^2] -> 0, in SVG[w, z] with letters free of z; z is a when a is a symbol, else the only symbol in the letters, or option \"External\" -> z.";
WSSVGProduct::usage = "WSSVGProduct[a, b, ...] is the shuffle-reduced product of linear combinations of SVG with arbitrary coefficients, collected in SVG[w, z]. No Expand is needed before.";
WSSVGWeight::usage = "WSSVGWeight[expr] is <|w -> part, ...|>: expr by transcendental weight (length of the words of SVG, SVHPL, G, HPL; Log and Pi 1; Zeta[n], PolyLog[n, x] n; MZV the sum of its indices; symbols and rational functions 0).";
SVGVector::usage = "SVGVector[id, n] is an expression of n terms kept in the WolfSymb session (WSSVGPack). It can be added, multiplied and given to every WSSVG* function, which then return SVGVector objects, so that large expressions do not pass through Mathematica. WSSVGUnpack or Normal give the expression. It lives until WSSVGRelease or the end of the session.";
WSSVGPack::usage = "WSSVGPack[expr] keeps expr in the WolfSymb session and returns an SVGVector; expr may contain SVGVector objects: WSSVGPack[s v1 + t v2 v3].";
WSSVGUnpack::usage = "WSSVGUnpack[expr] replaces the SVGVector objects of expr by their expressions.";
WSSVGRelease::usage = "WSSVGRelease[v, ...] forgets SVGVector objects, WSSVGRelease[] all of them; the number of objects forgotten.";
WSSVGFibration::usage = "WSSVGFibration[expr, z] writes SVG[{a1, ..., an}, x] with x and the letters rational in z, such as SVG[{0, 1, z/(z - 1)}, 1], in SVG[w, z] with letters free of z (exact). Option \"Conjugate\" -> zb.";
WSGraphicalFunction::usage = "WSGraphicalFunction[{{u, v}, ...}, z] is the four-dimensional graphical function (Schnetz, arXiv:1302.6445) of a graph with external vertices 0, 1 and z; every other label is an internal vertex, integrated with d^4x/Pi^2, and an edge is 1/(x_u - x_v)^2. The result is in SVG[w, z] and Conjugate[z] (option \"Conjugate\" -> zb).";
WSGraphicalAppend::usage = "WSGraphicalAppend[f, z] is the integral of f(x)/(x - z)^2 over d^4x/Pi^2 for f a function of z and Conjugate[z]: an edge appended to a graphical function.";
WSPhi4Period::usage = "WSPhi4Period[{{u, v}, ...}] is the period of a primitive phi^4 graph (integer vertices), or of its 4-regular completion, when it can be constructed by graphical functions.";
WSSVMap::usage = "WSSVMap[expr] applies the single-valued map to functions: G, HPL, PolyLog, Log -> SVG, Zeta[2 n + 1] -> 2 Zeta[2 n + 1], Pi -> 0.";
SSum::usage = "SSum[{a1, ..., ak}, n] is the nested harmonic sum Sum_{n >= i1 >= ... >= ik >= 1} Product sign(aj)^ij / ij^|aj| (Vermaseren), for complex n by analytic continuation; N works at complex n. With negative indices the continuations from even and odd n differ: SSumEven, SSumOdd.";
SSumEven::usage = "SSumEven[{a1, ..., ak}, n] is the analytic continuation of SSum[{a1, ..., ak}, n] from the even integers n.";
SSumOdd::usage = "SSumOdd[{a1, ..., ak}, n] is the analytic continuation of SSum[{a1, ..., ak}, n] from the odd integers n.";
WSSSumSeries::usage = "WSSSumSeries[expr, {n, n0, k}] expands nested sums SSum, ZSum (and any other functions of n) at an integer n0 of either sign or at Infinity, through order k; the coefficients are MZVs and Euler sums. Option \"Parity\" -> \"Even\" (default) or \"Odd\": the integers n from which sums with negative indices are continued.";
WSSSumContinue::usage = "WSSSumContinue[expr, n, \"Even\" | \"Odd\"] replaces every SSum[a, k n + m] with negative indices by SSumEven or SSumOdd.";
WSSSumMellin::usage = "WSSSumMellin[{a1, ..., ak}, x] is {P, M} in HPL[w, x] with SSum[a, n] = Integral_0^1 ((x^n - 1)/(x - 1) P + ((-x)^n - 1)/(x + 1) M) dx.";
WSSSumStuffle::usage = "WSSSumStuffle[expr] writes products of SSum with the same argument as sums (quasi-shuffle).";
WSSSumD::usage = "WSSSumD[expr, n] is d/dn of an expression in SSum, SSumEven, SSumOdd, ZSum, written in nested sums.";
WSZSumToSSum::usage = "WSZSumToSSum[expr] writes ZSum in SSum.";
ZSum::usage = "ZSum[{b1, ..., bk}, n] is the nested sum Sum_{n >= i1 > ... > ik >= 1} i1^-b1 ... ik^-bk.";
WSSVReduce::usage = "WSSVReduce[expr, z] writes a single-valued combination of HPL[u, z] HPL[v, Conjugate[z]] (and SVHPL/SVG of z, 1 - z, 1/z, z/(z - 1), 1 - 1/z, 1/(1 - z) and conjugates; Log[z], Log[1 - z]) with z-free coefficients as a sum of SVHPL[w, z] (SVG with \"Convention\" -> \"G\"), read off from the holomorphic part; it fails with E_NOT_SINGLE_VALUED otherwise. Options \"Convention\", \"Conjugate\".";
WSSVCoefficients::usage = "WSSVCoefficients[expr, z] is the Association w -> c of WSSVReduce[expr, z] (in the basis of \"Convention\").";
WSSVSingleValuedQ::usage = "WSSVSingleValuedQ[expr, z] tests whether expr is a single-valued combination of HPLs of z and Conjugate[z].";
WSSVShuffle::usage = "WSSVShuffle[expr] writes products of SVHPL/SVG with the same argument as sums (shuffle product).";
WSSVTransform::usage = "WSSVTransform[{a1, ..., an}, z, kind] is L_w(phi(z)) as a sum of SVHPL[v, z] with MZV coefficients, kind \"1-z\", \"1/z\", \"z/(z-1)\", \"1-1/z\", \"1/(1-z)\" or \"conj\" (z -> Conjugate[z], an involution at all weights). Option \"Convention\".";
WSSVConjugate::usage = "WSSVConjugate[{a1, ..., an}, z] is WSSVTransform[{a1, ..., an}, z, \"conj\"]: L_w(Conjugate[z]) in the SVHPL[v, z].";
WSSVTransformTable::usage = "WSSVTransformTable[{a1, ..., an}, kind] is the Association v -> c with L_w(phi(z)) = Sum c L_v(z) (option \"Convention\").";
WSSVRewrite::usage = "WSSVRewrite[expr, z] writes every SVHPL/SVG of phi(z) or phi(Conjugate[z]) in expr (phi one of the six maps of the sphere with three punctures) in SVHPL/SVG of z.";
WSSVAtOne::usage = "WSSVAtOne[{a1, ..., an}] is the shuffle-regularised L_w(1) in single-valued MZVs; \"Basis\" -> \"zetaSV\" writes it in ZetaSV. Option \"Convention\".";
WSSVExpansionAtZero::usage = "WSSVExpansionAtZero[{a1, ..., an}] is the list {p, u, v, c}: L_w = Sum c L^p HPL[u, z] HPL[v, Conjugate[z]], L = Log[Abs[z]^2], u and v without trailing zeros.";
WSSVSeries::usage = "WSSVSeries[{a1, ..., an}, z, point] is the expansion of L_w(z) at point 0 (HPLs of z), 1 (HPLs of 1 - z, L = Log[Abs[1 - z]^2]) or Infinity (HPLs of 1/z, L = -Log[Abs[z]^2]); option \"Log\" -> L (the symbol L).";
WSSVDiagonal::usage = "WSSVDiagonal[{a1, ..., an}, n] is Sum_p L^p [z^n Conjugate[z]^n] of the expansion at 0 (n >= 1) in powers of 1/n and ZSum[b, n - 1].";
WSSVD::usage = "WSSVD[expr, z] is the Wirtinger derivative d/dz of a single-valued combination.";
WSSVDBar::usage = "WSSVDBar[expr, z] is the Wirtinger derivative d/dConjugate[z] (dL/dzb = L (x0/zb + y1/(1 - zb))).";
WSSVWordOrbit::usage = "WSSVWordOrbit[w] is the orbit of w under reversal and 0 <-> 1; WSSVCanonicalWord[w] its smallest element.";
WSSVCanonicalWord::usage = "WSSVCanonicalWord[w] is the smallest word of the orbit of w under reversal and 0 <-> 1.";
WSKNShift::usage = "WSKNShift[f, z, {s, t}, kind] is an integrand g in SVHPL[w, z] with Integral |z|^(2s-2) |1-z|^(2t-2) |z|^2 f = Integral |z|^(2s-2) |1-z|^(2t-2) g (kind \"z\") or with |1 - z|^2 f (kind \"1-z\"): integration by parts with the Koba-Nielsen measure.";
WSKNCrossing::usage = "WSKNCrossing[f, z, {s, t}, kind]: with A(s, t) = Integral f, an integrand g with Integral g = A(t, s) (kind \"st\"), A(u, t) (\"su\": z -> 1/z with the |z|^2 shift) or A(s, u) (\"tu\": z -> z/(z - 1) with the |1 - z|^2 shift), u = -s - t.";
WSKNSymmetrize::usage = "WSKNSymmetrize[f, z] is (f(z) + f(Conjugate[z]))/2 in SVHPL: z <-> Conjugate[z]-odd integrands integrate to zero.";
WSHPLCoefficient::usage = "WSHPLCoefficient[w, n] is the coefficient of x^n in HPL[w, x] (w without trailing zeros): n^-m1 ZSum[{m2, ...}, n - 1].";
WSZSumGenerating::usage = "WSZSumGenerating[{b1, ..., bk}, x] is Sum_{n >= 0} ZSum[b, n] x^n = HPL[w(b), x]/(1 - x).";
WSZSumStuffle::usage = "WSZSumStuffle[expr] writes products of ZSum with the same upper bound as sums (stuffle).";
WSZetaReg::usage = "WSZetaReg[n, {b1, ..., bk}, eps] is zeta(n + 2 eps, b1, ..., bk) = Sum_{m1 > m2 > ...} m1^-(n + 2 eps) m2^-b1 ... continued to n <= 1, as a Laurent polynomial in eps through eps^0 with EulerGamma (arXiv:2607.21139 App. D).";
WSEtaSmallU::usage = "WSEtaSmallU[...] is WolfSymbEtaSmallU[...].";
WSEtaSmallUBatch::usage = "WSEtaSmallUBatch[...] is WolfSymbEtaSmallUBatch[...].";
WSEtaTaylorArray::usage = "WSEtaTaylorArray[...] is WolfSymbEtaTaylorArray[...].";
WSEtaLaurent::usage = "WSEtaLaurent[...] is WolfSymbEtaLaurent[...].";
WSEtaDepthPlan::usage = "WSEtaDepthPlan[...] is WolfSymbEtaDepthPlan[...].";
WSZhukovsky::usage = "WSZhukovsky[...] is WolfSymbZhukovsky[...].";
WSEtaCheck::usage = "WSEtaCheck[...] is WolfSymbEtaCheck[...].";
WSZetaCheck::usage = "WSZetaCheck[...] is WolfSymbZetaCheck[...].";
WSZetaN::usage = "WSZetaN[...] is WolfSymbZetaN[...].";
WSZetaReduceAll::usage = "WSZetaReduceAll[...] is WolfSymbZetaReduceAll[...].";
WSStats::usage = "WSStats[...] is WolfSymbStats[...].";
WSSetMaxWeight::usage = "WSSetMaxWeight[...] is WolfSymbSetMaxWeight[...].";
WSEtaLargeU::usage = "WSEtaLargeU[...] is WolfSymbEtaLargeU[...].";
WSEtaN::usage = "WSEtaN[...] is WolfSymbEtaN[...].";
WSEtaCanonical::usage = "WSEtaCanonical[...] is WolfSymbEtaCanonical[...].";
WSEtaShift::usage = "WSEtaShift[...] is WolfSymbEtaShift[...].";
WSEtaDiff::usage = "WSEtaDiff[...] is WolfSymbEtaDiff[...].";
WSEtaSigma::usage = "WSEtaSigma[...] is WolfSymbEtaSigma[...].";
WSEtaAnalyticSplit::usage = "WSEtaAnalyticSplit[...] is WolfSymbEtaAnalyticSplit[...].";
WSEtaHalfShiftR::usage = "WSEtaHalfShiftR[...] is WolfSymbEtaHalfShiftR[...].";
WSZetaReduce::usage = "WSZetaReduce[...] is WolfSymbZetaReduce[...].";
WSZetaBasis::usage = "WSZetaBasis[...] is WolfSymbZetaBasis[...].";
WSEtaReflect::usage = "WSEtaReflect[...] is WolfSymbEtaReflect[...].";
WSToZetaSV::usage = "WSToZetaSV[...] is WolfSymbToZetaSV[...].";
WSFromZetaSV::usage = "WSFromZetaSV[...] is WolfSymbFromZetaSV[...].";
WSZetaSVN::usage = "WSZetaSVN[...] is WolfSymbZetaSVN[...].";
WSSingleValuedQ::usage = "WSSingleValuedQ[...] is WolfSymbSingleValuedQ[...].";
WSZetaDerivative::usage = "WSZetaDerivative[...] is WolfSymbZetaDerivative[...].";
WSZetaCoaction::usage = "WSZetaCoaction[...] is WolfSymbZetaCoaction[...].";
WSFAlphabet::usage = "WSFAlphabet[...] is WolfSymbFAlphabet[...].";
WSFromFAlphabet::usage = "WSFromFAlphabet[...] is WolfSymbFromFAlphabet[...].";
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
$wfunctions = {{"Abs", "abs"}, {"AbsoluteTiming", "timed"}, {"Accumulate", "accumulate"},
  {"AiryAi", "airyAi"}, {"AiryAiPrime", "airyAiPrime"}, {"AiryBi", "airyBi"}, {"AiryBiPrime", "airyBiPrime"},
  {"Apart", "apart"}, {"AppellF1", "appellF1"}, {"AppellF2", "appellF2"}, {"AppellF3", "appellF3"},
  {"AppellF4", "appellF4"}, {"Append", "append"}, {"ArcCos", "acos"}, {"ArcCosh", "acosh"},
  {"ArcCot", "atan"}, {"ArcSin", "asin"}, {"ArcSinh", "asinh"}, {"ArcTan", "atan2"}, {"ArcTanh", "atanh"},
  {"Arg", "arg"}, {"Array", "array"}, {"ArrayDepth", "arrayDepth"}, {"ArrayFlatten", "arrayFlatten"},
  {"ArrayQ", "arrayQ"}, {"ArrayRules", "arrayRules"}, {"Association", "association"},
  {"AssociationQ", "associationQ"}, {"AssociationThread", "associationThread"}, {"BarnesG", "barnesG"},
  {"BernoulliB", "bernoulliB"}, {"BesselI", "besselI"}, {"BesselJ", "besselJ"}, {"BesselK", "besselK"},
  {"BesselY", "besselY"}, {"Binomial", "binomial"}, {"ByteCount", "byteCount"}, {"Cancel", "cancel"},
  {"CarlsonRC", "carlsonRC"}, {"CarlsonRD", "carlsonRD"}, {"CarlsonRF", "carlsonRF"},
  {"CarlsonRG", "carlsonRG"}, {"CarlsonRJ", "carlsonRJ"}, {"Cases", "cases"}, {"Ceiling", "ceiling"},
  {"ChebyshevT", "chebyshevT"}, {"ChebyshevU", "chebyshevU"}, {"Chop", "chop"}, {"Clip", "clip"},
  {"Coefficient", "coefficient"}, {"CoefficientArrays", "coefficientArrays"},
  {"CoefficientList", "coefficientList"}, {"CoefficientRules", "coefficientRules"}, {"Collect", "collect"},
  {"Complement", "complement"}, {"ComplexExpand", "complexExpand"}, {"Conjugate", "mmaConjugate"},
  {"ConstantArray", "constantArray"}, {"ContourPlot", "contourPlot"}, {"Cos", "cos"},
  {"CosIntegral", "cosIntegral"}, {"Cosh", "cosh"}, {"CoshIntegral", "coshIntegral"}, {"Cot", "cot"},
  {"Coth", "coth"}, {"Count", "count"}, {"Csc", "csc"}, {"Csch", "csch"}, {"D", "diff"},
  {"DSolve", "dsolve"}, {"Delete", "delete"}, {"DeleteCases", "deleteCases"},
  {"DeleteDuplicates", "deleteDuplicates"}, {"DeleteDuplicatesBy", "deleteDuplicatesBy"},
  {"Denominator", "denominator"}, {"DensityPlot", "densityPlot"}, {"Det", "det"},
  {"DiagonalMatrix", "diagonalMatrix"}, {"Differences", "differences"}, {"Dimensions", "dimensions"},
  {"Dot", "dot"}, {"Drop", "drop"}, {"Eigensystem", "eigensystem"}, {"Eigenvalues", "eigenvalues"},
  {"Eigenvectors", "eigenvectors"}, {"Eliminate", "eliminate"}, {"EllipticE", "ellipticE"},
  {"EllipticF", "ellipticF"}, {"EllipticK", "ellipticK"}, {"EllipticPi", "ellipticPi"},
  {"EllipticTheta", "ellipticTheta"}, {"Erf", "erf"}, {"Erfc", "erfc"}, {"Erfi", "erfi"}, {"EvenQ", "evenQ"},
  {"Exp", "exp"}, {"ExpIntegralE", "expIntegralE"}, {"ExpIntegralEi", "expIntegralEi"},
  {"ExpToTrig", "expToTrig"}, {"Expand", "expand"}, {"ExpandAll", "expand"},
  {"ExpandNumerator", "expandNumerator"}, {"Exponent", "exponent"}, {"Export", "writeData"},
  {"ExportString", "formatData"}, {"ExpressionSize", "expressionSize"}, {"Extract", "extract"},
  {"Factor", "factor"}, {"Factorial", "factorial"}, {"FindIntegerNullVector", "findIntegerNullVector"},
  {"FindMaximum", "findMaximum"}, {"FindMinimum", "findMinimum"}, {"FindRoot", "findRoot"},
  {"First", "first"}, {"Flatten", "flatten"}, {"Floor", "floor"}, {"Fold", "fold"},
  {"FractionalPart", "fractionalPart"}, {"FreeQ", "freeQ"}, {"FresnelC", "fresnelC"},
  {"FresnelS", "fresnelS"}, {"FullSimplify", "fullSimplify"}, {"FunctionExpand", "functionExpand"},
  {"GCD", "gcd"}, {"Gamma", "gamma"}, {"GegenbauerC", "gegenbauerC"}, {"GraphicsGrid", "gridPlot"},
  {"GroebnerBasis", "groebnerBasis"}, {"HarmonicNumber", "harmonicNumber"}, {"Head", "headOf"},
  {"HermiteDecomposition", "hermiteDecomposition"}, {"HurwitzZeta", "hurwitzZeta"},
  {"Hypergeometric0F1", "hypergeometric0F1"},
  {"Hypergeometric0F1Regularized", "hypergeometric0F1Regularized"},
  {"Hypergeometric1F1", "hypergeometric1F1"},
  {"Hypergeometric1F1Regularized", "hypergeometric1F1Regularized"},
  {"Hypergeometric2F1", "hypergeometric2F1"},
  {"Hypergeometric2F1Regularized", "hypergeometric2F1Regularized"},
  {"HypergeometricPFQ", "hypergeometricPFQ"},
  {"HypergeometricPFQRegularized", "hypergeometricPFQRegularized"}, {"HypergeometricU", "hypergeometricU"},
  {"IdentityMatrix", "identity"}, {"Im", "mmaIm"}, {"Import", "readData"}, {"ImportString", "parseData"},
  {"IntegerPart", "truncate"}, {"IntegerPartitions", "integerPartitions"}, {"Integrate", "integrate"},
  {"InterpolatingPolynomial", "interpolatingPolynomial"}, {"Intersection", "intersection"},
  {"Inverse", "inverse"}, {"JacobiAmplitude", "jacobiAmplitude"}, {"JacobiCN", "jacobiCN"},
  {"JacobiDN", "jacobiDN"}, {"JacobiSN", "jacobiSN"}, {"Join", "join"}, {"Key", "keyWrap"},
  {"KeyExistsQ", "keyExistsQ"}, {"KeySelect", "keySelect"}, {"KeyValueMap", "keyValueMap"}, {"Keys", "keys"},
  {"KroneckerDelta", "delta"}, {"LCM", "lcm"}, {"Last", "last"}, {"LatticeReduce", "latticeReduce"},
  {"LeafCount", "leafCount"}, {"Length", "length"}, {"LengthWhile", "lengthWhile"}, {"Limit", "lim"},
  {"LinearSolve", "linearSolve"}, {"LinearSystemSeries", "linearSystemSeries"},
  {"LinearSystemValue", "linearSystemValue"}, {"ListLinePlot", "listPlot"}, {"ListPlot", "listPlot"},
  {"Log", "log"}, {"LogIntegral", "logIntegral"}, {"Lookup", "lookup"}, {"MapAt", "mapAt"},
  {"MapThread", "mapThread"}, {"MatchQ", "matchQ"}, {"MatrixExp", "matrixExp"}, {"MatrixForm", "="},
  {"MatrixPower", "matrixPower"}, {"MatrixRank", "matrixRank"}, {"Max", "max"}, {"MemberQ", "memberQ"},
  {"Min", "min"}, {"Mod", "mod"}, {"Most", "most"}, {"N", "N"}, {"NDSolve", "ndsolve"},
  {"NDSolveValue", "ndsolveValue"}, {"NIntegrate", "nintegrate"}, {"NSolve", "nsolve"}, {"Nest", "nest"},
  {"NestList", "nestList"}, {"Normal", "normal"}, {"NullSpace", "nullSpace"}, {"Numerator", "numerator"},
  {"NumericQ", "numericQ"}, {"O", "bigO"}, {"OddQ", "oddQ"}, {"Outer", "outer"}, {"PadLeft", "padLeft"},
  {"PadRight", "padRight"}, {"ParametricPlot", "parametricPlot"}, {"Partition", "partition"},
  {"Permutations", "permutations"}, {"Piecewise", "piecewise"}, {"Plot", "plot"}, {"Plot3D", "plot3d"},
  {"Pochhammer", "pochhammer"}, {"PolyGamma", "polygamma"}, {"PolyLog", "polyLog"}, {"Position", "position"},
  {"PowerExpand", "powerExpand"}, {"PowerMod", "powerMod"}, {"Prepend", "prepend"}, {"Product", "product"},
  {"ProductLog", "productLog"}, {"Quotient", "quotient"}, {"Range", "range"}, {"Rationalize", "rationalize"},
  {"Re", "mmaRe"}, {"Reap", "reap"}, {"Refine", "refine"}, {"ReplacePart", "replacePart"},
  {"Residue", "residue"}, {"Rest", "rest"}, {"Reverse", "reverse"}, {"Riffle", "riffle"},
  {"RotateLeft", "rotateLeft"}, {"RotateRight", "rotateRight"}, {"Round", "round"},
  {"RowReduce", "rowReduce"}, {"Sec", "sec"}, {"Sech", "sech"}, {"Series", "series"},
  {"SeriesCoefficient", "seriesCoefficientAt"}, {"Show", "overlayPlot"}, {"Sign", "sign"},
  {"Signature", "signature"}, {"Simplify", "simplify"}, {"Sin", "sin"}, {"SinIntegral", "sinIntegral"},
  {"Sinh", "sinh"}, {"SinhIntegral", "sinhIntegral"}, {"Solve", "solve"}, {"Sort", "sort"}, {"Sow", "sow"},
  {"Span", "span"}, {"SparseArray", "sparseArray"}, {"Sqrt", "sqrt"}, {"StieltjesGamma", "stieltjesGamma"},
  {"StringJoin", "stringJoin"}, {"StringLength", "stringLength"}, {"StringReplace", "stringReplace"},
  {"StringRiffle", "stringRiffle"}, {"Subsets", "subsets"}, {"Sum", "sum"}, {"Take", "take"},
  {"TakeWhile", "takeWhile"}, {"Tan", "tan"}, {"Tanh", "tanh"}, {"Thread", "thread"}, {"Timing", "timed"},
  {"ToString", "toString"}, {"Together", "together"}, {"Total", "total"}, {"Tr", "trace"},
  {"Transpose", "transpose"}, {"TrigExpand", "trigExpand"}, {"TrigReduce", "trigReduce"},
  {"TrigToExp", "trigToExp"}, {"TrueQ", "trueQ"}, {"Tuples", "tuples"}, {"Union", "union"},
  {"UnitStep", "unitStep"}, {"UnitVector", "unitVector"}, {"UnsameQ", "!="}, {"Values", "values"},
  {"Variables", "variables"}, {"WhittakerW", "whittakerW"}, {"Zeta", "zeta"}};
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
  If[StringQ[$WolfSymbStatusFile], request[<|"op" -> "configure", "status_file" -> ExpandFileName[$WolfSymbStatusFile]|>]];
  request[<|"op" -> "configure", "system_names" -> Names["System`*"]|>];   (* for WXF replies: which names are System *)
  pong["output"]];

(* ---------------------------------------------------------------- eta / MZV (computed in the C++ kernel) *)

$wsAliases = {"EtaSmallU", "EtaSmallUBatch", "EtaTaylorArray", "EtaLaurent", "EtaDepthPlan", "Zhukovsky", "EtaCheck", "ZetaCheck", "ZetaN", "ZetaReduceAll", "Stats", "SetMaxWeight", "EtaLargeU", "EtaN", "EtaCanonical", "EtaShift", "EtaDiff", "EtaSigma", "EtaAnalyticSplit", "EtaHalfShiftR", "ZetaReduce", "ZetaBasis", "EtaReflect", "ToZetaSV", "FromZetaSV", "ZetaSVN", "SingleValuedQ", "ZetaDerivative", "ZetaCoaction", "FAlphabet", "FromFAlphabet"};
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
  TrueQ[r["ok"]], mzvMap[withPath[ToExpression[r["output"], InputForm]], o],
  True, etaFailure[r["error"], o]];
etaCall[assoc_Association, o_Association : Association[$etaOptions]] := With[{f = failed[Values[assoc]]},
  If[f =!= None, f, etaAnswer[request[Join[assoc, etaFields[o]]], o]]];
(* replies are read with WolfSymb` visible (last), also when the package was loaded inside Block[{$ContextPath}, ...] *)
SetAttributes[withPath, HoldAll];
withPath[e_] := Block[{$ContextPath = If[MemberQ[$ContextPath, "WolfSymb`"], $ContextPath, Append[$ContextPath, "WolfSymb`"]]}, e];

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
  laurentAssoc[etaCall[<|"op" -> "eta_laurent", "expr" -> exprText[expr], "order" -> n, "var" -> exprText[u]|>, o], o]];
WolfSymbEtaDepthPlan[expr_, n_Integer, u_Symbol : Global`u, opts : OptionsPattern[]] :=
  etaCall[<|"op" -> "eta_plan", "expr" -> exprText[expr], "order" -> n, "var" -> exprText[u]|>, etaOpts[WolfSymbEtaDepthPlan, {opts}]];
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
(* ---------------------------------------------------------------- multiloop tools (C++: cpp/ibp, symbols, intersection, de) *)

hep[fn_String, args_Association] := etaCall[<|"op" -> "hep", "fn" -> fn, "args" -> If[StringStartsQ[fn, "svg_"] &&
    AnyTrue[Select[Flatten[Values[args]], StringQ], StringContainsQ["svgVec"]], Append[args, "packed" -> True], args]|>];
txt[l_List] := exprText /@ l;
txtM[m_List] := Map[exprText, m, {2}];
kinTriples[ext_List, kin_List] := Module[{pos = AssociationThread[ext -> Range[0, Length[ext] - 1]], pair},
  pair[x_^2] := {pos[x], pos[x]};
  pair[x_ y_] /; KeyExistsQ[pos, x] && KeyExistsQ[pos, y] := Sort[{pos[x], pos[y]}];
  pair[{x_, y_}] := Sort[{pos[x], pos[y]}];
  ({Sequence @@ pair[#[[1]]], exprText[#[[2]]]} &) /@ kin];
family[loop_, ext_, props_, kin_] := <|"loop" -> txt[loop], "external" -> txt[ext], "propagators" -> txt[props],
  "kinematics" -> kinTriples[ext, kin]|>;
Options[WSIBPReduce] = {"Dimension" -> Global`d, "MaxDots" -> -1, "MaxNumerator" -> -1, "Threads" -> 0, "Symmetries" -> 2, "SyzygyDegree" -> 0, "Laporta" -> True};
WSIBPReduce[loop_List, ext_List, props_List, kin_List, targets : {{__Integer} ..}, OptionsPattern[]] :=
  hep["ibp_reduce", Join[family[loop, ext, props, kin], <|"targets" -> targets, "d" -> exprText[OptionValue["Dimension"]],
    "max_dots" -> OptionValue["MaxDots"], "max_numerator" -> OptionValue["MaxNumerator"], "threads" -> OptionValue["Threads"],
    "symmetries" -> OptionValue["Symmetries"], "syzygy_degree" -> OptionValue["SyzygyDegree"],
    "laporta" -> TrueQ[OptionValue["Laporta"]]|>]];
WSIBPReduce[loop_List, ext_List, props_List, kin_List, target : {__Integer}, opts : OptionsPattern[]] :=
  WSIBPReduce[loop, ext, props, kin, {target}, opts];
WSSectorZeroQ[loop_List, ext_List, props_List, kin_List, sector : {__Integer}] :=
  hep["ibp_sector_zero", Append[family[loop, ext, props, kin], "mask" -> Total[MapIndexed[If[#1 > 0, 2^(#2[[1]] - 1), 0] &, sector]]]];
WSSymanzik[loop_List, ext_List, props_List, kin_List, x_List] := hep["ibp_symanzik", Append[family[loop, ext, props, kin], "x" -> txt[x]]];

Options[WSSymbol] = {"KeepConstants" -> False};
WSSymbol[e_, OptionsPattern[]] := hep["symbol", <|"expr" -> exprText[e], "keep_constants" -> TrueQ[OptionValue["KeepConstants"]]|>];
WSAlphabet[s_] := hep["alphabet", <|"expr" -> exprText[s]|>];
WSIntegrabilityFailures[s_] := hep["integrability_failures", <|"expr" -> exprText[s]|>];
WSIntegrableQ[s_] := Replace[WSIntegrabilityFailures[s], {l_List :> l === {}}];
WSSymbolD[s_, x_] := hep["symbol_derivative", <|"expr" -> exprText[s], "x" -> exprText[x]|>];
WSLastEntries[s_] := hep["last_entries", <|"expr" -> exprText[s]|>];
WSSymbolShuffle[a_, b_] := hep["symbol_shuffle", <|"a" -> exprText[a], "b" -> exprText[b]|>];
Options[WSIntegrableDimensions] = Options[WSIntegrableBasis] = {"LastEntries" -> {}, "Steinmann" -> {}, "Adjacency" -> {}};
symbolSpace[letters_, w_, first_, opts_] := <|"letters" -> txt[letters], "weight" -> w, "first" -> txt[first],
  "last" -> txt[OptionValue[WSIntegrableDimensions, opts, "LastEntries"]],
  "steinmann" -> txtM[OptionValue[WSIntegrableDimensions, opts, "Steinmann"]],
  "adjacency" -> txtM[OptionValue[WSIntegrableDimensions, opts, "Adjacency"]]|>;
WSIntegrableDimensions[letters_List, w_Integer, first_List : {}, opts : OptionsPattern[]] :=
  hep["integrable_dimensions", symbolSpace[letters, w, first, {opts}]];
WSCoaction[f_] := hep["coaction", <|"expr" -> exprText[f]|>];
WSCoaction[f_, k_Integer] := hep["coaction", <|"expr" -> exprText[f], "right_weight" -> k|>];
WSLiftSymbol[s_, vars_List] := hep["lift_symbol", <|"expr" -> exprText[s], "vars" -> txt[vars]|>];
WSLiftSymbol[s_, x_Symbol] := WSLiftSymbol[s, {x}];
WSIntegrableBasis[letters_List, w_Integer, first_List : {}, opts : OptionsPattern[]] :=
  hep["integrable_basis", symbolSpace[letters, w, first, {opts}]];

WSTwistedDlog[u_, z_] := hep["twisted_dlog", <|"u" -> exprText[u], "z" -> exprText[z]|>];
WSIntersectionNumber[w_, l_, r_, z_] := hep["intersection_number", <|"omega" -> exprText[w], "left" -> exprText[l], "right" -> exprText[r], "z" -> exprText[z]|>];
WSIntersectionMatrix[w_, l_List, r_List, z_] := hep["intersection_matrix", <|"omega" -> exprText[w], "left" -> txt[l], "right" -> txt[r], "z" -> exprText[z]|>];
WSIntersectionNumber2[u_, l_, r_, {z1_, z2_}, {il_List, ir_List}] := hep["intersection_number_2", <|"u" -> exprText[u],
  "left" -> exprText[l], "right" -> exprText[r], "z1" -> exprText[z1], "z2" -> exprText[z2], "inner_left" -> txt[il], "inner_right" -> txt[ir]|>];
WSDecompose2[u_, phi_, l_List, r_List, {z1_, z2_}, {il_List, ir_List}] := hep["decompose_2", <|"u" -> exprText[u],
  "phi" -> exprText[phi], "left" -> txt[l], "right" -> txt[r], "z1" -> exprText[z1], "z2" -> exprText[z2], "inner_left" -> txt[il], "inner_right" -> txt[ir]|>];
WSDecompose[w_, phi_, l_List, r_List, z_] := hep["decompose", <|"omega" -> exprText[w], "phi" -> exprText[phi], "left" -> txt[l], "right" -> txt[r], "z" -> exprText[z]|>];
WSConnectionMatrix[u_, l_List, r_List, z_, x_] := hep["connection_matrix", <|"u" -> exprText[u], "left" -> txt[l], "right" -> txt[r], "z" -> exprText[z], "x" -> exprText[x]|>];
WSCountMasters[w_, z_] := hep["count_masters", <|"omega" -> exprText[w], "z" -> exprText[z]|>];

WSGaugeTransform[A_List, T_List, x_] := hep["gauge_transform", <|"A" -> txtM[A], "T" -> txtM[T], "x" -> exprText[x]|>];
WSSingularPoints[A_List, x_] := hep["singular_points", <|"A" -> txtM[A], "x" -> exprText[x]|>];
WSFuchsianQ[A_List, x_] := TrueQ[hep["is_fuchsian", <|"A" -> txtM[A], "x" -> exprText[x]|>]];
WSEpsilonFormQ[A_List, eps_] := TrueQ[hep["is_epsilon_form", <|"A" -> txtM[A], "eps" -> exprText[eps]|>]];
WSEpsilonFactor[A_List, x_, eps_] := hep["epsilon_factor", <|"A" -> txtM[A], "x" -> exprText[x], "eps" -> exprText[eps]|>];
WSSolveCanonical[A_List, x_, eps_, boundary_List, n_Integer] :=
  hep["solve_canonical", <|"A" -> txtM[A], "x" -> exprText[x], "eps" -> exprText[eps], "boundary" -> txtM[boundary], "order" -> n|>];

WSFuchsify[A_List, x_] := hep["fuchsify", <|"A" -> txtM[A], "x" -> exprText[x]|>];
WSNormalize[A_List, x_, eps_] := hep["normalize", <|"A" -> txtM[A], "x" -> exprText[x], "eps" -> exprText[eps]|>];
WSEpsilonForm[A_List, x_, eps_] := hep["epsilon_form", <|"A" -> txtM[A], "x" -> exprText[x], "eps" -> exprText[eps]|>];
WSBalance[P_List, x1_, x2_, x_] := hep["balance", <|"P" -> txtM[P], "x1" -> exprText[x1], "x2" -> exprText[x2], "x" -> exprText[x]|>];

Options[WSTransport] = {"Digits" -> 30, "Initial" -> {}};
WSTransport[A_List, x_List, path_List, OptionsPattern[]] :=
  hep["transport", <|"A" -> (txtM /@ A), "vars" -> txt[x], "path" -> (txt /@ path), "initial" -> txtM[OptionValue["Initial"]], "digits" -> OptionValue["Digits"]|>];
WSTransport[A_List, x_, path_List, opts : OptionsPattern[]] := WSTransport[{A}, {x}, List /@ path, opts];

WSBlockTriangular[A_List] := hep["block_triangular", <|"A" -> txtM[A]|>];

WSHPLShuffle[e_] := hep["hpl_shuffle", <|"expr" -> exprText[e]|>];
WSHPLAtOne[w : {___Integer}] := hep["hpl_at_one", <|"word" -> w|>];
WSHPLTransform[w : {___Integer}, x_, kind_String] := hep["hpl_transform", <|"word" -> w, "x" -> exprText[x], "kind" -> kind|>];
WSHPLSeries[w : {___Integer}, x_, n_Integer] := hep["hpl_series", <|"word" -> w, "x" -> exprText[x], "order" -> n|>];
Options[WSGraphPolynomial] = {"Variables" -> Automatic};
gVars[o_] := Replace[o, {Automatic -> {}, l_List :> txt[l]}];
WSGraphPolynomial[edges_List, o : OptionsPattern[]] := hep["graph_polynomial", <|"edges" -> edges, "x" -> gVars[OptionValue["Variables"]]|>];
Options[WSSecondPolynomial] = {"Variables" -> Automatic, "Momenta" -> {}, "Kinematics" -> {}, "Masses" -> {}};
WSSecondPolynomial[edges_List, o : OptionsPattern[]] := hep["second_polynomial", <|"edges" -> edges, "x" -> gVars[OptionValue["Variables"]],
  "momenta" -> ({#[[1]], exprText[#[[2]]]} & /@ OptionValue["Momenta"]), "kinematics" -> ({exprText[#[[1]]], exprText[#[[2]]]} & /@ OptionValue["Kinematics"]),
  "masses" -> txt[OptionValue["Masses"]]|>];
Options[WSForestPolynomial] = {"Variables" -> Automatic};
WSForestPolynomial[edges_List, parts_List, o : OptionsPattern[]] := hep["forest_polynomial", <|"edges" -> edges, "parts" -> parts, "x" -> gVars[OptionValue["Variables"]]|>];
Options[WSPolynomialReduction] = {"Fubini" -> True, "MaxSize" -> -1};
WSPolynomialReduction[polys_List, vars_List, o : OptionsPattern[]] := hep["polynomial_reduction", <|"polys" -> txt[polys], "vars" -> txt[vars],
  "fubini" -> TrueQ[OptionValue["Fubini"]], "max_size" -> OptionValue["MaxSize"]|>];
WSLinearReducibleOrders[polys_List, vars_List, n_Integer : 1] := hep["linear_reducible_orders", <|"polys" -> txt[polys], "vars" -> txt[vars], "limit" -> n|>];
WSLyndonDecompose[e_, order_List : {}] := hep["lyndon_decompose", <|"expr" -> exprText[e], "order" -> txt[order]|>];
WSExtractZeroes[e_] := hep["extract_zeros", <|"expr" -> exprText[e]|>];
WSGToClassical[e_] := hep["to_classical", <|"expr" -> exprText[e]|>];
WSSymbolProductProjector[e_] := hep["symbol_projector", <|"expr" -> exprText[e]|>];
WSSymbolAntipode[e_] := hep["symbol_antipode", <|"expr" -> exprText[e]|>];
WSSymbolCobracket[e_, p_Integer] := hep["symbol_cobracket", <|"expr" -> exprText[e], "p" -> p|>];
WSClassicalQ[e_] := hep["classical_q", <|"expr" -> exprText[e]|>];
Options[WSHyperInt] = {"Keep" -> {}, "Order" -> "Given", "AllowDivergent" -> False};
WSHyperInt[f_, vars_List, o : OptionsPattern[]] := hep["hyperint", <|"expr" -> exprText[f], "vars" -> txt[vars], "keep" -> txt[OptionValue["Keep"]],
  "order" -> ToLowerCase[ToString[OptionValue["Order"]]], "allow_divergent" -> TrueQ[OptionValue["AllowDivergent"]]|>];
Options[WSHyperIntEps] = {"Keep" -> {}, "Order" -> "Auto"};
WSHyperIntEps[f_, vars_List, {eps_, 0, n_Integer}, o : OptionsPattern[]] := hep["hyperint_eps", <|"expr" -> exprText[f], "vars" -> txt[vars],
  "eps" -> exprText[eps], "order" -> n, "keep" -> txt[OptionValue["Keep"]], "var_order" -> ToLowerCase[ToString[OptionValue["Order"]]]|>];
WSFindDivergences[f_, vars_List, eps_] := hep["find_divergences", <|"expr" -> exprText[f], "vars" -> txt[vars], "eps" -> exprText[eps]|>];
WSDimReg[f_, vars_List, eps_] := hep["dimreg", <|"expr" -> exprText[f], "vars" -> txt[vars], "eps" -> exprText[eps]|>];
Options[WSFeynmanIntegral] = {"Momenta" -> {}, "Kinematics" -> {}, "Masses" -> {}, "Powers" -> {}, "Dimension" -> Automatic, "Normalization" -> Automatic};
WSFeynmanIntegral[edges_List, {eps_, 0, n_Integer}, o : OptionsPattern[]] := hep["feynman_integral", <|"edges" -> edges, "eps" -> exprText[eps], "order" -> n,
  "momenta" -> ({#[[1]], exprText[#[[2]]]} & /@ OptionValue["Momenta"]), "kinematics" -> ({exprText[#[[1]]], exprText[#[[2]]]} & /@ OptionValue["Kinematics"]),
  "masses" -> txt[OptionValue["Masses"]], "powers" -> txt[OptionValue["Powers"]], "dim" -> exprText[Replace[OptionValue["Dimension"], Automatic -> 4 - 2 eps]],
  "normalization" -> exprText[Replace[OptionValue["Normalization"], Automatic :> Exp[(Length[edges] - Length[Union[Flatten[edges]]] + 1) eps EulerGamma]]]|>];
WSFibrationBasis[e_, vars_List] := hep["fibration_basis", <|"expr" -> exprText[e], "vars" -> txt[vars]|>];
WSGPrimitive[e_, x_] := hep["primitive", <|"expr" -> exprText[e], "x" -> exprText[x]|>];
WSGSeries[e_, x_, n_Integer] := hep["g_series", <|"expr" -> exprText[e], "x" -> exprText[x], "order" -> n|>];
WSGToLi[e_] := hep["g_to_li", <|"expr" -> exprText[e]|>];
WSLiToG[e_] := hep["li_to_g", <|"expr" -> exprText[e]|>];
WSCoproduct[e_, parts : {__Integer}] := hep["coproduct", <|"expr" -> exprText[e], "parts" -> parts|>];
SetAttributes[WolfSymbCitations, HoldFirst];
WolfSymbCitations[] := hep["cite_used", <||>];
WolfSymbCitations[expr_] := Module[{id = hep["cite_begin", <||>], r, keys},
  r = expr;
  keys = hep["cite_end", <|"id" -> id|>];
  <|"Result" -> r, "Keys" -> keys, "BibTeX" -> hep["cite_bibtex", <|"keys" -> keys|>]|>];
WolfSymbBibTeX[] := hep["cite_bibtex", <||>];
WolfSymbBibTeX[keys : {___String}] := hep["cite_bibtex", <|"keys" -> keys|>];
WolfSymbCitationsReset[] := hep["cite_reset", <||>];
WolfSymbRegisterCitations[bib_String] := hep["cite_register", <|"bibtex" -> bib|>];
WolfSymbCite[key_String] := hep["cite_use", <|"key" -> key|>];
svOpts = {"Convention" -> "H", "Conjugate" -> Automatic};
svArgs[o_] := <|"convention" -> OptionValue[svOpts, o, "Convention"],
  "zbar" -> Replace[OptionValue[svOpts, o, "Conjugate"], {Automatic -> "", zb_ :> exprText[zb]}]|>;
Options[WSSVHPL] = svOpts;
WSSVHPL[w : {___Integer}, z_, o : OptionsPattern[]] := hep["svhpl", Join[<|"word" -> w, "z" -> exprText[z]|>, svArgs[{o}]]];
Options[WSSVReduce] = svOpts;
WSSVReduce[e_, z_, o : OptionsPattern[]] := hep["sv_reduce", Join[<|"expr" -> exprText[e], "z" -> exprText[z]|>, svArgs[{o}]]];
Options[WSSVCoefficients] = svOpts;
WSSVCoefficients[e_, z_, o : OptionsPattern[]] := hep["sv_coefficients", Join[<|"expr" -> exprText[e], "z" -> exprText[z]|>, svArgs[{o}]]];
Options[WSSVSingleValuedQ] = svOpts;
WSSVSingleValuedQ[e_, z_, o : OptionsPattern[]] := hep["sv_single_valued", Join[<|"expr" -> exprText[e], "z" -> exprText[z]|>, svArgs[{o}]]];
WSSVShuffle[e_] := hep["svg_shuffle", <|"expr" -> exprText[e]|>];
Options[WSSVTransform] = svOpts;
WSSVTransform[w : {___Integer}, z_, kind_String, o : OptionsPattern[]] :=
  hep["sv_transform", Join[<|"word" -> w, "z" -> exprText[z], "kind" -> kind|>, svArgs[{o}]]];
Options[WSSVConjugate] = svOpts;
WSSVConjugate[w : {___Integer}, z_, o : OptionsPattern[]] := WSSVTransform[w, z, "conj", o];
Options[WSSVTransformTable] = svOpts;
WSSVTransformTable[w : {___Integer}, kind_String, o : OptionsPattern[]] := hep["sv_transform_table", Join[<|"word" -> w, "kind" -> kind|>, svArgs[{o}]]];
Options[WSSVRewrite] = svOpts;
WSSVRewrite[e_, z_, o : OptionsPattern[]] := hep["sv_rewrite", Join[<|"expr" -> exprText[e], "z" -> exprText[z]|>, svArgs[{o}]]];
Options[WSSVAtOne] = {"Convention" -> "H", "Basis" -> "MZV"};
WSSVAtOne[w : {___Integer}, o : OptionsPattern[]] := hep["sv_at_one", <|"word" -> w, "convention" -> OptionValue["Convention"],
  "basis" -> If[OptionValue["Basis"] === "zetaSV" || OptionValue["Basis"] === "ZetaSV", "zetaSV", "mzv"]|>];
Options[WSSVExpansionAtZero] = svOpts;
WSSVExpansionAtZero[w : {___Integer}, o : OptionsPattern[]] := hep["sv_expansion_at_zero", Join[<|"word" -> w|>, svArgs[{o}]]];
Options[WSSVSeries] = Append[svOpts, "Log" -> Automatic];
WSSVSeries[w : {___Integer}, z_, point_, o : OptionsPattern[]] := hep["sv_series", Join[<|"word" -> w, "z" -> exprText[z],
  "point" -> Switch[point, 0, "0", 1, "1", Infinity | DirectedInfinity[_], "inf", _, ToString[point]],
  "L" -> Replace[OptionValue["Log"], {Automatic -> "L", l_ :> exprText[l]}]|>, svArgs[FilterRules[{o}, svOpts]]]];
Options[WSSVDiagonal] = Append[svOpts, "Log" -> Automatic];
WSSVDiagonal[w : {___Integer}, n_, o : OptionsPattern[]] := hep["sv_diagonal", Join[<|"word" -> w, "n" -> exprText[n],
  "L" -> Replace[OptionValue["Log"], {Automatic -> "L", l_ :> exprText[l]}]|>, svArgs[FilterRules[{o}, svOpts]]]];
Options[WSSVD] = svOpts;
WSSVD[e_, z_, o : OptionsPattern[]] := hep["sv_dz", Join[<|"expr" -> exprText[e], "z" -> exprText[z]|>, svArgs[{o}]]];
Options[WSSVDBar] = svOpts;
WSSVDBar[e_, z_, o : OptionsPattern[]] := hep["sv_dzbar", Join[<|"expr" -> exprText[e], "z" -> exprText[z]|>, svArgs[{o}]]];
svgZb[o___] := Replace[OptionValue[{"Conjugate" -> Automatic, "Log" -> Automatic}, {o}, "Conjugate"], {Automatic -> "", zb_ :> exprText[zb]}];
svgPoint[c_] := Switch[c, Infinity | DirectedInfinity[_], "inf", _, exprText[c]];
Options[WSSVGExpand] = {"Conjugate" -> Automatic};
WSSVGExpand[e_, o : OptionsPattern[]] := hep["svg_expand", <|"expr" -> exprText[e], "zbar" -> svgZb[o]|>];
Options[WSSVGD] = {"Conjugate" -> Automatic};
WSSVGD[e_, z_, o : OptionsPattern[]] := hep["svg_dz", <|"expr" -> exprText[e], "z" -> exprText[z], "zbar" -> svgZb[o]|>];
Options[WSSVGDBar] = {"Conjugate" -> Automatic};
WSSVGDBar[e_, z_, o : OptionsPattern[]] := hep["svg_dzbar", <|"expr" -> exprText[e], "z" -> exprText[z], "zbar" -> svgZb[o]|>];
Options[WSSVGConjugate] = {"Conjugate" -> Automatic};
WSSVGConjugate[e_, z_, o : OptionsPattern[]] := hep["svg_conjugate", <|"expr" -> exprText[e], "z" -> exprText[z], "zbar" -> svgZb[o]|>];
WSSVGShift[e_, z_, c_] := hep["svg_shift", <|"expr" -> exprText[e], "z" -> exprText[z], "point" -> svgPoint[c]|>];
Options[WSSVGSeries] = {"Conjugate" -> Automatic, "Log" -> Automatic};
WSSVGSeries[e_, {z_, c_, n_Integer}, o : OptionsPattern[]] := hep["svg_series", <|"expr" -> exprText[e], "z" -> exprText[z], "point" -> svgPoint[c], "order" -> n,
  "L" -> Replace[OptionValue["Log"], {Automatic -> "L", l_ :> exprText[l]}], "zbar" -> svgZb[o]|>];
Options[WSSVGIntegrate] = {"Conjugate" -> Automatic};
WSSVGIntegrate[e_, Conjugate[z_], o : OptionsPattern[]] := hep["svg_integrate", <|"expr" -> exprText[e], "z" -> exprText[z], "wrt" -> "zbar", "zbar" -> svgZb[o]|>];
WSSVGIntegrate[e_, z_Symbol, o : OptionsPattern[]] := hep["svg_integrate", <|"expr" -> exprText[e], "z" -> exprText[z], "wrt" -> "z", "zbar" -> svgZb[o]|>];
Options[WSGraphicalFunction] = {"Conjugate" -> Automatic};
WSGraphicalFunction[edges : {{_, _} ..}, z_, o : OptionsPattern[]] := hep["graphical_function", <|"edges" -> Map[If[# === z, "z", ToString[#]] &, edges, {2}], "z" -> exprText[z], "zbar" -> svgZb[o]|>];
Options[WSGraphicalAppend] = {"Conjugate" -> Automatic};
WSGraphicalAppend[f_, z_, o : OptionsPattern[]] := hep["graphical_append", <|"expr" -> exprText[f], "z" -> exprText[z], "zbar" -> svgZb[o]|>];
WSPhi4Period[edges : {{_Integer, _Integer} ..}] := hep["phi4_period", <|"edges" -> edges|>];
Options[WSSVGPlaneIntegral] = {"Conjugate" -> Automatic, "Regularization" -> None, "Coefficients" -> False, "CutoffRadii" -> <||>, "LogCutoffRadii" -> <||>};
SVLog[u_, 0] := SVG[{0}, u];
SVLog[u_, a : 1 | -1] := SVG[{a}, u];
SVLog[u_, a_] := SVG[{a}, u] + SVG[{0}, a];
svgLogR2[r_] := 2 PowerExpand[Log[r]] /. Log[Abs[x_]] :> SVG[{0}, x]/2;
svgRadii[r_, k_] := Join[KeyValueMap[{svgPoint[#1], exprText[svgLogR2[#2]]} &, Association[r]], KeyValueMap[{svgPoint[#1], exprText[#2]} &, Association[k]]];
svgCoeffs[c_] := Switch[c, "PerPoint", "points", _, TrueQ[c]];
svgReg[r_] := Replace[r, {None | Automatic -> "", _ :> ToString[r]}];
WSSVGPlaneIntegral[e_, z_, OptionsPattern[]] := hep["svg_plane_integral", <|"expr" -> exprText[e], "z" -> exprText[z],
  "zbar" -> Replace[OptionValue["Conjugate"], {Automatic -> "", zb_ :> exprText[zb]}],
  "regularization" -> svgReg[OptionValue["Regularization"]], "coefficients" -> svgCoeffs[OptionValue["Coefficients"]],
  "log_radii" -> svgRadii[OptionValue["CutoffRadii"], OptionValue["LogCutoffRadii"]]|>];
Options[WSSVGPlaneIntegralSV] = Append[Options[WSSVGPlaneIntegral], "ExternalConjugate" -> Automatic];
WSSVGPlaneIntegralSV[e_, u_, z_, OptionsPattern[]] := hep["svg_plane_integral", <|"expr" -> exprText[e], "z" -> exprText[u], "external" -> exprText[z],
  "zbar" -> Replace[OptionValue["Conjugate"], {Automatic -> "", zb_ :> exprText[zb]}],
  "external_bar" -> Replace[OptionValue["ExternalConjugate"], {Automatic -> "", zb_ :> exprText[zb]}],
  "regularization" -> svgReg[OptionValue["Regularization"]], "coefficients" -> svgCoeffs[OptionValue["Coefficients"]],
  "log_radii" -> svgRadii[OptionValue["CutoffRadii"], OptionValue["LogCutoffRadii"]]|>];
Options[WSSVGFibration] = {"Conjugate" -> Automatic};
WSSVGFibration[e_, z_, o : OptionsPattern[]] := hep["svg_fibration", <|"expr" -> exprText[e], "z" -> exprText[z], "zbar" -> svgZb[o]|>];
svgExt[x_] := Replace[x, {Automatic | None -> "", z_ :> exprText[z]}];
Options[WSSVGConvolveLog] = {"Conjugate" -> Automatic, "CutoffRadii" -> <||>, "LogCutoffRadii" -> <||>, "External" -> Automatic};
WSSVGConvolveLog[rho_, v_, u_, OptionsPattern[]] := hep["svg_convolve_log", <|"expr" -> exprText[rho], "z" -> exprText[v], "u" -> exprText[u],
  "zbar" -> Replace[OptionValue["Conjugate"], {Automatic -> "", zb_ :> exprText[zb]}], "external" -> svgExt[OptionValue["External"]],
  "log_radii" -> svgRadii[OptionValue["CutoffRadii"], OptionValue["LogCutoffRadii"]]|>];
Options[WSSVGRegularValue] = {"Conjugate" -> Automatic, "External" -> Automatic};
WSSVGRegularValue[e_, u_, a_, OptionsPattern[]] := hep["svg_regular_value", <|"expr" -> exprText[e], "z" -> exprText[u], "point" -> svgPoint[a],
  "zbar" -> Replace[OptionValue["Conjugate"], {Automatic -> "", zb_ :> exprText[zb]}], "external" -> svgExt[OptionValue["External"]]|>];
WSSVGProduct[fs__] := hep["svg_product", <|"expr" -> "0", "factors" -> txt[{fs}]|>];
WSSVGWeight[e_] := hep["svg_weight", <|"expr" -> exprText[e]|>];
WSSVGPack[e_] := hep["svg_pack", <|"expr" -> exprText[e]|>];
WSSVGUnpack[e_] := hep["svg_unpack", <|"expr" -> exprText[e]|>];
WSSVGRelease[] := hep["svg_release", <|"expr" -> "0"|>];
WSSVGRelease[v__SVGVector] := hep["svg_release", <|"expr" -> "0", "ids" -> {v}[[All, 1]]|>];
SVGVector /: Normal[v_SVGVector] := WSSVGUnpack[v];
WSSVMap[e_] := hep["svg_map", <|"expr" -> exprText[e]|>];
WSSVWordOrbit[w : {___Integer}] := hep["sv_word_orbit", <|"word" -> w|>];
WSSVCanonicalWord[w : {___Integer}] := hep["sv_canonical_word", <|"word" -> w|>];
Options[WSKNShift] = svOpts;
WSKNShift[f_, z_, {s_, t_}, kind_String : "z", o : OptionsPattern[]] := hep["kn_shift",
  Join[<|"expr" -> exprText[f], "z" -> exprText[z], "s" -> exprText[s], "t" -> exprText[t], "kind" -> kind|>, svArgs[{o}]]];
Options[WSKNCrossing] = svOpts;
WSKNCrossing[f_, z_, {s_, t_}, kind_String, o : OptionsPattern[]] := hep["kn_crossing",
  Join[<|"expr" -> exprText[f], "z" -> exprText[z], "s" -> exprText[s], "t" -> exprText[t], "kind" -> kind|>, svArgs[{o}]]];
Options[WSKNSymmetrize] = svOpts;
WSKNSymmetrize[f_, z_, o : OptionsPattern[]] := hep["kn_symmetrize", Join[<|"expr" -> exprText[f], "z" -> exprText[z]|>, svArgs[{o}]]];
WSHPLCoefficient[w : {___Integer}, n_] := hep["hpl_coefficient", <|"word" -> w, "n" -> exprText[n]|>];
WSZSumGenerating[b : {___Integer}, x_] := hep["zsum_generating", <|"b" -> b, "x" -> exprText[x]|>];
WSZSumStuffle[e_] := hep["zsum_stuffle", <|"expr" -> exprText[e]|>];
ssumParity[p_] := Switch[ToLowerCase[ToString[p]], "odd", "odd", _, "even"];
Options[WSSSumSeries] = {"Parity" -> "Even"};
WSSSumSeries[e_, {n_, n0_, k_Integer}, OptionsPattern[]] := With[{r = hep["ssum_series", <|"expr" -> exprText[e], "n" -> exprText[n],
    "point" -> svgPoint[n0], "order" -> k, "parity" -> ssumParity[OptionValue["Parity"]]|>]}, If[FailureQ[r] || r === $Failed, r, r + O[n, n0]^(k + 1)]];
WSSSumContinue[e_, n_, p_ : "Even"] := hep["ssum_continue", <|"expr" -> exprText[e], "n" -> exprText[n], "parity" -> ssumParity[p]|>];
WSSSumMellin[a : {___Integer}, x_] := hep["ssum_mellin", <|"a" -> a, "x" -> exprText[x]|>];
WSSSumStuffle[e_] := hep["ssum_stuffle", <|"expr" -> exprText[e]|>];
WSSSumD[e_, n_] := hep["ssum_diff", <|"expr" -> exprText[e], "n" -> exprText[n]|>];
WSZSumToSSum[e_] := hep["zsum_to_ssum", <|"expr" -> exprText[e]|>];
WSZetaReg[n_Integer, b : {___Integer}, eps_] := hep["zeta_reg", <|"n" -> n, "b" -> b, "eps" -> exprText[eps]|>];
(* numerics of the first-class heads go through the kernel (Arb) *)
svN[f_, p_] := With[{d = If[p === MachinePrecision, 17, Ceiling[p]]},
  With[{v = hep["sv_n", <|"expr" -> exprText[f /. x_?InexactNumberQ :> Rationalize[x, 0]], "digits" -> d + 6|>]}, If[NumericQ[v], N[v, p], v]]];
SSum /: N[f : SSum[{___Integer}, n_?NumericQ], {p_, _}] := svN[f, p];
SSumEven /: N[f : SSumEven[{___Integer}, n_?NumericQ], {p_, _}] := svN[f, p];
SSumOdd /: N[f : SSumOdd[{___Integer}, n_?NumericQ], {p_, _}] := svN[f, p];
SVHPL /: N[f : SVHPL[{___Integer}, z_?NumericQ], {p_, _}] := svN[f, p];
SVG /: N[f : SVG[{___?NumericQ}, z_?NumericQ], {p_, _}] := svN[f, p];

(* WS aliases of the eta/MZV functions: WSEtaSmallU = WolfSymbEtaSmallU, ... (same options) *)
Scan[Function[name, With[{ws = Symbol["WolfSymb`WS" <> name], long = Symbol["WolfSymb`WolfSymb" <> name]},
    ws[args___] := long[args];
    Options[ws] = Options[long];
    MessageName[ws, "usage"] = "WS" <> name <> "[...] is WolfSymb" <> name <> "[...]: " <> MessageName[long, "usage"]]],
  $wsAliases];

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
(* a Failure (or $Failed) in an argument: the wrapper returns it instead of sending it *)
failed[e_] := FirstCase[{e}, _Failure | $Failed, None, {0, Infinity}];
(* Symbols that WolfSymb would read as something else (Greek names are the Greek letters, pi, true, false, inf ...) or cannot read
   (Module variables, other contexts, letters that are not ASCII) travel as wsSym<hexadecimal code of the full name> and come back
   as the same symbol. Function heads keep their names: eta[u, 2], gamma[x] are WolfSymb functions. *)
$greek = {"alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta", "iota", "kappa", "lambda", "mu", "nu", "xi", "omicron", "rho", "sigma",
  "tau", "upsilon", "phi", "chi", "psi", "omega"};
$greek = Join[$greek, Capitalize /@ $greek];
$ownMeaning = {"pi", "true", "false", "inf", "oo", "f2", "fWord", "zetaSV"};
$reservedNames = AssociationThread[Join[$greek, $ownMeaning] -> True];
SetAttributes[{plainName, reservedName, encodeName}, HoldAll];
plainName[s_Symbol] := MemberQ[{"System`", "WolfSymb`"}, Context[s]] || validName[s];
reservedName[s_Symbol] := KeyExistsQ[$reservedNames, SymbolName[Unevaluated[s]]] && Context[s] =!= "WolfSymb`";
encodeName[s_Symbol] := Symbol["WolfSymb`wsSym" <> StringJoin[IntegerString[ToCharacterCode[Context[s] <> SymbolName[Unevaluated[s]]], 16, 4]]];
encodeSymbols[e_] := Module[{all = DeleteDuplicates@Cases[{e}, s_Symbol :> Hold[s], Infinity, Heads -> True], bad, own},
  bad = Select[all, Function[h, Replace[h, Hold[s_] :> ! plainName[s]]]];
  own = Select[Complement[all, bad], Function[h, Replace[h, Hold[s_] :> reservedName[s]]]];
  If[bad === {} && own === {}, e,
    Replace[e, Replace[own, Hold[s_] :> (HoldPattern[s] -> encodeName[s]), {1}], {0, Infinity}] /.
      Replace[bad, Hold[s_] :> (HoldPattern[s] -> encodeName[s]), {1}]]];
decodeNames[t_String] := If[StringContainsQ[t, "wsSym"], StringReplace[t, RegularExpression["(?:WolfSymb`)?wsSym((?:[0-9a-f]{4})+)"] :>
  FromCharacterCode[FromDigits[#, 16] & /@ StringPartition["$1", 4]]], t];
decodeNames[x_] := x;
decodeReply[r_Association] := Module[{q = r},
  If[StringQ[q["output"]], q["output"] = decodeNames[q["output"]]];
  If[AssociationQ[q["error"]], q["error"] = Map[decodeNames, q["error"]]]; q];
decodeReply[r_] := r;
exprText[e_] := Which[StringQ[e], e, failed[e] =!= None, failed[e], True, StringReplace[ToString[encodeSymbols[e], InputForm], {"WolfSymb`MZV[" -> "MZV[", "Global`MZV[" -> "MZV[",
  RegularExpression["(?<![A-Za-z0-9`$])(WolfSymb`)?ZetaSV\\["] -> "zetaSV[", RegularExpression["(?<![A-Za-z0-9`$])(WolfSymb`)?FWord\\["] -> "fWord[",
  RegularExpression["(?<![A-Za-z0-9`$])(WolfSymb`)?FTwo(?![A-Za-z0-9`$])"] -> "f2",
  RegularExpression["(?<![A-Za-z0-9`$])(WolfSymb`)?SB\\["] -> "SB[",
  (* qualified names, when WolfSymb` is not on $ContextPath *)
  RegularExpression["(?<![A-Za-z0-9`$])(?:WolfSymb`)?SVGVector\\[\"([0-9n]+)\", [0-9]+\\]"] -> "svgVec$1",
  RegularExpression["(?<![A-Za-z0-9`$])WolfSymb`(?=[A-Za-z])"] -> ""}]];
WolfSymbEtaCanonical[expr_, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_canonical", "expr" -> exprText[expr], "var" -> exprText[u]|>];
WolfSymbEtaShift[expr_, delta_, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_shift", "expr" -> exprText[expr], "delta" -> exprText[delta], "var" -> exprText[u]|>];
WolfSymbEtaDiff[expr_, n_Integer : 1, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_diff", "expr" -> exprText[expr], "n" -> n, "var" -> exprText[u]|>];
WolfSymbEtaSigma[expr_, convention_String : "QSCWeakCoupling", u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_sigma", "expr" -> exprText[expr], "convention" -> convention, "var" -> exprText[u]|>];
WolfSymbEtaAnalyticSplit[expr_, lineIm_ : 0, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_analytic_split", "expr" -> exprText[expr], "line_im" -> exprText[lineIm], "var" -> exprText[u]|>];
WolfSymbEtaHalfShiftR[expr_, lineIm_ : 0, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_half_shift_R", "expr" -> exprText[expr], "line_im" -> exprText[lineIm], "var" -> exprText[u]|>];
WolfSymbZetaReduce[words : {__List}, opts : OptionsPattern[]] := With[{o = etaOpts[WolfSymbZetaReduce, {opts}],
    reg = OptionValue[WolfSymbZetaReduce, {opts}, "Regularization"], t = OptionValue[WolfSymbZetaReduce, {opts}, "T"]},
  etaCall[DeleteMissing@<|"op" -> "zeta_reduce", "words" -> words,
    "regularization" -> If[StringQ[reg], ToLowerCase[reg], Missing[]], "T" -> If[t === Automatic, Missing[], exprText[t]]|>, o]];
WolfSymbZetaReduce[word : {__Integer}, opts : OptionsPattern[]] := Replace[WolfSymbZetaReduce[{word}, opts], {r_} :> r];
WolfSymbZetaBasis[w_Integer, opts : OptionsPattern[]] := etaCall[<|"op" -> "zeta_basis", "weight" -> w|>, etaOpts[WolfSymbZetaBasis, {opts}]];
WolfSymbEtaReflect[word : {__Integer}, form_String : "minus_u", u_Symbol : Global`u, opts : OptionsPattern[]] :=
  etaCall[<|"op" -> "eta_reflect", "word" -> word, "form" -> form, "var" -> exprText[u]|>, etaOpts[WolfSymbEtaReflect, {opts}]];

WolfSymbStop[] := (If[running[], Quiet@WriteLine[$proc, "{\"op\": \"quit\"}"]; Pause[0.1]; KillProcess[$proc]]; $proc = None;);

If[!ValueQ[$WolfSymbStrict], $WolfSymbStrict = False];
If[!ValueQ[$WolfSymbHeartbeat], $WolfSymbHeartbeat = 10];
If[!ValueQ[$WolfSymbTransport], $WolfSymbTransport = Automatic];
If[!ValueQ[$WolfSymbProgressHandler], $WolfSymbProgressHandler = Automatic];
$WolfSymbProgress = <||>;
$lastStats = <||>;
$lastProfile = <||>;
If[!ValueQ[$WolfSymbStatusFile], $WolfSymbStatusFile = None];
$shown = None;

(* One request, one reply line with its id. Lines with an "event" (progress, print, the answers of cancel and
   stats) come in between; replies with another id belong to requests abandoned by an abort and are skipped.
   An abort (Alt+. or TimeConstrained) sends the session a cancel for the request; the session stops it at its
   next check and keeps its definitions and memo tables. *)
request[assoc_Association] := Module[{id, hb = $WolfSymbHeartbeat, r, done = False},
  If[!running[] && assoc["op"] =!= "ping", If[WolfSymbStart[] === $Failed, Return[$Failed]]];
  id = ++$id;
  WriteLine[$proc, ExportString[Join[assoc, <|"id" -> id|>,
    If[assoc["op"] === "eval" && NumericQ[hb] && hb > 0, <|"heartbeat" -> N[hb]|>, <||>],
    If[assoc["op"] === "eval" && $WolfSymbTransport =!= "Text",
      <|"transport" -> If[$WolfSymbTransport === "WXF", "wxf", "auto"], "wxf_min" -> 2000,
        "context" -> $Context|>, <||>]], "RawJSON", "Compact" -> True]];
  (* the cleanup runs on an abort too, which then goes on as usual (TimeConstrained still returns its failexpr);
     it must not use ExportString, which an abort in progress interrupts *)
  Internal`WithLocalSettings[Null, r = decodeReply[readReply[id]]; done = True;
    If[AssociationQ[r] && AssociationQ[r["stats"]], $lastStats = r["stats"]];
    If[AssociationQ[r] && AssociationQ[r["profile"]], $lastProfile = r["profile"]]; r,
    If[!done && running[], Quiet@WriteLine[$proc, "{\"op\": \"cancel\", \"target\": " <> ToString[id] <> "}"];
      Message[WolfSymb::aborted]]]];

readReply[id_] := Module[{line, r},
  While[True,
    line = ReadLine[$proc];
    If[!StringQ[line], If[!running[], $proc = None]; Return[$Failed, Module]];
    r = Quiet@ImportString[line, "RawJSON"];
    Which[
      !AssociationQ[r], Null,
      MemberQ[{"progress", "print"}, Lookup[r, "event", None]], event[id, r],
      r["id"] === id, Return[r, Module]]]];

event[id_, r_] := Switch[r["event"],
  "print", Print[StringDelete[r["text"], "\n" ~~ EndOfString]],
  "progress", $WolfSymbProgress = KeyDrop[r, {"event", "id", "busy", "op"}];
    Which[
      $WolfSymbProgressHandler === Automatic, If[$Notebooks && $shown =!= id, $shown = id;
        PrintTemporary[Dynamic[progressLine[WolfSymb`$WolfSymbProgress]]]],
      $WolfSymbProgressHandler =!= None, $WolfSymbProgressHandler[$WolfSymbProgress]],
  _, Null];

progressLine[a_Association] := With[{w = Lookup[a, "where", <||>]}, Row[{"WolfSymb: ", Round[Lookup[a, "elapsed", 0]], " s, ",
  Round[Lookup[a, "rss", 0]/2.^20], " MB", If[Lookup[a, "stack", {}] =!= {}, "   " <> StringRiffle[a["stack"], " \[RightGuillemet] "], ""],
  If[AssociationQ[w] && Lookup[w, "operations", {}] =!= {}, "   in " <> StringRiffle[w["operations"], " \[RightGuillemet] "], ""],
  If[AssociationQ[w] && StringQ[w["native"]], "  [" <> w["native"] <> "]", ""]}]];

(* Symbols that are not WolfSymb identifiers (Module variables x$123, other contexts) travel under
   temporary names and are mapped back. *)
validName[s_Symbol] := StringMatchQ[SymbolName[s], RegularExpression["[A-Za-z][A-Za-z0-9]*"]] &&
  MemberQ[{"Global`", $Context}, Context[s]];
rename[held_Hold] := Module[{syms, tmp, own, ownTmp, h2},
  (* pi, true, ... are symbols of this session, not WolfSymb's constants; as heads they keep their names. So are alpha, ... when the
     letter \[Alpha] occurs too (WolfSymb reads both as the letter), and a name a when aX occurs too (see wordRules) *)
  own = With[{names = Association[# -> True & /@ DeleteDuplicates@Cases[held, s_Symbol :> SymbolName[Unevaluated[s]], {0, Infinity}, Heads -> True]]},
    DeleteDuplicates@Cases[held, s_Symbol /; Context[s] =!= "System`" && validName[s] && (KeyExistsQ[names, SymbolName[Unevaluated[s]] <> "X"] ||
      reservedName[s] && (MemberQ[$ownMeaning, SymbolName[Unevaluated[s]]] || ! FreeQ[held, letterOf[SymbolName[Unevaluated[s]]]])) :> Hold[s],
      {0, Infinity}, Heads -> False]];
  If[own =!= {}, ownTmp = Table[Symbol["Global`wsTmp" <> ToString[k] <> "y" <> ToString[$ModuleNumber]], {k, Length[own]}];
    h2 = Replace[held, MapThread[Replace[#1, Hold[s_] :> (HoldPattern[s] -> #2)] &, {own, ownTmp}], {1, Infinity}];
    Return[With[{r = renameOther[h2]}, {r[[1]], Join[r[[2]], MapThread[Replace[#1, Hold[s_] :> (#2 :> s)] &, {own, ownTmp}]]}]]];
  renameOther[held]];
letterOf[name_String] := With[{c = greekLetter[name]}, If[c === None, Hold[], Symbol[c]]];
greekLetter[name_String] := If[MemberQ[$greek, name], ToExpression["\"\\[" <> If[UpperCaseQ[StringTake[name, 1]], "Capital", ""] <> Capitalize[name] <> "]\""], None];
(* alpha in the input and \[Alpha] in the reply: the same symbol *)
letterRules[held_Hold] := DeleteDuplicates@Cases[held, s_Symbol /; Context[s] =!= "System`" && MemberQ[$greek, SymbolName[Unevaluated[s]]] &&
   FreeQ[held, letterOf[SymbolName[Unevaluated[s]]]] :> With[{l = letterOf[SymbolName[Unevaluated[s]]]}, HoldPattern[l] :> s], {0, Infinity}, Heads -> False];
$letters = {};
(* the session writes a symbol that is also one of its words (eta, sum, log, ...) as etaX, sumX, ...: back to the symbol sent *)
inputSymbols[held_Hold] := DeleteDuplicates@Cases[held, s_Symbol /; Context[s] =!= "System`" :> Hold[s], {0, Infinity}, Heads -> False];
$sent = {};
wordRules[reply_] := If[$sent === {}, {}, Module[{names = Association[Replace[$sent, Hold[s_] :> (SymbolName[Unevaluated[s]] -> Hold[s]), {1}]]},
  DeleteDuplicates@Cases[reply, x_Symbol /; Context[x] =!= "System`" && StringEndsQ[SymbolName[Unevaluated[x]], "X"] && ! KeyExistsQ[names, SymbolName[Unevaluated[x]]] &&
     KeyExistsQ[names, StringDrop[SymbolName[Unevaluated[x]], -1]] :> Replace[names[StringDrop[SymbolName[Unevaluated[x]], -1]], Hold[s_] :> (HoldPattern[x] :> s)],
    {0, Infinity}, Heads -> True]]];
renameOther[held_Hold] := Module[{syms, tmp},
  syms = DeleteDuplicates@Cases[held, s_Symbol /; Context[s] =!= "System`" && !validName[s] && ! greekSymbolQ[s], {0, Infinity}, Heads -> True];
  tmp = Table[Symbol["Global`wsTmp" <> ToString[k] <> "z" <> ToString[$ModuleNumber]], {k, Length[syms]}];
  {held /. Thread[syms -> tmp], Thread[tmp -> syms]}];

greekSymbolQ[s_Symbol] := MemberQ[{"Global`", $Context}, Context[s]] && MemberQ[greekLetter /@ $greek, SymbolName[s]];

report[r_Association] := (
  If[StringQ[r["printed"]] && r["printed"] =!= "", Print[r["printed"]]];
  Scan[Message[WolfSymb::msg, #["code"], #["message"]] &, Lookup[r, "messages", {}]]);

(* The reply is parsed held: before Mathematica evaluates it, functions the session left unevaluated but this
   Mathematica session defines are reported (they would be computed here, silently and maybe for hours), and
   with "Strict" -> True the result is $Failed. *)
answer[r_, back_List, strict_ : Automatic] := Module[{e, held, local},
  If[!AssociationQ[r], Message[WolfSymb::err, "E_SESSION", "the WolfSymb session ended"]; Return[$Failed]];
  report[r];
  If[TrueQ[r["ok"]],
    held = Which[
      StringQ[Lookup[r, "wxf_file", Null]],                   (* a large WXF reply, in a file beside the session *)
        With[{f = r["wxf_file"]}, Internal`WithLocalSettings[Null, BinaryDeserialize[ReadByteArray[f], Hold], Quiet@DeleteFile[f]]],
      StringQ[Lookup[r, "wxf", Null]], BinaryDeserialize[BaseDecode[r["wxf"]], Hold],
      True, ToExpression[r["output"], InputForm, Hold]] /. back /. $letters;
    held = held /. wordRules[held];
    Quiet[Remove @@ (ToString /@ back[[All, 1]])];
    local = localHeads[held];
    If[local =!= {},
      With[{st = TrueQ[If[strict === Automatic, $WolfSymbStrict, strict]]},
        Scan[If[st, Message[WolfSymb::strict, ##], Message[WolfSymb::uneval, ##]] & @@ {#, If[MemberQ[Lookup[r, "undefined", {}], #],
          "the session has no definition for it", "its session definitions do not apply to these arguments"]} &, local];
        If[st, Return[$Failed, Module]]]];
    ReleaseHold[held],
    e = r["error"];
    Message[WolfSymb::err, e["code"], First@StringSplit[e["message"], "\n"]];
    If[StringQ[Lookup[e, "hint", Null]], Message[WolfSymb::hint, e["hint"]]];
    If[Length[Lookup[e, "did_you_mean", {}]] > 0, Message[WolfSymb::dym, StringRiffle[e["did_you_mean"], " or "]]];
    $Failed]];

(* user functions in a held result that Mathematica would evaluate with its own definitions *)
localHeads[held_] := Cases[DeleteDuplicates@Cases[held, (s_Symbol)[___] :> HoldComplete[s], {0, Infinity}, Heads -> True],
  HoldComplete[s_] /; localDefinedQ[s] :> SymbolName[Unevaluated[s]]];
SetAttributes[localDefinedQ, HoldAll];
localDefinedQ[s_Symbol] := !StringStartsQ[Context[s], "System`" | "WolfSymb`"] &&
  Quiet[DownValues[s] =!= {} || SubValues[s] =!= {} || UpValues[s] =!= {}];

send[held_Hold, strict_ : Automatic] := Block[{h, back, $letters = letterRules[held], $sent = inputSymbols[held]},
  {h, back} = rename[held];
  answer[request[<|"op" -> "eval", "input" -> StringTake[ToString[h, InputForm], {6, -2}]|>], back, strict]];

SetAttributes[WolfSymb, HoldAll];
WolfSymb[s_String, "Strict" -> st_] := answer[request[<|"op" -> "eval", "input" -> s|>], {}, st];
WolfSymb[s_String] := With[{h = wsCall[s]}, If[h === None, answer[request[<|"op" -> "eval", "input" -> s|>], {}], ReleaseHold[h]]];
(* a string that is one call of a WS* function is that call *)
wsCall[s_String] := If[!StringMatchQ[s, RegularExpression["(?s)\\s*(WolfSymb`)?WS[A-Za-z0-9]+\\s*\\[.*"]], None,
  Replace[Quiet[withPath[ToExpression[s, InputForm, Hold]]], {h : Hold[(f_Symbol)[___]] /; Context[f] === "WolfSymb`" :> h, _ -> None}]];
WolfSymb[e_, "Strict" -> st_] := send[Hold[e], st];
WolfSymb[e_] := send[Hold[e]];

(* ---------------------------------------------------------------- session state and compatibility *)

output[r_, f_ : Identity] := Which[
  AssociationQ[r] && TrueQ[r["ok"]], f[r["output"]],
  AssociationQ[r], Message[WolfSymb::err, Lookup[r["error"], "code", "E_SESSION"], Lookup[r["error"], "message", ""]]; $Failed,
  True, Message[WolfSymb::err, "E_SESSION", "the WolfSymb session ended"]; $Failed];

WolfSymbLoad[file_String] := WolfSymbLoad[file, "Strict" -> Automatic];
WolfSymbLoad[file_String, "Strict" -> st_] := Module[{text = Quiet@ReadString[file]},
  If[!StringQ[text], Message[WolfSymb::nofile, file]; Return[$Failed]];
  answer[request[<|"op" -> "eval", "input" -> text|>], {}, st]];

SetAttributes[WolfSymbDefinedQ, HoldFirst];
WolfSymbDefinedQ[names : {___String}] := output[request[<|"op" -> "defined", "names" -> names|>]];
WolfSymbDefinedQ[name_String] := Replace[WolfSymbDefinedQ[{name}], {b_} :> b];
WolfSymbDefinedQ[s_Symbol] := WolfSymbDefinedQ[Evaluate[SymbolName[Unevaluated[s]]]];
WolfSymbDefinedQ[l_List] := WolfSymbDefinedQ[Evaluate[Replace[Unevaluated[l], s_Symbol :> SymbolName[Unevaluated[s]], {1}]]];

WolfSymbDefinitions[] := output[request[<|"op" -> "definitions"|>],
  Map[<|"Name" -> #name, "Kind" -> #kind, "Rules" -> #rules, "Memo" -> #memo|> &, #] &];

WolfSymbSave[file_String] := output[request[<|"op" -> "save", "path" -> ExpandFileName[file]|>]];
WolfSymbRestore[file_String] := If[!FileExistsQ[file], Message[WolfSymb::nofile, file]; $Failed,
  output[request[<|"op" -> "restore", "path" -> ExpandFileName[file]|>]]];

WolfSymbLastStats[] := $lastStats;

WolfSymbSession[op_String, args_Association : <||>] := output[request[<|"op" -> "side", "request" -> Join[args, <|"op" -> op|>]|>]];
WolfSymbSessionPID[] := If[running[], Replace[Quiet@$proc["PID"], Except[_Integer] :> Lookup[First[$proc], "PID", Missing["Unknown"]]], Missing["NotStarted"]];
WolfSymbLastProfile[] := $lastProfile;

Options[WolfSymbMonitor] = {"Interval" -> 2, "Profile" -> Automatic};
WolfSymbMonitor[] := output[request[<|"op" -> "configure"|>]];
WolfSymbMonitor[None, OptionsPattern[]] := output[request[<|"op" -> "configure", "status_file" -> Null, "profile" -> TrueQ[OptionValue["Profile"]]|>]];
WolfSymbMonitor[file_String, OptionsPattern[]] := output[request[DeleteMissing@<|"op" -> "configure", "status_file" -> ExpandFileName[file],
  "status_interval" -> N[OptionValue["Interval"]], "profile" -> If[OptionValue["Profile"] === Automatic, Missing[], TrueQ[OptionValue["Profile"]]]|>]];

(* ---------------------------------------------------------------- definitions from this kernel to the session *)

patternFreeQ[e_] := FreeQ[e, _Pattern | _Blank | _BlankSequence | _BlankNullSequence | _Optional | _PatternTest | _Condition | _Alternatives | _Repeated];
userSymbolQ = Function[s, With[{c = Context[s]}, !StringStartsQ[c, "System`" | "WolfSymb`" | "Internal`" | "PacletManager`"]], HoldAll];
SetAttributes[definedHere, HoldAll];
definedHere[s_Symbol] := Quiet[OwnValues[s] =!= {} || DownValues[s] =!= {} || SubValues[s] =!= {}];
(* the rules of a symbol as text lines, and the user symbols with definitions their right sides use *)
SetAttributes[definitionLines, HoldAll];
definitionLines[s_Symbol, memo_] := Module[{rules, lines = {}, used = {}, nmemo = 0, issues = {}},
  rules = Join[OwnValues[s], DownValues[s], SubValues[s]];
  Do[With[{r = rule},
      r /. (Verbatim[HoldPattern][l_] :> rhs_) :> Module[{lit = patternFreeQ[HoldComplete[l]], call = Length[Unevaluated[l]] > 0},
        If[lit && call && !memo, Null,
          If[lit && call, nmemo++];
          AppendTo[lines, ToString[Unevaluated[l], InputForm] <> If[lit, " = ", " := "] <> ToString[Unevaluated[rhs], InputForm]];
          used = Join[used, Cases[HoldComplete[rhs], x_Symbol /; userSymbolQ[x] && definedHere[x] :> HoldComplete[x], {0, Infinity}, Heads -> True]]]]],
    {rule, rules}];
  If[UpValues[s] =!= {}, AppendTo[issues, ToString[Unevaluated[s]] <> ": up-values are not transferred"]];
  With[{a = Complement[Attributes[s], {Protected, ReadProtected, Temporary}]},
    If[a =!= {}, AppendTo[issues, ToString[Unevaluated[s]] <> ": attributes " <> ToString[a] <> " are not transferred"]]];
  {lines, DeleteDuplicates[used], nmemo, issues}];

Options[WolfSymbTransfer] = {"Dependencies" -> True, "MemoValues" -> True, "Send" -> True, "Script" -> None, "Source" -> None};
SetAttributes[WolfSymbTransfer, HoldFirst];
WolfSymbTransfer[s_Symbol, opts : OptionsPattern[]] := WolfSymbTransfer[{s}, opts];
WolfSymbTransfer[syms_List, OptionsPattern[]] := Module[{todo, done = {}, lines = {}, nmemo = 0, issues = {}, text, conv, sent = False, r, names, defined},
  todo = Cases[Unevaluated[syms], x_Symbol :> HoldComplete[x]];
  While[todo =!= {},
    With[{h = First[todo]},
      todo = Rest[todo];
      If[!MemberQ[done, h],
        AppendTo[done, h];
        With[{d = h /. HoldComplete[x_] :> definitionLines[x, TrueQ[OptionValue["MemoValues"]]]},
          lines = Join[lines, d[[1]]]; nmemo += d[[3]]; issues = Join[issues, d[[4]]];
          If[TrueQ[OptionValue["Dependencies"]], todo = Join[todo, Complement[d[[2]], done]]]]]]];
  names = done /. HoldComplete[x_] :> SymbolName[Unevaluated[x]];
  text = StringRiffle[lines, ";\n"];
  If[StringQ[OptionValue["Source"]], Export[OptionValue["Source"], text, "Text"]];
  conv = output[request[<|"op" -> "convert", "input" -> text|>]];
  If[!AssociationQ[conv], Return[$Failed, Module]];
  issues = Join[issues, Cases[conv["heads"], h_ /; h["status"] === "unsupported" || (h["kind"] === "user_function" && !MemberQ[names, h["head"]] && !TrueQ[h["session"]]) :>
    h["head"] <> ": " <> If[h["status"] === "unsupported", h["message"], "a function with no definition here or in the session"]]];
  If[StringQ[OptionValue["Script"]], Export[OptionValue["Script"], conv["script"], "Text"]];
  If[TrueQ[OptionValue["Send"]] && TrueQ[conv["executable"]] && text =!= "",
    r = request[<|"op" -> "eval", "input" -> text <> ";\nNull"|>];
    sent = AssociationQ[r] && TrueQ[r["ok"]];
    If[!sent, report[r]; If[AssociationQ[r], Message[WolfSymb::err, r["error"]["code"], First@StringSplit[r["error"]["message"], "\n"]]]]];
  defined = If[sent, WolfSymbDefinedQ[Evaluate[names]], ConstantArray[False, Length[names]]];
  <|"Symbols" -> names, "Definitions" -> Length[lines], "MemoValues" -> nmemo, "Issues" -> DeleteDuplicates[issues],
    "Sent" -> sent, "Defined" -> AssociationThread[names, defined]|>];

WolfSymbRestart[] := Module[{file = FileNameJoin[{$TemporaryDirectory, "wolfsymb-restart-" <> ToString[$ProcessID] <> ".pkl"}], saved, r},
  If[!running[], Return[WolfSymbStart[]]];
  saved = WolfSymbSave[file];
  If[!AssociationQ[saved], Return[$Failed]];
  WolfSymbStop[];
  If[WolfSymbStart[] === $Failed, Return[$Failed]];
  r = WolfSymbRestore[file];
  Quiet@DeleteFile[file];
  r];

WolfSymbStatus[] := If[!running[], <|"busy" -> Null, "running" -> False|>, output[request[<|"op" -> "stats"|>]]];

SetAttributes[WolfSymbAnalog, HoldFirst];
WolfSymbAnalog[names : {___String}] := output[request[<|"op" -> "analog", "names" -> names,
    "system" -> (NameQ["System`" <> #] &) /@ names|>],
  Map[<|"Mathematica" -> #mathematica, "WolfSymb" -> Replace[#wolfsymb, Null -> None], "Status" -> #status,
    "Summary" -> #summary, "Note" -> #note, "Suggestions" -> #suggestions|> &, #] &];
WolfSymbAnalog[name_String] := Replace[WolfSymbAnalog[{name}], {a_} :> a];
WolfSymbAnalog[s_Symbol] := WolfSymbAnalog[Evaluate[SymbolName[Unevaluated[s]]]];
WolfSymbAnalog[l_List] := WolfSymbAnalog[Evaluate[Replace[Unevaluated[l], s_Symbol :> SymbolName[Unevaluated[s]], {1}]]];

WolfSymbCheck[File[file_String]] := Module[{text = Quiet@ReadString[file]},
  If[StringQ[text], WolfSymbCheck[text], Message[WolfSymb::nofile, file]; $Failed]];
WolfSymbCheck[text_String] := output[request[<|"op" -> "check", "input" -> text|>],
  <|"Status" -> #status, "Executable" -> #executable, "Heads" -> Map[<|"Head" -> #head, "Status" -> #status, "Kind" -> #kind,
    "Message" -> #message, "Session" -> #session|> &, #heads]|> &];

WolfSymbHelp[name_String, full_ : False] := Module[{r = request[<|"op" -> "help", "name" -> name, "full" -> TrueQ[full]|>]},
  If[AssociationQ[r] && TrueQ[r["ok"]], r["output"], Message[WolfSymb::err, "E_HELP", Lookup[Lookup[r, "error", <||>], "message", name]]; $Failed]];

WolfSymbFunctions[] := Select[$wfunctions, NameQ["System`" <> #[[1]]] &];

(* WIntegrate[args] is Integrate[args] computed by WolfSymb; the arguments are evaluated first. *)
Scan[
  With[{w = Symbol["WolfSymb`W" <> #[[1]]], m = Symbol["System`" <> #[[1]]], ws = #[[2]], name = #[[1]]},
    w[args___] := With[{f = failed[{args}]}, If[f =!= None, f, send[Hold[m[args]]]]];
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
  r = r /. back /. $letters;
  Quiet[Remove @@ (ToString /@ back[[All, 1]])];
  If[MatchQ[r, $Failed["WolfSymb", _, _]], Message[WolfSymb::err, r[[2]], r[[3]]]; $Failed, r]];

lsend[held_Hold] := Block[{h, back, $letters = letterRules[held]}, {h, back} = rename[held];
  result[run[StringTake[ToString[h, InputForm], {6, -2}]], back]];

SetAttributes[WolfSymbRun, HoldAll];
WolfSymbRun[s_String] := result[run[s]];
WolfSymbRun[e_] := lsend[Hold[e]];

call[head_String, args__] := With[{h = Symbol[head], f = failed[{args}]}, If[f =!= None, f, lsend[Hold[h[args]]]]];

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
