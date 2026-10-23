
ClearAll[mul, mulS, powS, nmul, wW, wV, wS, wSU, wC, wM, pw, sparseA, sparseB, paramA, paramB, cfun, wvars, fgrad, gaussPoly, g1, g2, fac, res, gbz, mom, p];
mul[p_, q_, w_] := Expand[Distribute[nmul[Expand[p], Expand[q]]] /. nmul[c1_. w[x___], c2_. w[y___]] :> c1 c2 w[x, y]];
(* binary powering, as WolfSymb's ** does *)
pw[p_, 1, w_] := p;
pw[p_, n_?EvenQ, w_] := With[{s = pw[p, n/2, w]}, mul[s, s, w]];
pw[p_, n_, w_] := mul[pw[p, n - 1, w], p, w];
powS[p_, 1] := p;
powS[p_, n_?EvenQ] := With[{s = powS[p, n/2]}, mulS[s, s]];
powS[p_, n_] := mulS[powS[p, n - 1], p];
wW[l___, a, ad, r___] := wW[l, ad, a, r] + wW[l, r];
wV[l___, L[m_], L[n_], r___] /; m > n := wV[l, L[n], L[m], r] + (m - n) wV[l, L[m + n], r] + c/12 (m^3 - m) KroneckerDelta[m + n] wV[l, r];
wSU[l___, f, e, r___] := wSU[l, e, f, r] - wSU[l, h, r];
wSU[l___, h, e, r___] := wSU[l, e, h, r] + 2 wSU[l, e, r];
wSU[l___, h, f, r___] := wSU[l, f, h, r] - 2 wSU[l, f, r];
mulS[p_, q_] := Expand[Distribute[nmul[Expand[p], Expand[q]]] /. nmul[c1_. wS[x___], c2_. wS[y___]] :> Together[c1 (c2 /. u -> u + I Length[{x}])] wS[x, y]];
wC[l___, g[i_], g[j_], r___] /; i > j := -wC[l, g[j], g[i], r];
wC[l___, g[i_], g[i_], r___] := If[i == 0, 1, -1] wC[l, r];
g1 = Expand[(x + y + z + 1)^10 (x - y)^5]; g2 = Expand[(x + y + z + 1)^8 (x + 2 z)^6];
fac = Expand[(x + y + z)^6 (x - y + 1)^5 (x z + 1)^3];
res = Table[p[i]^2 - p[Mod[i, 100] + 1] + Sin[p[i]] p[Mod[i + 1, 100] + 1], {i, 100}];
gbz = GroebnerBasis[{g xp^2 - (u + I/2) xp + g, g xm^2 - (u - I/2) xm + g}, {xp, xm}, CoefficientDomain -> RationalFunctions];
mom = Expand[(p1 + 2 p2 + p3 + 3 p4)^8 (p1 - p4)^4];
sparseCols[i_] := {i, Mod[i*7 + 1, 2000], Mod[i*13 + 5, 2000], Mod[i*29 + 11, 2000], Mod[i*31 + 17, 2000]};
sparseA = SparseArray[Normal[Merge[Flatten[Table[With[{v = Mod[i + 3 k, 9] - 4}, {i + 1, sparseCols[i][[k + 1]] + 1} -> If[v == 0, 1, v]], {i, 0, 1999}, {k, 0, 4}]], Total]], {2000, 2000}];
sparseB = Table[Mod[i, 5] - 2, {i, 0, 1999}];
paramA = Normal[SparseArray[Flatten[Table[{i + 1, c + 1} -> (Mod[i + 2 c, 5] - 2) + Mod[i c, 3] g, {i, 0, 29}, {c, Union[{i, Mod[i + 1, 30], Mod[3 i + 2, 30], Mod[7 i + 5, 30]}]}]], {30, 30}]];
paramB = Table[1 + Mod[i, 2] g, {i, 0, 29}];
cfun = Compile[{{x, _Real}, {y, _Real}, {z, _Real}}, Sin[x y] + Exp[-z] x^3/(1 + y^2), RuntimeAttributes -> {Listable}, Parallelization -> True];
SeedRandom[0]; pts1 = RandomReal[1, 10^6]; pts2 = RandomReal[1, 10^6]; pts3 = RandomReal[1, 10^6]; cfun[pts1, pts2, pts3];
wvars = Table[Symbol["w" <> ToString[i]], {i, 0, 199}];
fgrad = Sum[Sin[wvars[[i + 1]] wvars[[Mod[i + 1, 200] + 1]]] wvars[[Mod[i + 7, 200] + 1]]^2, {i, 0, 199}];
gaussPoly = Expand[(x + I y + 1)^3 (x - I y)^2 (x^2 + y + I)];
wM[l___, a[i_], ad[j_], r___] := wM[l, ad[j], a[i], r] + KroneckerDelta[i, j] wM[l, r];
wM[l___, a[i_], a[j_], r___] /; i > j := wM[l, a[j], a[i], r];
wM[l___, ad[i_], ad[j_], r___] /; i > j := wM[l, ad[j], ad[i], r];

ExportString[<|"fateman_20" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[f = Expand[(1 + x + y + z + t)^20]; Expand[f (f + 1)];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"gaussian_power_200" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Expand[(x + I y + 1/2)^200];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"collect_product" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Collect[Expand[(x + y + z + 1)^12 (x - y + 2)^6], x];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"together_50" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Together[Sum[1/(x + k y + k^2), {k, 1, 50}]];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"cancel_300" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Cancel[(x^300 - y^300)/(x - y)];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"gcd_trivariate" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[PolynomialGCD[g1, g2];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"factor_trivariate" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Factor[fac];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"exp_sin_1000" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Series[Exp[Sin[x]], {x, 0, 1000}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"nested_200" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Series[Log[1 + Sin[x] + x^2]/Sqrt[1 + Tan[x]], {x, 0, 200}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"rational_10000" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Series[1/(1 - x - x^2), {x, 0, 10000}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"cancel_30" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Series[(Sin[Tan[x]] - Tan[Sin[x]])/x^7, {x, 0, 30}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"alpha_power_40" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Series[(1 + I/(2 u))^alpha, {u, Infinity, 40}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"zhukovsky_explicit_40" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Series[(u + Sqrt[u^2 - 4 g^2])/(2 g), {u, Infinity, 40}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"zhukovsky_branch_40" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Series[((u + I/2) + Sqrt[(u + I/2)^2 - 4 g^2])/(2 g), {u, Infinity, 40}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"gamma_eps_8" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Series[Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps], {eps, 0, 8}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"weighted_g_u_16" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Normal[Series[1/(u - g^2 - g/u) /. {g -> g t^(1/2), u -> u/t}, {t, 0, 16}]] /. t -> 1;, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"jacobian_100" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[D[res, {Array[p, 100]}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"diff_10_nested" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[D[Exp[Sin[x]]/(1 + x^2), {x, 10}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"limit_tan_sin" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Limit[(Sin[Tan[x]] - Tan[Sin[x]])/x^7, x -> 0];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"limit_infinity" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Limit[x ((1 + 1/x)^x - E), x -> Infinity];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"zhukovsky_reduce_20" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Last[PolynomialReduce[(xp + xm)^20, gbz, {xp, xm}, CoefficientDomain -> RationalFunctions]];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"zhukovsky_basis" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[GroebnerBasis[{g xp^2 - (u + I/2) xp + g, g xm^2 - (u - I/2) xm + g}, {xp, xm}, CoefficientDomain -> RationalFunctions];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"momentum_reduce" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Last[PolynomialReduce[mom, {p1 + p2 + p3 + p4}, {p4, p3, p2, p1}]];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"groebner_cyclic4" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[GroebnerBasis[{x + y + z + t, x y + y z + z t + t x, x y z + y z t + z t x + t x y, x y z t - 1}, {x, y, z, t}, MonomialOrder -> DegreeReverseLexicographic];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"minimal_polynomial_8" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[MinimalPolynomial[Sqrt[2] + Sqrt[3] + Sqrt[5], t];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"weyl_power_30" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[pw[wW[a] + wW[ad], 30, wW];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"su2_pbw_6" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[pw[wSU[e] + wSU[f] + wSU[h], 6, wSU];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"virasoro_products_6" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[pw[wV[L[-2]] + wV[L[-1]] + wV[L[1]] + wV[L[2]], 6, wV];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"clifford_4d_10" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[pw[wC[g[0]] + wC[g[1]] + wC[g[2]] + wC[g[3]], 10, wC];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"shift_power_12" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[powS[wS[S] + u wS[], 12];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"linear_dense_300" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[LinearSolve[Table[Mod[i*37 + j*91 + i*j*13, 19] - 9 + If[i == j, 50, 0], {i, 0, 299}, {j, 0, 299}], Table[Mod[i*7, 11] - 5, {i, 0, 299}]];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"linear_sparse_2000" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[LinearSolve[sparseA, sparseB];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"linear_param_30" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Together[LinearSolve[paramA, paramB]];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"compiled_eval_1e6" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[cfun[pts1, pts2, pts3];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"gradient_reverse_200" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[D[fgrad, {wvars}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"gaussian_factor" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Factor[gaussPoly];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"factor_mod_101" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Factor[x^60 - 1, Modulus -> 101];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"inverse_series_200" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[InverseSeries[Series[x Exp[x], {x, 0, 200}]];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"stirling_ratio_20" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[Series[Gamma[u + 1/2]/Gamma[u], {u, Infinity, 20}];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]],
"weyl_modes_3x10" -> Module[{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[pw[Sum[wM[a[i]] + wM[ad[i]], {i, 0, 2}], 10, wM];, 300, $Failed]]]], t1}, t1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]]|>, "JSON"]