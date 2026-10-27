(* Fresh-argument timings against tests/benchmarks/core_wave7_fresh.py (same templates, j = 0..19; j = 0 is a warm-up,
   the mean is over j = 1..19, each a first call on a distinct input). Evaluate through Wolfbook:
     Get[".../core_wave7_fresh.wl"]; coreWave7FreshRun[]  -> writes core_wave7_fresh_mathematica.json *)
coreWave7FreshDir = DirectoryName[$InputFileName];
SetAttributes[coreWave7FreshMean, HoldFirst];
coreWave7FreshMean[body_, j_Symbol] := (Block[{j = 0}, body]; Mean[Table[Block[{j = jj}, First@AbsoluteTiming[body]], {jj, 1, 19}]]);
coreWave7FreshRun[] := Block[{k, n, a, b, x, y, z, j, res},
  Clear[Global`c];
  res = <|
   "fresh-sum-binomial(n,k)binomial(j+3,k)" -> coreWave7FreshMean[Sum[Binomial[n, k] Binomial[j + 3, k], {k, 0, n}], j],
   "fresh-sum-(k+j)^4" -> coreWave7FreshMean[Sum[(k + j)^4, {k, 1, n}], j],
   "fresh-sum-1/((k+j)(k+j+1)(k+j+2))" -> coreWave7FreshMean[Sum[1/((k + j) (k + j + 1) (k + j + 2)), {k, 1, n}], j],
   "fresh-sum-1/binomial(2k+j,k)-oo" -> coreWave7FreshMean[Sum[1/Binomial[2 k + j, k], {k, 1, Infinity}], j],
   "fresh-inverse-3x3-symbolic" -> coreWave7FreshMean[Inverse[{{a, b, j}, {1, a, b}, {0, 1, a}}], j],
   "fresh-det-5x5-symbolic" -> coreWave7FreshMean[Det[Table[Mod[i l, 5] + 1 + x Mod[i + l, 3] + j i, {i, 0, 4}, {l, 0, 4}]], j],
   "fresh-N30-besselJ" -> coreWave7FreshMean[N[BesselJ[0, 9/(j + 3)], 30], j],
   "fresh-N30-airyAi" -> coreWave7FreshMean[N[AiryAi[j + 1/3], 30], j],
   "fresh-N30-polylog" -> coreWave7FreshMean[N[PolyLog[2, 1/(j + 3)], 30], j],
   "fresh-N30-hyp2f1" -> coreWave7FreshMean[N[Hypergeometric2F1[1/2, 1/3, 5/4, 1/(j + 3)], 30], j],
   "fresh-N30-zeta" -> coreWave7FreshMean[N[Zeta[(j + 5)/3], 30], j],
   "fresh-N30-erf" -> coreWave7FreshMean[N[Erf[(j + 1)/7], 30], j],
   "fresh-D-besselJ" -> coreWave7FreshMean[D[BesselJ[2, x^2 + j], x], j],
   "fresh-together-3var" -> coreWave7FreshMean[Together[1/(x - y) + 1/(y - z) + 1/(z - x) + x/(x y + z) - y/(x + j + y z)], j],
   "fresh-apart-param" -> coreWave7FreshMean[Apart[1/((x^2 - a^2) (x^2 - b^2) (x + j)), x], j],
   "fresh-solve-linear-2x2" -> coreWave7FreshMean[Solve[{a x + y - j == 0, x + b y - 2 == 0}, {x, y}], j],
   "fresh-solve-x^2+a*x+b" -> coreWave7FreshMean[Solve[x^2 + a x + b + j == 0, x], j],
   "fresh-groebner-circle-hyperbola" -> coreWave7FreshMean[GroebnerBasis[{x^2 + y^2 - j - 1, x y - 1/2}, {x, y}], j]|>;
  Export[FileNameJoin[{coreWave7FreshDir, "core_wave7_fresh_mathematica.json"}],
   Association[KeyValueMap[#1 -> <|"mean_seconds" -> #2|> &, res]], "RawJSON"]];
