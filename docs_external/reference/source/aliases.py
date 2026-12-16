"""Other names of reference entries (plan H1): functions documented on a sibling's page, result classes and
constants documented with the function that produces them. tools/build_reference.py adds these to the
entries' aliases, so help("besselY") shows the page of besselJ. Mathematica names of the built-in heads and
script names that call a documented function are added automatically."""

ALIASES = {
    "besselJ": ["besselY", "besselI", "besselK"],
    "sec": ["csc", "cot"],
    "sech": ["csch", "coth"],
    "airyAi": ["airyBi", "airyAiPrime", "airyBiPrime"],
    "ellipticK": ["ellipticE"],
    "erf": ["erfc"],
    "expIntegralEi": ["expIntegralE"],
    "sinIntegral": ["cosIntegral", "sinhIntegral", "coshIntegral"],
    "fresnelS": ["fresnelC"],
    "floor": ["ceil", "ceiling", "round", "truncate", "fractionalPart", "IntegerPart"],
    "sign": ["unitStep"],
    "minimum": ["maximum", "min", "max"],
    "modulus": ["abs"],
    "lt": ["le", "gt", "ge", "ne"],
    "and_": ["or_", "and", "or"],
    "truth": ["true", "false"],
    "not_": ["not"],
    "evaluate_batch": ["BatchResult", "BATCH_STATUS"],
    "evaluate_box": ["BoxResult", "BOX_STATUS"],
    "domain_info": ["DomainInfo"],
    "class": ["script_class"],
    "abort": ["AbortController", "abort_scope", "check_abort"],
    "carlsonRF": ["carlsonRD", "carlsonRJ", "carlsonRC", "carlsonRG"],
    "jacobiSN": ["jacobiCN", "jacobiDN", "jacobiAmplitude"],
    "weierstrassP": ["weierstrassPPrime", "weierstrassZeta", "weierstrassSigma"],
    "root_sum": ["rootSum", "RootSum"],
    "gamma": ["Gamma", "gammaRegularized"],                       # the FacetIR head of gamma (catalogue name)
    "expand": ["ExpandAll"],                  # the converter maps ExpandAll to expand
    "harmonic_sums.ssum_series": ["ssum_series", "sSum", "sSumEven", "sSumOdd", "SSum", "SSumEven", "SSumOdd", "WSSSumSeries",
                                  "ssum_continue", "WSSSumContinue", "WSSSumD", "harmonic sums", "nested sums"],
    "harmonic_sums.ssum_mellin": ["ssum_mellin", "WSSSumMellin", "ssum_stuffle", "WSSSumStuffle", "zsum_to_ssum", "WSZSumToSSum"],
    "sv_mpl.sv_expand": ["svmpl", "SVG"],
}
