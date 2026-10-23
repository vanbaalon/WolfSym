# Review sheet: 50 authored seed problems

Status: assistant-authored; human review pending. See [construction and admission notes](AUTHORED_500.md). References are proposed equivalent representations, not global optima.

These are all small controls before scripted construction swell. Review usefulness, exclusions, normalization, ancestry and both goals. Related seeds remain together; this is not a family-disjoint holdout.

| ID | Primary mechanism | Written input | Proposed reference | Authoring note |
|---|---|---|---|---|
| c01 | cancellation | `(x^2-y^2)/(x-y)` | `x+y` | A removable diagonal pole survives the input representation. Ancestry: `polynomial_products`. |
| c02 | cancellation | `(x^3+y^3)/(x+y)` | `x^2-x*y+y^2` | Odd-power cancellation with alternating quotient signs. Ancestry: `polynomial_products`. |
| c03 | cancellation | `(x^5-y^5)/(x-y)` | `x^4+x^3*y+x^2*y^2+x*y^3+y^4` | A short quotient versus a longer polynomial answer. Ancestry: `polynomial_products`. |
| c04 | cancellation | `(x^4-2*x^2*y^2+y^4)/(x^2-y^2)` | `x^2-y^2` | Repeated common factor written as an expanded biquadratic. Ancestry: `polynomial_products`. |
| c05 | cancellation | `(x*y+x*z+y^2+y*z)/(x+y)` | `y+z` | Common factor spans four multivariate terms. Ancestry: `polynomial_products`. |
| c06 | cancellation | `(x^2-y^2)/(x-y)-(x+y)+z/(z+1)` | `z/(z+1)` | Separated cancellation leaves an unrelated rational residual. Ancestry: `expanded_rational_identities`. |
| c07 | cancellation | `(x^2-1)*(y^2-4)/((x-1)*(y+2))` | `(x+1)*(y-2)` | Two independent cancellations retain both original exclusions. Ancestry: `polynomial_products`. |
| c08 | cancellation | `(x^2/6-y^2/6)/(x/3-y/3)` | `(x+y)/2` | Rational coefficient content must be normalized correctly. Ancestry: `polynomial_products`. |
| d01 | denominators | `1/(x+1)+1/(x+2)` | `(2*x+3)/((x+1)*(x+2))` | Two nearby poles and a factored common denominator. Ancestry: `propagator_channels`. |
| d02 | denominators | `1/(x+1)+1/(y+1)+1/(x+1)^2` | `((x+2)*(y+1)+(x+1)^2)/((x+1)^2*(y+1))` | A repeated denominator and one unrelated channel. Ancestry: `propagator_channels`. |
| d03 | denominators | `x/(x*y)+z/(x*z)` | `1/y+1/x` | Monomial cancellations erase z from the answer but not the domain. Ancestry: `propagator_channels`. |
| d04 | denominators | `1/(x+y)+1/(x-y)+1/(z+1)` | `2*x/(x^2-y^2)+1/(z+1)` | Merge the symmetric subset while retaining a separate channel. Ancestry: `symmetric_channels`. |
| d05 | denominators | `x/(x^2+y^2+1)+y/(x^2+z^2+2)` | `(x*(x^2+z^2+2)+y*(x^2+y^2+1))/((x^2+y^2+1)*(x^2+z^2+2))` | Coprime quadratic channels can make whole-sum merging costly. Ancestry: `coprime_quadratics`. |
| d06 | denominators | `1/(x-1)^2-1/((x-1)*(x+1))` | `2/((x-1)^2*(x+1))` | Shared pole multiplicity changes the merged numerator. Ancestry: `propagator_channels`. |
| d07 | denominators | `(x+y)/(x+1)+(z-y)/(x+2)` | `((x+y)*(x+2)+(z-y)*(x+1))/((x+1)*(x+2))` | Numerator cancellation appears only after selected terms merge. Ancestry: `propagator_channels`. |
| d08 | denominators | `(x+2)/(x^2+3*x+2)+y/(x+1)+1/(z+1)` | `(y+1)/(x+1)+1/(z+1)` | Factor/cancel one term before finding the useful subset. Ancestry: `propagator_channels`. |
| n01 | components | `(x^4-1)/(x^3+x^2+x+1)` | `x-1` | Geometric denominator divides a sparse numerator. Ancestry: `polynomial_products`. |
| n02 | components | `(x^2+2*x*y+y^2)/(x^2-y^2)` | `(x+y)/(x-y)` | Both polynomial parts need factoring. Ancestry: `polynomial_products`. |
| n03 | components | `(6*x+6*y)/(9*x^2-9*y^2)` | `2/(3*(x-y))` | Rational content and polynomial cancellation interact. Ancestry: `polynomial_products`. |
| n04 | components | `((x^2-y^2)/(x-y))/((x+y)/(z+1))` | `z+1` | A quotient of quotients hides cancellations and excluded loci. Ancestry: `nested_rational`. |
| n05 | components | `(3*x^3*y+6*x^2*y^2)/(9*x^2*y)` | `(x+2*y)/3` | Extract numerical and common monomial content only. Ancestry: `polynomial_products`. |
| n06 | components | `(-x^2+2*x*y-y^2)/(y-x)` | `x-y` | Denominator orientation controls the cancellation sign. Ancestry: `polynomial_products`. |
| n07 | components | `((x^2-1)/(x+2)+(x+1)/(x+2))/(x+1)` | `x/(x+2)` | Combine the numerator before cancelling the outer denominator. Ancestry: `nested_rational`. |
| v01 | collection | `y*x^2/(z+1)+x^2/(z+1)+z*x/(y+1)+x/(y+1)` | `(y+1)*x^2/(z+1)+(z+1)*x/(y+1)` | Collect two powers with different rational coefficient fields. Ancestry: `rational_coefficient_collection`. |
| v02 | collection | `x^3/(y+1)+y*x^3/(y+1)+z*x^2/(y+1)+x^2/(y+1)` | `x^3+(z+1)*x^2/(y+1)` | One collected coefficient cancels to a polynomial. Ancestry: `rational_coefficient_collection`. |
| v03 | collection | `x*y/(z+1)+x*z/(z+1)+y^2/(z+1)+y*z/(z+1)` | `(x+y)*(y+z)/(z+1)` | Collection in x or y exposes a shared block. Ancestry: `rational_coefficient_collection`. |
| v04 | collection | `2*x^3*y/3-4*x^2*y^2/3+2*x*y^3/3` | `2*x*y*(x-y)^2/3` | Monomial content first, then a square in the remaining polynomial. Ancestry: `polynomial_products`. |
| v05 | collection | `x^2/(y-1)-x^2/(y+1)+x/(y-1)-x/(y+1)` | `2*x*(x+1)/(y^2-1)` | Collecting coefficients can beat merging all four terms at once. Ancestry: `rational_coefficient_collection`. |
| v06 | collection | `y*x^2/(z+1)+x^2/(z+1)+3/7` | `(y+1)*x^2/(z+1)+3/7` | An exact additive constant must survive coefficient collection. Ancestry: `rational_coefficient_collection`. |
| p01 | partial_fractions | `(2*x+3)/(x^2+3*x+2)` | `1/(x+1)+1/(x+2)` | A polynomial denominator becomes two simple rational terms. Ancestry: `propagator_channels`. |
| p02 | partial_fractions | `(x+3)/(x+1)^2` | `1/(x+1)+2/(x+1)^2` | Repeated linear poles need separate orders. Ancestry: `propagator_channels`. |
| p03 | partial_fractions | `1/(x*(x^2+1))` | `1/x-x/(x^2+1)` | Retain the irreducible quadratic over Q. Ancestry: `irreducible_spectra`. |
| p04 | partial_fractions | `(y*x+z)/(x*(x+1))` | `z/x+(y-z)/(x+1)` | The univariate variable has rational-function-field coefficients. Ancestry: `propagator_channels`. |
| p05 | partial_fractions | `(x^2+1)/(x*(x-1))` | `1-1/x+2/(x-1)` | Improper rational functions include a polynomial quotient. Ancestry: `propagator_channels`. |
| p06 | partial_fractions | `1/(x^2*(x+1))` | `1/x^2-1/x+1/(x+1)` | A repeated zero pole and nonzero simple pole interact. Ancestry: `propagator_channels`. |
| i01 | intermediates | `(2*x*(x+1)-(x^2+1))/(x+1)^2` | `(x^2+2*x-1)/(x+1)^2` | Written quotient-rule numerator for d[(x^2+1)/(x+1)]/dx. Ancestry: `rational_differentiation`. |
| i02 | intermediates | `((x+y)*(x+z)+x*(x+z)+x*(x+y))/(x*(x+y)*(x+z))` | `1/x+1/(x+y)+1/(x+z)` | Product derivative divided by its original product. Ancestry: `rational_differentiation`. |
| i03 | intermediates | `z-y^2/x` | `(x*z-y^2)/x` | Two-by-two Schur complement before common-denominator conversion. Ancestry: `tridiagonal_elimination`. |
| i04 | intermediates | `(z-y*(t-y*z/x)/(z-y^2/x))/x` | `(z^2-y*t)/(x*z-y^2)` | Back substitution for matrix [[x,y],[y,z]] and RHS [z,t]. Ancestry: `tridiagonal_elimination`. |
| i05 | intermediates | `-y*(y^2-z)+y*z` | `-y^3+2*y*z` | Third reciprocal-series coefficient from 1/(1+y*x+z*x^2). Ancestry: `rational_generating_series`. |
| i06 | intermediates | `(1/(x+y)-1/x)/y` | `-1/(x*(x+y))` | First divided difference of a reciprocal with symbolic spacing. Ancestry: `interpolation_divided_differences`. |
| s01 | tradeoffs | `1/(1/(x+y)+1/(x-y))` | `(x^2-y^2)/(2*x)` | A short nested quotient and a single-denominator endpoint compete. Ancestry: `nested_rational`. |
| s02 | tradeoffs | `(x+1)*(x+2)*(x+3)-(x^3+6*x^2+11*x)` | `6` | Expansion grows a product before exposing a constant residual. Ancestry: `polynomial_products`. |
| s03 | tradeoffs | `x^2+2*x*y+y^2+z` | `(x+y)^2+z` | A compact collected representation need not be the Q factor normal form. Ancestry: `polynomial_products`. |
| s04 | tradeoffs | `(x/(x+y)+y/(x+y))/(1/(x+y))` | `x+y` | Simplify inner rational coefficients before inverting the outer quotient. Ancestry: `nested_rational`. |
| s05 | tradeoffs | `1/(x+1)+1/(x+2)-1/((x+1)*(x+2))` | `2/(x+2)` | A locally larger merged numerator eliminates an entire pole. Ancestry: `propagator_channels`. |
| k01 | controls | `(x+y)/(z+1)` | `(x+y)/(z+1)` | Identity control with an existing factored denominator. Ancestry: `rational_controls`. |
| k02 | controls | `-7*x/3+2*y/5-11/13` | `-7*x/3+2*y/5-11/13` | Signed rational coefficients and a constant; no target improvement asserted. Ancestry: `rational_controls`. |
| k03 | controls | `((x+y)/(z+1))^2+(x+y)/(z+1)` | `((x+y)/(z+1))^2+(x+y)/(z+1)` | Repeated subexpression identity control. Ancestry: `rational_controls`. |
| k04 | controls | `(x-x)/(y-1)` | `0` | Early normalization erases a denominator; raw definedness must survive. Ancestry: `rational_controls`. |

Automated review finds normalized identities in `d03`, `k01`, `k02`, `k03`, `k04`. In particular, the raw exclusion `y-1 != 0` for `k04` remains in the data although its constructed expression is zero. The full staged records contain exact and independent check statuses and the other retained domain conditions.
