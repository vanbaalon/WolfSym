// Text forms of series results.
#pragma once

#include <string>

#include "io/facet.hpp"
#include "series/series.hpp"

namespace wolfsymb {

// FacetIR tree: (+ terms... (O t^end)); the remainder uses the head O.
facet::Ref series_to_facet(const SeriesResult& s, bool pretty);

// "surface", "strict", "core", "object", "latex", or "mathematica" /
// "fullform" (exact SeriesData[x, x0, {coefficients}, nmin, nmax, den]).
std::string print_series(const SeriesResult& s, const std::string& projection);

}  // namespace wolfsymb
