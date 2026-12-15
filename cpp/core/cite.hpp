// The citation registry: algorithms record the papers they implement when they run, so that any computation can
// report the bibliography it relied on (wolfsymb.citations; the BibTeX entries are in python/wolfsymb/citations.bib,
// keyed by the same names).
//
//   WOLFSYMB_CITE("Brown2004svmpl");        // at the entry of an algorithm (not in inner loops)
//
// Uses are counted for the whole process (used, reset) and collected by every open scope (begin_scope/end_scope:
// nestable, thread-safe). Packages built on WolfSymb record their own keys with the same call.
#pragma once

#include <string>
#include <utility>
#include <vector>

namespace wolfsymb::cite {

void use(const char* key);
void use(const std::string& key);
// keys with their use counts since the start of the process or the last reset, sorted by key
std::vector<std::pair<std::string, long>> used();
void reset();
// a scope collects the keys used until it is ended (scopes may nest and overlap)
long begin_scope();
std::vector<std::string> end_scope(long id);
// keys used so far in an open scope, without ending it
std::vector<std::string> scope_keys(long id);

}  // namespace wolfsymb::cite

#define WOLFSYMB_CITE(key) ::wolfsymb::cite::use(key)
