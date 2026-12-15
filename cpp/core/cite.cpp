#include "core/cite.hpp"

#include <map>
#include <mutex>
#include <set>

namespace wolfsymb::cite {

namespace {
struct Registry {
    std::mutex mu;
    std::map<std::string, long> counts;
    std::map<long, std::set<std::string>> scopes;
    long next = 1;
};
Registry& reg() {
    static auto& r = *new Registry;
    return r;
}
}  // namespace

void use(const std::string& key) {
    Registry& r = reg();
    std::lock_guard<std::mutex> lock(r.mu);
    ++r.counts[key];
    for (auto& [id, s] : r.scopes) s.insert(key);
}

void use(const char* key) { use(std::string(key)); }

std::vector<std::pair<std::string, long>> used() {
    Registry& r = reg();
    std::lock_guard<std::mutex> lock(r.mu);
    return {r.counts.begin(), r.counts.end()};
}

void reset() {
    Registry& r = reg();
    std::lock_guard<std::mutex> lock(r.mu);
    r.counts.clear();
}

long begin_scope() {
    Registry& r = reg();
    std::lock_guard<std::mutex> lock(r.mu);
    long id = r.next++;
    r.scopes[id];
    return id;
}

std::vector<std::string> scope_keys(long id) {
    Registry& r = reg();
    std::lock_guard<std::mutex> lock(r.mu);
    auto it = r.scopes.find(id);
    if (it == r.scopes.end()) return {};
    return {it->second.begin(), it->second.end()};
}

std::vector<std::string> end_scope(long id) {
    Registry& r = reg();
    std::lock_guard<std::mutex> lock(r.mu);
    auto it = r.scopes.find(id);
    if (it == r.scopes.end()) return {};
    std::vector<std::string> out(it->second.begin(), it->second.end());
    r.scopes.erase(it);
    return out;
}

}  // namespace wolfsymb::cite
