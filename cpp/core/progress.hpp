// Process-wide progress of the kernel operation running now (open-items plan C4: peek at a running job).
//
// A long kernel loop announces itself with begin(op, unit, total) and reports work with advance(n); add_total
// grows the total when it is discovered on the way (0 = unknown), and partial(n) records the size of the valid
// partial result held so far (terms merged). Readers (the job worker's watchdog, `_core.progress()`) take a
// snapshot from another thread. Updates are relaxed atomics, issued per row or per block, so the cost is a few
// nanoseconds per thousand units of work. Nested or concurrent operations share one record: the last begin wins.
#pragma once

#include <cstdint>
#include <string>

namespace wolfsymb::progress {

void begin(const char* op, const char* unit, uint64_t total);
void advance(uint64_t n);
void add_total(uint64_t n);
void partial(uint64_t n);
void end();

struct Snapshot {
    std::string op, unit;
    uint64_t done = 0, total = 0, partial = 0, serial = 0;
    double seconds = 0;     // since begin
    bool active = false;
};
Snapshot snapshot();

}  // namespace wolfsymb::progress
