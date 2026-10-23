// SHA-256 (FIPS 180-4), used for stable expression digests.
#pragma once

#include <string>

namespace wolfsymb {

// Lower-case hexadecimal SHA-256 of the bytes in `data`.
std::string sha256_hex(const std::string& data);

}  // namespace wolfsymb
