# Wolfbook BTL line breaker

`line_breaker.cpp` and `line_breaker.h` are adapted from wolfbook-btl 2.2.34,
https://github.com/vanbaalon/wolfbook-btl (MIT license, per upstream package.json).
Copyright (c) Wolfbook contributors.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

Port changes: namespace isolation; standalone C ABI and Python/WebAssembly
adapters; input bounds. Algorithm retains upstream glyph estimates, dynamic
programming, fraction layout, delimiter balancing and paging support.

Upstream source SHA-256:
- `line_breaker.cpp`: `698b45c22a67b0640617dc9fb75eac6f6fc42e8f6cb8f1fdc7574b9d2b2814cb`
- `line_breaker.h`: `3319e86e3edd600ad8dbe7e88684b813b4d2159a8c9515c804949d18eab3ca49`
