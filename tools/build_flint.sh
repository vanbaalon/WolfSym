#!/bin/sh
# Build GMP, MPFR and FLINT 3.6 from source into $PREFIX (CI and manylinux wheels).
set -eu
PREFIX="${PREFIX:-$HOME/deps}"
JOBS="${JOBS:-4}"
mkdir -p "$PREFIX/src"
cd "$PREFIX/src"
fetch() { [ -f "$2" ] || curl -fsSL "$1" -o "$2"; }
fetch https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz gmp.tar.xz
fetch https://ftp.gnu.org/gnu/mpfr/mpfr-4.2.1.tar.xz mpfr.tar.xz
fetch https://github.com/flintlib/flint/releases/download/v3.6.0/flint-3.6.0.tar.gz flint.tar.gz
tar xf gmp.tar.xz && (cd gmp-6.3.0 && ./configure --prefix="$PREFIX" --enable-shared --disable-static && make -j"$JOBS" && make install)
tar xf mpfr.tar.xz && (cd mpfr-4.2.1 && ./configure --prefix="$PREFIX" --with-gmp="$PREFIX" && make -j"$JOBS" && make install)
tar xf flint.tar.gz && (cd flint-3.6.0 && ./configure --prefix="$PREFIX" --with-gmp="$PREFIX" --with-mpfr="$PREFIX" && make -j"$JOBS" && make install)
