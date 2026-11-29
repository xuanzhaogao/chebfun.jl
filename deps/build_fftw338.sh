#!/bin/bash
# Build FFTW 3.3.8 the way MATLAB R2025a ships it ("fftw-3.3.8-sse2-avx", see
# MATLAB's `version('-fftw')`), for bit-for-bit agreement of Chebfun.jl's FFTs
# (and hence of chebfun lengths and coefficients) with MATLAB Chebfun.
#
# Usage:   deps/build_fftw338.sh [install-prefix]     (default: deps/usr)
# Then:    export CHEBFUN_FFTW_LIBRARY=<prefix>/lib/libfftw3.so
#          (or call Chebfun.use_fftw_library(path) in a session).
#
# FFTW is GPL-licensed; this script only downloads and builds it locally.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
prefix="${1:-$here/usr}"
work="$(mktemp -d)"
cd "$work"
curl -sSfLO https://www.fftw.org/fftw-3.3.8.tar.gz
echo "6113262f6e92c5bd474f2875fa1b01054c4ad5040f6b0da7c03c98821d9ae303  fftw-3.3.8.tar.gz" | sha256sum -c -
tar xzf fftw-3.3.8.tar.gz
cd fftw-3.3.8
# Double precision, shared library, SSE2 + AVX kernels only (no AVX2/FMA,
# no threads), generic x86-64 code generation (no -march=native: FMA
# contraction would change the bits).
./configure --prefix="$prefix" --enable-shared --disable-static \
    --enable-sse2 --enable-avx --disable-avx2 --disable-avx512 --disable-fma \
    CFLAGS="-O3 -fomit-frame-pointer -fno-fast-math -ffp-contract=off"
make -j4
make install
echo "Built $prefix/lib/libfftw3.so"
echo "Use it with:  export CHEBFUN_FFTW_LIBRARY=$prefix/lib/libfftw3.so"
