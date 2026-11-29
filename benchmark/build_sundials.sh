#!/usr/bin/env bash
# Build an optimized C SUNDIALS v7.9.0 for the speed benchmark, separate from
# the verification build in reference/ (which uses -ffp-contract=off).
#
# Settings follow the performance notes in the SUNDIALS installation guide:
# a Release build (-O3 -DNDEBUG), no extra error checks, no logging, no
# profiling or monitoring.  -mcpu=native matches the FVODE benchmark build.
# Run through pixi:  pixi run -e reference bench-build
set -euo pipefail

TAG=v7.9.0
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$HERE/../reference/sundials"
BLD="$HERE/build/sundials"
INS="$HERE/build/sundials-install"

if [ ! -d "$SRC" ]; then
    git clone --depth 1 --branch "$TAG" https://github.com/LLNL/sundials.git "$SRC"
fi

if [ -f "$INS/.built-$TAG" ]; then
    echo "benchmark SUNDIALS $TAG already built in $INS"
    exit 0
fi

cmake -S "$SRC" -B "$BLD" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_FLAGS="${BENCH_CFLAGS:--mcpu=native}" \
    -DCMAKE_INSTALL_PREFIX="$INS" \
    -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON \
    -DBUILD_ARKODE=OFF -DBUILD_CVODES=OFF -DBUILD_IDA=OFF -DBUILD_IDAS=OFF \
    -DBUILD_KINSOL=OFF -DBUILD_CVODE=ON \
    -DEXAMPLES_ENABLE_C=OFF -DEXAMPLES_INSTALL=OFF \
    -DSUNDIALS_PRECISION=double -DSUNDIALS_INDEX_SIZE=64 \
    -DSUNDIALS_ENABLE_ERROR_CHECKS=OFF \
    -DSUNDIALS_LOGGING_LEVEL=0 \
    -DSUNDIALS_ENABLE_PROFILING=OFF \
    -DSUNDIALS_ENABLE_MONITORING=OFF
cmake --build "$BLD"
cmake --install "$BLD"
touch "$INS/.built-$TAG"
