#!/usr/bin/env bash
# Speed benchmark: C CVODE vs FVODE on the same problems (see README.md).
# Run through pixi:  pixi run -e reference bench
# Writes benchmark/results/benchmark.csv; plot with: pixi run bench-plot
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$HERE/.."
INS="$HERE/build/sundials-install"
OUT="$HERE/results/benchmark.csv"

# compiler flags (both sides: -O3 and tuning for the host CPU)
CFLAGS="-O3 -DNDEBUG -mcpu=native"
FFLAGS="${FVODE_BENCH_FFLAGS:--mcpu=native -fstack-arrays}"   # added to fpm's release profile

bash "$HERE/build_sundials.sh"

# C driver, linked against the optimized static SUNDIALS
L="$INS/lib/libsundials"
cc $CFLAGS -I"$INS/include" "$HERE/bench_cvode.c" -o "$HERE/build/bench_cvode" \
    "${L}_cvode.a" "${L}_sunlinsolband.a" "${L}_sunlinsoldense.a" "${L}_sunlinsolspgmr.a" \
    "${L}_sunmatrixband.a" "${L}_sunmatrixdense.a" "${L}_sunnonlinsolfixedpoint.a" \
    "${L}_sunnonlinsolnewton.a" "${L}_nvecserial.a" "${L}_core.a" -lm

# Fortran driver (fpm release profile + FFLAGS)
cd "$ROOT"
fpm build --profile release --flag "$FFLAGS"
FV=$(fpm run --example bench_fvode --profile release --flag "$FFLAGS" --runner echo | tail -1)

CASES=(
    "robertson" "vdp" "kepler"
    "brusselator 16" "brusselator 64" "brusselator 256" "brusselator 1024" "brusselator 4096"
    "heat2d 10" "heat2d 20" "heat2d 40" "heat2d 80"
)

echo "solver,problem,n,nst,nfe,nje,nli,us_per_solve,nrep,checksum" > "$OUT"
for c in "${CASES[@]}"; do
    # shellcheck disable=SC2086
    "$HERE/build/bench_cvode" $c | tee -a "$OUT"
    # shellcheck disable=SC2086
    "$FV" $c | tee -a "$OUT"
done
echo "wrote $OUT"
