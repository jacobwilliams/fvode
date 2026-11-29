# Plan: optional optimized LAPACK/BLAS backends

**Status:** proposal. Only the timing test (`benchmark/lapack/`) exists so far.

FVODE's linear algebra is native Fortran, translated from SUNDIALS. That keeps the
library dependency-free and makes the exact comparisons against C possible. This plan adds
*optional* solvers that call an optimized LAPACK/BLAS (Apple Accelerate, OpenBLAS, MKL)
where that pays off. The native solvers stay the default and remain the reference path.

C SUNDIALS already has this split. `SUNLinSol_LapackDense` and `SUNLinSol_LapackBand` sit
next to the native `SUNLinSol_Dense` and `SUNLinSol_Band`, use the same matrix storage,
and have upstream examples (`cvRoberts_dnsL`, `cvAdvDiff_bndL`).

## 1. Measurements

`pixi run bench-lu` (macOS) times FVODE's native dense LU against Accelerate on random
n×n matrices. It times one factorization and one solve with a single right-hand side,
which matches one CVODE Jacobian update and one Newton iteration. The machine was an
Apple M5 (macOS 27), with gfortran 16.2 and `-O3 -funroll-loops -mcpu=native
-fstack-arrays`. Each time is the best of 5 batches of at least 0.1 s.

| n | native `dense_getrf` (µs) | Accelerate `dgetrf` (µs) | factor speed-up | native `dense_getrs` (µs) | Accelerate `dgetrs` (µs) | Accelerate swaps + 2 × `dtrsv` (µs) |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.018 | 0.12 | 0.15× | 0.022 | 0.031 | 0.022 |
| 8 | 0.090 | 0.24 | 0.38× | 0.058 | 0.054 | 0.049 |
| 16 | 0.52 | 0.60 | 0.87× | 0.14 | 0.13 | 0.11 |
| 32 | 3.95 | 3.10 | 1.3× | 0.32 | 0.37 | 0.25 |
| 64 | 27.5 | 11.3 | 2.4× | 0.74 | 2.19 | 0.55 |
| 128 | 218 | 42.2 | 5.2× | 2.06 | 7.22 | 1.44 |
| 256 | 1967 | 189 | 10.4× | 9.12 | 24.7 | 5.91 |
| 512 | 15471 | 1234 | 12.5× | 36.1 | 88.9 | 28.3 |
| 1024 | 119256 | 8159 | 14.6× | 146 | 336 | 68.8 |

The native and LAPACK solutions agree to rounding (relative difference 1e-16 to 6e-14).

Findings:

1. **Factorization.** LAPACK wins from n ≈ 32 and is 10–15× faster from n ≈ 256. Below
   n ≈ 16 its call and blocking overhead makes it *slower* than the native LU, up to 7×
   at n = 4.
2. **`dgetrs` with one right-hand side is slow in Accelerate.** It is 2.5–3.5× slower
   than the native solve from n = 64 on. Applying the row interchanges in a loop and then
   calling BLAS `dtrsv` twice (unit lower, then upper triangle) is 1.3–2× *faster* than
   native. So the LAPACK dense solver should factor with `dgetrf` but solve with
   `dtrsv`. CVODE always solves with one right-hand side.
3. **Threading.** `VECLIB_MAXIMUM_THREADS=1` gives the same times, so Accelerate runs
   these sizes on one thread.
4. **Where it matters.** CVODE factors I − γJ at most every 20 steps, or after a
   convergence failure or a large change in γ, and solves about 1–3 times per step. For
   dense problems with n ≳ 64 the factorization dominates the linear-algebra cost. Then
   the LAPACK solver gives most of the 2.4–15× factorization gain. How much of the total
   run time that is depends on the cost of f and of the difference-quotient Jacobian
   (n evaluations of f per update). This hasn't been measured end to end yet (phase 1).

## 2. Candidates

| Operation | Native today | LAPACK/BLAS | Expected gain | Priority |
|---|---|---|---|---|
| Dense LU factor | `dense_getrf` (unblocked, SUNDIALS) | `dgetrf` | 2.4× at n = 64, 10–15× at n ≥ 256 (measured) | **1** |
| Dense LU solve | `dense_getrs` | row swaps + 2 × `dtrsv` | 1.3–2× from n ≈ 32 (measured); *not* `dgetrs` | 1 (with the factor) |
| Band LU factor | `band_gbtrf` | `dgbtrf` | wide bands only (bandwidth ≳ 20–30); none for `ml = mu = 2` | 2 (measure first) |
| Band LU solve | `band_gbtrs` | `dgbtrs`, or swaps + `dtbsv` | probably small; serial in both | 2 (measure first) |
| Krylov dot products, norms, axpy | `n_vdotprod`, array syntax | `ddot`, `dnrm2`, `daxpy` | ~2–4× while in cache, memory-bound beyond; **changes summation order** | 3 |
| Classical Gram–Schmidt | loop of dot products/updates | 2 × `dgemv` (SUNDIALS' fused `N_VDotProdMulti`) | moderate for large `maxl` | 3 |
| GMRES/Anderson small QR, Hessenberg solves | native | — | none (size `maxl`/`m`) | no |
| Diagonal solver, DQ Jacobians | native | — | none (not linear algebra) | no |

## 3. Design

### 3.1 Solver types

* `sun_linsol_lapackdense` (C: `SUNLinSol_LapackDense`) and `sun_linsol_lapackband` (C:
  `SUNLinSol_LapackBand`). Each extends `sun_linear_solver` with the same
  `setup`/`solve`/`get_type` contract and statistics as the native solvers
  (`SUNLINEARSOLVER_DIRECT`). Each takes a `dense_matrix` or `band_matrix`, so user code
  and CVODE need no changes. Attach them with `cvode%set_linear_solver(sun_linsol_lapackdense(n), dense_matrix(n,n), flag)`.
* **Dense.** `setup`: `dgetrf` on the matrix storage in place (`dense_matrix` is
  column-major with leading dimension n, so there is no copy), keeping the pivots in the
  solver. `solve`: the row interchanges in a Fortran loop, then `dtrsv('L','N','U')` and
  `dtrsv('U','N','N')` (§1, finding 2). A zero pivot gives `SUNLS_LUFACT_FAIL` with the
  same `last_flag` convention as the native solver.
* **Band.** `band_matrix` storage with `smu = mu + ml` is LAPACK's band layout
  (`LDAB = 2*ml + mu + 1`, the extra rows for fill-in), as in C SUNDIALS, so `dgbtrf`
  works on it in place. Whether `dgbtrs` or swaps plus `dtbsv` is faster is still to be
  measured (§1 found that `dgetrs` is slow).
* **Integer kinds.** Accelerate's current interface has an ILP64 variant
  (`dgetrf$NEWLAPACK$ILP64`, 64-bit integers). That matches FVODE's default `ip = int64`,
  so sizes and pivots pass through unchanged. Reference LAPACK, OpenBLAS and MKL as
  normally packaged are LP64 (32-bit integers). They need a `lapack_int` kind, a
  separate 32-bit pivot array and a size check (n < 2³¹).
* **Symbol names.** Accelerate's current interface uses symbol names that need
  `bind(c, name='dgetrf$NEWLAPACK$ILP64')`, passing the hidden character lengths
  explicitly, as in `benchmark/lapack/app/bench_lu.f90`. Its legacy `dgetrf_` symbols
  are LP64 and deprecated. Other LAPACKs use plain Fortran external interfaces
  (`dgetrf_`). Choose with a preprocessor macro.

### 3.2 Build and packaging

fpm can't make a dependency optional, and it can't link a macOS framework through
`link = [...]`. The options:

* **A (recommended): preprocessor-guarded module in the main library.** Add
  `src/linsol/fvode_linsol_lapack.F90`, compiled to an empty module unless `-DFVODE_LAPACK`
  is given. With `-DFVODE_LAPACK_ACCELERATE`, it uses the Accelerate ILP64 names;
  otherwise it uses LP64 `dgetrf_` etc. Users opt in with:
  * macOS: `fpm build --flag "-DFVODE_LAPACK -DFVODE_LAPACK_ACCELERATE" --link-flag "-framework Accelerate"`;
  * elsewhere: `fpm build --flag -DFVODE_LAPACK --link-flag "-llapack -lblas"`.

  The default build is unchanged and needs no LAPACK.
* **B: a separate fpm package** (e.g. `fvode-lapack`) depending on `fvode`, with
  `[build] link = ["lapack", "blas"]`. This is cleaner, but fpm git dependencies can't
  point into a subdirectory of the FVODE repo, so it would need its own repository. It
  also still needs `--link-flag` for Accelerate.

**pixi.** Add a `lapack` feature and environment. On Linux, use conda-forge `liblapack`
and `libblas`; OpenBLAS is the default backend, and the BLAS switch also offers
MKL and, on macOS, Accelerate variants (to be verified). On macOS, link the system
Accelerate framework directly. Tasks: `test-lapack`, `bench-lu`, `examples-lapack`.

### 3.3 Selection guidance

Don't switch automatically. Document it instead: LAPACK dense for n ≳ 32–64, native
below that (§1, finding 1). A later option could pick the backend by size inside one
solver type, but that hides which code ran, so that's deferred.

## 4. Verification

The LAPACK paths are not bitwise-identical to C, and C SUNDIALS' own LAPACK solvers
aren't bitwise-reproducible across LAPACK builds either. So they are checked with
tolerances:

1. **Unit tests** (`test/test_lapack.f90`, built only with `-DFVODE_LAPACK`):
   * factor and solve random and ill-conditioned systems, and compare with the native
     solver (relative tolerance);
   * zero-pivot detection (`SUNLS_LUFACT_FAIL`);
   * band storage round trip with `smu = mu + ml`;
   * the ILP64/LP64 size check.
2. **Integrator.** Run `cv_roberts_dns` and `cv_direct_demo` with the LAPACK solver.
   Solutions must agree with the native runs within the integration tolerance, and step
   counts should be close.
3. **Ports of the upstream LAPACK examples** `cvRoberts_dnsL` and `cvAdvDiff_bndL`, added
   to `compare_examples.py` with a tolerance comparison. C SUNDIALS would then need a
   second reference build with `-DSUNDIALS_ENABLE_LAPACK=ON` against the same LAPACK.
4. The native solvers, `compare-exact` and `compare-examples` stay as they are.

## 5. Phases

1. **Dense LAPACK solver.**
   * Write `sun_linsol_lapackdense` (Accelerate ILP64 first, then LP64), with its unit
     tests and the `cv_roberts_dnsL` port.
   * Add a dense stiff problem to the CVODE-vs-FVODE benchmark, for example a
     Brusselator-type reaction–diffusion system with a dense Jacobian, n = 50–500. Run
     it with native FVODE, LAPACK FVODE, native CVODE and CVODE + `SUNLinSol_LapackDense`
     to measure the end-to-end gain.
2. **Band LAPACK solver.**
   * First extend `bench_lu` to band matrices (narrow and wide bands; `dgbtrf`/`dgbtrs`
     vs swaps + `dtbsv`).
   * Then write `sun_linsol_lapackband`, its unit tests and the `cv_advdiff_bndL` port.
   * Skip it if the measured gain for realistic bandwidths is small.
3. **Optional BLAS reductions in the Krylov solvers.** Put `ddot`/`dnrm2`/`daxpy` and a
   `dgemv`-based classical Gram–Schmidt behind a separate macro (`-DFVODE_BLAS_VECTOR_OPS`),
   off by default because the summation order changes. Benchmark against the heat2d case.
4. **Documentation and CI.**
   * README section with the opt-in build lines and the selection guidance.
   * FORD pages for the new types.
   * A CI job building and testing with `-DFVODE_LAPACK` on Linux (OpenBLAS) and macOS
     (Accelerate).

## 6. Risks

| Risk | Mitigation |
|---|---|
| Slower than native for small n | Native stays the default; documented threshold (§3.3) |
| Results not bitwise-reproducible | Tolerance-based tests; the native solvers remain the reference path |
| LP64/ILP64 mismatch (silent memory corruption) | `lapack_int` kind chosen by macro; size check; unit test with a pivot near the end |
| Accelerate's interface or symbol names change between macOS releases | Keep the binding in one module; `bench-lu` doubles as a link test |
| Library-level threading (OpenBLAS, MKL) competing with user threads | Document `OPENBLAS_NUM_THREADS`/`MKL_NUM_THREADS`; Accelerate stayed single-threaded at these sizes |
| fpm can't express optional dependencies or frameworks | Option A (preprocessor + `--link-flag`), documented build lines and pixi tasks |
| Windows | No LAPACK feature on win-64 initially; the native solvers still work |

## 7. Open questions

* Option A or B for packaging (§3.2)?
* Should the LP64 build support 32-bit FVODE indices (`-DINT32`) directly, without
  conversion?
* Should phase 3 go ahead at all, given that it gives up exact agreement with C in the
  Krylov path?
