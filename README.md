FVODE: Modern Fortran port of CVODE

**Status:** early development. See [PLAN.md](PLAN.md) for the conversion plan and progress.

FVODE is a native Modern Fortran translation of the CVODE ODE integrator from
[SUNDIALS](https://github.com/LLNL/sundials) v7.9.0. The goal is a faithful
translation: given the same problem and options, FVODE should take exactly the same
steps as CVODE. This is checked by comparing step-by-step traces against the C library.

### History: from Fortran to C and back

CVODE comes from a long line of Fortran solvers developed at Lawrence Livermore
National Laboratory (LLNL):

* **GEAR** and **EPISODE** (1970s) were Hindmarsh's and Byrne's early
  implementations of the Adams and BDF methods, building on Gear's DIFSUB.
* **LSODE** (part of ODEPACK, 1980s) became the standard Fortran stiff/non-stiff
  solver.
* **VODE** (Brown, Byrne and Hindmarsh, 1989) combined EPISODE's
  variable-coefficient Adams and BDF methods, written in Nordsieck form, with the
  user interface and design of LSODE. `DVODE` is its double-precision version.
  **VODPK** added Krylov (preconditioned GMRES) linear solvers for large systems.
* **CVODE** (Cohen and Hindmarsh, 1994) rewrote VODE and VODPK in C. It was
  followed by the parallel PVODE, and both were merged into the
  [SUNDIALS](https://github.com/LLNL/sundials) suite in the early 2000s. CVODE has
  been developed in C ever since. It now has more linear and nonlinear solver
  options, root finding, constraint handling, projection and more.

FVODE brings CVODE back to Fortran, this time as Modern Fortran with derived
types, type-bound procedures, submodules and an fpm build. All of SUNDIALS'
improvements since the split are kept.

For the Fortran predecessor itself, see
[DVODE](https://github.com/jacobwilliams/dvode), a modernized (Fortran 2008+)
edition of the original `DVODE`. The two solvers share the same core method, and
the solver comparison test (`pixi run solver-comparison`) runs them side by side:
for the same tolerance they use essentially the same number of function
evaluations.

### Building

Everything runs through [pixi](https://pixi.sh):

```
pixi run build      # build the library (fpm)
pixi run test       # run the unit tests
pixi run docs       # FORD documentation in ./doc
```

### Example

The Robertson chemical kinetics problem, a classic stiff test case, solved with
BDF, a Newton iteration and a dense direct linear solver. The Jacobian is
approximated by difference quotients.

```fortran
program robertson

    use fvode                                     ! kinds and constants
    use fvode_core,          only: cvode_solver
    use fvode_matrix,        only: dense_matrix
    use fvode_linsol_direct, only: sun_linsol_dense

    implicit none

    type(cvode_solver) :: cvode
    real(wp) :: y(3), t, tout
    integer  :: i, flag

    y = [1.0_wp, 0.0_wp, 0.0_wp]                  ! initial condition at t = 0

    call cvode%create(CV_BDF, flag)               ! BDF method for a stiff problem
    call cvode%init(rhs, 0.0_wp, y, flag)
    call cvode%sv_tolerances(1.0e-4_wp, [1.0e-8_wp, 1.0e-14_wp, 1.0e-6_wp], flag)
    call cvode%set_linear_solver(sun_linsol_dense(3_ip), dense_matrix(3_ip, 3_ip), flag)

    tout = 0.4_wp
    do i = 1, 6
        call cvode%solve(tout, y, t, CV_NORMAL, flag)
        if (flag < 0) error stop 'integration failed'
        write(*,'(a,es10.3,a,3es14.6)') 't = ', t, '   y =', y
        tout = tout * 10.0_wp
    end do

    write(*,'(a,i0,a,i0)') 'steps: ', cvode%get_num_steps(), &
                           '   rhs evals: ', cvode%get_num_rhs_evals()
    call cvode%destroy()

contains

    function rhs(me, t, y, ydot) result(retval)
        !! Robertson chemical kinetics: ydot = f(t, y)
        class(cvode_solver), intent(inout) :: me
        real(wp), intent(in)  :: t, y(:)
        real(wp), intent(out) :: ydot(:)
        integer :: retval
        ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
        ydot(3) =  3.0e7_wp*y(2)**2
        ydot(2) = -ydot(1) - ydot(3)
        retval = 0                                ! 0 = success
    end function rhs

end program robertson
```

Output:

```
t =  4.000E-01   y =  9.851641E-01  3.386242E-05  1.480205E-02
t =  4.000E+00   y =  9.055097E-01  2.240338E-05  9.446793E-02
t =  4.000E+01   y =  7.157956E-01  9.183493E-06  2.841952E-01
t =  4.000E+02   y =  4.505294E-01  3.223044E-06  5.494674E-01
t =  4.000E+03   y =  1.831814E-01  8.940625E-07  8.168177E-01
t =  4.000E+04   y =  3.897848E-02  1.621552E-07  9.610214E-01
steps: 389   rhs evals: 586
```

To use FVODE in your own fpm project, add it as a dependency in `fpm.toml`:

```toml
[dependencies]
fvode = { git = "https://github.com/jacobwilliams/fvode" }
```

For non-stiff problems, use `CV_ADAMS` and attach the fixed-point nonlinear
solver instead of a linear solver:
`call cvode%set_nonlinear_solver(sun_nonlinsol_fixedpoint(n, 0), flag)` from
`fvode_nonlinsol_fixedpoint` (see
[example/cv_analytic_fp.f90](example/cv_analytic_fp.f90)). To pass problem data to
the right-hand side, extend `cvode_solver` with your own components and use
`select type` inside the function. The programs in [example/](example/) are
ports of the SUNDIALS C examples and show this and the other solver options.

### Performance

FVODE's speed was compared with the C CVODE from SUNDIALS v7.9.0, on the same problems
with the same solver setups and tolerances. On small systems FVODE is 15–30% faster.
On large systems the two are within about 10% of each other.

![CVODE vs FVODE wall time](benchmark/results/speed.png)

| Problem | n | Solver setup | CVODE (µs) | FVODE (µs) | FVODE / CVODE | steps (C / F) |
|---|---:|---|---:|---:|---:|---:|
| Robertson kinetics, t ≤ 4e10 | 3 | BDF, dense, DQ Jacobian | 118.9 | 90.0 | 0.76 | 620 / 587 |
| van der Pol (VDPOL, ε = 1e-3), t ≤ 3 | 2 | BDF, dense, DQ Jacobian | 224.4 | 154.7 | 0.69 | 1165 / 1146 |
| Kepler orbit (e = 0.6), 10 orbits | 4 | Adams, fixed point | 605.1 | 484.8 | 0.80 | 3065 / 3065 |
| 1-D Brusselator, t ≤ 10 | 32 | BDF, band, DQ Jacobian | 168.4 | 141.2 | 0.84 | 222 / 222 |
| | 128 | | 520.5 | 499.1 | 0.96 | 221 / 221 |
| | 512 | | 1820.6 | 2004.0 | 1.10 | 221 / 221 |
| | 2048 | | 7864.9 | 8106.5 | 1.03 | 222 / 222 |
| | 8192 | | 31695.6 | 34484.2 | 1.09 | 223 / 223 |
| 2-D heat equation, t ≤ 0.05 | 100 | BDF, GMRES (no preconditioner) | 66.8 | 64.5 | 0.97 | 40 / 40 |
| | 400 | | 328.5 | 322.5 | 0.98 | 52 / 52 |
| | 1600 | | 2200.4 | 2136.1 | 0.97 | 59 / 59 |
| | 6400 | | 17227.0 | 16894.7 | 0.98 | 67 / 67 |

Times are wall time per complete solve. Each solve creates the integrator, vectors and
solvers, integrates from t0 to the final time in one call, reads the counters, and
frees everything. The C `SUNContext` is created once, since FVODE has no equivalent.
Each time is the best of 7 batches, and each batch runs at least 0.2 s. The machine was
an Apple M5 (arm64) running macOS. Run-to-run variation is a few percent.

* **Same work.** The two codes take the same steps and make the same number of function
  and Jacobian evaluations and linear iterations. The exception is the two long stiff
  runs (Robertson, van der Pol). There the C and Fortran compilers round slightly
  differently (fused multiply-adds), and the step sequences drift apart by 1–5%. FVODE
  is also faster per step on those two.
* **Small systems.** On small systems, fixed costs per step dominate. These are
  probably lower in FVODE because its vector operations are inlined array expressions.
  In C, each `N_Vector`, `SUNMatrix` and `SUNLinearSolver` operation is a separate call
  through a function pointer.
* **Large banded systems.** The largest Brusselator runs are 3–10% slower in FVODE.
  Most of that time is the band triangular solve (`gbtrs`), the same serial algorithm
  in both codes.
* **Krylov solvers.** For GMRES, FVODE's dot products and norms add their terms in
  the same order as C, but compute the products as a vector first. Otherwise gfortran
  turns each sum into one long chain of fused multiply-adds, which was about 20%
  slower on this problem.

**Compiler flags**

| | Compiler | Flags |
|---|---|---|
| SUNDIALS (C) | clang 21.1 (conda-forge) | CMake `Release` build (`-O3 -DNDEBUG`) plus `-mcpu=native`; static libraries; `SUNDIALS_LOGGING_LEVEL=0`; error checks, profiling and monitoring off |
| Benchmark driver (C) | clang 21.1 | `-O3 -DNDEBUG -mcpu=native` |
| FVODE | gfortran 16.2 (conda-forge) | the fpm `release` profile (`-O3 -funroll-loops`) plus `-mcpu=native -fstack-arrays` |

The SUNDIALS settings follow the performance notes in the SUNDIALS installation guide:
logging, extra error checks, profiling and monitoring all cost time. For FVODE,
`-fstack-arrays` (automatic arrays on the stack instead of the heap) gained a few
percent on the Kepler and Brusselator problems. Very large systems may then need a
larger stack (`ulimit -s`). Use `-march=native` instead of `-mcpu=native` on x86.
These flags made no measurable difference: `-flto`, `-Ofast`, `-fno-unroll-loops`.
Global `-ffp-contract=off` sped up GMRES but slowed down the small systems; the
reduction kernels above get the GMRES speed-up without that cost.

To reproduce (the `reference` environment builds the optimized SUNDIALS once):

```
pixi run -e reference bench   # writes benchmark/results/benchmark.csv
pixi run bench-plot           # writes benchmark/results/speed.png and prints the table
```

The drivers are [benchmark/bench_cvode.c](benchmark/bench_cvode.c) and
[benchmark/fortran/bench_fvode.f90](benchmark/fortran/bench_fvode.f90). Set
`FVODE_BENCH_FFLAGS` to try other FVODE flags.

### Verifying against the C reference

The `reference` environment builds the pinned C SUNDIALS and runs the trace drivers
in [reference/](reference/):

```
pixi run -e reference ref-build   # fetch + build SUNDIALS v7.9.0 (once)
pixi run -e reference ref-run     # run the C trace drivers, regenerate test data
pixi run -e reference compare     # compare FVODE traces against the C traces
```

### License

FVODE is released under the [MIT License](LICENSE).

FVODE is derived from SUNDIALS, which is Copyright (c) 2002-2026, Lawrence Livermore
National Security, Southern Methodist University, University of Maryland Baltimore
County, and the SUNDIALS contributors, and is distributed under the BSD 3-Clause
License. The SUNDIALS license and notice are reproduced in
[LICENSE-SUNDIALS](LICENSE-SUNDIALS).

### References

* Original CVODE: https://github.com/LLNL/sundials
* A. C. Hindmarsh et al., "SUNDIALS: Suite of Nonlinear and Differential/Algebraic
  Equation Solvers," ACM Trans. Math. Softw. 31(3), 2005.
* D. J. Gardner et al., "Enabling new flexibility in the SUNDIALS suite of nonlinear
  and differential/algebraic equation solvers," ACM Trans. Math. Softw. 48(3), 2022.
* Modernized DVODE: https://github.com/jacobwilliams/dvode
* Modernized ODEPACK (LSODE): https://github.com/jacobwilliams/odepack
* G. D. Byrne and A. C. Hindmarsh, "A Polyalgorithm for the Numerical Solution of
  Ordinary Differential Equations," ACM Trans. Math. Softw. 1(1), 1975 (EPISODE).
* A. C. Hindmarsh, "ODEPACK, A Systematized Collection of ODE Solvers," in
  *Scientific Computing*, R. S. Stepleman et al. (eds.), North-Holland, 1983 (LSODE).
* P. N. Brown, G. D. Byrne and A. C. Hindmarsh, "VODE: A Variable-Coefficient ODE
  Solver," SIAM J. Sci. Stat. Comput. 10(5), 1989.
* S. D. Cohen and A. C. Hindmarsh, "CVODE, a Stiff/Nonstiff ODE Solver in C,"
  Computers in Physics 10(2), 1996.
