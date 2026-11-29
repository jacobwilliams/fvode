/* -----------------------------------------------------------------------------
 * Speed benchmark: C CVODE (SUNDIALS v7.9.0).
 *
 * The same problems, tolerances, solver setups and timing method as
 * benchmark/fortran/bench_fvode.f90. Each "solve" is a complete integration:
 * create the integrator, vectors and solvers, integrate from t0 to tfinal in
 * one CVode call, read the counters, and free everything. The SUNContext is
 * created once (it has no FVODE counterpart).
 *
 * Usage: bench_cvode <problem> [size]
 *   robertson | vdp | kepler | brusselator N | heat2d M
 * Prints one CSV line:
 *   solver,problem,n,nst,nfe,nje,nli,us_per_solve,nrep,checksum
 * ---------------------------------------------------------------------------*/
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include <cvode/cvode.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sunlinsol/sunlinsol_band.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunlinsol/sunlinsol_spgmr.h>
#include <sunmatrix/sunmatrix_band.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunnonlinsol/sunnonlinsol_fixedpoint.h>

#define PI 3.141592653589793238462643383279502884

enum { ROBERTSON, VDP, KEPLER, BRUSSELATOR, HEAT2D };

static int problem;    /* which problem */
static sunindextype n; /* number of equations */
static int nb;         /* Brusselator grid points / heat grid points per side */

/* ---------------------------------------------------------------- problems */

/* Robertson chemical kinetics */

static int f_robertson(sunrealtype t, N_Vector y, N_Vector ydot, void* ud)
{
  sunrealtype* u  = N_VGetArrayPointer(y);
  sunrealtype* du = N_VGetArrayPointer(ydot);
  du[0] = -0.04 * u[0] + 1.0e4 * u[1] * u[2];
  du[2] = 3.0e7 * u[1] * u[1];
  du[1] = -du[0] - du[2];
  return 0;
}

/* van der Pol oscillator in the stiff scaling of Hairer & Wanner (VDPOL),
 * eps = 1e-3 */
static int f_vdp(sunrealtype t, N_Vector y, N_Vector ydot, void* ud)
{
  const sunrealtype eps = 1.0e-3;
  sunrealtype* u        = N_VGetArrayPointer(y);
  sunrealtype* du       = N_VGetArrayPointer(ydot);
  du[0] = u[1];
  du[1] = ((1.0 - u[0] * u[0]) * u[1] - u[0]) / eps;
  return 0;
}

/* two-body (Kepler) problem, mu = 1 */
static int f_kepler(sunrealtype t, N_Vector y, N_Vector ydot, void* ud)
{
  sunrealtype* u  = N_VGetArrayPointer(y);
  sunrealtype* du = N_VGetArrayPointer(ydot);
  sunrealtype r   = sqrt(u[0] * u[0] + u[1] * u[1]);
  sunrealtype r3  = r * r * r;
  du[0] = u[2];
  du[1] = u[3];
  du[2] = -u[0] / r3;
  du[3] = -u[1] / r3;
  return 0;
}

/* 1-D Brusselator (Hairer & Wanner II), y = [u1, v1, u2, v2, ...] */
static int f_brusselator(sunrealtype t, N_Vector y, N_Vector ydot, void* ud)
{
  const sunrealtype A = 1.0, B = 3.0, alpha = 1.0 / 50.0;
  sunrealtype* w  = N_VGetArrayPointer(y);
  sunrealtype* dw = N_VGetArrayPointer(ydot);
  sunrealtype c   = alpha * (nb + 1) * (nb + 1);
  for (int i = 0; i < nb; i++)
  {
    sunrealtype u  = w[2 * i];
    sunrealtype v  = w[2 * i + 1];
    sunrealtype ul = (i == 0) ? 1.0 : w[2 * i - 2];
    sunrealtype vl = (i == 0) ? 3.0 : w[2 * i - 1];
    sunrealtype ur = (i == nb - 1) ? 1.0 : w[2 * i + 2];
    sunrealtype vr = (i == nb - 1) ? 3.0 : w[2 * i + 3];
    dw[2 * i]     = A + u * u * v - (B + 1.0) * u + c * (ul - 2.0 * u + ur);
    dw[2 * i + 1] = B * u - u * u * v + c * (vl - 2.0 * v + vr);
  }
  return 0;
}

/* 2-D heat equation on the unit square, M x M interior points, u = 0 on the
 * boundary; u(i,j) is stored at [i + j*M] */
static int f_heat2d(sunrealtype t, N_Vector y, N_Vector ydot, void* ud)
{
  sunrealtype* u  = N_VGetArrayPointer(y);
  sunrealtype* du = N_VGetArrayPointer(ydot);
  int m           = nb;
  sunrealtype c   = (m + 1) * (m + 1);
  for (int j = 0; j < m; j++)
  {
    for (int i = 0; i < m; i++)
    {
      sunrealtype uc = u[i + j * m];
      sunrealtype ul = (i > 0) ? u[i - 1 + j * m] : 0.0;
      sunrealtype ur = (i < m - 1) ? u[i + 1 + j * m] : 0.0;
      sunrealtype ub = (j > 0) ? u[i + (j - 1) * m] : 0.0;
      sunrealtype ut = (j < m - 1) ? u[i + (j + 1) * m] : 0.0;
      du[i + j * m]  = c * (ul + ur + ub + ut - 4.0 * uc);
    }
  }
  return 0;
}

/* ------------------------------------------------------------------- solve */

typedef struct
{
  long nst, nfe, nje, nli;
  double checksum;
} result_t;

static void check(int flag, const char* what)
{
  if (flag < 0)
  {
    fprintf(stderr, "bench_cvode: %s failed with flag %d\n", what, flag);
    exit(1);
  }
}

/* one complete integration */
static result_t solve(SUNContext ctx)
{
  result_t r   = {0, 0, 0, 0, 0.0};
  N_Vector y   = N_VNew_Serial(n, ctx);
  sunrealtype* yd = N_VGetArrayPointer(y);
  N_Vector atol   = NULL;
  SUNMatrix A     = NULL;
  SUNLinearSolver LS        = NULL;
  SUNNonlinearSolver NLS    = NULL;
  void* mem                 = NULL;
  sunrealtype t0 = 0.0, tf = 0.0, t;

  switch (problem)
  {
  case ROBERTSON:
    yd[0] = 1.0; yd[1] = 0.0; yd[2] = 0.0;
    tf    = 4.0e10;
    mem   = CVodeCreate(CV_BDF, ctx);
    check(CVodeInit(mem, f_robertson, t0, y), "CVodeInit");
    atol = N_VNew_Serial(n, ctx);
    N_VGetArrayPointer(atol)[0] = 1.0e-8;
    N_VGetArrayPointer(atol)[1] = 1.0e-14;
    N_VGetArrayPointer(atol)[2] = 1.0e-6;
    check(CVodeSVtolerances(mem, 1.0e-4, atol), "CVodeSVtolerances");
    A  = SUNDenseMatrix(n, n, ctx);
    LS = SUNLinSol_Dense(y, A, ctx);
    check(CVodeSetLinearSolver(mem, LS, A), "CVodeSetLinearSolver");
    break;
  case VDP:
    yd[0] = 2.0; yd[1] = 0.0;
    tf    = 3.0; /* about two periods */
    mem   = CVodeCreate(CV_BDF, ctx);
    check(CVodeInit(mem, f_vdp, t0, y), "CVodeInit");
    check(CVodeSStolerances(mem, 1.0e-6, 1.0e-6), "CVodeSStolerances");
    A  = SUNDenseMatrix(n, n, ctx);
    LS = SUNLinSol_Dense(y, A, ctx);
    check(CVodeSetLinearSolver(mem, LS, A), "CVodeSetLinearSolver");
    break;
  case KEPLER:
  {
    const sunrealtype e = 0.6;
    yd[0] = 1.0 - e; yd[1] = 0.0; yd[2] = 0.0;
    yd[3] = sqrt((1.0 + e) / (1.0 - e));
    tf    = 20.0 * PI; /* 10 orbits */
    mem   = CVodeCreate(CV_ADAMS, ctx);
    check(CVodeInit(mem, f_kepler, t0, y), "CVodeInit");
    check(CVodeSStolerances(mem, 1.0e-10, 1.0e-10), "CVodeSStolerances");
    NLS = SUNNonlinSol_FixedPoint(y, 0, ctx);
    check(CVodeSetNonlinearSolver(mem, NLS), "CVodeSetNonlinearSolver");
    break;
  }
  case BRUSSELATOR:
    for (int i = 0; i < nb; i++)
    {
      yd[2 * i]     = 1.0 + sin(2.0 * PI * (i + 1) / (nb + 1));
      yd[2 * i + 1] = 3.0;
    }
    tf  = 10.0;
    mem = CVodeCreate(CV_BDF, ctx);
    check(CVodeInit(mem, f_brusselator, t0, y), "CVodeInit");
    check(CVodeSStolerances(mem, 1.0e-6, 1.0e-8), "CVodeSStolerances");
    A  = SUNBandMatrix(n, 2, 2, ctx);
    LS = SUNLinSol_Band(y, A, ctx);
    check(CVodeSetLinearSolver(mem, LS, A), "CVodeSetLinearSolver");
    break;
  case HEAT2D:
    for (int j = 0; j < nb; j++)
    {
      for (int i = 0; i < nb; i++)
      {
        sunrealtype x = (i + 1.0) / (nb + 1), yy = (j + 1.0) / (nb + 1);
        yd[i + j * nb] = 16.0 * x * (1.0 - x) * yy * (1.0 - yy);
      }
    }
    tf  = 0.05;
    mem = CVodeCreate(CV_BDF, ctx);
    check(CVodeInit(mem, f_heat2d, t0, y), "CVodeInit");
    check(CVodeSStolerances(mem, 1.0e-5, 1.0e-8), "CVodeSStolerances");
    LS = SUNLinSol_SPGMR(y, SUN_PREC_NONE, 20, ctx);
    check(CVodeSetLinearSolver(mem, LS, NULL), "CVodeSetLinearSolver");
    break;
  }

  check(CVodeSetMaxNumSteps(mem, 100000), "CVodeSetMaxNumSteps");
  check(CVode(mem, tf, y, &t, CV_NORMAL), "CVode");

  CVodeGetNumSteps(mem, &r.nst);
  CVodeGetNumRhsEvals(mem, &r.nfe);
  if (LS)
  {
    long nfels = 0;
    CVodeGetNumLinRhsEvals(mem, &nfels);
    r.nfe += nfels;
    if (A) CVodeGetNumJacEvals(mem, &r.nje);
    else CVodeGetNumLinIters(mem, &r.nli);
  }
  for (sunindextype i = 0; i < n; i++) r.checksum += yd[i];

  CVodeFree(&mem);
  if (NLS) SUNNonlinSolFree(NLS);
  if (LS) SUNLinSolFree(LS);
  if (A) SUNMatDestroy(A);
  if (atol) N_VDestroy(atol);
  N_VDestroy(y);
  return r;
}

static double now(void)
{
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1.0e-9 * ts.tv_nsec;
}

int main(int argc, char* argv[])
{
  const char* names[] = {"robertson", "vdp", "kepler", "brusselator", "heat2d"};
  if (argc < 2) { fprintf(stderr, "usage: bench_cvode <problem> [size]\n"); return 1; }
  problem = -1;
  for (int i = 0; i < 5; i++) if (strcmp(argv[1], names[i]) == 0) problem = i;
  nb = (argc > 2) ? atoi(argv[2]) : 0;
  switch (problem)
  {
  case ROBERTSON: n = 3; break;
  case VDP: n = 2; break;
  case KEPLER: n = 4; break;
  case BRUSSELATOR: if (nb < 1) nb = 100; n = 2 * nb; break;
  case HEAT2D: if (nb < 1) nb = 30; n = nb * nb; break;
  default: fprintf(stderr, "bench_cvode: unknown problem %s\n", argv[1]); return 1;
  }

  SUNContext ctx;
  check(SUNContext_Create(SUN_COMM_NULL, &ctx), "SUNContext_Create");

  /* warm up, then calibrate: enough repetitions for about 0.2 s per batch */
  result_t r = solve(ctx);
  double t1  = now();
  r          = solve(ctx);
  double once = now() - t1;
  long nrep   = (long)ceil(0.2 / (once > 1.0e-9 ? once : 1.0e-9));
  if (nrep < 1) nrep = 1;

  /* best of 7 batches */
  double best = 1.0e300;
  for (int b = 0; b < 7; b++)
  {
    t1 = now();
    for (long k = 0; k < nrep; k++) r = solve(ctx);
    double dt = (now() - t1) / nrep;
    if (dt < best) best = dt;
  }

  printf("cvode,%s,%ld,%ld,%ld,%ld,%ld,%.4f,%ld,%.15e\n", names[problem], (long)n, r.nst,
         r.nfe, r.nje, r.nli, best * 1.0e6, nrep, r.checksum);
  SUNContext_Free(&ctx);
  return 0;
}
