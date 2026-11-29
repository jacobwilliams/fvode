!*****************************************************************************************
!>
!  Speed benchmark: FVODE.
!
!  The same problems, tolerances, solver setups and timing method as
!  `benchmark/bench_cvode.c` (C CVODE). Each "solve" is a complete
!  integration: create the integrator and solvers, integrate from t0 to
!  tfinal in one `solve` call, read the counters, and free everything.
!
!  Usage: `bench_fvode <problem> [size]` with problem one of `robertson`,
!  `vdp`, `kepler`, `brusselator N`, `heat2d M`. Prints one CSV line:
!  `solver,problem,n,nst,nfe,nje,nli,us_per_solve,nrep,checksum`.

    module bench_fvode_problems

    use fvode
    use fvode_core, only: cvode_solver

    implicit none

    private

    real(wp),parameter,public :: PI = acos(-1.0_wp)  !! pi

    integer,public :: nb = 0  !! Brusselator grid points, or heat grid points per side

    public :: f_robertson, f_vdp, f_kepler, f_brusselator, f_heat2d

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Robertson chemical kinetics.

    function f_robertson(me, t, y, ydot) result(retval)
    class(cvode_solver),intent(inout) :: me  !! the solver
    real(wp),intent(in) :: t  !! time
    real(wp),dimension(:),intent(in) :: y  !! state
    real(wp),dimension(:),intent(out) :: ydot  !! f(t, y)
    integer :: retval  !! 0: success
    ydot(1) = -0.04_wp * y(1) + 1.0e4_wp * y(2) * y(3)
    ydot(3) = 3.0e7_wp * y(2) * y(2)
    ydot(2) = -ydot(1) - ydot(3)
    retval = 0
    end function f_robertson
!*****************************************************************************************

!*****************************************************************************************
!>
!  van der Pol oscillator in the stiff scaling of Hairer and Wanner
!  (VDPOL), eps = 1e-3.

    function f_vdp(me, t, y, ydot) result(retval)
    class(cvode_solver),intent(inout) :: me  !! the solver
    real(wp),intent(in) :: t  !! time
    real(wp),dimension(:),intent(in) :: y  !! state
    real(wp),dimension(:),intent(out) :: ydot  !! f(t, y)
    integer :: retval  !! 0: success
    real(wp),parameter :: eps = 1.0e-3_wp  !! stiffness parameter
    ydot(1) = y(2)
    ydot(2) = ((1.0_wp - y(1) * y(1)) * y(2) - y(1)) / eps
    retval = 0
    end function f_vdp
!*****************************************************************************************

!*****************************************************************************************
!>
!  Two-body (Kepler) problem, mu = 1.

    function f_kepler(me, t, y, ydot) result(retval)
    class(cvode_solver),intent(inout) :: me  !! the solver
    real(wp),intent(in) :: t  !! time
    real(wp),dimension(:),intent(in) :: y  !! state (position, velocity)
    real(wp),dimension(:),intent(out) :: ydot  !! f(t, y)
    integer :: retval  !! 0: success
    real(wp) :: r, r3  !! radius and its cube
    r  = sqrt(y(1) * y(1) + y(2) * y(2))
    r3 = r * r * r
    ydot(1) = y(3)
    ydot(2) = y(4)
    ydot(3) = -y(1) / r3
    ydot(4) = -y(2) / r3
    retval = 0
    end function f_kepler
!*****************************************************************************************

!*****************************************************************************************
!>
!  1-D Brusselator (Hairer and Wanner II), `y = [u1, v1, u2, v2, ...]`.

    function f_brusselator(me, t, y, ydot) result(retval)
    class(cvode_solver),intent(inout) :: me  !! the solver
    real(wp),intent(in) :: t  !! time
    real(wp),dimension(:),intent(in) :: y  !! state
    real(wp),dimension(:),intent(out) :: ydot  !! f(t, y)
    integer :: retval  !! 0: success
    real(wp),parameter :: A = 1.0_wp, B = 3.0_wp, alpha = 1.0_wp / 50.0_wp  !! model parameters
    real(wp) :: c, u, v, ul, vl, ur, vr  !! diffusion coefficient, point values and neighbours
    integer :: i  !! grid point
    c = alpha * (nb + 1) * (nb + 1)
    do i = 1, nb
        u = y(2*i-1)
        v = y(2*i)
        if (i == 1) then
            ul = 1.0_wp; vl = 3.0_wp
        else
            ul = y(2*i-3); vl = y(2*i-2)
        end if
        if (i == nb) then
            ur = 1.0_wp; vr = 3.0_wp
        else
            ur = y(2*i+1); vr = y(2*i+2)
        end if
        ydot(2*i-1) = A + u * u * v - (B + 1.0_wp) * u + c * (ul - 2.0_wp * u + ur)
        ydot(2*i)   = B * u - u * u * v + c * (vl - 2.0_wp * v + vr)
    end do
    retval = 0
    end function f_brusselator
!*****************************************************************************************

!*****************************************************************************************
!>
!  2-D heat equation on the unit square, M x M interior points, u = 0 on the
!  boundary; u(i,j) is stored at `i + (j-1)*M`.

    function f_heat2d(me, t, y, ydot) result(retval)
    class(cvode_solver),intent(inout) :: me  !! the solver
    real(wp),intent(in) :: t  !! time
    real(wp),dimension(:),intent(in) :: y  !! state
    real(wp),dimension(:),intent(out) :: ydot  !! f(t, y)
    integer :: retval  !! 0: success
    real(wp) :: c, uc, ul, ur, ub, ut  !! 1/h**2, centre and neighbour values
    integer :: i, j, m  !! grid indices and points per side
    m = nb
    c = real((m + 1) * (m + 1), wp)
    do j = 1, m
        do i = 1, m
            uc = y(i + (j-1)*m)
            ul = 0.0_wp; ur = 0.0_wp; ub = 0.0_wp; ut = 0.0_wp
            if (i > 1) ul = y(i-1 + (j-1)*m)
            if (i < m) ur = y(i+1 + (j-1)*m)
            if (j > 1) ub = y(i + (j-2)*m)
            if (j < m) ut = y(i + j*m)
            ydot(i + (j-1)*m) = c * (ul + ur + ub + ut - 4.0_wp * uc)
        end do
    end do
    retval = 0
    end function f_heat2d
!*****************************************************************************************

    end module bench_fvode_problems
!*****************************************************************************************

!*****************************************************************************************
!>
!  The benchmark driver (see the module above).

    program bench_fvode

    use iso_fortran_env, only: int64
    use fvode
    use fvode_core, only: cvode_solver
    use fvode_matrix, only: dense_matrix, band_matrix
    use fvode_linsol_direct, only: sun_linsol_dense, sun_linsol_band
    use fvode_linsol_spgmr, only: sun_linsol_spgmr
    use fvode_nonlinsol_fixedpoint, only: sun_nonlinsol_fixedpoint
    use bench_fvode_problems

    implicit none

    type :: result_type
        !! counters and checksum of one integration
        integer(li) :: nst = 0  !! steps
        integer(li) :: nfe = 0  !! f evaluations (including the linear solver's)
        integer(li) :: nje = 0  !! Jacobian evaluations
        integer(li) :: nli = 0  !! linear (Krylov) iterations
        real(wp) :: checksum = 0.0_wp  !! sum of the final solution
    end type result_type

    character(len=*),dimension(5),parameter :: names = &
        [character(len=11) :: 'robertson', 'vdp', 'kepler', 'brusselator', 'heat2d']  !! problem names
    character(len=32) :: arg  !! command-line argument
    character(len=32) :: csum  !! the checksum as text
    integer :: problem  !! problem index (1-5)
    integer :: n  !! number of equations
    integer :: i, b  !! counters
    integer(int64) :: k, nrep  !! repetition counter and repetitions per batch
    real(wp) :: once, dt, best  !! timings (s)
    type(result_type) :: r  !! result of the last solve

    if (command_argument_count() < 1) error stop 'usage: bench_fvode <problem> [size]'
    call get_command_argument(1, arg)
    problem = 0
    do i = 1, size(names)
        if (trim(arg) == trim(names(i))) problem = i
    end do
    if (command_argument_count() > 1) then
        call get_command_argument(2, arg)
        read(arg, *) nb
    end if
    select case (problem)
    case (1); n = 3
    case (2); n = 2
    case (3); n = 4
    case (4); if (nb < 1) nb = 100; n = 2 * nb
    case (5); if (nb < 1) nb = 30;  n = nb * nb
    case default; error stop 'bench_fvode: unknown problem'
    end select

    ! warm up, then calibrate: enough repetitions for about 0.2 s per batch
    r = solve()
    once = now()
    r = solve()
    once = now() - once
    nrep = max(1_int64, ceiling(0.2_wp / max(once, 1.0e-9_wp), int64))

    ! best of 7 batches
    best = huge(1.0_wp)
    do b = 1, 7
        dt = now()
        do k = 1, nrep
            r = solve()
        end do
        dt = (now() - dt) / nrep
        best = min(best, dt)
    end do

    write(csum,'(es22.15)') r%checksum
    write(*,'(a,",",a,5(",",i0),",",f0.4,",",i0,",",a)') 'fvode', trim(names(problem)), n, &
        r%nst, r%nfe, r%nje, r%nli, best * 1.0e6_wp, nrep, trim(adjustl(csum))

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Wall-clock time (s).

    function now() result(t)
    real(wp) :: t  !! seconds since an arbitrary origin
    integer(int64) :: count, rate  !! clock count and rate
    call system_clock(count, rate)
    t = real(count, wp) / real(rate, wp)
    end function now
!*****************************************************************************************

!*****************************************************************************************
!>
!  One complete integration of the selected problem.

    function solve() result(r)
    type(result_type) :: r  !! counters and checksum
    type(cvode_solver) :: cvode  !! the integrator
    real(wp),dimension(n) :: y  !! solution
    real(wp) :: t, tf, e, x, yy  !! times, eccentricity, grid coordinates
    integer :: flag, i, j  !! return flag, grid indices
    logical :: has_ls, has_matrix  !! linear solver / matrix attached?

    has_ls = .true.
    has_matrix = .true.
    select case (problem)
    case (1)
        y = [1.0_wp, 0.0_wp, 0.0_wp]
        tf = 4.0e10_wp
        call cvode%create(CV_BDF, flag)
        call cvode%init(f_robertson, 0.0_wp, y, flag)
        call cvode%sv_tolerances(1.0e-4_wp, [1.0e-8_wp, 1.0e-14_wp, 1.0e-6_wp], flag)
        call cvode%set_linear_solver(sun_linsol_dense(int(n,ip)), dense_matrix(int(n,ip), int(n,ip)), flag)
    case (2)
        y = [2.0_wp, 0.0_wp]
        tf = 3.0_wp  ! about two periods
        call cvode%create(CV_BDF, flag)
        call cvode%init(f_vdp, 0.0_wp, y, flag)
        call cvode%ss_tolerances(1.0e-6_wp, 1.0e-6_wp, flag)
        call cvode%set_linear_solver(sun_linsol_dense(int(n,ip)), dense_matrix(int(n,ip), int(n,ip)), flag)
    case (3)
        e = 0.6_wp
        y = [1.0_wp - e, 0.0_wp, 0.0_wp, sqrt((1.0_wp + e) / (1.0_wp - e))]
        tf = 20.0_wp * PI  ! 10 orbits
        call cvode%create(CV_ADAMS, flag)
        call cvode%init(f_kepler, 0.0_wp, y, flag)
        call cvode%ss_tolerances(1.0e-10_wp, 1.0e-10_wp, flag)
        call cvode%set_nonlinear_solver(sun_nonlinsol_fixedpoint(n, 0), flag)
        has_ls = .false.
    case (4)
        do i = 1, nb
            y(2*i-1) = 1.0_wp + sin(2.0_wp * PI * i / (nb + 1))
            y(2*i)   = 3.0_wp
        end do
        tf = 10.0_wp
        call cvode%create(CV_BDF, flag)
        call cvode%init(f_brusselator, 0.0_wp, y, flag)
        call cvode%ss_tolerances(1.0e-6_wp, 1.0e-8_wp, flag)
        call cvode%set_linear_solver(sun_linsol_band(int(n,ip)), band_matrix(int(n,ip), 2_ip, 2_ip), flag)
    case (5)
        do j = 1, nb
            do i = 1, nb
                x  = real(i, wp) / (nb + 1)
                yy = real(j, wp) / (nb + 1)
                y(i + (j-1)*nb) = 16.0_wp * x * (1.0_wp - x) * yy * (1.0_wp - yy)
            end do
        end do
        tf = 0.05_wp
        call cvode%create(CV_BDF, flag)
        call cvode%init(f_heat2d, 0.0_wp, y, flag)
        call cvode%ss_tolerances(1.0e-5_wp, 1.0e-8_wp, flag)
        call cvode%set_linear_solver(sun_linsol_spgmr(n, SUN_PREC_NONE, 20), flag=flag)
        has_matrix = .false.
    end select
    if (flag < 0) error stop 'bench_fvode: setup failed'

    call cvode%set_max_num_steps(100000_li, flag)
    call cvode%solve(tf, y, t, CV_NORMAL, flag)
    if (flag < 0) error stop 'bench_fvode: solve failed'

    r%nst = cvode%get_num_steps()
    r%nfe = cvode%get_num_rhs_evals()
    if (has_ls) then
        r%nfe = r%nfe + cvode%get_num_lin_rhs_evals()
        if (has_matrix) then
            r%nje = cvode%get_num_jac_evals()
        else
            r%nli = cvode%get_num_lin_iters()
        end if
    end if
    r%checksum = sum(y)

    call cvode%destroy()

    end function solve
!*****************************************************************************************

    end program bench_fvode
!*****************************************************************************************
