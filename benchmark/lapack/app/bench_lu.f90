!*****************************************************************************************
!>
!  Timing of FVODE's native dense LU (`dense_getrf` / `dense_getrs`, the
!  SUNDIALS algorithm) against Apple Accelerate's LAPACK (`dgetrf` /
!  `dgetrs`, the current interface with 64-bit integers).
!
!  For each size n, a random n x n matrix is factored and then one right-hand
!  side is solved with the factors (with `dgetrs`, and with the row
!  interchanges plus two BLAS `dtrsv` calls), as in one CVODE Jacobian update and one
!  Newton iteration. The last column is the largest difference between the
!  native and `dgetrs` solutions, relative to the largest element. Each
!  time is the best of 5 batches of at least 0.1 s.
!  The cost of restoring the matrix before each factorization is measured
!  separately and subtracted. The solutions of the two codes are compared.
!
!  Accelerate may use several threads for large matrices; set
!  `VECLIB_MAXIMUM_THREADS=1` to compare single-threaded.

    module accelerate_lapack

    use iso_c_binding, only: c_char, c_double, c_int64_t, c_size_t

    implicit none

    private

    public :: dgetrf, dgetrs, dtrsv

    interface
        subroutine dgetrf(m, n, a, lda, ipiv, info) bind(c, name='dgetrf$NEWLAPACK$ILP64')
            !! LU factorization with partial pivoting (Accelerate, ILP64)
            import :: c_double, c_int64_t
            implicit none
            integer(c_int64_t),intent(in) :: m  !! rows
            integer(c_int64_t),intent(in) :: n  !! columns
            real(c_double),dimension(lda,*),intent(inout) :: a  !! matrix, overwritten by its LU factors
            integer(c_int64_t),intent(in) :: lda  !! leading dimension of a
            integer(c_int64_t),dimension(*),intent(out) :: ipiv  !! pivot indices
            integer(c_int64_t),intent(out) :: info  !! 0 on success
        end subroutine dgetrf
        subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info, trans_len) &
            bind(c, name='dgetrs$NEWLAPACK$ILP64')
            !! solve with the LU factors from `dgetrf` (Accelerate, ILP64)
            import :: c_char, c_double, c_int64_t, c_size_t
            implicit none
            character(kind=c_char),intent(in) :: trans  !! 'N': solve A x = b
            integer(c_int64_t),intent(in) :: n  !! order of A
            integer(c_int64_t),intent(in) :: nrhs  !! number of right-hand sides
            real(c_double),dimension(lda,*),intent(in) :: a  !! the LU factors
            integer(c_int64_t),intent(in) :: lda  !! leading dimension of a
            integer(c_int64_t),dimension(*),intent(in) :: ipiv  !! the pivots
            real(c_double),dimension(ldb,*),intent(inout) :: b  !! right-hand sides, overwritten by the solutions
            integer(c_int64_t),intent(in) :: ldb  !! leading dimension of b
            integer(c_int64_t),intent(out) :: info  !! 0 on success
            integer(c_size_t),value :: trans_len  !! length of trans (Fortran hidden argument)
        end subroutine dgetrs
        subroutine dtrsv(uplo, trans, diag, n, a, lda, x, incx, uplo_len, trans_len, diag_len) &
            bind(c, name='dtrsv$NEWLAPACK$ILP64')
            !! triangular solve with one vector (Accelerate BLAS, ILP64)
            import :: c_char, c_double, c_int64_t, c_size_t
            implicit none
            character(kind=c_char),intent(in) :: uplo  !! 'L' or 'U' triangle
            character(kind=c_char),intent(in) :: trans  !! 'N': solve T x = b
            character(kind=c_char),intent(in) :: diag  !! 'U': unit diagonal, 'N': not
            integer(c_int64_t),intent(in) :: n  !! order
            real(c_double),dimension(lda,*),intent(in) :: a  !! the triangular matrix
            integer(c_int64_t),intent(in) :: lda  !! leading dimension of a
            real(c_double),dimension(*),intent(inout) :: x  !! right-hand side, overwritten by the solution
            integer(c_int64_t),intent(in) :: incx  !! stride of x
            integer(c_size_t),value :: uplo_len  !! length of uplo (Fortran hidden argument)
            integer(c_size_t),value :: trans_len  !! length of trans (Fortran hidden argument)
            integer(c_size_t),value :: diag_len  !! length of diag (Fortran hidden argument)
        end subroutine dtrsv
    end interface

    end module accelerate_lapack
!*****************************************************************************************

!*****************************************************************************************
!>
!  The timing driver.

    program bench_lu

    use iso_fortran_env, only: int64
    use fvode_kinds, only: wp, ip
    use fvode_linsol_direct, only: dense_getrf, dense_getrs
    use accelerate_lapack, only: dgetrf, dgetrs, dtrsv

    implicit none

    integer,dimension(*),parameter :: sizes = [4, 8, 16, 32, 64, 128, 256, 512, 1024]  !! matrix sizes
    real(wp),parameter :: min_batch = 0.1_wp  !! minimum time of a batch (s)
    integer,parameter :: nbatch = 5  !! number of batches (the best is kept)

    real(wp),dimension(:,:),allocatable :: a0, a  !! the matrix and its working copy
    real(wp),dimension(:),allocatable :: b0, x_nat, x_lap, x_trsv  !! right-hand side and the three solutions
    integer(ip),dimension(:),allocatable :: p  !! pivots
    integer(ip) :: n, info  !! size and LAPACK/native status
    integer :: is  !! size index
    real(wp) :: t_copy, t_fnat, t_flap, t_snat, t_slap, t_strsv  !! times (s)
    real(wp) :: sink  !! accumulates results so that no timed work is optimized away

    sink = 0.0_wp
    write(*,'(a)') '| n | native factor (us) | Accelerate factor (us) | speed-up | '// &
                   'native solve (us) | Accelerate dgetrs (us) | Accelerate 2 x dtrsv (us) | max rel. diff |'
    write(*,'(a)') '|---:|---:|---:|---:|---:|---:|---:|---:|'
    do is = 1, size(sizes)
        n = sizes(is)
        if (allocated(a0)) deallocate(a0, a, b0, x_nat, x_lap, x_trsv, p)
        allocate(a0(n,n), a(n,n), b0(n), x_nat(n), x_lap(n), x_trsv(n), p(n))
        call random_number(a0)
        a0 = 2.0_wp * a0 - 1.0_wp
        call random_number(b0)

        t_copy = best_time(copy_only)
        t_fnat = best_time(factor_native) - t_copy
        t_flap = best_time(factor_lapack) - t_copy

        ! solve timings use the factors left by the factorization
        a = a0; info = dense_getrf(a, p)
        if (info /= 0) error stop 'bench_lu: native factorization failed'
        t_snat = best_time(solve_native)
        x_nat = b0; call dense_getrs(a, p, x_nat)

        a = a0; call dgetrf(n, n, a, n, p, info)
        if (info /= 0) error stop 'bench_lu: dgetrf failed'
        t_slap = best_time(solve_lapack)
        x_lap = b0; call dgetrs('N', n, 1_ip, a, n, p, x_lap, n, info, 1_int64)
        if (info /= 0) error stop 'bench_lu: dgetrs failed'
        t_strsv = best_time(solve_trsv)
        if (maxval(abs(x_trsv - x_lap)) > 1.0e-10_wp * maxval(abs(x_lap))) &
            write(*,'(a)') 'note: the dtrsv and dgetrs solutions disagree'

        write(*,'(a,i0,11a,es8.1,a)') '| ', n, ' | ', &
            num(1.0e6_wp * t_fnat), ' | ', num(1.0e6_wp * t_flap), ' | ', num(t_fnat / t_flap)//'x | ', &
            num(1.0e6_wp * t_snat), ' | ', num(1.0e6_wp * t_slap), ' | ', num(1.0e6_wp * t_strsv)//' | ', &
            maxval(abs(x_nat - x_lap)) / maxval(abs(x_nat)), ' |'
    end do
    if (sink == 12345.0_wp) write(*,*) sink  ! keep the results alive

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Best time per call (s) of a test routine over `nbatch` batches of at
!  least `min_batch` seconds.

    function best_time(work) result(best)
    interface
        subroutine work()
        !! the timed operation
        end subroutine work
    end interface
    real(wp) :: best  !! best time per call
    integer(int64) :: nrep, k, c0, c1, rate  !! repetitions, counter and clock values
    integer :: ib  !! batch counter
    real(wp) :: dt  !! time of a batch
    ! calibrate (after a warm-up call)
    call work()
    nrep = 1
    do
        call system_clock(c0, rate)
        do k = 1, nrep
            call work()
        end do
        call system_clock(c1)
        dt = real(c1 - c0, wp) / rate
        if (dt >= min_batch) exit
        nrep = nrep * 2
    end do
    best = dt / nrep
    do ib = 2, nbatch
        call system_clock(c0, rate)
        do k = 1, nrep
            call work()
        end do
        call system_clock(c1)
        best = min(best, real(c1 - c0, wp) / rate / nrep)
    end do
    end function best_time
!*****************************************************************************************

!*****************************************************************************************
!>
!  A positive number as text with 3 significant digits.

    function num(x) result(str)
    real(wp),intent(in) :: x  !! the number
    character(len=:),allocatable :: str  !! its text
    character(len=24) :: buf  !! write buffer
    integer :: d  !! digits after the decimal point
    d = min(9, max(0, 2 - floor(log10(x))))
    write(buf,'(f24.'//achar(iachar('0') + d)//')') x
    str = trim(adjustl(buf))
    if (str(len(str):len(str)) == '.') str = str(1:len(str)-1)
    end function num
!*****************************************************************************************

!*****************************************************************************************
!>
!  Restore the matrix only (subtracted from the factorization times).

    subroutine copy_only()
    a = a0
    sink = sink + a(1,1)
    end subroutine copy_only
!*****************************************************************************************

!*****************************************************************************************
!>
!  Restore the matrix and factor it with the native LU.

    subroutine factor_native()
    a = a0
    info = dense_getrf(a, p)
    sink = sink + a(1,1)
    end subroutine factor_native
!*****************************************************************************************

!*****************************************************************************************
!>
!  Restore the matrix and factor it with Accelerate's `dgetrf`.

    subroutine factor_lapack()
    a = a0
    call dgetrf(n, n, a, n, p, info)
    sink = sink + a(1,1)
    end subroutine factor_lapack
!*****************************************************************************************

!*****************************************************************************************
!>
!  One solve with the native LU factors.

    subroutine solve_native()
    x_nat = b0
    call dense_getrs(a, p, x_nat)
    sink = sink + x_nat(1)
    end subroutine solve_native
!*****************************************************************************************

!*****************************************************************************************
!>
!  One solve with Accelerate's `dgetrs`.

    subroutine solve_lapack()
    x_lap = b0
    call dgetrs('N', n, 1_ip, a, n, p, x_lap, n, info, 1_int64)
    sink = sink + x_lap(1)
    end subroutine solve_lapack
!*****************************************************************************************

!*****************************************************************************************
!>
!  One solve with Accelerate's LU factors: the row interchanges, then two
!  `dtrsv` calls (unit lower, then upper triangle).

    subroutine solve_trsv()
    integer(ip) :: k  !! row index
    real(wp) :: tmp  !! temporary for swapping
    x_trsv = b0
    do k = 1, n
        if (p(k) /= k) then
            tmp = x_trsv(k); x_trsv(k) = x_trsv(p(k)); x_trsv(p(k)) = tmp
        end if
    end do
    call dtrsv('L', 'N', 'U', n, a, n, x_trsv, 1_ip, 1_int64, 1_int64, 1_int64)
    call dtrsv('U', 'N', 'N', n, a, n, x_trsv, 1_ip, 1_int64, 1_int64, 1_int64)
    sink = sink + x_trsv(1)
    end subroutine solve_trsv
!*****************************************************************************************

    end program bench_lu
!*****************************************************************************************
