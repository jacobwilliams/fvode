!*****************************************************************************************
!>
!  Vector operations with nontrivial logic (SUNDIALS v7.9.0 `N_Vector`).
!
!  CVODE only uses serial vectors, so the generic N_Vector type becomes a plain
!  `real(wp)` array, and simple operations are written directly as Fortran
!  array expressions in the translated code:
!
!  | SUNDIALS                     | Fortran                 |
!  |------------------------------|-------------------------|
!  | `N_VLinearSum(a,x,b,y,z)`    | `z = a*x + b*y`         |
!  | `N_VScale(c,x,z)`            | `z = c*x`               |
!  | `N_VConst(c,z)`              | `z = c`                 |
!  | `N_VProd` / `N_VDiv`         | `z = x*y` / `z = x/y`   |
!  | `N_VAbs` / `N_VInv`          | `z = abs(x)` / `z = 1/x`|
!  | `N_VAddConst(x,b,z)`         | `z = x + b`             |
!  | `N_VDotProd(x,y)`            | [[n_vdotprod]]`(x,y)`   |
!  | `N_VMaxNorm(x)` / `N_VMin(x)`| `maxval(abs(x))` / `minval(x)` |
!  | `N_VCompare(c,x,z)`          | `z = merge(1, 0, abs(x) >= c)` |
!  | `N_VLinearCombination` etc.  | sums over columns of `zn` |
!
!  This module holds the operations that are more than one expression, and
!  the reductions (dot product and weighted norm).
!  Translated from `src/nvector/serial/nvector_serial.c`.
!
!  The reductions add their terms in the C order, one after another. With
!  multiply-add contraction (the gfortran default), `dot_product(x,y)`
!  becomes a single chain of fused multiply-adds, whose latency limits the
!  speed. The kernels here compute the products of a block of
!  elements first (a vectorized loop) and then add them in order, so the
!  sum is a chain of plain additions, as in the compiled C library. The
!  order of the additions is unchanged. Vectors shorter than one block
!  (`NBLK`) use the direct expression, which is faster for them.

    module fvode_nvector

    use fvode_kinds, only: wp
    use fvode_parameters, only: SUN_BIG_REAL

    implicit none

    private

    integer,parameter :: NBLK = 32  !! block length of the reduction kernels

    public :: n_vdotprod, n_vwrmsnorm, n_vinvtest, n_vconstrmask, n_vminquotient

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  `N_VDotProd`: dot product `sum(x*y)`, added in order (see the module
!  notes).

    pure function n_vdotprod(x, y) result(s)

    real(wp),dimension(:),intent(in) :: x  !! first vector
    real(wp),dimension(:),intent(in) :: y  !! second vector
    real(wp) :: s  !! the dot product

    real(wp),dimension(NBLK) :: p  !! products of one block
    integer :: i, j, m  !! block start, element in the block, block length

    if (size(x) < NBLK) then
        s = sum(x*y)
        return
    end if

    s = 0.0_wp
    do i = 1, size(x), NBLK
        m = min(NBLK, size(x) - i + 1)
        do j = 1, m
            p(j) = x(i+j-1) * y(i+j-1)
        end do
        do j = 1, m
            s = s + p(j)
        end do
    end do

    end function n_vdotprod
!*****************************************************************************************

!*****************************************************************************************
!>
!  `N_VWrmsNorm`: weighted root-mean-square norm `sqrt(sum((x*w)**2) / n)`,
!  added in order (see the module notes).

    pure function n_vwrmsnorm(x, w) result(norm)

    real(wp),dimension(:),intent(in) :: x  !! vector
    real(wp),dimension(:),intent(in) :: w  !! weights
    real(wp) :: norm  !! weighted RMS norm of x

    real(wp),dimension(NBLK) :: p  !! squared weighted elements of one block
    real(wp) :: s  !! sum of squares
    integer :: i, j, m  !! block start, element in the block, block length

    if (size(x) < NBLK) then
        norm = sqrt(sum((x*w)**2) / size(x))
        return
    end if

    s = 0.0_wp
    do i = 1, size(x), NBLK
        m = min(NBLK, size(x) - i + 1)
        do j = 1, m
            p(j) = x(i+j-1) * w(i+j-1)
            p(j) = p(j) * p(j)
        end do
        do j = 1, m
            s = s + p(j)
        end do
    end do
    norm = sqrt(s / size(x))

    end function n_vwrmsnorm
!*****************************************************************************************

!*****************************************************************************************
!>
!  `N_VInvTest`: `z(i) = 1/x(i)` where `x(i) /= 0` (other elements of `z` are
!  left unchanged). Returns `.false.` if any `x(i) == 0`.

    function n_vinvtest(x, z) result(no_zero_found)

    real(wp),dimension(:),intent(in) :: x  !! vector to invert
    real(wp),dimension(:),intent(inout) :: z  !! 1/x where x /= 0 (other elements unchanged)
    logical :: no_zero_found  !! true if no element of x is zero

    where (x /= 0.0_wp) z = 1.0_wp / x
    no_zero_found = all(x /= 0.0_wp)

    end function n_vinvtest
!*****************************************************************************************

!*****************************************************************************************
!>
!  `N_VConstrMask`: checks `x` against the constraints `c`
!  (`c(i)` = 0: none, 1: `x >= 0`, -1: `x <= 0`, 2: `x > 0`, -2: `x < 0`).
!  Sets `m(i) = 1` where a constraint is violated, else `0`. Returns `.true.`
!  if all constraints are satisfied.

    function n_vconstrmask(c, x, m) result(ok)

    real(wp),dimension(:),intent(in) :: c  !! constraint flags (0, +-1, +-2)
    real(wp),dimension(:),intent(in) :: x  !! vector to check
    real(wp),dimension(:),intent(out) :: m  !! mask: 1 where a constraint is violated, else 0
    logical :: ok  !! true if all constraints are satisfied

    logical,dimension(size(x)) :: violated  !! elements that violate their constraint

    violated = (c /= 0.0_wp) .and. &
               ((abs(c) > 1.5_wp .and. x*c <= 0.0_wp) .or. &
                (abs(c) > 0.5_wp .and. x*c <  0.0_wp))
    m  = merge(1.0_wp, 0.0_wp, violated)
    ok = .not. any(violated)

    end function n_vconstrmask
!*****************************************************************************************

!*****************************************************************************************
!>
!  `N_VMinQuotient`: `min num(i)/denom(i)` over `denom(i) /= 0`.
!  Returns `SUN_BIG_REAL` if every `denom(i)` is zero.

    pure function n_vminquotient(num, denom) result(qmin)

    real(wp),dimension(:),intent(in) :: num  !! numerators
    real(wp),dimension(:),intent(in) :: denom  !! denominators
    real(wp) :: qmin  !! minimum quotient (SUN_BIG_REAL if all denominators are zero)

    if (any(denom /= 0.0_wp)) then
        qmin = minval(num / denom, mask = denom /= 0.0_wp)
    else
        qmin = SUN_BIG_REAL
    end if

    end function n_vminquotient
!*****************************************************************************************

    end module fvode_nvector
!*****************************************************************************************
