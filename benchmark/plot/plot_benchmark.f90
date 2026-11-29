!*****************************************************************************************
!>
!  Plot the C CVODE vs FVODE speed benchmark.
!
!  Reads `benchmark/results/benchmark.csv` (written by
!  `benchmark/run_benchmark.sh`), writes `benchmark/results/speed.png` with
!  fplotlib, and prints the Markdown results table used in `README.md`.
!  Run from the repository root: `fpm run --example plot_benchmark`.

    program plot_benchmark

    use iso_fortran_env, only: wp => real64
    use fplotlib, only: pdp => dp, status_t, STATUS_OK, figure, subplot, bar, &
                        xticks, set_yscale, grid, legend, text, suptitle, set_zorder, &
                        tight_layout, savefig, plt_title => title, plt_xlabel => xlabel, &
                        plt_ylabel => ylabel, plt_close => close, ylim

    implicit none

    character(len=*),parameter :: csv_file = 'benchmark/results/benchmark.csv'  !! benchmark results
    character(len=*),parameter :: png_file = 'benchmark/results/speed.png'  !! output plot
    character(len=*),parameter :: c_color = '#4C72B0'  !! color of the CVODE series
    character(len=*),parameter :: f_color = '#DD8452'  !! color of the FVODE series
    character(len=*),parameter :: c_label = 'CVODE (C, SUNDIALS 7.9.0)'  !! legend label of CVODE
    character(len=*),parameter :: f_label = 'FVODE (Fortran)'  !! legend label of FVODE
    integer,parameter :: maxrows = 200  !! maximum rows in the file
    real(pdp),parameter :: Z_BARS = 2.0_pdp  !! z-order of the bars: above the grid (1.5), below the text (3)

    type :: row_type
        !! one line of the results file
        character(len=8) :: solver = ''  !! `cvode` or `fvode`
        character(len=16) :: problem = ''  !! problem name
        integer :: n = 0  !! number of equations
        integer :: nst = 0  !! steps
        real(wp) :: us = 0.0_wp  !! wall time per solve (microseconds)
    end type row_type

    type(row_type),dimension(maxrows) :: rows  !! the results
    integer :: nrows  !! number of results

    call read_results()
    call make_plot(png_file)
    call print_table()

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Read the results file (skipping the header line).

    subroutine read_results()
    integer :: iunit, istat  !! file unit and I/O status
    character(len=256) :: line  !! one line of the file
    character(len=32),dimension(10) :: f  !! the fields of a line
    open(newunit=iunit, file=csv_file, status='old', action='read', iostat=istat)
    if (istat /= 0) error stop 'plot_benchmark: cannot open '//csv_file
    read(iunit, '(a)')  ! header
    nrows = 0
    do
        read(iunit, '(a)', iostat=istat) line
        if (istat /= 0) exit
        if (len_trim(line) == 0) cycle
        call split(line, f)
        nrows = nrows + 1
        rows(nrows)%solver  = f(1)
        rows(nrows)%problem = f(2)
        read(f(3), *) rows(nrows)%n
        read(f(4), *) rows(nrows)%nst
        read(f(8), *) rows(nrows)%us
    end do
    close(iunit)
    end subroutine read_results
!*****************************************************************************************

!*****************************************************************************************
!>
!  Split a comma-separated line into fields.

    subroutine split(line, f)
    character(len=*),intent(in) :: line  !! the line
    character(len=*),dimension(:),intent(out) :: f  !! the fields
    integer :: i, k, start  !! character index, field index and field start
    f = ''
    k = 1
    start = 1
    do i = 1, len_trim(line) + 1
        if (i > len_trim(line) .or. line(i:i) == ',') then
            if (k <= size(f)) f(k) = adjustl(line(start:i-1))
            k = k + 1
            start = i + 1
        end if
    end do
    end subroutine split
!*****************************************************************************************

!*****************************************************************************************
!>
!  Wall time (microseconds) of one solver on one problem size (-1 if absent).

    function time_of(solver, problem, n) result(us)
    character(len=*),intent(in) :: solver  !! `cvode` or `fvode`
    character(len=*),intent(in) :: problem  !! problem name
    integer,intent(in) :: n  !! number of equations
    real(wp) :: us  !! wall time per solve
    integer :: i  !! row index
    us = -1.0_wp
    do i = 1, nrows
        if (rows(i)%solver == solver .and. rows(i)%problem == problem .and. rows(i)%n == n) then
            us = rows(i)%us
            return
        end if
    end do
    end function time_of
!*****************************************************************************************

!*****************************************************************************************
!>
!  The sizes (number of equations) of a problem in the results, ascending.

    function sizes_of(problem) result(ns)
    character(len=*),intent(in) :: problem  !! problem name
    integer,dimension(:),allocatable :: ns  !! the sizes
    integer :: i  !! row index
    allocate(ns(0))
    do i = 1, nrows
        if (rows(i)%solver == 'cvode' .and. rows(i)%problem == problem) ns = [ns, rows(i)%n]
    end do
    end function sizes_of
!*****************************************************************************************

!*****************************************************************************************
!>
!  The three-panel figure of grouped bars: the small systems, and the
!  Brusselator and heat-equation problems for each n (log scale).

    subroutine make_plot(file)

    character(len=*),intent(in) :: file  !! output file

    character(len=*),dimension(3),parameter :: small = [character(len=9) :: 'robertson', 'vdp', 'kepler']  !! small problems
    character(len=*),dimension(3),parameter :: small_labels = &
        [character(len=24) :: 'Robertson (stiff, n=3)', 'van der Pol (stiff, n=2)', 'Kepler (non-stiff, n=4)']  !! their tick labels
    integer,dimension(3),parameter :: small_n = [3, 2, 4]  !! their sizes
    real(pdp),dimension(3) :: x, tc, tf  !! bar positions and times
    real(pdp),parameter :: w = 0.38_pdp  !! bar width
    type(status_t) :: status  !! status of writing the file
    character(len=16) :: s  !! bar label
    integer :: i  !! counter

    call figure(figsize=[15.0_pdp, 4.8_pdp])

    ! (a) small systems: grouped bars
    call subplot(1, 3, 1)
    do i = 1, 3
        x(i)  = real(i - 1, pdp)
        tc(i) = real(time_of('cvode', small(i), small_n(i)), pdp)
        tf(i) = real(time_of('fvode', small(i), small_n(i)), pdp)
    end do
    call bar(x - w/2, tc, width=w, color=c_color, label=c_label)
    call set_zorder(Z_BARS)
    call bar(x + w/2, tf, width=w, color=f_color, label=f_label)
    call set_zorder(Z_BARS)
    do i = 1, 3
        write(s,'(i0)') nint(tc(i))
        call text(x(i) - w/2, tc(i) + 0.02_pdp * maxval(tc), trim(s), fontsize=8.0_pdp, ha='center')
        write(s,'(i0)') nint(tf(i))
        call text(x(i) + w/2, tf(i) + 0.02_pdp * maxval(tc), trim(s), fontsize=8.0_pdp, ha='center')
    end do
    call xticks(x, small_labels)
    call ylim(0.0_pdp, 1.2_pdp * maxval([tc, tf]))
    call plt_ylabel('wall time per solve (us)')
    call plt_title('Small systems (dense LU / fixed point)')
    call legend(loc='upper left', fontsize=8.0_pdp)

    ! (b), (c) scaling with the number of equations
    call scaling_panel(2, 'brusselator', '1-D Brusselator (BDF + band LU)')
    call scaling_panel(3, 'heat2d', '2-D heat equation (BDF + GMRES)')

    call suptitle('CVODE vs FVODE wall time (lower is better)')
    call tight_layout()
    call savefig(file, status=status)
    call plt_close()
    if (status%code /= STATUS_OK) error stop 'plot_benchmark: '//trim(status%message)
    write(*,'(a)') 'wrote '//file

    end subroutine make_plot
!*****************************************************************************************

!*****************************************************************************************
!>
!  One panel of grouped bars: wall time of both solvers for each n (log
!  scale), each bar labelled with its time.

    subroutine scaling_panel(ipanel, problem, title)
    integer,intent(in) :: ipanel  !! subplot index
    character(len=*),intent(in) :: problem  !! problem name
    character(len=*),intent(in) :: title  !! panel title
    integer,dimension(:),allocatable :: ns  !! problem sizes
    real(pdp),dimension(:),allocatable :: xn, tc, tf  !! bar positions and times (ms)
    character(len=8),dimension(:),allocatable :: ticks  !! bar tick labels (n)
    real(pdp),parameter :: w = 0.38_pdp  !! bar width
    integer :: i  !! counter
    ns = sizes_of(problem)
    allocate(xn(size(ns)), tc(size(ns)), tf(size(ns)), ticks(size(ns)))
    do i = 1, size(ns)
        tc(i) = real(time_of('cvode', problem, ns(i)), pdp) / 1000.0_pdp
        tf(i) = real(time_of('fvode', problem, ns(i)), pdp) / 1000.0_pdp
        write(ticks(i),'(i0)') ns(i)
    end do
    call subplot(1, 3, ipanel)
    xn = [(real(i - 1, pdp), i = 1, size(ns))]
    call bar(xn - w/2, tc, width=w, color=c_color, label=c_label)
    call set_zorder(Z_BARS)
    call bar(xn + w/2, tf, width=w, color=f_color, label=f_label)
    call set_zorder(Z_BARS)
    call xticks(xn, ticks)
    ! each bar's time, as in the small-systems panel
    do i = 1, size(ns)
        call text(xn(i) - w/2, 1.12_pdp * tc(i), sig3(tc(i)), fontsize=7.5_pdp, ha='center')
        call text(xn(i) + w/2, 1.12_pdp * tf(i), sig3(tf(i)), fontsize=7.5_pdp, ha='center')
    end do
    call set_yscale('log')
    call ylim(0.3_pdp * minval([tc, tf]), 3.0_pdp * maxval([tc, tf]))
    call grid(.true.)
    call plt_xlabel('number of equations n')
    call plt_ylabel('wall time per solve (ms)')
    call plt_title(title)
    call legend(loc='upper left', fontsize=8.0_pdp)
    end subroutine scaling_panel
!*****************************************************************************************

!*****************************************************************************************
!>
!  A positive number as text with 3 significant digits (e.g. `0.168`,
!  `1.82`, `31.7`, `605`).

    function sig3(x) result(str)
    real(pdp),intent(in) :: x  !! the number
    character(len=:),allocatable :: str  !! its text
    character(len=16) :: buf  !! write buffer
    integer :: d  !! digits after the decimal point
    d = max(0, 2 - floor(log10(x)))
    write(buf,'(f0.'//achar(iachar('0') + min(d, 9))//')') x
    str = trim(buf)
    if (str(1:1) == '.') str = '0'//str
    if (str(len(str):len(str)) == '.') str = str(1:len(str)-1)
    end function sig3
!*****************************************************************************************

!*****************************************************************************************
!>
!  Print the results as a Markdown table.

    subroutine print_table()
    character(len=*),dimension(5),parameter :: order = &
        [character(len=11) :: 'robertson', 'vdp', 'kepler', 'brusselator', 'heat2d']  !! row order
    character(len=*),dimension(5),parameter :: setup = &
        [character(len=24) :: 'BDF, dense, DQ Jacobian', 'BDF, dense, DQ Jacobian', &
         'Adams, fixed point', 'BDF, band, DQ Jacobian', 'BDF, GMRES (no prec.)']  !! solver setups
    integer,dimension(:),allocatable :: ns  !! problem sizes
    integer :: ip, i, ic, jf  !! problem, size and row indices
    write(*,'(/a)') '| Problem | n | Solver setup | CVODE (us) | FVODE (us) | FVODE / CVODE | steps (C / F) |'
    write(*,'(a)')  '|---|---:|---|---:|---:|---:|---:|'
    do ip = 1, size(order)
        ns = sizes_of(trim(order(ip)))
        do i = 1, size(ns)
            ic = find('cvode', trim(order(ip)), ns(i))
            jf = find('fvode', trim(order(ip)), ns(i))
            write(*,'(a,i0,a,f0.1,a,f0.1,a,f4.2,a,i0,a,i0,a)') '| '//trim(order(ip))//' | ', ns(i), &
                ' | '//trim(setup(ip))//' | ', rows(ic)%us, ' | ', rows(jf)%us, ' | ', &
                rows(jf)%us / rows(ic)%us, ' | ', rows(ic)%nst, ' / ', rows(jf)%nst, ' |'
        end do
    end do
    end subroutine print_table
!*****************************************************************************************

!*****************************************************************************************
!>
!  Row index of one solver on one problem size.

    function find(solver, problem, n) result(idx)
    character(len=*),intent(in) :: solver  !! `cvode` or `fvode`
    character(len=*),intent(in) :: problem  !! problem name
    integer,intent(in) :: n  !! number of equations
    integer :: idx  !! the row (0 if absent)
    integer :: i  !! row index
    idx = 0
    do i = 1, nrows
        if (rows(i)%solver == solver .and. rows(i)%problem == problem .and. rows(i)%n == n) then
            idx = i
            return
        end if
    end do
    end function find
!*****************************************************************************************

    end program plot_benchmark
!*****************************************************************************************
