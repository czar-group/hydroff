! Driver for DIFOFA (Santamarina Rios and Saborido Silva, Comput. Phys. Commun. 151 (2003) 79).
! The DIFOFA sources are not part of hydroff; build.sh compiles this driver against them.
!
!   difofa_driver list FILE         each line "n1 l1 m1 n2 l2 m2 q"  ->  prints the value of DIFOFA
!   difofa_driver diag NMAX Q REP   the diagonal workload n <= NMAX, 0 <= l < n, 0 <= m <= l,
!                                   repeated REP times; prints the count and the wall time per pass
!
! DIFOFA takes the quantization axis along the collision direction, perpendicular to q
! (Eq. (14) of the DIFOFA paper), and equal initial and final masses.
program difofa_driver
  implicit none
  double precision, external :: DIFOFA
  character(len=256) :: mode, arg
  integer :: n1, l1, m1, n2, l2, m2, nmax, rep, r, n, l, m, ios, count
  integer(kind=8) :: t0, t1, rate
  double precision :: q, value, checksum

  call get_command_argument(1, mode)
  if (trim(mode) == 'list') then
    call get_command_argument(2, arg)
    open(unit=10, file=trim(arg), status='old', action='read')
    do
      read(10, *, iostat=ios) n1, l1, m1, n2, l2, m2, q
      if (ios /= 0) exit
      value = DIFOFA(n1, l1, m1, n2, l2, m2, q)
      write(*, '(6I6,2ES26.17E3)') n1, l1, m1, n2, l2, m2, q, value
    end do
    close(10)
  else if (trim(mode) == 'diag') then
    call get_command_argument(2, arg); read(arg, *) nmax
    call get_command_argument(3, arg); read(arg, *) q
    call get_command_argument(4, arg); read(arg, *) rep
    checksum = 0.d0
    call system_clock(t0, rate)
    do r = 1, rep
      count = 0
      do n = 1, nmax
        do l = 0, n - 1
          do m = 0, l
            checksum = checksum + abs(DIFOFA(n, l, m, n, l, m, q))
            count = count + 1
          end do
        end do
      end do
    end do
    call system_clock(t1)
    write(*, '(A,I8,A,ES14.6,A,ES24.15)') 'transitions ', count, ' seconds_per_pass ', &
      dble(t1 - t0) / dble(rate) / dble(rep), ' checksum_per_pass ', checksum / dble(rep)
  else
    write(*, *) 'usage: difofa_driver list FILE | diag NMAX Q REP'
  end if
end program difofa_driver
