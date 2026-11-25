! Driver for FTRANS of MuMuPy (Uskov, Alizzi and Silagadze, Comput. Phys. Commun. 276 (2022) 108329).
! MuMuPy is GPLv3 and is not part of hydroff; build.sh compiles this driver against its crsmumu.f.
!
!   mumupy_driver list FILE AXIS METHOD         each line "n1 l1 m1 n2 l2 m2 q"
!   mumupy_driver diag NMAX Q REP AXIS METHOD   the diagonal workload, as in difofa_driver
!
! AXIS 0: quantization axis along q;  AXIS 1: along the beam, perpendicular to q.
! METHOD 1: Alizzi, Sen and Silagadze (2021);  2: Afanasev and Tarasov (1996);  3: Dewangan (2012).
! FTRANS has equal initial and final masses and returns a real number: it leaves out the phase
! i**(l1+l2) (-1)**m1 of the form factor and the factor exp(i m phi).
program mumupy_driver
  implicit none
  real(kind=8), external :: FTRANS
  character(len=256) :: mode, arg
  integer :: n1, l1, m1, n2, l2, m2, nmax, rep, r, n, l, m, ios, count, iq(2), base
  integer(kind=8) :: t0, t1, rate
  real(kind=8) :: q, value, checksum

  call get_command_argument(1, mode)
  if (trim(mode) == 'list') then
    base = 3
  else
    base = 5
  end if
  call get_command_argument(base, arg); read(arg, *) iq(1)
  call get_command_argument(base + 1, arg); read(arg, *) iq(2)

  if (trim(mode) == 'list') then
    call get_command_argument(2, arg)
    open(unit=10, file=trim(arg), status='old', action='read')
    do
      read(10, *, iostat=ios) n1, l1, m1, n2, l2, m2, q
      if (ios /= 0) exit
      value = FTRANS(iq, n1, l1, m1, n2, l2, m2, q)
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
            checksum = checksum + abs(FTRANS(iq, n, l, m, n, l, m, q))
            count = count + 1
          end do
        end do
      end do
    end do
    call system_clock(t1)
    write(*, '(A,I8,A,ES14.6,A,ES24.15)') 'transitions ', count, ' seconds_per_pass ', &
      dble(t1 - t0) / dble(rate) / dble(rep), ' checksum_per_pass ', checksum / dble(rep)
  else
    write(*, *) 'usage: mumupy_driver list FILE AXIS METHOD | diag NMAX Q REP AXIS METHOD'
  end if
end program mumupy_driver
