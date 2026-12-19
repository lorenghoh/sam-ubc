module elapse_mod

! nelapsemin (namelist): stop the run cleanly before the time limit of its job.
!
! At the end of each statistics interval (every nstat steps) the first rank
! compares the wall time since the start of the run with nelapsemin minutes.
! If another interval would not fit, taking twice the time of the last one,
! every rank sets nelapse to zero: this step becomes the last, stepout writes
! the restart files, and the run ends with exit code 0.  Continue it with
! nrestart = 1.
!
! The run stops only at the end of a statistics interval, so that the
! statistics file holds whole blocks.  Leave room in nelapsemin for the
! writing of the restart files, which is not counted.
!
! The variable comes from the University of Washington version of SAM, which
! uses the same rule.  Until 2026-12 it was read here and had no effect.

implicit none
private
public :: elapse_start, elapse_check

integer(8) :: count0 = -1, count_last = -1

contains

subroutine elapse_start()
integer(8) rate
call system_clock(count0, rate)
count_last = count0
end subroutine elapse_start

subroutine elapse_check()
use grid, only: nelapsemin, nelapse, nstep, nstop, nstat, masterproc, dompi
integer(8) count, rate
integer flag(1), flagall(1)
real(8) elapsed, last

if(nelapsemin.ge.999999999) return
if(mod(nstep,nstat).ne.0) return
if(count0.lt.0) call elapse_start()

call system_clock(count, rate)
elapsed = dble(count-count0)/dble(rate)
last = dble(count-count_last)/dble(rate)
count_last = count

! The first rank decides, so that every rank stops at the same step.
flag(1) = 0
if(masterproc.and.elapsed+2.*last.gt.60.*dble(nelapsemin)) flag(1) = 1
if(dompi) then
  call task_max_integer(flag,flagall,1)
else
  flagall = flag
end if

if(flagall(1).eq.1.and.nstep.lt.nstop) then
  nelapse = 0
  if(masterproc) write(*,'(a,i0,a,f0.1,a,i0)') ' nelapsemin = ',nelapsemin,' minutes: ', &
        elapsed/60.,' minutes used, stopping after step ',nstep
end if

end subroutine elapse_check

end module elapse_mod
