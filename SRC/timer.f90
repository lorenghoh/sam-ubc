! module to collect timing information of a running program
! to replace C-based t_* code
! (C) Marat Khairoutdinov, October 2019

module timer

implicit none

! I decided not to use derived data types (too verbose) =MK
integer, parameter :: NTIMERS_MAX = 100 !maximum allowed number of timers
character(20):: name(NTIMERS_MAX) = ' ' ! unique name of the given timer
logical:: active(NTIMERS_MAX) =.false. ! to tell if it is active now
integer:: parent(NTIMERS_MAX) = 0      ! parrent (called from) timer
real:: time_start(NTIMERS_MAX)  ! time when t_startf is called 
real:: time(NTIMERS_MAX) = 0. ! accumulated time
integer:: ncalls(NTIMERS_MAX) = 0 ! number of calls of t_startf

integer:: ntimers = 0 ! number of created timers
integer:: current_active   ! currently active timer
integer:: current_parent   ! self-explanatory

logical:: initialized = .false.
real:: time0 ! time of initialization of timers

! Wall time this rank has spent inside MPI_Barrier (task_barrier), with the
! parts called by the timers themselves and by the halo exchange
! (task_exchange), and the number of calls.  t_barrier_collect fills the mean
! and the maximum over the ranks for t_prf.  1: all, 2: timers, 3: exchange.
real(8):: barrier_time(3) = 0.
integer(8):: barrier_calls(3) = 0
real(8):: barrier_mean(3) = 0., barrier_max(3) = 0.
! The wait in the barrier at the stop of each timer (the time until the
! slowest rank has finished that piece of work) and in the one at its start
! (the same for the work since the last timer), with their means over ranks.
real(8):: wait_in(NTIMERS_MAX) = 0., wait_before(NTIMERS_MAX) = 0.
real(8):: wait_in_mean(NTIMERS_MAX) = 0., wait_before_mean(NTIMERS_MAX) = 0.
! The timers call the barrier only if this is true (dotimerbarrier in the
! namelist, set by setparm, false until then).  Without it the times of a
! piece of work are this rank's own, and the waits move to the next barrier
! or receive.
logical:: timer_barrier = .false.

contains

recursive subroutine print_children(iparent,fmt)
implicit none
integer, intent(in) :: iparent
character(*) ::  fmt
integer i
! find children
do i=1,ntimers
  if(parent(i).eq.iparent) then
   write(*,'('//fmt//',T68,f9.2,T79,f9.2)') trim(name(i)),ncalls(i),time(i),time(i)/time(1)*100., &
                                              wait_in_mean(i),wait_before_mean(i)
   call print_children(i,'TR3,'//trim(fmt))
  end if
end do
end subroutine print_children


subroutine t_error(str)
 implicit none
 character(*) str
  print*,str,current_active,name(current_active)
  call task_abort()
end subroutine t_error

end module timer

