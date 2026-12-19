subroutine t_setoptionf (i, j)
integer i,j
end

subroutine t_initializef()
 use timer
 if(initialized) call t_error("t_initialize should be called only once")
 call cpu_time(time0)
 initialized = .true.
 ntimers = 1
 name(1) = "_total"
 active(1) = .true.
 current_active = 1
 current_parent = 0
end

subroutine t_startf(str)
 use timer
 use grid, only: masterproc
 implicit none
 character(*), intent(in) :: str
 integer id
 logical:: found 
 real ttt
 real(8) tb
 tb = barrier_time(1)
 if(timer_barrier) then
  call task_barrier()
  barrier_time(2) = barrier_time(2) + (barrier_time(1) - tb)
  barrier_calls(2) = barrier_calls(2) + 1
 end if
 tb = barrier_time(1) - tb
 !if(masterproc) print*,'>>>start  ',trim(str)
 found = .false.
 call cpu_time(ttt)
 if(.not.initialized) call t_error("t_initialize should be called first")
 do id=1,ntimers
  if(trim(str).eq.trim(name(id)).and.parent(id).eq.current_active) then
    found = .true.
    exit
  end if
 end do
 if(.not.found) then
  ntimers = ntimers+1
  id = ntimers
  name(id) = trim(str)
 end if
 if(active(id)) call t_error('timer '//str//' is already active.')
 wait_before(id) = wait_before(id) + tb
 parent(id) = current_active
 current_parent = parent(id)
 active(id) = .true.
 current_active = id
 time_start(id) = ttt
end 

subroutine t_stopf(str)
 use timer
 implicit none
 character(*), intent(in) ::  str
 integer id
 real ttt
 logical:: found 
 real(8) tb
 tb = barrier_time(1)
 if(timer_barrier) then
  call task_barrier()
  barrier_time(2) = barrier_time(2) + (barrier_time(1) - tb)
  barrier_calls(2) = barrier_calls(2) + 1
 end if
 tb = barrier_time(1) - tb
 found = .false.
 do id=1,ntimers
  if(trim(name(id)).eq.trim(str).and.parent(id).eq.current_parent) then
   if(.not.active(id)) &
     call t_error('t_stopf for time '//str//' is called without t_startf first')
   found = .true.
   wait_in(id) = wait_in(id) + tb
   active(id) = .false.
   current_active = parent(id)
   current_parent = parent(current_active)
   call cpu_time(ttt)
   time(id) = time(id) + ttt-time_start(id)
   ncalls(id) = ncalls(id)+1
   exit
  end if
 end do
 if(.not.found) &
  call t_error('timer '//str//' cannot be stopped as it was not started')
end 

subroutine t_prf(rank)
use timer
use grid, only: masterproc
implicit none
integer, intent(in) :: rank
real ttt
integer i, iparents
call cpu_time(ttt)
time(1) = ttt-time0
if(.not.masterproc) return
print*,'------------------------------------------------------'
print*,'ntimers=',ntimers
if(.not.timer_barrier) print*,'The timers did not call MPI_Barrier (dotimerbarrier = .false.): the times are those of rank 0 alone.'
print*,'------------ timer ----------Ncalls--------time(s)-------- % of total--wait in--wait before (s, mean of ranks)'
call print_children(1,'a,T30,i9,T40,g15.7,T60,f6.2') 
ttt = 0.
do i=1,ntimers
 if(parent(i).eq.1) ttt = ttt+time(i)
end do
write(*,'(a,T40,g15.7,T60,f6.2)') 'TOTAL:',ttt,ttt/time(1)*100.
! Wall time inside MPI_Barrier: every timer start and stop and every halo
! exchange calls it, and a rank waits in it for the slowest one.
print*,'------------ MPI_Barrier ----calls------rank 0 (s)---mean of ranks (s)---max (s)--- mean, % of total'
write(*,'(a,T22,i12,T36,f10.3,T52,f10.3,T68,f10.3,T82,f6.2)') 'all',barrier_calls(1),barrier_time(1),barrier_mean(1),barrier_max(1),barrier_mean(1)/time(1)*100.
write(*,'(a,T22,i12,T36,f10.3,T52,f10.3,T68,f10.3,T82,f6.2)') '   from timers',barrier_calls(2),barrier_time(2),barrier_mean(2),barrier_max(2),barrier_mean(2)/time(1)*100.
write(*,'(a,T22,i12,T36,f10.3,T52,f10.3,T68,f10.3,T82,f6.2)') '   from halo exchange',barrier_calls(3),barrier_time(3),barrier_mean(3),barrier_max(3),barrier_mean(3)/time(1)*100.
end 

subroutine t_barrier_collect()
! Called by every rank before t_prf: the mean and the maximum over the ranks
! of the time spent inside MPI_Barrier.
use timer
use grid, only: dompi
use domain, only: nsubdomains_x, nsubdomains_y
implicit none
real buf(3), s(3), m(3), w(NTIMERS_MAX), ws(NTIMERS_MAX)
buf = barrier_time
if(dompi) then
  call task_sum_real(buf,s,3)
  call task_max_real(buf,m,3)
  w = wait_in
  call task_sum_real(w,ws,NTIMERS_MAX)
  wait_in_mean = ws/(nsubdomains_x*nsubdomains_y)
  w = wait_before
  call task_sum_real(w,ws,NTIMERS_MAX)
  wait_before_mean = ws/(nsubdomains_x*nsubdomains_y)
else
  s = buf
  m = buf
end if
barrier_mean = s/(nsubdomains_x*nsubdomains_y)
barrier_max = m
end



