subroutine pressure

! call a pressure solver

use grid
use params, only: pressure_solver
use pressure_pencil_mod, only: pressure_pencil
implicit none

call t_startf ('pressure')

if(RUN3D) then
! pressure_solver (namelist): 'pencil' is the default (UBC, 2026-12).  'big'
! and 'orig' are SAM's solvers, which stop on the grids and numbers of
! ranks they cannot do.  Until 2026-12, big was used when nx_gl is
! divisible by the number of ranks and orig otherwise.
 select case (trim(pressure_solver))
 case ('pencil')
  call pressure_pencil
 case ('big')
  call pressure_big
 case ('orig')
  call pressure_orig
 case default
  if(masterproc) print*,'pressure: pressure_solver should be pencil, big or orig. It is ',trim(pressure_solver)
  call task_abort
 end select
else
  call pressure_orig
end if

call t_stopf ('pressure')

end
