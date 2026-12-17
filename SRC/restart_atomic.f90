module restart_atomic

! Every restart file is written to <name>.tmp, and the rank that owns it
! registers <name>.  Once the whole set is written and closed, restart_commit
! renames the registered files, so a run that dies while writing leaves the
! previous set as it was.  The misc file is registered last and renamed last.

use iso_c_binding, only: c_int, c_char, c_null_char

implicit none
private
public :: restart_tmp, restart_register, restart_commit, rename_file

integer, parameter :: MAXREG = 8
character(256) :: reg(MAXREG)
integer :: nreg = 0

interface
  integer(c_int) function c_rename(old, new) bind(C, name='rename')
    import :: c_int, c_char
    character(kind=c_char), dimension(*) :: old, new
  end function c_rename
end interface

contains

function restart_tmp(fname) result(tname)
  ! The name a restart file is written under before restart_commit.
  character(*), intent(in) :: fname
  character(len=len_trim(fname)+4) :: tname
  tname = trim(fname)//'.tmp'
end function restart_tmp

subroutine restart_register(fname)
  ! Called by the one rank that owns fname (the rank that opened it
  ! without position='append' in shared-file mode, every rank for its own
  ! file with restart_sep).  RRTM writes its file earlier in the same time
  ! step, and it is renamed with the others.  A name already registered is
  ! ignored.
  character(*), intent(in) :: fname
  integer :: i
  do i = 1, nreg
    if (trim(reg(i)) == trim(fname)) return
  end do
  if (nreg >= MAXREG) then
    print*, 'restart_register: more than MAXREG restart files on one rank'
    call task_abort()
  end if
  nreg = nreg + 1
  reg(nreg) = fname
end subroutine restart_register

subroutine restart_commit()
  ! Rename every registered <name>.tmp to <name>, in registration order.
  integer :: i
  integer(c_int) :: ierr
  call task_barrier()
  do i = 1, nreg
    ierr = c_rename(trim(reg(i))//'.tmp'//c_null_char, trim(reg(i))//c_null_char)
    if (ierr /= 0) then
      print*, 'restart_commit: rename failed for ', trim(reg(i))
      call task_abort()
    end if
  end do
  nreg = 0
  call task_barrier()
end subroutine restart_commit

subroutine rename_file(old, new, ierr)
  ! POSIX rename for callers outside the restart set (the stat file).
  character(*), intent(in) :: old, new
  integer, intent(out) :: ierr
  ierr = int(c_rename(trim(old)//c_null_char, trim(new)//c_null_char))
end subroutine rename_file

end module restart_atomic
