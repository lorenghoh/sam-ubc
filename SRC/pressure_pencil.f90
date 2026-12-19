module pressure_pencil_mod

! Pressure solver for 3D domains on pencils (UBC, 2026-12).
!
! The same solution as pressure_big, to the last bit: the same FFT routines
! on the same lines, first in x then in y, and the same tridiagonal solve in
! the vertical for each pair of wavenumbers.  What differs is how the data
! are laid out among the ranks for each step.
!
! pressure_big gives each rank a slab, a full plane of the domain, so the
! ranks cannot outnumber the points in x and have to divide them, and nx_gl
! has to be a multiple of ny_gl.  Here each rank holds a pencil, a block that
! is whole in one direction and split among the ranks in the other two:
!
!   pencil in z   whole in z, x split by nsubdomains_x, y by nsubdomains_y.
!                 This is the model's own subdomain.
!   pencil in y   whole in y, x split by nsubdomains_x, z by nsubdomains_y.
!   pencil in x   whole in x, y split by nsubdomains_x, z by nsubdomains_y.
!
! Going from z to y only ranks with the same place in x exchange data (a
! column of the rank grid), and from y to x only ranks with the same block of
! levels (a row).  Each move is one MPI_Alltoallv on a communicator of that
! column or row, made once.  There are no barriers and no receives that take
! any message.
!
! Limits: nsubdomains_y <= nzm and nsubdomains_x <= ny_gl.  The levels and
! the y points of the pencils need not divide evenly.
!
! The first call moves the right-hand side through all four moves and
! requires it to come back unchanged.

use vars
use params, only: dowallx, dowally, docolumn
implicit none
private
public :: pressure_pencil

integer, parameter :: px = nsubdomains_x, py = nsubdomains_y

logical :: ready = .false.
integer :: ip, jp                    ! this rank's place in the rank grid in x and y, from 0
integer :: comm_col = -1             ! the ranks with the same ip, in the order of jp
integer :: comm_row = -1             ! the ranks with the same jp, in the order of ip
integer :: mpi_real_t                ! MPI type of a default real
integer :: zoff(0:py-1), zcnt(0:py-1) ! the levels of each rank of a column: first minus 1, number
integer :: yoff(0:px-1), ycnt(0:px-1) ! the y points of each rank of a row, in a pencil in x
integer :: nzb, nyb                  ! this rank's number of levels and of y points in a pencil

real, allocatable :: yp(:, :, :)     ! pencil in y: (ny_gl, nx, nzb)
real, allocatable :: xp(:, :, :)     ! pencil in x: (nx_gl, nyb, nzb)
real, allocatable :: sbuf(:), rbuf(:)
real(8), allocatable :: gx(:, :), gy(:, :), work(:)
real(8), allocatable :: eign(:, :), b(:, :), alfa(:, :, :), beta(:, :, :)

contains

!==========================================================================

subroutine pressure_pencil

real ppp(nx, ny, nzm)                ! rhs and solution, without the extra boundaries
real(8) trigxi(3*nx_gl/2+1), trigxj(3*ny_gl/2+1)
integer ifaxj(100), ifaxi(100)
real(8) a(nzm), c(nzm), e
real(8) xi, xj, xnx, xny, ddx2, ddy2, pii, factx, facty
integer i, j, k, id, jd, it, jt

if(docolumn) return
if(RUN2D) then
  print*,'pressure_pencil cannot be called for 2D domains. Quitting...'
  call task_abort()
endif

if(.not.ready) call pencil_init()

!  Compute the r.h.s. of the Poisson equation for pressure

call press_rhs()

ppp(1:nx,1:ny,1:nzm) = p(1:nx,1:ny,1:nzm)

if(.not.ready) then
  call pencil_selfcheck(ppp)
  ready = .true.
end if

!==========================================================================
! Fourier transform in x, on pencils in x:

call move_z_to_y(ppp)
call move_y_to_x()

call fftfax_crm(nx_gl,ifaxi,trigxi)

if(dowallx) then
 do k=1,nzb
  gx(1:nx_gl,1:nyb) = xp(1:nx_gl,1:nyb,k)
  call cosft_crm(gx,work,trigxi,ifaxi,1,nx_gl+2,nx_gl,nyb,-1)
  xp(1:nx_gl,1:nyb,k) = gx(1:nx_gl,1:nyb)
 end do
else
 do k=1,nzb
  gx(1:nx_gl,1:nyb) = xp(1:nx_gl,1:nyb,k)
  call fft991_crm(gx,work,trigxi,ifaxi,1,nx_gl+2,nx_gl,nyb,-1)
  xp(1,1:nyb,k) = gx(1,1:nyb)
  xp(2:nx_gl,1:nyb,k) = gx(3:nx_gl+1,1:nyb)
 end do
end if

!==========================================================================
! Fourier transform in y, on pencils in y:

call move_x_to_y()

call fftfax_crm(ny_gl,ifaxj,trigxj)

do k=1,nzb
   gy(1:ny_gl,1:nx) = yp(1:ny_gl,1:nx,k)
   if(dowally) then
    call cosft_crm(gy,work,trigxj,ifaxj,1,ny_gl+2,ny_gl,nx,-1)
    yp(1:ny_gl,1:nx,k) = gy(1:ny_gl,1:nx)
   else
    call fft991_crm(gy,work,trigxj,ifaxj,1,ny_gl+2,ny_gl,nx,-1)
    yp(1,1:nx,k) = gy(1,1:nx)
    yp(2:ny_gl,1:nx,k) = gy(3:ny_gl+1,1:nx)
   end if
end do

!==========================================================================
! Solve the tri-diagonal system for the Fourier coefficients in the
! vertical, on the model's own subdomains.  ppp(i,j,k) is now the
! coefficient of the wavenumber pair with the global indices i+it, j+jt.

call move_y_to_z(ppp)

do k=1,nzm
    a(k)=rhow(k)/rho(k)/(adz(k)*adzw(k)*dz*dz)
    c(k)=rhow(k+1)/rho(k)/(adz(k)*adzw(k+1)*dz*dz)
end do

ddx2=dx*dx
ddy2=dy*dy
pii = dacos(-1.d0)
xny=ny_gl
xnx=nx_gl
it=ip*nx
jt=jp*ny
do j=1,ny
 if(dowally) then
    jd=j+jt-1
    facty = 1.d0
 else
    if(j+jt.eq.1) then
     jd = 0
    else
     jd=(j+jt+1-0.1)/2.
    end if
    facty = 2.d0
 end if
 xj=jd
 do i=1,nx
   if(dowallx) then
      id=i+it-1
      factx = 1.d0
   else
      if(i+it.eq.1) then
       id = 0
      else
       id=(i+it+1-0.1)/2.
      end if
      factx = 2.d0
   end if
   xi=id
   eign(i,j)=(2.d0*cos(factx*pii/xnx*xi)-2.d0)/ddx2+ &
            (2.d0*cos(facty*pii/xny*xj)-2.d0)/ddy2
   if(id+jd.eq.0) then
     b(i,j)=eign(i,j)-a(1)-c(1)
     alfa(i,j,1)=-c(1)/b(i,j)
     beta(i,j,1)=ppp(i,j,1)/b(i,j)
   else
     b(i,j)=eign(i,j)-c(1)
     alfa(i,j,1)=-c(1)/b(i,j)
     beta(i,j,1)=ppp(i,j,1)/b(i,j)
   end if
 end do
end do

do k=2,nzm-1
 do j=1,ny
  do i=1,nx
    e=eign(i,j)-a(k)-c(k)+a(k)*alfa(i,j,k-1)
    alfa(i,j,k)=-c(k)/e
    beta(i,j,k)=(ppp(i,j,k)-a(k)*beta(i,j,k-1))/e
  end do
 end do
end do

do j=1,ny
  do i=1,nx
     ppp(i,j,nzm)=(ppp(i,j,nzm)-a(nzm)*beta(i,j,nzm-1))/ &
                (eign(i,j)-a(nzm)+a(nzm)*alfa(i,j,nzm-1))
  end do
end do

do k=nzm-1,1,-1
  do j=1,ny
    do i=1,nx
       ppp(i,j,k)=alfa(i,j,k)*ppp(i,j,k+1)+beta(i,j,k)
    end do
  end do
end do

!==========================================================================
! Inverse Fourier transform in y, on pencils in y:

call move_z_to_y(ppp)

call fftfax_crm(ny_gl,ifaxj,trigxj)

 do k=1,nzb
   if(dowally) then
     gy(1:ny_gl,1:nx) = yp(1:ny_gl,1:nx,k)
     gy(ny_gl+1:ny_gl+2,1:nx) = 0.
     call cosft_crm(gy,work,trigxj,ifaxj,1,ny_gl+2,ny_gl,nx,1)
   else
     gy(1,1:nx) = yp(1,1:nx,k)
     gy(2,1:nx) = 0.
     gy(3:ny_gl+1,1:nx) = yp(2:ny_gl,1:nx,k)
     gy(ny_gl+2,1:nx) = 0.
     call fft991_crm(gy,work,trigxj,ifaxj,1,ny_gl+2,ny_gl,nx,1)
   end if
   yp(1:ny_gl,1:nx,k) = gy(1:ny_gl,1:nx)
 end do

!==========================================================================
! Inverse Fourier transform in x, on pencils in x:

call move_y_to_x()

 call fftfax_crm(nx_gl,ifaxi,trigxi)

if(dowallx) then
 do k=1,nzb
  gx(1:nx_gl,1:nyb) = xp(1:nx_gl,1:nyb,k)
  gx(nx_gl+1:nx_gl+2,:) = 0.
  call cosft_crm(gx,work,trigxi,ifaxi,1,nx_gl+2,nx_gl,nyb,1)
  xp(1:nx_gl,1:nyb,k) = gx(1:nx_gl,1:nyb)
 end do
else
 do k=1,nzb
  gx(1,1:nyb) = xp(1,1:nyb,k)
  gx(2,1:nyb) = 0.
  gx(3:nx_gl+1,1:nyb) = xp(2:nx_gl,1:nyb,k)
  gx(nx_gl+2,1:nyb) = 0.
  call fft991_crm(gx,work,trigxi,ifaxi,1,nx_gl+2,nx_gl,nyb,1)
  xp(1:nx_gl,1:nyb,k) = gx(1:nx_gl,1:nyb)
 end do
end if

call move_x_to_y()
call move_y_to_z(ppp)

p(1:nx,1:ny,1:nzm) = ppp(:,:,:)

!==========================================================================
!  Update the pressure fields in the subdomains: the western and southern
!  boundaries of p, from the neighbours' eastern and northern edges.  The
!  same points are set as in pressure_big.

call wrap_p()

! overwrite for the case of walls in x and y
if(dowallx.and.ip.eq.0) then
  p(0,:,1:nzm) = p(1,:,1:nzm)
end if
if(dowally.and.jp.eq.0) then
  p(:,1-YES3D,1:nzm) = p(:,1,1:nzm)
end if

!==========================================================================
!  Add pressure gradient term to the rhs of the momentum equation:

call press_grad()

end subroutine pressure_pencil

!==========================================================================

subroutine pencil_init
! The splits of the levels and of the y points, the communicators of this
! rank's column and row of the rank grid, and the work arrays.
use mpi
integer q, n, ierr

if(py.gt.nzm) then
  if(masterproc) print*,'pressure_pencil: nsubdomains_y is larger than the number of levels. STOP'
  call task_abort
endif
if(px.gt.ny_gl) then
  if(masterproc) print*,'pressure_pencil: nsubdomains_x is larger than ny_gl. STOP'
  call task_abort
endif

ip = mod(rank,px)
jp = rank/px

n = 0
do q = 0,py-1
  zcnt(q) = nzm/py
  if(q.lt.mod(nzm,py)) zcnt(q) = zcnt(q)+1
  zoff(q) = n
  n = n+zcnt(q)
end do
n = 0
do q = 0,px-1
  ycnt(q) = ny_gl/px
  if(q.lt.mod(ny_gl,px)) ycnt(q) = ycnt(q)+1
  yoff(q) = n
  n = n+ycnt(q)
end do
nzb = zcnt(jp)
nyb = ycnt(ip)

if(dompi) then
  if(kind(1.).eq.4) then
    mpi_real_t = MPI_REAL
  else
    mpi_real_t = MPI_REAL8
  end if
  call MPI_COMM_SPLIT(MPI_COMM_WORLD, ip, jp, comm_col, ierr)
  call MPI_COMM_SPLIT(MPI_COMM_WORLD, jp, ip, comm_row, ierr)
end if

allocate(yp(ny_gl,nx,nzb), xp(nx_gl,nyb,nzb))
n = max(nx*ny*nzm, nx*ny_gl*nzb, nx_gl*nyb*nzb)
allocate(sbuf(n), rbuf(n))
allocate(gx(nx_gl+2,nyb), gy(ny_gl+2,nx))
allocate(work(max((nx_gl+3)*(nyb+1),(nx+1)*(ny_gl+2))))
allocate(eign(nx,ny), b(nx,ny), alfa(nx,ny,nzm), beta(nx,ny,nzm))

if(masterproc) print*,'pressure_pencil: rank grid',px,' x',py,', levels per rank',nzm/py, &
                      ' or one more, y points per rank in a pencil in x',ny_gl/px,' or one more'

end subroutine pencil_init

!==========================================================================

subroutine pencil_selfcheck(f)
! Through all four moves and back: the field has to return unchanged.
real, intent(in) :: f(nx, ny, nzm)
real g(nx, ny, nzm)
integer bad(1), badsum(1)

call move_z_to_y(f)
call move_y_to_x()
call move_x_to_y()
call move_y_to_z(g)
bad(1) = count(g.ne.f)
badsum = bad
if(dompi) call task_sum_integer(bad,badsum,1)
if(badsum(1).ne.0) then
  if(masterproc) print*,'pressure_pencil: the moves between the pencils do not return their input,', &
                        badsum(1),' points differ. STOP'
  call task_abort
end if
if(masterproc) print*,'pressure_pencil: the moves between the pencils return their input.'

end subroutine pencil_selfcheck

!==========================================================================

subroutine exchange(comm, n, sb, scnt, sdsp, rb, rcnt, rdsp)
! One move: n ranks, each sends scnt(q) values from sb(sdsp(q)+1) to rank q of
! comm and receives rcnt(q) values from it into rb(rdsp(q)+1).
use mpi
integer, intent(in) :: comm, n
integer, intent(in) :: scnt(0:n-1), sdsp(0:n-1), rcnt(0:n-1), rdsp(0:n-1)
real, intent(in) :: sb(*)
real, intent(inout) :: rb(*)
integer ierr

if(n.eq.1) then
  rb(rdsp(0)+1:rdsp(0)+rcnt(0)) = sb(sdsp(0)+1:sdsp(0)+scnt(0))
else
  call MPI_ALLTOALLV(sb, scnt, sdsp, mpi_real_t, rb, rcnt, rdsp, mpi_real_t, comm, ierr)
end if

end subroutine exchange

!==========================================================================

subroutine move_z_to_y(f)
! From the model's subdomain to a pencil in y, among the ranks of a column.
! Rank q of the column gets its levels of this rank's block in y, which lie
! together in f, so f itself is the send buffer.
real, intent(in) :: f(nx, ny, nzm)
integer scnt(0:py-1), sdsp(0:py-1), rcnt(0:py-1), rdsp(0:py-1)
integer q, i, j, k, m

do q = 0,py-1
  scnt(q) = nx*ny*zcnt(q)
  sdsp(q) = nx*ny*zoff(q)
  rcnt(q) = nx*ny*nzb
  rdsp(q) = nx*ny*nzb*q
end do
call exchange(comm_col, py, f, scnt, sdsp, rbuf, rcnt, rdsp)
do q = 0,py-1
  do k = 1,nzb
    do j = 1,ny
      m = rdsp(q)+((k-1)*ny+(j-1))*nx
      do i = 1,nx
        yp(q*ny+j,i,k) = rbuf(m+i)
      end do
    end do
  end do
end do

end subroutine move_z_to_y

!==========================================================================

subroutine move_y_to_z(f)
! Back from a pencil in y to the model's subdomain.
real, intent(out) :: f(nx, ny, nzm)
integer scnt(0:py-1), sdsp(0:py-1), rcnt(0:py-1), rdsp(0:py-1)
integer q, i, j, k, m

do q = 0,py-1
  scnt(q) = nx*ny*nzb
  sdsp(q) = nx*ny*nzb*q
  rcnt(q) = nx*ny*zcnt(q)
  rdsp(q) = nx*ny*zoff(q)
end do
do q = 0,py-1
  do k = 1,nzb
    do j = 1,ny
      m = sdsp(q)+((k-1)*ny+(j-1))*nx
      do i = 1,nx
        sbuf(m+i) = yp(q*ny+j,i,k)
      end do
    end do
  end do
end do
call exchange(comm_col, py, sbuf, scnt, sdsp, f, rcnt, rdsp)

end subroutine move_y_to_z

!==========================================================================

subroutine move_y_to_x()
! From a pencil in y to a pencil in x, among the ranks of a row.  Rank q of
! the row gets its y points of this rank's block in x.
integer scnt(0:px-1), sdsp(0:px-1), rcnt(0:px-1), rdsp(0:px-1)
integer q, i, j, k, m

do q = 0,px-1
  scnt(q) = nx*ycnt(q)*nzb
  sdsp(q) = nx*yoff(q)*nzb
  rcnt(q) = nx*nyb*nzb
  rdsp(q) = nx*nyb*nzb*q
end do
do q = 0,px-1
  do k = 1,nzb
    do j = 1,ycnt(q)
      m = sdsp(q)+((k-1)*ycnt(q)+(j-1))*nx
      do i = 1,nx
        sbuf(m+i) = yp(yoff(q)+j,i,k)
      end do
    end do
  end do
end do
call exchange(comm_row, px, sbuf, scnt, sdsp, rbuf, rcnt, rdsp)
do q = 0,px-1
  do k = 1,nzb
    do j = 1,nyb
      m = rdsp(q)+((k-1)*nyb+(j-1))*nx
      do i = 1,nx
        xp(q*nx+i,j,k) = rbuf(m+i)
      end do
    end do
  end do
end do

end subroutine move_y_to_x

!==========================================================================

subroutine move_x_to_y()
! Back from a pencil in x to a pencil in y.
integer scnt(0:px-1), sdsp(0:px-1), rcnt(0:px-1), rdsp(0:px-1)
integer q, i, j, k, m

do q = 0,px-1
  scnt(q) = nx*nyb*nzb
  sdsp(q) = nx*nyb*nzb*q
  rcnt(q) = nx*ycnt(q)*nzb
  rdsp(q) = nx*yoff(q)*nzb
end do
do q = 0,px-1
  do k = 1,nzb
    do j = 1,nyb
      m = sdsp(q)+((k-1)*nyb+(j-1))*nx
      do i = 1,nx
        sbuf(m+i) = xp(q*nx+i,j,k)
      end do
    end do
  end do
end do
call exchange(comm_row, px, sbuf, scnt, sdsp, rbuf, rcnt, rdsp)
do q = 0,px-1
  do k = 1,nzb
    do j = 1,ycnt(q)
      m = rdsp(q)+((k-1)*ycnt(q)+(j-1))*nx
      do i = 1,nx
        yp(yoff(q)+j,i,k) = rbuf(m+i)
      end do
    end do
  end do
end do

end subroutine move_x_to_y

!==========================================================================

subroutine wrap_p()
! p(0,1:ny,:) from the western neighbour's p(nx,1:ny,:), then p(1:nx,1-YES3D,:)
! from the southern neighbour's p(1:nx,ny,:).  A rank that is its own
! neighbour copies, in y including the column i=0, as pressure_big does.
use mpi
real se(ny, nzm), re(ny, nzm), sn(nx, nzm), rn(nx, nzm)
integer ierr

if(.not.dompi) then
  p(0,:,1:nzm) = p(nx,:,1:nzm)
  p(:,1-YES3D,1:nzm) = p(:,ny,1:nzm)
  return
end if

if(rank.eq.rankee) then
  p(0,1:ny,1:nzm) = p(nx,1:ny,1:nzm)
else
  se(1:ny,1:nzm) = p(nx,1:ny,1:nzm)
  call MPI_SENDRECV(se, ny*nzm, mpi_real_t, rankee, 71, &
                    re, ny*nzm, mpi_real_t, rankww, 71, &
                    MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
  p(0,1:ny,1:nzm) = re(1:ny,1:nzm)
end if

if(rank.eq.ranknn) then
  p(:,1-YES3D,1:nzm) = p(:,ny,1:nzm)
else
  sn(1:nx,1:nzm) = p(1:nx,ny,1:nzm)
  call MPI_SENDRECV(sn, nx*nzm, mpi_real_t, ranknn, 72, &
                    rn, nx*nzm, mpi_real_t, rankss, 72, &
                    MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
  p(1:nx,1-YES3D,1:nzm) = rn(1:nx,1:nzm)
end if

end subroutine wrap_p

end module pressure_pencil_mod
