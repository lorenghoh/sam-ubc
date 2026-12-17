subroutine calculate_diffusive_momentum_fluxes()
	
!        momentum tendency due to SGS diffusion

use vars
use sgs
use entrainment

implicit none

real rdx2, rdy2, rdz2, rdz, rdx25, rdy25
real rdx251, rdy251, rdz25
real dxz, dyz

integer i, j, k, ic, ib, jb, jc, kc, kcu, kb
real tkx, tky, tkz, rhoi, iadz
real fuw(0:nx, 0:ny, nz), fvw(0:nx, 0:ny, nz), fww(0:nx, 0:ny, nz)

rdx2 = 1./(dx*dx)
rdy2 = 1./(dy*dy)

rdx25 = 0.25*rdx2
rdy25 = 0.25*rdy2

dxz = dx/dz
dyz = dy/dz

do k = 1,nzm
  kc = k + 1
  kcu = min(kc, nzm)
  dxz = dx/(dz*adzw(kc))
  dyz = dy/(dz*adzw(kc))
  rdx251 = rdx25  * grdf_x(k)
  rdy251 = rdy25  * grdf_y(k)
  do j = 1,ny
    jb = j-1
    do i = 0,nx
      ic = i+1
      tkx = rdx251*(tk(i, j, k) + tk(ic, j, k) + tk(i, j, kcu) + tk(ic, j, kcu)) 	
      fuw(i, j, k) = -tkx*(w(ic, j, kc) - w(i, j, kc) + (u(ic, j, kcu) - u(ic, j, k))*dxz)
    end do
  end do

  do j = 0,ny
    jc = j+1
    do i = 1,nx
      ib = i-1
      tky = rdy251*(tk(i, j, k) + tk(i, jc, k) + tk(i, j, kcu) + tk(i, jc, kcu))
      fvw(i, j, k) = -tky*(w(i, jc, kc) - w(i, j, kc) + (v(i, jc, kcu) - v(i, jc, k))*dyz)
    end do
  end do
end do
 
!-------------------------
rdz = 1./dz

do k = 1,nzm
  kc = k+1
  iadz = 1./adz(k)
  rdz2 = rdz*rdz * grdf_z(k)
  rdz25 = 0.25*rdz2
  do j = 1,ny
    jb = j-1
    do i = 1,nx
      ib = i-1
      tkz = rdz2*tk(i, j, k)
      fww(i, j, kc) = -2.*tkz*(w(i, j, kc) - w(i, j, k))*rho(k)*iadz
    end do
  end do
end do

! Fluxes through the faces of the scalar cells, in the units and with the levels of
! calculate_advective_momentum_fluxes.  fuw(k) and fvw(k) belong to w level k+1,
! fww(k+1) to the centre of cell k.

do k = 1,nzm
  do j = 1,ny
    do i = 1,nx+1
      u_w_dif_flux_store(i, j, k, na) = fuw(i-1, j, k)*rhow(k+1) * dx / 2.
      if (k .gt. 1) u_w_dif_flux_store(i, j, k, na) = u_w_dif_flux_store(i, j, k, na) &
                                                    + fuw(i-1, j, k-1)*rhow(k) * dx / 2.
    end do
  end do
  do j = 1,ny+YES3D
    jb = j-YES3D
    do i = 1,nx
      v_w_dif_flux_store(i, j, k, na) = fvw(i, jb, k)*rhow(k+1) * dy / 2.
      if (k .gt. 1) v_w_dif_flux_store(i, j, k, na) = v_w_dif_flux_store(i, j, k, na) &
                                                    + fvw(i, jb, k-1)*rhow(k) * dy / 2.
    end do
  end do
end do

do k = 2,nzm
  do j = 1,ny
    do i = 1,nx
      w_w_dif_flux_store(i, j, k, na) = (fww(i, j, k+1) + fww(i, j, k)) * dz / 2.
    end do
  end do
end do

w_w_dif_flux_store(:, :, 1, na) = 0.
w_w_dif_flux_store(:, :, nz, na) = 0.

end subroutine calculate_diffusive_momentum_fluxes
