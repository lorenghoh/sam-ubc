! Simple randaom number generator in the range [0,1]
! ranset_(iseed) initializes with iseed
! ranf_() returns next random numer




      real function ranf_()
       implicit none
       real rand_
!       ranf_ = rand_(0)
        call random_number(ranf_)
       return
      end


      subroutine ranset_(iseed)
      ! Seed the intrinsic generator from iseed and perturb_seed.  gfortran
      ! seeds it from the operating system otherwise, so that no run could be
      ! repeated.  The seed is the same on every rank: setperturb draws one
      ! number per global grid point on every rank and keeps its own part, so
      ! the initial noise does not depend on the number of ranks.
      use params, only: perturb_seed
      implicit none
      integer iseed, i, n
      integer, allocatable :: put(:)
      call random_seed(size=n)
      allocate(put(n))
      do i = 1,n
        put(i) = 104729*i + 7919*iseed + 1000003*mod(perturb_seed, 1000)
      end do
      call random_seed(put=put)
      deallocate(put)
      return
      end





      real function rand_(iseed)
      implicit none
      integer iseed
      integer ia1, ia0, ia1ma0, ic, ix1, ix0, iy0, iy1
      save ia1, ia0, ia1ma0, ic, ix1, ix0
      data ix1, ix0, ia1, ia0, ia1ma0, ic/0,0,1536,1029,507,1731/
      if (iseed.ne.0) then   
	ia1 = 1536
        ia0 = 1029
        ia1ma0 = 507
        ic = 1731
        ix1 = 0
        ix0 = 0
	rand_ = 0
      else
       iy0 = ia0*ix0
       iy1 = ia1*ix1 + ia1ma0*(ix0-ix1) + iy0
       iy0 = iy0 + ic
       ix0 = mod (iy0, 2048)
       iy1 = iy1 + (iy0-ix0)/2048
       ix1 = mod (iy1, 2048)
       rand_ = ix1*2048 + ix0
       rand_ = rand_ / 4194304.
      end if
      return
      end



