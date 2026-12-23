!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testvelfieldturb
!
! Unit tests of the turbulent velocity field generator
!
! :References: None
!
! :Owner: Yann Bernard
!
! :Runtime parameters: None
!
! :Dependencies: io, part, random, table_utils, testutils, velfield_turb
!
 use testutils, only:checkval,update_test_scores
 use io,        only:id,master
 implicit none
 public :: test_velfield_turb

 private

 real, parameter :: rmax = 1.

contains
!--------------------------------------------
!+
!  Unit tests of the velfield_turb module
!+
!--------------------------------------------
subroutine test_velfield_turb(ntests,npass)
 use velfield_turb, only:kmin_turb,kmax_turb,beta_turb,index_turb,seed_turb
 use part,          only:npart,xyzh
 integer, intent(inout) :: ntests,npass
 integer :: kmin_save,kmax_save,seed_save,nside
 real    :: beta_save,index_save

 if (id==master) write(*,"(/,a)") '--> TESTING TURBULENT VELOCITY FIELD GENERATOR'

 kmin_save  = kmin_turb
 kmax_save  = kmax_turb
 seed_save  = seed_turb
 beta_save  = beta_turb
 index_save = index_turb

 kmin_turb  = 1
 kmax_turb  = 4
 index_turb = 4.
 seed_turb  = 42

 ! place the particles on the nodes of the interpolation grid, so the tests are free
 ! of interpolation errors: the grid has 8*kmax_turb points across the box of side
 ! 4*rmax, i.e. 4*kmax_turb+1 nodes across the region [-rmax,rmax]
 nside = 4*kmax_turb + 1
 call set_grid_nodes(nside,npart,xyzh)

 call test_interpolation(ntests,npass)
 call test_directsum(ntests,npass)
 call test_helmholtz(ntests,npass,nside)
 call test_seed(ntests,npass)

 kmin_turb  = kmin_save
 kmax_turb  = kmax_save
 seed_turb  = seed_save
 beta_turb  = beta_save
 index_turb = index_save

 if (id==master) write(*,"(/,a)") '<-- TURBULENT VELOCITY FIELD TEST COMPLETE'

end subroutine test_velfield_turb

!-----------------------------------------------------------------------
!+
!  check that trilinear interpolation is exact for a trilinear function,
!  for both real*4 and real*8 grids
!+
!-----------------------------------------------------------------------
subroutine test_interpolation(ntests,npass)
 use table_utils, only:interp_trilinear
 integer, intent(inout) :: ntests,npass
 real(kind=4) :: grid4(3,4,5)
 real(kind=8) :: grid8(3,4,5)
 real    :: val,x,y,z
 integer :: i,j,k,ndiff(2)

 if (id==master) write(*,"(/,a)") '--> checking trilinear interpolation'
 do k=1,5
    do j=1,4
       do i=1,3
          grid8(i,j,k) = 1. + 2.*i - 3.*j + 0.5*k + i*j*k
       enddo
    enddo
 enddo
 grid4 = real(grid8,kind=4)
 x = 2.25
 y = 3.5
 z = 1.75
 val = 1. + 2.*x - 3.*y + 0.5*z + x*y*z
 call checkval(interp_trilinear(grid4,2,3,1,0.25,0.5,0.75),val,1.e-5,ndiff(1),'real*4 grid')
 call checkval(interp_trilinear(grid8,2,3,1,0.25,0.5,0.75),val,100.*epsilon(1.),ndiff(2),'real*8 grid')
 call update_test_scores(ntests,ndiff,npass)

end subroutine test_interpolation

!-----------------------------------------------------------------------
!+
!  check the field against a direct sum of the Fourier modes, with the
!  random numbers drawn up to a larger shell than needed: this checks
!  both the Fourier synthesis and that the modes do not depend on kmax
!+
!-----------------------------------------------------------------------
subroutine test_directsum(ntests,npass)
 use velfield_turb, only:set_velfield_turb,kmin_turb,kmax_turb,beta_turb
 use part,          only:npart,xyzh,vxyzu
 integer, intent(inout) :: ntests,npass
 real    :: vref(3),errmax,vmax
 integer :: i,ierr,ndiff(1)

 if (id==master) write(*,"(/,a)") '--> checking field against direct sum of modes drawn up to a larger shell'
 beta_turb = 0.3
 call set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 vmax   = maxval(abs(vxyzu(1:3,1:npart)))
 errmax = 0.
 do i=1,npart,97
    vref   = direct_sum(xyzh(1:3,i),4*kmax_turb,2*kmin_turb,2*kmax_turb)
    errmax = max(errmax,maxval(abs(vref - vxyzu(1:3,i))))
 enddo
 call checkval(errmax/vmax,0.,1000.*epsilon(1.),ndiff(1),'field = direct sum of modes')
 call update_test_scores(ntests,ndiff,npass)

end subroutine test_directsum

!-----------------------------------------------------------------------
!+
!  check the Helmholtz decomposition: divergence-free for beta=1,
!  curl-free for beta=0, and <div^2>/<curl^2> = (1-beta)^2/(2 beta^2)
!  for a mixture (1/2 for the natural mixture beta=0.5)
!+
!-----------------------------------------------------------------------
subroutine test_helmholtz(ntests,npass,nside)
 use velfield_turb, only:set_velfield_turb,beta_turb
 use part,          only:npart,xyzh,vxyzu
 integer, intent(inout) :: ntests,npass
 integer, intent(in)    :: nside
 real    :: div2,curl2
 integer :: ierr,ndiff(3)

 if (id==master) write(*,"(/,a)") '--> checking solenoidal/compressive decomposition'
 beta_turb = 1.
 call set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 call get_div_curl(nside,vxyzu,div2,curl2)
 call checkval(div2/curl2,0.,1.e-2,ndiff(1),'beta=1 is divergence-free')

 beta_turb = 0.
 call set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 call get_div_curl(nside,vxyzu,div2,curl2)
 call checkval(curl2/div2,0.,1.e-2,ndiff(2),'beta=0 is curl-free')

 beta_turb = 0.5
 call set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 call get_div_curl(nside,vxyzu,div2,curl2)
 call checkval(div2/curl2,0.5,0.25,ndiff(3),'beta=0.5 gives <div^2>/<curl^2> = 1/2')
 call update_test_scores(ntests,ndiff,npass)

end subroutine test_helmholtz

!-----------------------------------------------------------------------
!+
!  check that the field is reproducible for a given seed, changes with
!  the seed, and keeps its large scales when kmax is increased
!+
!-----------------------------------------------------------------------
subroutine test_seed(ntests,npass)
 use velfield_turb, only:set_velfield_turb,beta_turb,seed_turb,kmax_turb
 use part,          only:npart,xyzh,vxyzu
 integer, intent(inout) :: ntests,npass
 real, allocatable :: vref(:,:)
 integer :: ierr,ndiff(3)

 if (id==master) write(*,"(/,a)") '--> checking random seed'
 beta_turb = 0.5
 call set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 vref = vxyzu(1:3,1:npart)
 call set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 call checkval(maxval(abs(vxyzu(1:3,1:npart)-vref)),0.,0.,ndiff(1),'same seed gives same field')

 seed_turb = seed_turb + 1
 call set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 call checkval(abs(correlation(vxyzu(1:3,1:npart),vref)),0.,0.5,ndiff(2),'different seed gives uncorrelated field')
 seed_turb = seed_turb - 1

 ! the particles are also nodes of the finer grid used for kmax_turb=8
 kmax_turb = 2*kmax_turb
 call set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 call checkval(correlation(vxyzu(1:3,1:npart),vref),1.,0.2,ndiff(3),'large scales unchanged when kmax increases')
 kmax_turb = kmax_turb/2
 call update_test_scores(ntests,ndiff,npass)
 deallocate(vref)

end subroutine test_seed

!-----------------------------------------------------------------------
!+
!  place the particles on a regular grid of nside^3 points
!  spanning [-rmax,rmax]^3
!+
!-----------------------------------------------------------------------
subroutine set_grid_nodes(nside,npart,xyzh)
 integer, intent(in)  :: nside
 integer, intent(out) :: npart
 real,    intent(out) :: xyzh(:,:)
 integer :: i,j,k

 npart = 0
 do k=1,nside
    do j=1,nside
       do i=1,nside
          npart = npart + 1
          xyzh(1:3,npart) = -rmax + 2.*rmax*(/i-1,j-1,k-1/)/real(nside-1)
          xyzh(4,npart)   = 2.*rmax/real(nside-1)
       enddo
    enddo
 enddo

end subroutine set_grid_nodes

!-----------------------------------------------------------------------
!+
!  reference field: direct sum of the Fourier modes in the box of side
!  4*rmax, with random numbers drawn in cubic shells up to nshell and
!  modes kept for kmin_box <= |k| <= kmax_box (box units)
!+
!-----------------------------------------------------------------------
function direct_sum(x,nshell,kmin_box,kmax_box) result(v)
 use random,        only:gauss_random
 use velfield_turb, only:index_turb,beta_turb,seed_turb
 real,    intent(in) :: x(3)
 integer, intent(in) :: nshell,kmin_box,kmax_box
 real    :: v(3),k,khat(3),are(3),aim(3),s(3),twopi
 complex :: avec(3),kdota,vsum(3)
 integer :: ishell,kx,ky,kz,j,iseed

 twopi = 8.*atan(1.)
 s     = (x + rmax)/(4.*rmax)
 iseed = -max(abs(seed_turb),1)
 vsum  = (0.,0.)
 do ishell=1,nshell
    do kz=-ishell,ishell
       do ky=-ishell,ishell
          do kx=-ishell,ishell
             if (max(abs(kx),abs(ky),abs(kz)) /= ishell) cycle
             do j=1,3
                are(j) = gauss_random(iseed)
                aim(j) = gauss_random(iseed)
             enddo
             k = sqrt(real(kx*kx + ky*ky + kz*kz))
             if (k < kmin_box .or. k > kmax_box) cycle
             khat  = (/kx,ky,kz/)/k
             avec  = k**(-0.5*index_turb)*cmplx(are,aim,kind=kind(avec))
             kdota = dot_product(khat,avec)
             vsum  = vsum + (beta_turb*avec + (1. - 2.*beta_turb)*khat*kdota) &
                     *exp(cmplx(0.,twopi*(kx*s(1) + ky*s(2) + kz*s(3)),kind=kind(avec)))
          enddo
       enddo
    enddo
 enddo
 v = real(vsum)

end function direct_sum

!-----------------------------------------------------------------------
!+
!  mean squared divergence and curl, using centred finite differences
!  on the interior grid nodes
!+
!-----------------------------------------------------------------------
subroutine get_div_curl(nside,vxyzu,div2,curl2)
 integer, intent(in)  :: nside
 real,    intent(in)  :: vxyzu(:,:)
 real,    intent(out) :: div2,curl2
 real, allocatable :: v(:,:,:,:)
 real    :: dx,div,curl(3)
 integer :: i,j,k

 v  = reshape(vxyzu(1:3,1:nside**3),(/3,nside,nside,nside/))
 dx = 2.*rmax/real(nside-1)
 div2  = 0.
 curl2 = 0.
 do k=2,nside-1
    do j=2,nside-1
       do i=2,nside-1
          div = (v(1,i+1,j,k) - v(1,i-1,j,k) + v(2,i,j+1,k) - v(2,i,j-1,k) &
               + v(3,i,j,k+1) - v(3,i,j,k-1))/(2.*dx)
          curl(1) = (v(3,i,j+1,k) - v(3,i,j-1,k) - v(2,i,j,k+1) + v(2,i,j,k-1))/(2.*dx)
          curl(2) = (v(1,i,j,k+1) - v(1,i,j,k-1) - v(3,i+1,j,k) + v(3,i-1,j,k))/(2.*dx)
          curl(3) = (v(2,i+1,j,k) - v(2,i-1,j,k) - v(1,i,j+1,k) + v(1,i,j-1,k))/(2.*dx)
          div2  = div2 + div*div
          curl2 = curl2 + dot_product(curl,curl)
       enddo
    enddo
 enddo
 deallocate(v)

end subroutine get_div_curl

!-----------------------------------------------------------------------
!+
!  correlation coefficient between two velocity fields
!+
!-----------------------------------------------------------------------
real function correlation(v1,v2)
 real, intent(in) :: v1(:,:),v2(:,:)

 correlation = sum(v1*v2)/sqrt(sum(v1**2)*sum(v2**2))

end function correlation

end module testvelfieldturb
