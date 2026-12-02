!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module velfield_turb
!
! Generates a random Gaussian turbulent velocity field on the fly,
! as a replacement for reading pre-computed velocity cubes.
!
! The modes are generated in a periodic box of side 4*rmax, twice the
! size of the cloud region [-rmax,rmax]^3 where the field is used, so that
! opposite sides of the cloud are not periodic images of each other.
! kmin_turb and kmax_turb are given in units of the cloud size
! (k=1: one wavelength across the cloud), i.e. the modes sampled in the
! box are kmin_box = 2*kmin_turb to kmax_box = 2*kmax_turb, in units of
! the box size. The field is then interpolated from the central cube.
! The power per mode is |v_k|^2 propto k^(-n), i.e. E(k) propto k^(2-n):
! n=4 gives a Burgers spectrum, n=11/3 a Kolmogorov spectrum.
! Modes are projected with the Helmholtz mixture parameter beta
! (1: purely solenoidal, 0: purely compressive, 0.5: natural mixture).
! The field is computed on the central half of a grid, then interpolated
! to the particles.
!
! :References: Federrath et al. (2010), A&A 512, A81
!
! :Owner: Yann Bernard
!
! :Runtime parameters:
!   - beta_turb  : *mixture parameter (1: solenoidal, 0: compressive, 0.5: natural)*
!   - index_turb : *power per mode |v_k|^2 ~ k^-n (4: Burgers, 11/3: Kolmogorov)*
!   - kmax_turb  : *largest mode sampled, in units of the cloud size (k=1: one wavelength)*
!   - kmin_turb  : *smallest mode sampled, in units of the cloud size (k=1: one wavelength)*
!   - seed_turb  : *random seed for the turbulent velocity field*
!
! :Dependencies: infile_utils, random
!
 implicit none

 integer, public :: kmin_turb  = 1
 integer, public :: kmax_turb  = 32
 integer, public :: seed_turb  = 12345
 real,    public :: beta_turb  = 0.5
 real,    public :: index_turb = 4.

 public :: set_velfield_turb
 public :: write_options_turb,read_options_turb

 private

contains

!-----------------------------------------------------------------------
!+
!  set up a turbulent velocity field on the particles, using the
!  parameters stored in this module. The field is used in the region
!  [-rmax,rmax]^3, the centre of a periodic box of side 4*rmax.
!  Velocities are not normalised: use normalise_vfield
!+
!-----------------------------------------------------------------------
subroutine set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 integer, intent(in)    :: npart
 real,    intent(in)    :: xyzh(:,:)
 real,    intent(inout) :: vxyzu(:,:)
 real,    intent(in)    :: rmax
 integer, intent(out)   :: ierr
 complex, allocatable   :: vhat(:,:,:,:)
 real,    allocatable   :: vgrid(:,:,:,:)
 integer :: ngrid,nsub,kmin_box,kmax_box,i
 real    :: dx

 ierr = 0
 if (kmin_turb < 1 .or. kmax_turb < kmin_turb .or. beta_turb < 0. .or. beta_turb > 1. .or. rmax <= 0.) then
    write(*,"(1x,a)") 'ERROR: set_velfield_turb: invalid parameters (need 1 <= kmin <= kmax, 0 <= beta <= 1)'
    ierr = 1
    return
 endif

 ! modes in units of the box (side 4*rmax) from modes in units of the cloud (side 2*rmax)
 kmin_box = 2*kmin_turb
 kmax_box = 2*kmax_turb
 ! four grid points per wavelength at kmax_box, only the central cube is computed
 ngrid = max(16,4*kmax_box)
 nsub  = ngrid/2 + 1
 dx    = 4.*rmax/ngrid
 write(*,"(1x,a,4(i0,a))") 'Generating turbulent velocity field: k = ',kmin_turb,'-',kmax_turb, &
       ' (cloud units), ',kmin_box,'-',kmax_box,' (box units)'

 allocate(vhat(3,-kmax_box:kmax_box,-kmax_box:kmax_box,-kmax_box:kmax_box))
 allocate(vgrid(3,nsub,nsub,nsub))

 call get_fourier_modes(kmin_box,kmax_box,index_turb,beta_turb,seed_turb,vhat)
 call fourier_to_grid(kmax_box,ngrid,nsub,vhat,vgrid)
 deallocate(vhat)

 !$omp parallel do default(none) shared(npart,xyzh,vxyzu,vgrid,nsub,rmax,dx) private(i)
 do i=1,npart
    vxyzu(1:3,i) = interp_grid(vgrid,nsub,(xyzh(1:3,i)+rmax)/dx)
 enddo
 !$omp end parallel do

 deallocate(vgrid)

end subroutine set_velfield_turb

!-----------------------------------------------------------------------
!+
!  draw the Fourier coefficients: Gaussian random complex vectors with
!  amplitude k^(-pindex/2), projected with the Helmholtz mixture
!  v_i = (beta delta_ij + (1-2 beta) k_i k_j/k^2) a_j
!  All wavenumbers here are in units of the box size.
!  The random numbers are drawn in cubic shells s = max(|kx|,|ky|,|kz|)
!  of increasing s, for every lattice point including those outside
!  [kmin,kmax], so that for a given seed each mode always gets the same
!  random numbers whatever kmin and kmax are
!+
!-----------------------------------------------------------------------
subroutine get_fourier_modes(kmin,kmax,pindex,beta,iseed_in,vhat)
 use random, only:gauss_random
 integer, intent(in)  :: kmin,kmax,iseed_in
 real,    intent(in)  :: pindex,beta
 complex, intent(out) :: vhat(3,-kmax:kmax,-kmax:kmax,-kmax:kmax)
 integer :: kx,ky,kz,j,iseed,ishell
 real    :: k,amp,khat(3),are(3),aim(3)
 complex :: avec(3),kdota

 iseed = -max(abs(iseed_in),1)  ! negative seed resets the generator, for reproducibility
 vhat  = (0.,0.)
 do ishell=1,kmax
    do kz=-ishell,ishell
       do ky=-ishell,ishell
          do kx=-ishell,ishell
             if (max(abs(kx),abs(ky),abs(kz)) /= ishell) cycle  ! only points on this shell
             do j=1,3
                are(j) = gauss_random(iseed)
                aim(j) = gauss_random(iseed)
             enddo
             k = sqrt(real(kx*kx + ky*ky + kz*kz))
             if (k < kmin .or. k > kmax) cycle
             amp   = k**(-0.5*pindex)
             khat  = (/kx,ky,kz/)/k
             avec  = amp*cmplx(are,aim,kind=kind(avec))
             kdota = dot_product(khat,avec)
             vhat(:,kx,ky,kz) = beta*avec + (1. - 2.*beta)*khat*kdota
          enddo
       enddo
    enddo
 enddo

end subroutine get_fourier_modes

!-----------------------------------------------------------------------
!+
!  evaluate v(x) = Re sum_k vhat_k exp(2 pi i k.x/L) on the first
!  nsub^3 points of a periodic grid of ngrid^3 points, as three
!  successive one-dimensional sums
!+
!-----------------------------------------------------------------------
subroutine fourier_to_grid(kmax,ngrid,nsub,vhat,vgrid)
 integer, intent(in)  :: kmax,ngrid,nsub
 complex, intent(in)  :: vhat(3,-kmax:kmax,-kmax:kmax,-kmax:kmax)
 real,    intent(out) :: vgrid(3,nsub,nsub,nsub)
 complex, allocatable :: phase(:,:),fz(:,:,:,:),fyz(:,:,:,:)
 complex :: sumv(3)
 real    :: twopi
 integer :: kx,ky,kz,ix,iy,iz,kmax2

 twopi = 8.*atan(1.)
 kmax2 = kmax*kmax
 allocate(phase(-kmax:kmax,nsub))
 do ix=1,nsub
    do kx=-kmax,kmax
       phase(kx,ix) = exp(cmplx(0.,twopi*kx*(ix-1)/real(ngrid),kind=kind(phase)))
    enddo
 enddo

 ! sum over kz
 allocate(fz(3,-kmax:kmax,-kmax:kmax,nsub))
 !$omp parallel do default(none) shared(kmax,kmax2,nsub,vhat,phase,fz) private(iz,ky,kx,kz,sumv)
 do iz=1,nsub
    do ky=-kmax,kmax
       do kx=-kmax,kmax
          sumv = (0.,0.)
          if (kx*kx + ky*ky <= kmax2) then
             do kz=-kmax,kmax
                sumv = sumv + vhat(:,kx,ky,kz)*phase(kz,iz)
             enddo
          endif
          fz(:,kx,ky,iz) = sumv
       enddo
    enddo
 enddo
 !$omp end parallel do

 ! sum over ky
 allocate(fyz(3,-kmax:kmax,nsub,nsub))
 !$omp parallel do default(none) shared(kmax,kmax2,nsub,fz,phase,fyz) private(iz,iy,kx,ky,sumv)
 do iz=1,nsub
    do iy=1,nsub
       do kx=-kmax,kmax
          sumv = (0.,0.)
          do ky=-kmax,kmax
             if (kx*kx + ky*ky > kmax2) cycle
             sumv = sumv + fz(:,kx,ky,iz)*phase(ky,iy)
          enddo
          fyz(:,kx,iy,iz) = sumv
       enddo
    enddo
 enddo
 !$omp end parallel do
 deallocate(fz)

 ! sum over kx, keeping the real part
 !$omp parallel do default(none) shared(kmax,nsub,fyz,phase,vgrid) private(iz,iy,ix,kx,sumv)
 do iz=1,nsub
    do iy=1,nsub
       do ix=1,nsub
          sumv = (0.,0.)
          do kx=-kmax,kmax
             sumv = sumv + fyz(:,kx,iy,iz)*phase(kx,ix)
          enddo
          vgrid(:,ix,iy,iz) = real(sumv)
       enddo
    enddo
 enddo
 !$omp end parallel do

 deallocate(fyz,phase)

end subroutine fourier_to_grid

!-----------------------------------------------------------------------
!+
!  trilinear interpolation from a grid of nsub^3 points, at position s
!  in units of the grid spacing (grid point i is at s = i-1). Positions
!  outside the grid take the value at the nearest edge
!+
!-----------------------------------------------------------------------
pure function interp_grid(vgrid,nsub,s) result(v)
 integer, intent(in) :: nsub
 real,    intent(in) :: vgrid(3,nsub,nsub,nsub)
 real,    intent(in) :: s(3)
 real    :: v(3),f(3)
 integer :: i0(3),i1(3)

 i0 = min(max(floor(s),0),nsub-2)
 f  = min(max(s - i0,0.),1.)
 i0 = i0 + 1
 i1 = i0 + 1

 v = (1.-f(3))*((1.-f(2))*((1.-f(1))*vgrid(:,i0(1),i0(2),i0(3)) + f(1)*vgrid(:,i1(1),i0(2),i0(3))) &
               +     f(2) *((1.-f(1))*vgrid(:,i0(1),i1(2),i0(3)) + f(1)*vgrid(:,i1(1),i1(2),i0(3)))) &
   +     f(3) *((1.-f(2))*((1.-f(1))*vgrid(:,i0(1),i0(2),i1(3)) + f(1)*vgrid(:,i1(1),i0(2),i1(3))) &
               +     f(2) *((1.-f(1))*vgrid(:,i0(1),i1(2),i1(3)) + f(1)*vgrid(:,i1(1),i1(2),i1(3))))

end function interp_grid

!-----------------------------------------------------------------------
!+
!  write options to the .setup file
!+
!-----------------------------------------------------------------------
subroutine write_options_turb(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 write(iunit,"(/,a)") '# options for the turbulent velocity field'
 call write_inopt(kmin_turb,'kmin_turb','smallest mode sampled, in units of the cloud size (k=1: one wavelength)',iunit)
 call write_inopt(kmax_turb,'kmax_turb','largest mode sampled, in units of the cloud size (k=1: one wavelength)',iunit)
 call write_inopt(index_turb,'index_turb','power per mode |v_k|^2 ~ k^-n (4: Burgers, 11/3: Kolmogorov)',iunit)
 call write_inopt(beta_turb,'beta_turb','mixture parameter (1: solenoidal, 0: compressive, 0.5: natural)',iunit)
 call write_inopt(seed_turb,'seed_turb','random seed for the turbulent velocity field',iunit)

end subroutine write_options_turb

!-----------------------------------------------------------------------
!+
!  read options from the .setup file
!+
!-----------------------------------------------------------------------
subroutine read_options_turb(db,nerr)
 use infile_utils, only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

 call read_inopt(kmin_turb,'kmin_turb',db,min=1,errcount=nerr)
 call read_inopt(kmax_turb,'kmax_turb',db,min=kmin_turb,errcount=nerr)
 call read_inopt(index_turb,'index_turb',db,errcount=nerr)
 call read_inopt(beta_turb,'beta_turb',db,min=0.,max=1.,errcount=nerr)
 call read_inopt(seed_turb,'seed_turb',db,errcount=nerr)

end subroutine read_options_turb

end module velfield_turb
