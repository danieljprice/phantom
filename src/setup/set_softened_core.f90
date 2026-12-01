!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setsoftenedcore
!
! This module solves for a softened density and pressure profile below
! a softening radius, rcore, of a stellar profile
!
! :References:
!
! :Owner: Mike Lau
!
! :Runtime parameters: None
!
! :Dependencies: eos, eos_mesa, io, physcon, setcubiccore,
!   setfixedentropycore, table_utils
!
 implicit none
 ! rcore: Radius / Rsun below which we replace the original profile with a
 !        softened profile.
 ! mcore: Mass / Msun of core particle

contains

!-----------------------------------------------------------------------
!+
!  Main subroutine that sets a softened core profile
!+
!-----------------------------------------------------------------------
subroutine set_softened_core(eos_type,isoftcore,isofteningopt,regrid_core,rcore,mcore,r,den,pres,m,X,Y,mu,ierr)
 use eos,                 only:X_in,Z_in,init_eos,gmw
 use eos_mesa,            only:init_eos_mesa
 use io,                  only:fatal
 use table_utils,         only:interpolator,yinterp,flip_array
 use setcubiccore,        only:set_cubic_core,find_mcore_given_rcore,&
                               find_rcore_given_mcore,check_rcore_and_mcore
 use setfixedentropycore, only:set_fixedS_softened_core
 use physcon,             only:solarr,solarm
 integer,           intent(in)    :: eos_type,isoftcore,isofteningopt
 logical,           intent(in)    :: regrid_core
 real,              intent(inout) :: rcore,mcore
 real, allocatable, intent(inout) :: r(:),den(:),m(:),pres(:),X(:),Y(:),mu(:)
 integer             :: core_index,ierr,npts,Ncore
 real                :: Xcore,Ycore,Zcore,mucore,rc
 logical             :: isort_decreasing,iexclude_core_mass
 real, allocatable   :: r1(:),den1(:),pres1(:),m1(:),X1(:),Y1(:),mu1(:)

 ierr = 0
 write(*,'(/,1x,a)') 'Setting softened core profile'
 ! Output data to be sorted from stellar surface to interior?
 isort_decreasing = .true.     ! Needs to be true if to be read by Phantom
 !
 ! Exclude core mass in output mass coordinate?
 iexclude_core_mass = .true.   ! Needs to be true if to be read by Phantom

 ! get values of rcore and mcore
 if (isoftcore == 1) then
    select case (isofteningopt)
    case(1)
       call find_mcore_given_rcore(rcore,r,den,m,mcore,ierr)
       if (ierr==1) call fatal('setup','Cannot find mcore that produces nice profile (mcore/m(h) > 0.98 reached)')
    case(2)
       call find_rcore_given_mcore(mcore,r,den,m,rcore,ierr)
       if (ierr==1) call fatal('setup','Cannot find softening length that produces nice profile (h/r(mcore) < 1.02 reached)')
    case(3) ! Both rcore and mcore are specified, check if values are sensible
       call check_rcore_and_mcore(rcore,mcore,r,den,m,ierr)
       if (ierr==1) call fatal('setup','mcore cannot exceed m(r=h)')
       if (ierr==2) call fatal('setup','softenedrho/rho > tolerance')
       if (ierr==3) call fatal('setup','drho/dr > 0 found in softened profile')
    end select
 endif

 ! set fixed composition (X, Z, mu) of softened region (take on values at the core boundary)
 rc = rcore*solarr ! convert to cm
 Xcore = yinterp(X,r,rc)
 Ycore = yinterp(Y,r,rc)
 Zcore = 1.-Xcore-Ycore
 mucore = yinterp(mu,r,rc)
 gmw = mucore  ! global mu, used for the whole star if composition is not variable

 write(*,'(1x,3(a,f7.5),a,g10.3,a)') 'Using composition at core boundary: X = ',Xcore, &
                                     ', Z = ',Zcore,', mu = ',mucore,' rc = ',rc/solarr,' Rsun'
 if (eos_type==10) then
    X_in = Xcore
    Z_in = Zcore
    if (ierr /= 0) call fatal('set_softened_core','could not initialise equation of state')
 endif
 call init_eos(eos_type,ierr)  ! need to initialise EoS again with newfound composition (also needed for iopacity_type = 1)

 if (regrid_core) then
    ! make copy of original arrays
    npts = size(r)
    allocate(r1(npts),den1(npts),pres1(npts),m1(npts),X1(npts),Y1(npts),mu1(npts))
    r1 = r
    den1 = den
    pres1 = pres
    m1 = m
    X1 = X
    Y1 = Y
    mu1 = mu
    Ncore = 5000  ! number of grid points in softened region (hardwired for now)
    call calc_regrid_core(Ncore,rc,r1,den1,pres1,m1,X1,Y1,mu1,r,den,pres,m,X,Y,mu)
    core_index = Ncore  ! the regridded core ends exactly at rc
 else
    call interpolator(r,rc,core_index)  ! find index of the zone closest to rc
 endif

 ! softened region has the composition at the core boundary
 X(1:core_index)  = Xcore
 Y(1:core_index)  = Ycore
 mu(1:core_index) = mucore

 ! call core-softening subroutines
 select case(isoftcore) ! choose type of core-softening
 case(1)
    call set_cubic_core(mcore,rcore,den,r,pres,m)
 case(2)
    call set_fixedS_softened_core(eos_type,mcore,rcore,den,r,pres,m,mucore,ierr)
    if (ierr /= 0) call fatal('setup','could not set fixed entropy softened core')
 end select

 ! Reverse arrays so that data is sorted from stellar surface to stellar centre.
 if (isort_decreasing) then
    call flip_array(m)
    call flip_array(pres)
    call flip_array(r)
    call flip_array(den)
    call flip_array(X)
    call flip_array(Y)
    call flip_array(mu)
 endif

 if (iexclude_core_mass) then
    m = m - mcore*solarm
 endif

end subroutine set_softened_core

!-----------------------------------------------------------------------
!+
!  Increase number of grid points in softened region to help converge in
!  shooting. Currently, use linear grid points, ending exactly at the
!  core radius, with the original profile interpolated onto them. The
!  original grid points outside the core radius are retained
!
!  Ncore: No. of grid points to use in softened region
!  rc:    core radius (cm)
!+
!-----------------------------------------------------------------------
subroutine calc_regrid_core(Ncore,rc,r1,den1,pres1,m1,X1,Y1,mu1,r2,den2,pres2,m2,X2,Y2,mu2)
 use table_utils, only:yinterp
 integer,           intent(in)  :: Ncore
 real,              intent(in)  :: rc
 real,              intent(in)  :: r1(:),den1(:),pres1(:),m1(:),X1(:),Y1(:),mu1(:)
 real, allocatable, intent(out) :: r2(:),den2(:),pres2(:),m2(:),X2(:),Y2(:),mu2(:)
 integer :: npts,npts_old,nenv,ienv,i
 real    :: dr

 ! original points outside the core radius (r1 increases outwards)
 npts_old = size(r1)
 nenv = count(r1 > rc)
 ienv = npts_old - nenv + 1
 npts = Ncore + nenv

 allocate(r2(npts),den2(npts),pres2(npts),m2(npts),X2(npts),Y2(npts),mu2(npts))
 r2(Ncore+1:npts)    = r1(ienv:npts_old)
 den2(Ncore+1:npts)  = den1(ienv:npts_old)
 pres2(Ncore+1:npts) = pres1(ienv:npts_old)
 m2(Ncore+1:npts)    = m1(ienv:npts_old)
 X2(Ncore+1:npts)    = X1(ienv:npts_old)
 Y2(Ncore+1:npts)    = Y1(ienv:npts_old)
 mu2(Ncore+1:npts)   = mu1(ienv:npts_old)

 ! uniform r grid in softened region ending at rc, interpolating the original profile
 dr = rc/real(Ncore)
 do i = 1,Ncore
    r2(i)    = real(i)*dr
    den2(i)  = yinterp(den1,r1,r2(i))
    pres2(i) = yinterp(pres1,r1,r2(i))
    m2(i)    = yinterp(m1,r1,r2(i))
    X2(i)    = yinterp(X1,r1,r2(i))
    Y2(i)    = yinterp(Y1,r1,r2(i))
    mu2(i)   = yinterp(mu1,r1,r2(i))
 enddo
 r2(Ncore) = rc  ! avoid round-off in the endpoint

end subroutine calc_regrid_core

end module setsoftenedcore
