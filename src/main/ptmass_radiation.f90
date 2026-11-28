!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module ptmass_radiation
!
! Implementation of radiation from sink particles
!   Contains routines to compute dust temperature assuming radiative equilibrium
!   Also routine to compute radiative acceleration based on sink particle luminosity
!   or based on a prescribed beta for a given grainsize
!
! :References: None
!
! :Owner: Lionel Siess
!
! :Runtime parameters:
!   - beta0_dust : *radiation pressure beta (Frad/Fgrav) for a grain of size s0_dust*
!   - beta_vgrad : *characterize the steepness of the velocity gradient of the wind profile*
!   - ibeta_sink : *sink that radiates for isink_radiation=5 (0=all sinks with L>0)*
!   - iget_tdust : *dust temperature (0:Tdust=Tgas 1:T(r) 2:Flux dilution 3:Attenuation 4:Lucy)*
!   - s0_dust    : *reference grain size for beta0_dust (in cm)*
!   - tdust_exp  : *exponent of the dust temperature profile*
!
! :Dependencies: dim, dust_formation, infile_utils, io, options, part,
!   physcon, raytracer, units
!
 implicit none
 integer, public  :: isink_radiation = 0
 integer, public  :: iget_tdust      = 0
 integer, public  :: iray_resolution = -1
 real,    public  :: tdust_exp       = 0.5
 real,    public  :: beta_vgrad      = 0.8
 !  options for isink_radiation = 5: beta(s) = beta0_dust*s0_dust/s 
 real,    public  :: beta0_dust      = 0.
 real,    public  :: s0_dust         = 1.e-4  ! reference grain size, in cm
 integer, public  :: ibeta_sink      = 1      ! radiating sink (0 = all sinks with L > 0)

 public :: get_rad_accel_from_ptmass,calc_alpha
 public :: read_options_ptmass_radiation,write_options_ptmass_radiation
 public :: get_dust_temperature,get_stellar_radius,get_Teff
 public :: init_radiation_ptmass
 public :: get_beta_grain,get_beta_particle,get_phi_rad,get_grad_phi_rad

 private

 character(len=*), parameter :: label = 'ptmass_radiation'

contains
!-----------------------------------------------------------------------
!+
!  Initialisation (if needed)
!+
!-----------------------------------------------------------------------
subroutine init_radiation_ptmass(ierr)

 integer, intent(out) :: ierr
 ierr = 0

end subroutine init_radiation_ptmass
!-----------------------------------------------------------------------
!  beta = Frad/Fgrav for a single grain of size s (s in CODE units)
!  beta(s) = beta0_dust*s0_dust/s, so that a grain of size s0_dust
!  (specified in cm in the .in file) has beta = beta0_dust
!-----------------------------------------------------------------------
real function get_beta_grain(s) result(betai)
 use units, only:udist
 real, intent(in) :: s

 betai = 0.
 if (s > tiny(s)) betai = beta0_dust*real(s0_dust/udist)/s

end function get_beta_grain
!-----------------------------------------------------------------------
!  effective beta for SPH particle i. 
!  Handles two-fluid and one-fluid cases
!-----------------------------------------------------------------------
real function get_beta_particle(i) result(betai)
 use dim,     only:use_dust,maxp
 use options, only:use_dustfrac
 use part,    only:iphase,iamdust,idusttype,maxphase,grainsize,dustfrac,ndustsmall
 integer, intent(in) :: i
 integer :: l

 betai = 0.
 if (.not.use_dust) return
 if (i < 1) return ! sink particles never feel rad pressure
 !--two-fluid: one species per particle type, gas gets beta=0
 if (maxphase==maxp) then
    if (iamdust(iphase(i))) then
       betai = get_beta_grain(grainsize(idusttype(iphase(i))))
       return
    endif
 endif
 !--one-fluid: the acceleration of the BARYCENTRE is reduced by
 !     beta_eff = sum_l dustfrac(l,i)*beta(grainsize(l))
 !     differential dust-gas drift handled in force.F90
 if (use_dustfrac) then
    do l=1,ndustsmall
       betai = betai + dustfrac(l,i)*get_beta_grain(grainsize(l))
    enddo
 endif

end function get_beta_particle
!-----------------------------------------------------------------------
!  potential of the radiating sink(s) at position (x,y,z)
!  Used by force.F90 to build the radiation-driven dust drift for
!  one-fluid dust since a_dust - a_gas = beta*grad(Phi_rad)
!-----------------------------------------------------------------------
subroutine get_phi_rad(x,y,z,nptmass,xyzmh_ptmass,phi)
 use part, only:ilum
 integer, intent(in)  :: nptmass
 real,    intent(in)  :: x,y,z,xyzmh_ptmass(:,:)
 real,    intent(out) :: phi
 integer :: j
 real    :: dx,dy,dz,r2

 phi = 0.
 do j=1,nptmass
    if (xyzmh_ptmass(4,j) < 0.) cycle
    if (.not.sink_is_radiating(j,xyzmh_ptmass(ilum,j))) cycle
    dx = x - xyzmh_ptmass(1,j)
    dy = y - xyzmh_ptmass(2,j)
    dz = z - xyzmh_ptmass(3,j)
    r2 = dx*dx + dy*dy + dz*dz
    if (r2 > tiny(r2)) phi = phi - xyzmh_ptmass(4,j)/sqrt(r2)
 enddo

end subroutine get_phi_rad
!-----------------------------------------------------------------------
!  grad(Phi_rad) at position (x,y,z). see above
!-----------------------------------------------------------------------
subroutine get_grad_phi_rad(x,y,z,nptmass,xyzmh_ptmass,gradphi)
 use part, only:ilum
 integer, intent(in)  :: nptmass
 real,    intent(in)  :: x,y,z,xyzmh_ptmass(:,:)
 real,    intent(out) :: gradphi(3)
 integer :: j
 real    :: dx,dy,dz,r2,fac

 gradphi(:) = 0.
 do j=1,nptmass
    if (xyzmh_ptmass(4,j) < 0.) cycle
    if (.not.sink_is_radiating(j,xyzmh_ptmass(ilum,j))) cycle
    dx = x - xyzmh_ptmass(1,j)
    dy = y - xyzmh_ptmass(2,j)
    dz = z - xyzmh_ptmass(3,j)
    r2 = dx*dx + dy*dy + dz*dz
    if (r2 > tiny(r2)) then
       fac = xyzmh_ptmass(4,j)/(r2*sqrt(r2))
       gradphi(1) = gradphi(1) + fac*dx
       gradphi(2) = gradphi(2) + fac*dy
       gradphi(3) = gradphi(3) + fac*dz
    endif
 enddo

end subroutine get_grad_phi_rad
!-----------------------------------------------------------------------
!  replaces the check if L>0 since isink_radiation=5 has no luminosity
!-----------------------------------------------------------------------
logical function sink_is_radiating(j,Lstar) result(is_rad)
 integer, intent(in) :: j
 real,    intent(in) :: Lstar

 if (isink_radiation == 5) then
    ! beta is prescribed directly, so no luminosity is required
    if (ibeta_sink > 0) then
       is_rad = (j == ibeta_sink)
    else
       is_rad = (Lstar > 0.)
    endif
 else
    is_rad = (Lstar > 0.)
 endif

end function sink_is_radiating

!-----------------------------------------------------------------------
!+
!  compute radiative acceleration from ALL sink particles
!+
!-----------------------------------------------------------------------
subroutine get_rad_accel_from_ptmass (nptmass,npart,i,xi,yi,zi,xyzmh_ptmass,fextx,fexty,fextz,tau,fsink_old,extrapfac)
 use part,    only:ilum,iseed_sink,iReff,ivwind,iwalpha
 use dim,     only:inject_parts
 integer, intent(in)    :: nptmass,npart,i
 real,    intent(in)    :: xi,yi,zi
 real,    intent(in)    :: xyzmh_ptmass(:,:)
 real,    intent(inout) :: fextx,fexty,fextz
 real,    intent(in), optional :: tau(:)
 real,    intent(in), optional :: fsink_old(:,:)
 real,    intent(in), optional :: extrapfac
 real                    :: dx,dy,dz,Mstar,Lstar,vwind,rstar,alpha_rad
 integer                 :: j
 logical                 :: extrap

 if (present(fsink_old)) then
    extrap = .true.
 else
    extrap = .false.
 endif

 do j=1,nptmass
    ! for the beta velocity profile, only compute the the radiative acceleration from the star the particle was emitted by
    if (isink_radiation == 4 .and. inject_parts) then
       if (iseed_sink(i) /= j) cycle
    endif
    if (xyzmh_ptmass(4,j) < 0.) cycle
    Mstar  = xyzmh_ptmass(4,j)
    Lstar  = xyzmh_ptmass(ilum,j)
    Rstar  = xyzmh_ptmass(iReff,j)
    vwind  = xyzmh_ptmass(ivwind,j)
    alpha_rad = xyzmh_ptmass(iwalpha,j)
    !compute radiative acceleration if sink particle is assigned a non-zero luminosity
    if (sink_is_radiating(j,Lstar)) then ! instead of L > 0 since isink_rad=5 has no L
       if (extrap) then
          dx = xi - xyzmh_ptmass(1,j) + extrapfac*fsink_old(1,j)
          dy = yi - xyzmh_ptmass(2,j) + extrapfac*fsink_old(2,j)
          dz = zi - xyzmh_ptmass(3,j) + extrapfac*fsink_old(3,j)
       else
          dx = xi - xyzmh_ptmass(1,j)
          dy = yi - xyzmh_ptmass(2,j)
          dz = zi - xyzmh_ptmass(3,j)
       endif
       call calc_rad_accel_from_ptmass(npart,i,dx,dy,dz,Lstar,Mstar,rstar,vwind,alpha_rad,fextx,fexty,fextz,tau)
    endif
 enddo

end subroutine get_rad_accel_from_ptmass

!-----------------------------------------------------------------------
!+
!  compute radiative acceleration on all particles
!+
!-----------------------------------------------------------------------
subroutine calc_rad_accel_from_ptmass(npart,i,dx,dy,dz,Lstar,Mstar,rstar,vwind,alpha_rad,fextx,fexty,fextz,tau)
 use part,  only:isdead_or_accreted,dust_temp,nucleation,idkappa,idalpha
 use dim,   only:do_nucleation,itau_alloc
 use dust_formation, only:calc_kappa_bowen
 integer, intent(in)    :: npart,i
 real,    intent(in)    :: dx,dy,dz,Lstar,Mstar,rstar,vwind,alpha_rad
 real,    intent(inout) :: fextx,fexty,fextz
 real,    intent(in), optional :: tau(:)
 real                             :: r,ax,ay,az,alpha,kappa,fac

 r = sqrt(dx**2 + dy**2 + dz**2)
 ! radiation pressure on dust grains with beta = beta0_dust*s0_dust/s
 !  (no P-R drag: simply reducing grav potential by a factor of (1-beta))
 !  two-fluid method
 if (isink_radiation == 5) then
    if (r > tiny(r)) then
       fac   = get_beta_particle(i)*Mstar/(r*r*r)
       fextx = fextx + fac*dx
       fexty = fexty + fac*dy
       fextz = fextz + fac*dz
    endif
    return
 endif
 if (do_nucleation) then
    if (itau_alloc == 1) then
       call get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
               nucleation(idkappa,i),alpha_rad,ax,ay,az,nucleation(idalpha,i),tau(i))
    else
       call get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
               nucleation(idkappa,i),alpha_rad,ax,ay,az,nucleation(idalpha,i))
    endif
 else
    kappa = calc_kappa_bowen(dust_temp(i))
    if (itau_alloc == 1) then
       call get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
               kappa,alpha_rad,ax,ay,az,alpha,tau(i))
    else
       call get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
               kappa,alpha_rad,ax,ay,az,alpha)
    endif
 endif
 fextx = fextx + ax
 fexty = fexty + ay
 fextz = fextz + az

end subroutine calc_rad_accel_from_ptmass

!-----------------------------------------------------------------------
!
!  compute alpha to get a beta-velocity law (Müller & Vink 2008)
!
!-----------------------------------------------------------------------
subroutine calc_alpha(r,Mstar,rstar,vwind,alpha,dalpha_dr)
! Mstar,vwind,rstar in code units
 use io,  only:fatal
 use units,  only:unit_velocity
 real, intent(in)  :: r,Mstar,vwind,rstar
 real, intent(out) :: alpha,dalpha_dr
 real :: g0

 if (abs(vwind) < tiny(0.) .or. Rstar > r) then
    alpha = 0.
    dalpha_dr = 0.
    return
 endif

 call get_radiative_g0(mstar,vwind,g0)

 if (g0 < 0.) then
    print *,'mass=',mstar,', v=',vwind*unit_velocity/1e5,', g0=',g0
    call fatal(label,'beta-velocity law factor g0 interpolation impossible, need to manually fix g0')
 endif

 alpha = g0 * (1.-Rstar/r)**(2.*beta_vgrad - 1.)
 dalpha_dr = alpha*(2.*beta_vgrad-1.)/(1.000000000001-Rstar/r)*Rstar/r**2

end subroutine calc_alpha

!-----------------------------------------------------------------------
!
!  compute g0, the radiative acceleration given by the CAK theory
! under development
!-----------------------------------------------------------------------
subroutine get_radiative_g0(mstar,vwind,g0)
 use units,   only:umass,unit_velocity
 use physcon, only:km,solarm
 real, intent(in)  :: mstar,vwind
 real, intent(out) :: g0
 real :: mstar_msun,vwind_kms

 g0 = -1.
 mstar_msun = mstar*umass/solarm
! vwind is the terminal wind velocity, not the injection velocity
 vwind_kms = vwind*unit_velocity/km
 if (nint(mstar_msun) == 30) then
    if (abs(vwind_kms-2500.) < 10.) g0 = 10.99
    if (abs(vwind_kms-2000.) < 10.) g0 = 7.60
 elseif (nint(mstar_msun) == 20) then
    if (abs(vwind_kms-1000.) < 10.) g0 = 3.79
    if (abs(vwind_kms-2000.) < 10.) g0 = 10.20
    if (abs(vwind_kms-2500.) < 10.) g0 = 15.70
    if (abs(vwind_kms-5000.) < 10.) g0 = 55.88
 endif

end subroutine get_radiative_g0

!-----------------------------------------------------------------------
!+
!  compute radiative acceleration from a SINGLE sink particle
!  based on sink particle luminosity and computed opacities / column depth
!+
!-----------------------------------------------------------------------
subroutine get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
     kappa,alpha_rad,ax,ay,az,alpha,tau_in)
 use units,          only:umass,unit_luminosity
 use dust_formation, only:calc_Eddington_factor
 real, intent(in)  :: r,dx,dy,dz,Mstar,Lstar,rstar,vwind,kappa,alpha_rad
 real, intent(out) :: ax,ay,az,alpha
 real, intent(in), optional :: tau_in
 real :: fac,tau,dalpha_dr
 real :: Mstar_cgs,Lstar_cgs

 if (present(tau_in)) then
    tau = tau_in
 else
    tau = 0.
 endif
 select case (isink_radiation)
 case (1)
    ! alpha wind
    alpha = alpha_rad
 case (2)
    ! radiation pressure on dust
    Mstar_cgs = Mstar*umass; Lstar_cgs = Lstar*unit_luminosity
    alpha = calc_Eddington_factor(Mstar_cgs, Lstar_cgs, kappa, tau)
 case (3)
    ! radiation pressure on dust + alpha_rad (=1+2)
    Mstar_cgs = Mstar*umass; Lstar_cgs = Lstar*unit_luminosity
    alpha = calc_Eddington_factor(Mstar_cgs, Lstar_cgs, kappa, tau) + alpha_rad
 case (4)
    ! beta-velocity law
    call calc_alpha(r,Mstar,rstar,vwind,alpha,dalpha_dr)
    ! if case(5) see calc_rad_accel_from_ptmass
 case default
    ! no radiation pressure
    alpha = 0.
 end select
 fac = alpha*Mstar/r**3
 ax = fac*dx
 ay = fac*dy
 az = fac*dz
end subroutine get_radiative_acceleration_from_star

!-----------------------------------------------------------------------
!+
!  compute dust temperature by performing simplistic ray tracing from sink particles
!  through the gas, or by simpler approximations
!+
!-----------------------------------------------------------------------
subroutine get_dust_temperature(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp)
 use part,      only:tau,tau_lucy,ikappa,nucleation,rho
 use raytracer, only:get_all_tau
 use dust_formation, only:calc_kappa_bowen,idust_opacity
 use dim,       only:itau_alloc
 integer, intent(in)  :: nptmass,npart
 real,    intent(in)  :: xyzh(:,:),xyzmh_ptmass(:,:),eos_vars(:,:)
 real,    intent(out) :: dust_temp(:)

 !
 ! compute dust temperature based on previous value of tau or tau_lucy
 !
 if (iget_tdust == 4) then
    ! calculate the dust temperature using the value of tau_Lucy from the last timestep
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau_lucy=tau_lucy)
 elseif (iget_tdust == 3) then
    ! calculate the dust temperature using attenuation of stellar flux (exp(-tau)) with the "standard" tau from the last timestep.
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau=tau)
 else
    ! other case : T(r) relation, Flux dilution or Tdust = Tgas
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp)
 endif
 !
 ! do ray tracing to get optical depth : calculate new tau, tau_lucy
 !
 if (iget_tdust == 4) then
    ! update tau_Lucy
    if (idust_opacity == 2) then
       call get_all_tau(npart, nptmass, xyzmh_ptmass, xyzh, rho, nucleation(:,ikappa),&
                         iray_resolution, .false., tau_lucy)
    else
       call get_all_tau(npart, nptmass, xyzmh_ptmass, xyzh, rho, calc_kappa_bowen(dust_temp(1:npart)),&
                         iray_resolution,  .false., tau_lucy)
    endif
 elseif (itau_alloc == 1) then
    ! update tau
    if (idust_opacity == 2) then
       call get_all_tau(npart, nptmass, xyzmh_ptmass, xyzh, rho, nucleation(:,ikappa),&
                         iray_resolution, .true., tau)
    else
       call get_all_tau(npart, nptmass, xyzmh_ptmass, xyzh, rho, calc_kappa_bowen(dust_temp(1:npart)),&
                         iray_resolution, .true., tau)
    endif
 endif
 !
 ! update Tdust with new optical depth. This step gives more consistency but may not be needed. To be checked
 !
 if (iget_tdust == 4) then
    ! update dust temperature with new tau_Lucy
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau_lucy=tau_lucy)
 elseif (iget_tdust == 3) then
    ! update dust temperature using new tau
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau=tau)
 endif

end subroutine get_dust_temperature

!-----------------------------------------------------------------------
!+
!  compute dust temperature once the optical depth is known
!+
!-----------------------------------------------------------------------
subroutine get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau,tau_lucy)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_nan
 use part,    only:isdead_or_accreted,iLum,iTeff,itemp
 integer, intent(in)  :: nptmass,npart
 real,    intent(in)  :: xyzh(:,:),xyzmh_ptmass(:,:),eos_vars(:,:)
 real,    intent(out) :: dust_temp(:)
 real,    intent(inout), optional :: tau(:), tau_lucy(:)
 real                    :: r,L_star,T_star,R_star,xa,ya,za
 integer                 :: i,j

 !
 ! sanity check, return zero if no sink particles or dust flag is off
 !
 if (nptmass < 1) then
    dust_temp = 0.
    return
 endif

 !property of the sink particle
 j = 1
 T_star = xyzmh_ptmass(iTeff,j)
 L_star = xyzmh_ptmass(iLum,j)
 R_star = get_stellar_radius(xyzmh_ptmass(:,j))
 xa = xyzmh_ptmass(1,j)
 ya = xyzmh_ptmass(2,j)
 za = xyzmh_ptmass(3,j)
 select case (iget_tdust)
 case (1)
    ! simple T(r) relation
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tdust_exp) &
    !$omp private(i,r)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          dust_temp(i) = T_star*(R_star/r)**tdust_exp
       endif
    enddo
    !$omp end parallel do
 case(2)
    ! Flux dilution without attenuation
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tdust_exp) &
    !$omp private(i,r)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          if (r > R_star) dust_temp(i) = T_star * (.5*(1.-sqrt(1.-(R_star/r)**2)))**(1./4.)
       endif
    enddo
    !$omp end parallel do
 case(3)
    ! Flux dilution with attenuation (exp(-tau))
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tdust_exp,tau) &
    !$omp private(i,r)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          if (r > R_star) dust_temp(i) = T_star * (.5*(1.-sqrt(1.-(R_star/r)**2))*exp(-tau(i)))**(1./4.)
       endif
    enddo
    !$omp end parallel do
 case(4)
    ! Lucy approximation for Tdust
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tdust_exp,tau_lucy) &
    !$omp private(i,r)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          if (r  <  R_star) r = R_star
          if (ieee_is_nan(tau_lucy(i))) tau_lucy(i) = 2./3.
          dust_temp(i) = T_star * (.5*(1.-sqrt(1.-(R_star/r)**2)+3./2.*tau_lucy(i)))**(1./4.)
       endif
    enddo
    !$omp end parallel do
 case default
    ! sets Tdust = Tgas
    !$omp parallel do default(none) &
    !$omp shared(npart,xyzh,eos_vars,dust_temp) &
    !$omp private(i)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          dust_temp(i) = eos_vars(itemp,i)
       endif
    enddo
    !$omp end parallel do
 end select

end subroutine get_dust_temperature_from_ptmass

!-----------------------------------------------------------------------
!+
!  write options to input file
!+
!-----------------------------------------------------------------------
subroutine write_options_ptmass_radiation(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 write(iunit,"(/,a)") '# options controlling radiation pressure from sink particles'
 call write_inopt(isink_radiation,'isink_radiation', &
     'sink radiation pressure method (0=off,1=alpha,2=dust,3=alpha+dust,4=alpha profile,5=beta(grainsize))',iunit)
 if (isink_radiation == 5) then
    call write_inopt(beta0_dust,'beta0_dust','radiation pressure beta (Frad/Fgrav) for a grain of size s0_dust',iunit)
    call write_inopt(s0_dust,'s0_dust','reference grain size for beta0_dust (in cm)',iunit)
    call write_inopt(ibeta_sink,'ibeta_sink','sink that radiates (0=all sinks with L>0)',iunit)
 endif
 if (isink_radiation == 2 .or. isink_radiation == 3) then
    call write_inopt(iget_tdust,'iget_tdust','dust temperature (0:Tdust=Tgas 1:T(r) 2:Flux dilution 3:Attenuation 4:Lucy)',iunit)
    if (iget_tdust /= 2) call write_inopt(iray_resolution,&
                                   'iray_resolution','set the number of rays to 12*4**iray_resolution (deactivated if <0)',iunit)
 endif
 if (isink_radiation == 4) then
    call write_inopt(beta_vgrad,'beta_vgrad','characterize the steepness of the velocity gradient of the wind profile', iunit)
 endif
 if (iget_tdust == 1) then
    call write_inopt(tdust_exp,'tdust_exp','exponent of the dust temperature profile',iunit)
 endif

end subroutine write_options_ptmass_radiation

!-----------------------------------------------------------------------
!+
!  read options from input file
!+
!-----------------------------------------------------------------------
subroutine read_options_ptmass_radiation(db,nerr)
 use io,             only:error
 use dim,            only:itau_alloc,itauL_alloc,use_dust
 use infile_utils,   only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr
 character(len=*), parameter :: label = 'read_infile'

 call read_inopt(isink_radiation,'isink_radiation',db,errcount=nerr,min=0,max=5)
 if (isink_radiation == 5) then
    call read_inopt(beta0_dust,'beta0_dust',db,errcount=nerr,min=0.)
    call read_inopt(s0_dust,'s0_dust',db,errcount=nerr,min=tiny(s0_dust))
    call read_inopt(ibeta_sink,'ibeta_sink',db,errcount=nerr,min=0,default=ibeta_sink)
    if (.not.use_dust) call error(label,'isink_radiation=5 requires the code to be compiled with DUST=yes')
 endif
 if (isink_radiation == 2 .or. isink_radiation == 3) then
    call read_inopt(iget_tdust,'iget_tdust',db,errcount=nerr,min=0,max=4)
    if (iget_tdust /= 2) call read_inopt(iray_resolution,'iray_resolution',db,errcount=nerr,min=-1)
    if (iray_resolution >= 0) itau_alloc = 1
    if (iget_tdust == 4) itauL_alloc = 1
 endif
 if (iget_tdust == 1) then
    call read_inopt(tdust_exp,'tdust_exp',db,errcount=nerr,min=0.)
 endif
 if (isink_radiation == 4) then
    call read_inopt(beta_vgrad,'beta_vgrad',db,errcount=nerr,min=0.5,max=2.)
 endif

 !when Lucy is activated, no need to calculate optical depth
 if (iget_tdust == 4) itauL_alloc = 1
 if (iget_tdust == 3) itau_alloc  = 1

end subroutine read_options_ptmass_radiation

!-----------------------------------------------------------------------
!+
!  stellar (photospheric) radius of a sink in code units, from
!  L = 4 pi sigma R^2 Teff^4. This can be smaller than the effective
!  radius iReff, which is where the wind is injected. If L or Teff
!  is not set, the effective radius is returned
!+
!-----------------------------------------------------------------------
real function get_stellar_radius(xyzmh_ptmassi) result(Rstar)
 use part,    only:ilum,iTeff,iReff
 use physcon, only:pi,steboltz
 use units,   only:udist,unit_luminosity
 real, intent(in) :: xyzmh_ptmassi(:)
 real :: Lstar,Teff

 Lstar = xyzmh_ptmassi(ilum)
 Teff  = xyzmh_ptmassi(iTeff)
 if (Lstar > 0. .and. Teff > 0.) then
    Rstar = real(sqrt(Lstar*unit_luminosity/(4.*pi*steboltz*Teff**4))/udist)
 else
    Rstar = xyzmh_ptmassi(iReff)
 endif

end function get_stellar_radius

!-----------------------------------------------------------------------
!+
!  effective temperature (K) from luminosity (Lsun) and radius (au)
!+
!-----------------------------------------------------------------------
real function get_Teff(lum_lsun,reff_au)
 use physcon, only:au,steboltz,solarl,pi
 real, intent(in) :: lum_lsun,reff_au

 get_Teff = real((lum_lsun*solarl/(4.*pi*steboltz*(reff_au*au)**2))**0.25)

end function get_Teff

end module ptmass_radiation
