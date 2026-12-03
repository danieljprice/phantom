!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module wind
!
! driver to integrate the wind equations
!
! :References: Lamers & Cassinelli "Introduction to stellar winds"
!
! :Owner: Lionel Siess
!
! :Runtime parameters: None
!
! :Dependencies: cooling_solver, dim, dust_formation, eos, io, options,
!   part, physcon, ptmass_radiation, table_utils, timestep, units,
!   wind_equations
!

!#define CALC_HYDRO_THEN_CHEM

 use part, only:n_nucleation,idJstar,idK0,idK1,idK2,idK3,idmu,idgamma,idsat,idkappa,idalpha
 use dim,  only:isothermal
 implicit none
 public :: setup_wind,wind_params,get_params_from_sink
 public :: solve_wind,get_wind_solution,get_wind_particle_mass
 public :: wind_state,save_windprofile,interp_wind_profile,interp_wind_profile_at_r
 public :: has_wind_profile,wind_age_at_r

 private
 ! Shared variables
 real, parameter :: Tdust_stop = 0.001  ! Temperature at outer boundary of wind simulation
 real, parameter :: dtmin = 1.d-3      ! Minimum allowed timsestep (for 1D integration)
 real, public :: rfill_domain_au = 0.
 real, public :: wind_shell_spacing = 1.  ! desired ratio of sphere spacing to particle spacing

 character(len=*), parameter :: label = 'wind'

 ! input parameters
 real :: u_to_temperature_ratio
 real :: wind_gamma
 ! 1D wind profile of one sink (cgs): rows of time, r, v, u and rho in trvurho,
 ! and the nucleation variables in JKmuS, at the same times
 type wind_profile
    real, allocatable :: trvurho(:,:),JKmuS(:,:)
 end type wind_profile
 type(wind_profile), allocatable, target, public :: wind_profiles(:)  ! one per sink

! wind properties
 type wind_state
    real :: dt,time,r,r0,Rstar,v,a,time_end,Tg,Tdust,vwind,vinfty
    real :: alpha,rho,p,u,c,dalpha_dr,r_old,Q,dQ_dr
    real :: kappa,mu,gamma,tau_lucy,alpha_Edd,tau
    real :: JKmuS(n_nucleation),K2
    integer :: spcode, nsteps
    logical :: dt_force, error, find_sonic_solution
 end type wind_state
! wind properties all in cgs
 type wind_params
    real :: Mdot,Mstar,Lstar,Rstar,vwind,Tstar,Twind,Rinject,vinfty,alpha_rad
 end type wind_params

contains

subroutine setup_wind(params,u_to_T,rsonic,tsonic,stype)
 use timestep, only:tmax
 use ptmass_radiation, only:iget_tdust
 use units,            only:utime,udist
 use physcon,          only:pi,Rg
 use eos,              only:gamma,gmw
 use dust_formation,   only:set_abundances,init_muGamma,idust_opacity

 integer,           intent(in)    :: stype
 type(wind_params), intent(inout) :: params !reset wind temperature if init_muGamma
 real,              intent(in)    :: u_to_T
 real,              intent(out)   :: rsonic, tsonic
 real :: tau_lucy_init,time_end,Rst
 real :: rho_cgs, wind_mu,T0,vin!, pH, pH_tot

 ! not every branch below finds the sonic point
 rsonic = 0.
 tsonic = 0.
 wind_gamma = gamma
 u_to_temperature_ratio = u_to_T
 time_end = tmax*utime
 T0 = params%Twind

 if (idust_opacity == 2) then
    call set_abundances
    ! trans-sonic winds have no input velocity: estimate it by the sound speed
    vin = params%vwind
    if (vin <= 0.) vin = sqrt(gamma*Rg*T0/gmw)
    rho_cgs      = params%Mdot/(4.*pi*params%Rinject**2*vin)
    wind_gamma   = gamma
    wind_mu      = gmw
    call init_muGamma(rho_cgs,T0,wind_mu,wind_gamma)
    print *,'reset gamma : ',gamma,wind_gamma
    print *,'reset gmw   : ',gmw,wind_mu
    params%Twind = T0
    gamma = wind_gamma
    gmw   = wind_mu
 endif

 if (iget_tdust == -3) then
    !not working
    print *,'get_initial_radius not working - what do we do with RST ?'
    call get_initial_radius(params,time_end,Rst,rsonic,tsonic,stype)
    print*,params%Rstar/udist,params%Rinject/udist,rsonic/udist,tsonic
    stop
 elseif (iget_tdust == 4) then
    call get_initial_tau_lucy(params,time_end,tau_lucy_init)
 else
    if (idust_opacity /= 2) call set_abundances
    call get_initial_wind_speed(params,time_end,rsonic,tsonic,stype)
 endif

end subroutine setup_wind

!-------------------------------------------------------------------------------
!+
!  get wind parameters from sink particle properties
!+
!-------------------------------------------------------------------------------
subroutine get_params_from_sink(xyzmh_ptmassi,wind_type,params)
 use part,              only:ilum,iTeff,iReff,ivwind,iTwind,imloss,iwalpha
 use units,             only:unit_velocity,umass,udist,unit_mdot,unit_luminosity
 use io,                only:warning,fatal
 use physcon,           only:au
 use ptmass_radiation,  only:isink_radiation,get_stellar_radius

 real,               intent(in)  :: xyzmh_ptmassi(:)
 integer,            intent(in)  :: wind_type
 type (wind_params), intent(out) :: params

 params%Mstar     = xyzmh_ptmassi(4)*umass
 params%Lstar     = xyzmh_ptmassi(ilum)*unit_luminosity
 params%Tstar     = xyzmh_ptmassi(iTeff)
 params%alpha_rad = xyzmh_ptmassi(iwalpha)
 params%vwind     = xyzmh_ptmassi(ivwind)*unit_velocity !injection velocity
 params%vinfty    = params%vwind !terminal wind velocity
 params%Mdot      = xyzmh_ptmassi(imloss)*unit_Mdot
 params%Twind     = 0.
 if (.not. isothermal) params%Twind = xyzmh_ptmassi(iTwind)
 if (params%Twind < 0.001) params%Twind = xyzmh_ptmassi(iTeff)
 if (isink_radiation == 4)  then
! take the initial velocity of the wind to be a fraction of the terminal velocity ~ 10-20%
! in case of radiation driven winds, give an estimate of the initial velocity to obtain the terminal value
    if (xyzmh_ptmassi(ivwind) < 1.2e8/unit_velocity) then
       params%vwind = 0.2 * params%vwind
    else
       params%vwind = 0.1 * params%vwind
    endif
 endif
! if you consider non-trans-sonic wind, provide an input wind velocity /= 0.
 if (params%vwind <= 0. .and. wind_type /= 1) call fatal(label,'zero input wind velocity')

 ! the wind is injected at the effective radius, which can be above
 ! the stellar photosphere (but not below it)
 params%Rinject = xyzmh_ptmassi(iReff)*udist
 params%Rstar   = get_stellar_radius(xyzmh_ptmassi)*udist
 ! allow for round-off when the wind is injected at the photosphere
 if (params%Rinject < (1.-1.e-6)*params%Rstar) then
    call warning(label,'wind injection radius < stellar radius',var='Rinj [au]',val=real(params%Rinject/au))
 endif

end subroutine get_params_from_sink

!-----------------------------------------------------------------------
!+
!  integrate the 1D wind equations to get the initial wind velocity
!  and the sonic radius for a given wind-emitting sink particle
!+
!-----------------------------------------------------------------------
subroutine solve_wind(xyzmh_ptmassi,wind_type,params,rsonic,tsonic)
 use io,             only:fatal
 use physcon,        only:au
 use units,          only:udist
 use part,           only:iTeff
 use eos,            only:gmw,gamma,temperature_coef
 use wind_equations, only:init_wind_equations
 real,              intent(in)    :: xyzmh_ptmassi(:)
 integer,           intent(in)    :: wind_type
 type(wind_params), intent(inout) :: params
 real,              intent(out)   :: rsonic,tsonic
 real :: gam1,u_to_T

 if (params%Rinject < xyzmh_ptmassi(5)*udist) then
    print *,'stop wind_inject_radius < Racc (au)',params%Rinject/au,xyzmh_ptmassi(5)*udist/au
    call fatal(label,'invalid setting wind_inject_radius < accretion radius')
 endif
 ! ratio u/T for an ideal gas (requires init_eos); monatomic value if isothermal
 gam1 = gamma - 1.
 if (gamma <= 1.0001) gam1 = 2./3.
 u_to_T = 1./(temperature_coef*gmw*gam1)
 call init_wind_equations(xyzmh_ptmassi(4),xyzmh_ptmassi(iTeff),u_to_T)
 call setup_wind(params,u_to_T,rsonic,tsonic,wind_type)

end subroutine solve_wind

!-----------------------------------------------------------------------
!+
!  wind parameters, injection velocity and sonic radius of a sink,
!  computed on a copy of the sink properties so that they are unchanged.
!  Trans-sonic winds need the 1D wind solution for these.
!+
!-----------------------------------------------------------------------
subroutine get_wind_solution(xyzmh_ptmassi,wind_type,xyzmh,params,rsonic)
 use units, only:udist,unit_velocity
 use part,  only:iReff,ivwind
 real,              intent(in)  :: xyzmh_ptmassi(:)
 integer,           intent(in)  :: wind_type
 real,              intent(out) :: xyzmh(:),rsonic
 type(wind_params), intent(out) :: params
 real :: tsonic

 xyzmh = xyzmh_ptmassi
 rsonic = 0.
 call get_params_from_sink(xyzmh,wind_type,params)
 xyzmh(iReff) = real(params%Rinject/udist)
 if (wind_type == 1 .or. xyzmh(ivwind) <= 0.) call solve_wind(xyzmh,wind_type,params,rsonic,tsonic)
 ! the injection speed, which differs from the speed given on the sink for
 ! trans-sonic winds and with isink_radiation = 4
 xyzmh(ivwind) = real(params%vwind/unit_velocity)

end subroutine get_wind_solution

!-----------------------------------------------------------------------
!+
!  particle mass giving either a chosen number of particles per shell,
!  or a chosen number of particle spacings between the injection radius
!  and the sonic point (trans-sonic winds). Called from the setup only.
!+
!-----------------------------------------------------------------------
real function get_wind_particle_mass(xyzmh_ptmassi,wind_type,particles_per_shell,nzones_sonic) result(pmass)
 use io,      only:fatal
 use physcon, only:pi
 use units,   only:udist
 use part,    only:iReff,imloss,ivwind
 real,    intent(in) :: xyzmh_ptmassi(:)
 integer, intent(in) :: wind_type,particles_per_shell,nzones_sonic
 type(wind_params) :: params
 real :: xyzmh(size(xyzmh_ptmassi)),rsonic,dr,rho_ini

 if (nzones_sonic > 0 .and. wind_type /= 1) call fatal(label,'resolving the sonic point requires a trans-sonic wind (vwind = 0)')
 call get_wind_solution(xyzmh_ptmassi,wind_type,xyzmh,params,rsonic)

 if (nzones_sonic > 0) then
    if (rsonic <= params%Rinject) call fatal(label,'no sonic point found outside the injection radius')
    dr      = real((rsonic-params%Rinject)/udist)/nzones_sonic
    rho_ini = xyzmh(imloss)/(4.*pi*xyzmh(iReff)**2*xyzmh(ivwind))
    pmass   = rho_ini*dr**3
 else
    pmass = sqrt(4.*pi)*wind_shell_spacing*xyzmh(iReff)*xyzmh(imloss)/&
            (real(particles_per_shell)**1.5*xyzmh(ivwind))
 endif

end function get_wind_particle_mass

!-----------------------------------------------------------------------
!
!  Initialize variables for wind integration
!
!-----------------------------------------------------------------------
subroutine init_wind(params,time_end,state,tau_lucy_init)
! all quantities in cgs
 use physcon,          only:pi,Rg
 use eos,              only:gmw
 use ptmass_radiation, only:iget_tdust
 use dust_formation,   only:kappa_gas,init_muGamma,idust_opacity

 real,              intent(in)  :: time_end
 type(wind_state),  intent(out) :: state
 type(wind_params), intent(in)  :: params
 real,              intent(in), optional :: tau_lucy_init

 state%Rstar  = params%Rstar
 state%vwind  = params%vwind
 state%vinfty = params%vinfty

 state%dt = 1000.
 if (time_end > 0.) then
    ! integration stops when time = time_end
    state%find_sonic_solution = .false.
    state%time_end = time_end
 else
    ! integration stops once the sonic point is reached
    state%find_sonic_solution = .true.
    state%time_end = -1.
 endif
 state%time   = 0.
 state%r_old  = 0.
 state%r0     = params%Rinject ! set to Rinject in setup_wind
 state%r      = params%Rinject
 state%v      = params%vwind
 state%a      = 0.
 state%Tg     = params%Twind
 if (present(tau_lucy_init)) then
    state%tau_lucy = tau_lucy_init
 else
    state%tau_lucy = 2./3.
 endif
 if (iget_tdust == 0) then
    state%Tdust = params%Twind
 elseif (iget_tdust == 1) then
    state%Tdust = params%Tstar
 elseif (iget_tdust == 2 .or. iget_tdust == 3) then
    state%Tdust = params%Tstar*(.5)**(1./4.)
 elseif (iget_tdust == 4) then
    state%Tdust = params%Tstar*(.5+3./4.*state%tau_lucy)**(1./4.)
 endif
 state%kappa  = kappa_gas
 state%Q      = 0.
 state%dQ_dr  = 0.
 state%rho    = params%Mdot/(4.*pi * state%r**2 * state%v)
 state%spcode = 0
 state%nsteps = 1
 state%tau    = 0

 state%alpha_Edd = 0.
 state%K2        = 0.
 state%mu        = gmw
 state%gamma     = wind_gamma
 state%JKmuS     = 0.
 if (idust_opacity == 2) call init_muGamma(state%rho,state%Tg,state%mu,state%gamma) !should not be needed because Tg = Twind
 state%alpha          = state%alpha_Edd + params%alpha_rad
 state%JKmuS(idalpha) = state%alpha
 state%JKmuS(idmu)    = state%mu
 state%JKmuS(idgamma) = state%gamma
 state%dalpha_dr = 0.
 state%p = state%rho*Rg*state%Tg/state%mu
 state%u = wind_internal_energy(state%p,state%rho,state%gamma)
 state%c = sqrt(state%gamma*Rg*state%Tg/state%mu)
 state%dt_force = .false.
 state%error    = .false.

end subroutine init_wind

!-----------------------------------------------------------------------
!
!  Specific internal energy of the wind (cgs). This is not defined for
!  an isothermal gas, where a dummy value is returned. For gamma -> 1
!  the monatomic value is used, consistent with u_to_T in solve_wind
!
!-----------------------------------------------------------------------
real function wind_internal_energy(p,rho,gamma) result(u)
 real, intent(in) :: p,rho,gamma
 real :: gam1

 if (isothermal) then
    u = 1.
 else
    gam1 = gamma - 1.
    if (gamma <= 1.0001) gam1 = 2./3.
    u = p/(gam1*rho)
 endif

end function wind_internal_energy

#ifdef CALC_HYDRO_THEN_CHEM

!-----------------------------------------------------------------------
!
!  Integrate chemistry, cooling and hydro over one time step
!
!-----------------------------------------------------------------------
subroutine wind_step(params,state)
! all quantities in cgs

 use wind_equations,   only:evolve_hydro
 use ptmass_radiation, only:iget_tdust,tdust_exp,isink_radiation,calc_alpha
 use physcon,          only:pi,Rg
 use dust_formation,   only:evolve_chem,calc_kappa_dust,calc_kappa_bowen,&
      calc_Eddington_factor,idust_opacity,calc_muGamma
 use part,             only:idK3,idmu,idgamma
 use cooling_solver,   only:calc_cooling_rate
 use options,          only:icooling
 use units,            only:unit_ergg,unit_density,utime,umass
 use dim,              only:itau_alloc,update_muGamma

 type(wind_state),  intent(inout) :: state
 type(wind_params), intent(in)    :: params
 real :: rvT(3), dt_next, v_old, dlnQ_dlnT, Q_code, pH, pH_tot
 real :: alpha_old, kappa_old, rho_old, Q_old, tau_lucy_bounded, mu_old, dt_old

 rvT(1) = state%r
 rvT(2) = state%v
 rvT(3) = state%Tg
 v_old  = state%v
 dt_old = state%dt
 state%r_old = state%r
 ! the injection radius is the length scale of the 1D wind equations
 call evolve_hydro(state%dt,rvT,state%r0,params%Mdot,state%mu,state%gamma,state%alpha,state%dalpha_dr,&
      state%Q,state%dQ_dr,state%spcode,state%dt_force,dt_next)
 state%r   = rvT(1)
 state%v   = rvT(2)
 state%a   = (state%v-v_old)/(state%dt)
 state%Tg  = rvT(3)
 !state%u   = rvT(3)
 rho_old   = state%rho
 state%rho = params%Mdot/(4.*pi*state%r**2*state%v)

 kappa_old = state%kappa
 alpha_old = state%alpha
 mu_old    = state%mu
 if (idust_opacity == 2) then
    !state%Tg   = state%u*(state%gamma-1.)/Rg*state%mu
    call evolve_chem(state%dt,state%Tg,state%rho,state%JKmuS)
    state%K2             = state%JKmuS(idK2)
    state%mu             = state%JKmuS(idmu)
    state%gamma          = state%JKmuS(idgamma)
    state%kappa          = calc_kappa_dust(state%JKmuS(idK3),state%Tdust,state%rho)
    state%JKmuS(idalpha) = state%alpha_Edd+params%alpha_rad
 else
    if (idust_opacity == 1) state%kappa = calc_kappa_bowen(state%Tdust)
    if (update_muGamma) call calc_muGamma(state%rho,state%Tg,state%mu,state%gamma,pH,pH_tot)
 endif

 if (itau_alloc == 1) then
    state%alpha_Edd = calc_Eddington_factor(params%Mstar,params%Lstar,state%kappa,state%tau)
 else
    state%alpha_Edd = calc_Eddington_factor(params%Mstar,params%Lstar,state%kappa)
 endif
 select case (isink_radiation)
 case (1)
    state%alpha     = params%alpha_rad
    state%dalpha_dr = (params%alpha_rad-alpha_old)/(1.e-10+state%r-state%r_old)
 case (2)
    state%alpha     = state%alpha_Edd
    state%dalpha_dr = (state%alpha_Edd-alpha_old)/(1.e-10+state%r-state%r_old)
 case (3)
    state%alpha     = state%alpha_Edd+params%alpha_rad
    state%dalpha_dr = (state%alpha_Edd+params%alpha_rad-alpha_old)/(1.e-10+state%r-state%r_old)
 case (4)
    call calc_alpha(state%r/udist,params%Mstar/umass,state%Rstar/udist,state%vinfty/unit_velocity,state%alpha,state%dalpha_dr)
 case default
    state%alpha     = 0.
    state%dalpha_dr = 0.
 end select
 state%c    = sqrt(state%gamma*Rg*state%Tg/state%mu)
 state%p    = state%rho*Rg*state%Tg/state%mu
 state%u    = wind_internal_energy(state%p,state%rho,state%gamma)
 !state%Tg   = state%p/(state%rho*Rg)*state%mu

 !calculate dust temperature using new r and old tau
 if (iget_tdust == 4) then
    tau_lucy_bounded = max(0.,state%tau_lucy)
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2)+3./2.*tau_lucy_bounded))**(1./4.)
 elseif (iget_tdust == 3) then
    !Flux dilution with attenuation
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2))*exp(-state%tau))**(1./4.)
 elseif (iget_tdust == 2) then
    !Flux dilution without attenuation
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2)))**(1./4.)
 elseif (iget_tdust == 1) then
    ! T(r) relation
    state%Tdust = params%Tstar*(state%Rstar/state%r)**tdust_exp
 else
    ! Tdust = Tgas
    state%Tdust = state%Tg
 endif

 !calculate opacity
 if (idust_opacity == 2) then
    state%kappa = calc_kappa_dust(state%JKmuS(idK3),state%Tdust,state%rho)
 elseif (idust_opacity == 1) then
    state%kappa = calc_kappa_bowen(state%Tdust)
 endif

 ! update optical depths
 state%tau      = state%tau + state%kappa*state%rho*(1.e-10+state%r-state%r_old)
 state%tau_lucy = state%tau_lucy &
      - (state%r-state%r_old) * state%Rstar**2 &
      * (state%kappa*state%rho/state%r**2 + kappa_old*rho_old/state%r_old**2)/2.

 !update dust temperature using new r and new tau
 if (iget_tdust == 4) then
    tau_lucy_bounded = max(0.,state%tau_lucy)
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2)+3./2.*tau_lucy_bounded))**(1./4.)
 elseif (iget_tdust == 3) then
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2))*exp(-state%tau))**(1./4.)
 endif

 !apply cooling
 if (icooling > 0) then
    Q_old = state%Q
    call calc_cooling_rate(Q_code,dlnQ_dlnT,state%rho/unit_density,state%Tg,state%Tdust,&
         state%mu,state%gamma,state%K2,state%kappa)
    state%Q = Q_code*unit_ergg/utime
    state%dQ_dr = (state%Q-Q_old)/(1.e-10+state%r-state%r_old)
 endif

 state%time = state%time + state%dt
 if (state%time + dt_next > state%time_end) then
    state%dt = state%time_end-state%time
    state%dt_force = .true.
 else
    state%dt = dt_next
 endif
 state%nsteps = mod(state%nsteps,65536)+1
 !if  not searching for the sonic point, keep integrating wind equation up to t = time_end
 if (state%time < state%time_end .and. .not.state%find_sonic_solution) state%spcode = 0

end subroutine wind_step

#else

!CURRENT ACTIVE VERSION

!-----------------------------------------------------------------------
!
!  Integrate chemistry, cooling and hydro over one time step
!
!-----------------------------------------------------------------------
subroutine wind_step(params,state)
! all quantities in cgs

 use wind_equations,   only:evolve_hydro
 use ptmass_radiation, only:iget_tdust,tdust_exp,isink_radiation,calc_alpha
 use physcon,          only:pi,Rg
 use dust_formation,   only:evolve_chem,calc_kappa_dust,calc_kappa_bowen,&
      calc_Eddington_factor,idust_opacity,calc_muGamma
 use part,             only:idK3,idmu,idgamma
 use cooling_solver,   only:calc_cooling_rate
 use options,          only:icooling
 use units,            only:unit_ergg,unit_density,utime,umass,unit_velocity,udist
 use dim,              only:itau_alloc,update_muGamma

 type(wind_state),  intent(inout) :: state
 type(wind_params), intent(in)    :: params
 real :: rvT(3), dt_next, v_old,dlnQ_dlnT,Q_code,pH,pH_tot
 real :: alpha_old,kappa_old,rho_old,Q_old,tau_lucy_bounded

 kappa_old  = state%kappa
 alpha_old  = state%alpha
 if (idust_opacity == 2) then
    call evolve_chem(state%dt,state%Tg,state%rho,state%JKmuS)
    state%K2        = state%JKmuS(idK2)
    state%mu        = state%JKmuS(idmu)
    state%gamma     = state%JKmuS(idgamma)
    state%kappa     = calc_kappa_dust(state%JKmuS(idK3),state%Tdust,state%rho)
 else
    if (idust_opacity == 1) state%kappa     = calc_kappa_bowen(state%Tdust)
    if (update_muGamma) call calc_muGamma(state%rho,state%Tg,state%mu,state%gamma,pH,pH_tot)
 endif

 if (itau_alloc == 1) then
    state%alpha_Edd = calc_Eddington_factor(params%Mstar,params%Lstar,state%kappa,state%tau)
 else
    state%alpha_Edd = calc_Eddington_factor(params%Mstar,params%Lstar,state%kappa)
 endif
 select case (isink_radiation)
 case (1)
    state%alpha = params%alpha_rad
 case (2)
    state%alpha = state%alpha_Edd
 case (3)
    state%alpha = state%alpha_Edd+params%alpha_rad
 case (4)
    call calc_alpha(real(state%r/udist),real(params%Mstar/umass),&
                    real(state%Rstar/udist),real(state%vinfty/unit_velocity),&
                    state%alpha,state%dalpha_dr)
 case default
    state%alpha = 0.
 end select
 if (idust_opacity == 2) state%JKmuS(idalpha) = state%alpha
 if (state%time > 0.)    state%dalpha_dr      = (state%alpha-alpha_old)/(1.e-10+state%r-state%r_old)

 rvT(1) = state%r
 rvT(2) = state%v
 rvT(3) = state%Tg
 v_old  = state%v
 state%r_old = state%r
 ! the injection radius is the length scale of the 1D wind equations
 call evolve_hydro(state%dt,rvT,state%r0,params%Mdot,state%mu,state%gamma,state%alpha,state%dalpha_dr,&
      state%Q,state%dQ_dr,state%spcode,state%dt_force,dt_next)
 state%r    = rvT(1)
 state%v    = rvT(2)
 state%a    = (state%v-v_old)/(state%dt)
 state%Tg   = rvT(3)
 state%time = state%time + state%dt
 state%dt   = dt_next
 rho_old    = state%rho

 state%c    = sqrt(state%gamma*Rg*state%Tg/state%mu)
 state%rho  = params%Mdot/(4.*pi*state%r**2*state%v)
 state%p    = state%rho*Rg*state%Tg/state%mu
 state%u    = wind_internal_energy(state%p,state%rho,state%gamma)

 !calculate dust temperature using new r but old tau
 if (iget_tdust == 4) then
    tau_lucy_bounded = max(0.,state%tau_lucy)
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2)+3./2.*tau_lucy_bounded))**(1./4.)
 elseif (iget_tdust == 3) then
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2))*exp(-state%tau))**(1./4.)
 elseif (iget_tdust == 2) then
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2)))**(1./4.)
 elseif (iget_tdust == 1) then
    state%Tdust = params%Tstar*(state%Rstar/state%r)**tdust_exp
 else
    state%Tdust = state%Tg
 endif

 !calculate opacity
 if (idust_opacity == 2) then
    state%kappa = calc_kappa_dust(state%JKmuS(idK3),state%Tdust,state%rho)
 elseif (idust_opacity == 1) then
    state%kappa = calc_kappa_bowen(state%Tdust)
 endif

 !calculate new tau
 state%tau      = state%tau + state%kappa*state%rho*(1.e-10+state%r-state%r_old)
 state%tau_lucy = state%tau_lucy &
      - (state%r-state%r_old) * state%Rstar**2 &
      * (state%kappa*state%rho/state%r**2 + kappa_old*rho_old/state%r_old**2)/2.

 !update dust temperature with new r and new tau
 if (iget_tdust == 4) then
    tau_lucy_bounded = max(0.,state%tau_lucy)
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2)+3./2.*tau_lucy_bounded))**(1./4.)
 elseif (iget_tdust == 3) then
    state%Tdust = params%Tstar * (.5*(1.-sqrt(1.-(state%Rstar/state%r)**2))*exp(-state%tau))**(1./4.)
 endif

 !apply cooling
 if (icooling > 0) then
    Q_old = state%Q
    call calc_cooling_rate(Q_code,dlnQ_dlnT,real(state%rho/unit_density),state%Tg,state%Tdust,&
         state%mu,state%gamma,state%K2,state%kappa)
    state%Q = Q_code*unit_ergg/utime
    state%dQ_dr = (state%Q-Q_old)/(1.e-10+state%r-state%r_old)
 endif

 if (state%time_end > 0. .and. state%time + state%dt > state%time_end) then
    state%dt = state%time_end-state%time
    state%dt_force = .true.
 endif
 state%nsteps = mod(state%nsteps,65536)+1
 !if  not searching for the sonic point, keep integrating wind equation up to t = time_end
 if (state%time < state%time_end .and. .not.state%find_sonic_solution) state%spcode = 0

end subroutine wind_step

#endif

!-----------------------------------------------------------------------
!
!  Integrate the dusty wind equation up to sonic point
!
!-----------------------------------------------------------------------
subroutine calc_wind_profile(params,time_end,state,tau_lucy_init)
! all quantities in cgs
 use ptmass_radiation, only:iget_tdust
 real,              intent(in)  :: time_end
 type(wind_state),  intent(out) :: state
 type(wind_params), intent(in)  :: params
 real,              intent(inout), optional :: tau_lucy_init
 real :: tau_lucy_last

 !initialize chemistry and variables
 if (iget_tdust == 4) then
    if (present(tau_lucy_init)) then
       call init_wind(params,time_end,state,tau_lucy_init)
    else
       call get_initial_tau_lucy(params,time_end,tau_lucy_init)
       call init_wind(params,time_end,state,tau_lucy_init)
    endif
 else
    call init_wind(params,time_end,state)
 endif

 if (state%v > state%c .and. state%find_sonic_solution) then
    print *,'[wind_profile] for trans-sonic solution, the initial velocity cannot exceed the sound speed : v0=',&
         state%v,', cs=',state%c
    return
 endif

! integrate 1D wind solution with dust
 do while(state%dt > dtmin .and. state%Tg > Tdust_stop .and. .not.state%error .and. state%spcode == 0)
    tau_lucy_last = state%tau_lucy

    call wind_step(params,state)

    if (iget_tdust == 4 .and. state%tau_lucy < 0.) exit
    !if (state%r == state%r_old .or. state%tau_lucy < -1.) state%error = .true.
    if (state%r == state%r_old) state%error = .true.
 enddo

end subroutine calc_wind_profile

!-----------------------------------------------------------------------
!
!  Determine the initial wind speed for a given stellar radius
!
!-----------------------------------------------------------------------
subroutine get_initial_wind_speed(params,time_end,rsonic,tsonic,wind_type)
!all quantities in cgs
 use io,       only:fatal,iverbose
 use units,    only:utime,udist
 use eos,      only:gmw,gamma
 use physcon,  only:Rg,Gg,au,years,solarm,km
 integer,           intent(in)    :: wind_type
 type(wind_params), intent(inout) :: params
 real,              intent(in)    :: time_end
 real,              intent(out)   :: rsonic, tsonic

 type(wind_state) :: state

 real, parameter :: v_over_cs_min = 1.d-4
 integer, parameter :: ncount_max = 20
 character(len=*), parameter :: label = 'get_initial_wind_speed'
 real :: v0min,v0max,v0last,vesc,cs,Rs,alpha_max,vin,gmax
 integer :: icount,stype

 if (wind_type == 1) then
    !trans-sonic solution
    stype = 1
 else
    ! do nothing, only display information and initialize variables
    stype = 0
 endif
 cs   = sqrt(gamma*Rg*params%Twind/gmw)
 Rs   = Gg*params%Mstar*(1.-params%alpha_rad)/(2.*cs*cs)
 if (iverbose>0) then
    vesc = sqrt(2.*Gg*params%Mstar*(1.-params%alpha_rad)/params%Rinject)
    vin  = cs*(vesc/2./cs)**2*exp(-(vesc/cs)**2/2.+1.5)
    if (vesc> 1.d-50) then
       alpha_max = 1.-(2.*cs/vesc)**2
    else
       alpha_max = 0.
    endif
    print *, "[get_initial_wind_speed] searching for initial velocity."
    print *, ' * type       = ',stype
    print *, ' * unit(au)   = ',udist/au
    print *, ' * Mstar      = ',params%Mstar/solarm
    print *, ' * Twind      = ',params%Twind
    print *, ' * Rinject(au)= ',params%Rinject/au
    if (.not.isothermal) print *, ' * gamma      = ',gamma
    print *, ' * mu         = ',gmw
    print *, ' * cs  (km/s) = ',cs/1e5
    print *, ' * vesc(km/s) = ',vesc/1e5
    if (stype == 1) then
       print *, ' * vin/cs     = ',vin/cs
    else
       print *, ' * v0  (km/s) = ',params%vwind/km
    endif
    print *, ' * alpha      = ',params%alpha_rad
    print *, ' * alpha_max  = ',alpha_max
    print *, ' * tend (s)   = ',time_end,time_end/years
 endif

 !
 ! seach for trans-sonic solution
 !
 if (stype == 1) then
    ! Find lower bound for initial velocity
    params%vwind = cs*0.991
    v0max  = params%vwind
    v0min  = v_over_cs_min*cs
    icount = 0

    do while (icount < ncount_max .and. params%vwind/cs > v_over_cs_min)
       call calc_wind_profile(params,0.,state)
       if (iverbose>1) print *,'< v0/cs = ',params%vwind/cs,', spcode = ',state%spcode
       if (state%spcode == -1) then
          v0min = params%vwind
          exit
       else
          v0max = params%vwind
          params%vwind = params%vwind / 2.
       endif
       icount = icount+1
    enddo
    if (iverbose>1) print *, 'Lower bound found for v0/cs :',v0min/cs,', icount=',icount
    if (icount == ncount_max .or. params%vwind/cs < v_over_cs_min) &
         call fatal(label,'cannot find v0min, change wind_temperature or wind_injection_radius ?')
    if (v0min/cs > 0.99) call fatal(label,'supersonic wind, set wind_type = 0 and provide wind_velocity or change alpha_rad')

    ! Find upper bound for initial velocity
    params%vwind = v0max
    icount = 0
    do while (icount < ncount_max)
       call calc_wind_profile(params,0.,state)
       if (iverbose>1) print *,'> v0/cs = ',params%vwind/cs,', spcode = ',state%spcode
       if (state%spcode == 1) then
          v0max = params%vwind
          exit
       else
          v0min = max(v0min, params%vwind)
          params%vwind = params%vwind * 1.1
          !asymptotically approaching v0max
          !params%vwind = min(params%vwind, v0max*(params%vwind/(1.+params%vwind)))
       endif
       icount = icount+1
    enddo
    if (iverbose>1) print *, 'Upper bound found for v0/cs :',v0max/cs,', icount=',icount
    if (icount == ncount_max) call fatal(label,'cannot find v0max, change wind_temperature or wind_injection_radius ?')

    ! Find sonic point by dichotomy between v0min and v0max
    do
       v0last = params%vwind
       params%vwind = (v0min+v0max)/2.
       call calc_wind_profile(params,0.,state)
       if (iverbose>1) print *, '= v0/cs = ',params%vwind/cs,', spcode = ',state%spcode
       if (state%spcode == -1) then
          v0min = params%vwind
       elseif (state%spcode == 1) then
          v0max = params%vwind
       else
          exit
       endif
       if (abs(params%vwind-v0last)/v0last < 1.e-12) then
          !if (params%vwind == v0last) then
          exit
       endif
    enddo

    write (*,'("Sonic point properties  cs (km/s) =",f9.3,", Rs/Rinject = ",f7.3,'//&
         '", vwind/cs = ",f9.6,", ts =",f8.1,", (Rs-r0)/ts (km/s) = ",f8.4)') &
         state%v/1e5,state%r/params%Rinject,params%vwind/state%v,state%time/utime,&
         (state%r-state%r0)/state%time/1.e5

    rsonic = state%r
    tsonic = state%time

 else
    if (iverbose>1) then
       gmax = 1.-2.*cs**2*params%Rinject/(Gg*params%Mstar)  !Eq 3.38 Lamers & Cassinelli
       if (params%vwind >= cs) then
          print *,' supersonic wind : vwind/cs = ',params%vwind/cs
       else
          !see discussion p72/73 in Lamers & Cassinelli textbook
          if (params%Rinject > Rs .or. params%alpha_rad > gmax ) then
             print *,'Rinject = ',params%Rinject,', Rs = ',rs,', Gamma_max =',gmax,', alpha_rad =',params%alpha_rad
             print '(/," WARNING : alpha_rad > Gamma_max = ",f7.5," breeze type solution (dv/dr < 0)",/)',gmax
          endif
          print '(" sub-sonic wind : vwind/cs = ",f7.5,", Gamma_max = ",f7.5)',params%vwind/cs,gmax
       endif
    endif
    rsonic = 0.!state%r
    tsonic = 0.!state%time
 endif

end subroutine get_initial_wind_speed

!-----------------------------------------------------------------------
!
!  Determine the initial stellar radius Rst so that tau_Lucy(Rst) = 2/3
!
!-----------------------------------------------------------------------
subroutine get_initial_radius(params,time_end,Rst,rsonic,tsonic,stype)
 !all quantities in cgs
 use physcon, only:pi
 use io,      only:iverbose
 use units,   only:udist
 integer,           intent(in)    :: stype
 type(wind_params), intent(inout) :: params
 real,              intent(in)    :: time_end
 real,              intent(out)   :: Rst,rsonic,tsonic

 real, parameter :: step_factor = 1.1
 real :: Rstmin,Rstmax,Rstbest,v0best,tau_lucy_best,initial_guess
 integer :: i,nstepsbest
 type(wind_state) :: state

 ! Find lower bound for initial radius
 !r0 = sqrt(params%Lstar/(4.*pi*steboltz*params%Tstar**4))
 initial_guess = params%Rinject
 Rstmax = params%Rinject
 Rst = params%Rinject
 params%vwind = 0.
 if (iverbose>0) print *, '[get_initial_radius] Searching lower bound for Rinject'
 do
    call get_initial_wind_speed(params,time_end,rsonic,tsonic,stype)
    call calc_wind_profile(params,time_end,state)
    if (iverbose>1) print *,' Rst = ', Rst/udist, 'tau_lucy = ',state%tau_lucy, 'rho = ',params%Mdot/(4.*pi*Rst**2*params%vwind)
    if (state%error) then
       ! something wrong happened!
       Rst = Rst / step_factor
       !elseif (Rst < initial_guess/10.) then
       !   Rstmin = Rst
       !   print *,'radius getting too small!',Rst,step_factor
       !   exit
    elseif (state%tau_lucy < 0.) then
       Rstmin = Rst
       exit
    else
       Rstmax = Rst
       Rst = Rst / step_factor
    endif
    params%Rinject = Rst; params%Rstar = Rst
 enddo
 if (iverbose>1) print *, 'Lower bound found for Rst :',Rstmin

! Find upper bound for initial radius
 if (iverbose>1) print *, 'Searching upper bound for Rst'
 params%Rinject = Rstmax; params%Rstar = Rstmax
 Rst = Rstmax
 do
    call get_initial_wind_speed(params,time_end,rsonic,tsonic,stype)
    call calc_wind_profile(params,time_end,state)
    if (iverbose>1) print *, 'Rst = ', Rst, 'tau_lucy = ',state%tau_lucy
    if (state%error) then
       ! something wrong happened!
       Rst = Rst * step_factor
    elseif (state%tau_lucy > 0.) then
       Rstmax = Rst
       exit
    else
       Rstmin = max(Rst,Rstmin)
       Rst = Rst * step_factor
    endif
    params%Rinject = Rst; params%Rstar = Rst
 enddo
 if (iverbose>1) print *,'Upper bound found for Rst :',Rstmax

 ! Find the initial radius by dichotomy between Rstmin and Rstmax
 if (iverbose>1) print *,'Searching Rst by dichotomy'

 params%Rinject = Rst; params%Rstar = Rst
 Rstbest = Rst
 v0best = params%vwind
 nstepsbest = state%nsteps
 tau_lucy_best = state%tau_lucy
 do i=1,30
    Rst = (Rstmin+Rstmax)/2.
    params%Rinject = Rst ; params%Rstar = Rst
    call get_initial_wind_speed(params,time_end,rsonic,tsonic,stype)
    call calc_wind_profile(params,time_end,state)
    if (iverbose>1) print *,'Rst = ',Rst, 'tau_lucy = ',state%tau_lucy
    if (abs(state%tau_lucy) < abs(tau_lucy_best)) then
       rsonic= state%r
       tsonic= state%time
       Rstbest = Rst
       v0best = params%vwind
       nstepsbest = state%nsteps
       tau_lucy_best = state%tau_lucy
    endif
    if (.not. state%error) then
       if (state%tau_lucy < 0.) then
          Rstmin = Rst
       else
          Rstmax = Rst
       endif
    else
       Rstmax = Rstmax + 12345.
    endif
    if (abs(Rstmin-Rstmax)/Rstmax < 1.e-5) exit
 enddo
 Rst = Rstbest
 params%vwind = v0best
 params%Rinject = Rst; params%Rstar = Rst

 if (iverbose>0) then
    print *,'Best initial radius found: Rst=',Rst,' , initial_guess=',initial_guess
    print *,'with v0=',params%vwind,' , T0=',params%Twind,' , leading to tau_lucy=',tau_lucy_best,' at t=',time_end
 endif
end subroutine get_initial_radius

!-----------------------------------------------------------------------
!
!  Determine the initial lucy optical depth profile at the stellar surface
!  so that tau_lucy converges to zero at infinity
!
!-----------------------------------------------------------------------
subroutine get_initial_tau_lucy(params,time_end,tau_lucy_init)
 !all quantities in cgs
 use io,      only:iverbose
 real, parameter :: step_factor = 1.1
 real,              intent(in)  :: time_end
 type(wind_params), intent(in)  :: params
 real,              intent(out) :: tau_lucy_init

 real :: tau_lucy_init_min,tau_lucy_init_max,tau_lucy_init_best,tau_lucy_best,initial_guess
 integer :: i,nstepsbest
 type(wind_state) :: state

 ! Find lower bound for tau_lucy
 initial_guess     = 2./3.
 tau_lucy_init_max = initial_guess
 tau_lucy_init     = initial_guess
 if (iverbose>0) print *,'[get_initial_tau_lucy] Searching lower bound for tau_lucy'
 do
    call calc_wind_profile(params,time_end,state,tau_lucy_init)
    if (iverbose>1) print *,' tau_lucy_init = ',tau_lucy_init, 'tau_lucy = ',state%tau_lucy
    if (state%error) then
       ! something wrong happened!
       tau_lucy_init = tau_lucy_init / step_factor
       !elseif (Rst < initial_guess/10.) then
       !   Rstmin = Rst
       !   print *,'radius getting too small!',Rst,step_factor
       !   exit
    elseif (state%tau_lucy < 0.) then
       tau_lucy_init_min = tau_lucy_init
       exit
    else
       tau_lucy_init_max = tau_lucy_init
       tau_lucy_init = tau_lucy_init / step_factor
    endif
 enddo
 if (iverbose>1) print *,'Lower bound found for tau_lucy_init :',tau_lucy_init_min

 ! Find upper bound for tau_lucy
 if (iverbose>1) print *,'Searching upper bound for tau_lucy_init'
 tau_lucy_init = tau_lucy_init_max
 do
    call calc_wind_profile(params,time_end,state,tau_lucy_init)
    if (iverbose>1) print *,'tau_lucy_init = ',tau_lucy_init,'tau_lucy = ',state%tau_lucy
    if (state%error) then
       ! something wrong happened!
       tau_lucy_init = tau_lucy_init * step_factor
    elseif (state%tau_lucy > 0.) then
       tau_lucy_init_max = tau_lucy_init
       exit
    else
       tau_lucy_init_min = max(tau_lucy_init,tau_lucy_init_min)
       tau_lucy_init = tau_lucy_init * step_factor
    endif
 enddo
 if (iverbose>1) print *,'Upper bound found for tau_lucy_init :',tau_lucy_init_max

 ! Find the initial tau_lucy by dichotomy between tau_lucy_init_min and tau_lucy_init_max
 if (iverbose>1) print *,'Searching tau_lucy_init by dichotomy'
 tau_lucy_init_best = tau_lucy_init
 nstepsbest = state%nsteps
 tau_lucy_best = state%tau_lucy
 do i=1,60
    tau_lucy_init = (tau_lucy_init_min+tau_lucy_init_max)/2.
    call calc_wind_profile(params,time_end,state,tau_lucy_init)
    if (iverbose>1) print *,'tau_lucy_init = ',tau_lucy_init,'tau_lucy = ',state%tau_lucy
    if (abs(state%tau_lucy) < abs(tau_lucy_best)) then
       tau_lucy_best = state%tau_lucy
    endif
    if (.not. state%error) then
       if (state%tau_lucy < 0.) then
          tau_lucy_init_min = tau_lucy_init
       else
          tau_lucy_init_max = tau_lucy_init
       endif
    else
       tau_lucy_init_max = tau_lucy_init_max + 0.1
    endif
    if (abs(tau_lucy_init_min-tau_lucy_init_max)/tau_lucy_init_max < 1.e-10) exit
 enddo
 tau_lucy_init = (tau_lucy_init_min+tau_lucy_init_max)/2.
 if (iverbose>0) then
    print *,'Best initial Lucy optical depth found: tau_lucy_init=',tau_lucy_init,' , initial_guess=',initial_guess
    print *,'with v0=',params%vwind,' , T0=',params%Twind,' , leading to tau_lucy=',tau_lucy_best,' at t=',time_end
 endif
end subroutine get_initial_tau_lucy

!-----------------------------------------------------------------------
!
!  Interpolate the 1D wind profile of a sink at a given age of the wind
!  (time since injection); in/out variables in code units, except JKmuS
!
!-----------------------------------------------------------------------
subroutine interp_wind_profile(isink,age,r,v,u,rho,JKmuS)
 use units,          only:udist,utime,unit_velocity,unit_density,unit_ergg
 use dust_formation, only:idust_opacity
 use table_utils,    only:find_nearest_index,interp_1d
 integer, intent(in)  :: isink
 real,    intent(in)  :: age
 real,    intent(out) :: r,v,u,rho
 real,    intent(out), optional :: JKmuS(:)
 real    :: ltime,t1,t2
 integer :: indx,j
 real, pointer :: trvurho(:,:)

 call check_wind_profile(isink)
 trvurho => wind_profiles(isink)%trvurho
 ltime = age*utime
 call find_nearest_index(trvurho(1,:),ltime,indx)
 t1 = trvurho(1,indx)
 t2 = trvurho(1,indx+1)

 r   = interp_1d(ltime,t1,t2,trvurho(2,indx),trvurho(2,indx+1))/udist
 v   = interp_1d(ltime,t1,t2,trvurho(3,indx),trvurho(3,indx+1))/unit_velocity
 if (isothermal) then
    u = 0.
 else
    u = interp_1d(ltime,t1,t2,trvurho(4,indx),trvurho(4,indx+1))/unit_ergg
 endif
 rho = interp_1d(ltime,t1,t2,trvurho(5,indx),trvurho(5,indx+1))/unit_density

 if (idust_opacity == 2 .and. present(JKmuS)) then
    do j=1,n_nucleation
       JKmuS(j) = interp_1d(ltime,t1,t2,wind_profiles(isink)%JKmuS(j,indx),wind_profiles(isink)%JKmuS(j,indx+1))
    enddo
 endif

end subroutine interp_wind_profile

!-----------------------------------------------------------------------
!
!  Age of the wind (time since injection, code units) at a given distance
!  r (code units) from the sink: the inverse of r(age) in interp_wind_profile,
!  using the same linear interpolation, so that r -> age -> r is exact
!
!-----------------------------------------------------------------------
real function wind_age_at_r(isink,r) result(age)
 use units,       only:udist,utime
 use table_utils, only:find_nearest_index,interp_1d
 integer, intent(in) :: isink
 real,    intent(in) :: r
 real    :: lr
 integer :: indx
 real, pointer :: trvurho(:,:)

 call check_wind_profile(isink)
 trvurho => wind_profiles(isink)%trvurho
 lr = r*udist
 call find_nearest_index(trvurho(2,:),lr,indx)
 age = interp_1d(lr,trvurho(2,indx),trvurho(2,indx+1),trvurho(1,indx),trvurho(1,indx+1))/utime

end function wind_age_at_r

!-----------------------------------------------------------------------
!
!  Interpolate 1D wind profile at a given radius (cgs)
!
!-----------------------------------------------------------------------
subroutine interp_wind_profile_at_r(r,v,u,rho,isink)
 use table_utils, only:yinterp
 real,    intent(in)  :: r
 real,    intent(out) :: v,u,rho
 integer, intent(in)  :: isink
 real, pointer :: trvurho(:,:)

 if (.not.has_wind_profile(isink)) then
    u = 0.
    v = 0.
    rho = 0.
    return
 endif

 trvurho => wind_profiles(isink)%trvurho
 v = yinterp(trvurho(3,:),trvurho(2,:),r)
 u = yinterp(trvurho(4,:),trvurho(2,:),r)
 rho = yinterp(trvurho(5,:),trvurho(2,:),r)

end subroutine interp_wind_profile_at_r

!-----------------------------------------------------------------------
!
!  whether the 1D wind profile of a sink has been computed
!
!-----------------------------------------------------------------------
logical function has_wind_profile(isink)
 integer, intent(in) :: isink

 has_wind_profile = .false.
 if (.not.allocated(wind_profiles)) return
 if (isink < 1 .or. isink > size(wind_profiles)) return
 has_wind_profile = allocated(wind_profiles(isink)%trvurho)

end function has_wind_profile

!-----------------------------------------------------------------------
!
!  stop if the 1D wind profile of a sink has not been computed, or has
!  too few points to interpolate
!
!-----------------------------------------------------------------------
subroutine check_wind_profile(isink)
 use io, only:fatal
 integer, intent(in) :: isink

 if (.not.has_wind_profile(isink)) then
    call fatal(label,'no 1D wind profile for sink',ival=isink)
 elseif (size(wind_profiles(isink)%trvurho,dim=2) < 2) then
    call fatal(label,'1D wind profile has fewer than 2 points for sink',ival=isink)
 endif

end subroutine check_wind_profile

!-----------------------------------------------------------------------
!
!  store the 1D wind profile of a sink, so the wind of every sink can be
!  interpolated
!
!-----------------------------------------------------------------------
subroutine store_wind_profile(isink,n,trvurho,JKmuS)
 use dim, only:maxptmass
 use io,  only:fatal
 integer, intent(in) :: isink,n
 real,    intent(in) :: trvurho(:,:)
 real,    intent(in), optional :: JKmuS(:,:)

 if (.not.allocated(wind_profiles)) allocate(wind_profiles(maxptmass))
 if (isink < 1 .or. isink > size(wind_profiles)) call fatal(label,'sink number out of range',ival=isink)
 if (allocated(wind_profiles(isink)%trvurho)) deallocate(wind_profiles(isink)%trvurho)
 allocate(wind_profiles(isink)%trvurho(size(trvurho,dim=1),n))
 wind_profiles(isink)%trvurho(:,:) = trvurho(:,1:n)
 if (allocated(wind_profiles(isink)%JKmuS)) deallocate(wind_profiles(isink)%JKmuS)
 if (present(JKmuS)) then
    allocate(wind_profiles(isink)%JKmuS(size(JKmuS,dim=1),n))
    wind_profiles(isink)%JKmuS(:,:) = JKmuS(:,1:n)
 endif

end subroutine store_wind_profile

!-----------------------------------------------------------------------
!
!  Integrate the steady wind equation and save wind profile to a file
!
!-----------------------------------------------------------------------
subroutine save_windprofile (params,rout,rfill,tend,tcross,tfill,filename,isink)
! all quantities are in cgs
 use physcon,          only:au
 use units,            only:utime
 use dust_formation,   only:idust_opacity
 use ptmass_radiation, only:iget_tdust
 use options,          only:write_files
 use io,               only:id,master
 integer,           intent(in)  :: isink
 type(wind_params), intent(in)  :: params
 real,              intent(in)  :: tend,rout,rfill
 real,              intent(out) :: tcross,tfill          !time to cross the entire integration domain
 character(*),      intent(in)  :: filename

 integer, parameter :: nlmax = 8192   ! maxium number of steps store in the 1D profile
 integer :: iu
 real :: time_end, tau_lucy_init
 real :: r_incr,v_incr,T_incr,mu_incr,gamma_incr,r_base,v_base,T_base,mu_base,gamma_base,&
         eps,time_base,time_incr,r_bound,alpha_bound
 logical :: supersonic
 real, allocatable :: trvurho_temp(:,:)
 real, allocatable :: JKmuS_temp(:,:)
 type(wind_state) :: state
 integer :: iter,itermax,nwrite,writeline
 logical :: do_write
 character(len=64) :: cstop

 if (.not. allocated(trvurho_temp)) allocate (trvurho_temp(5,nlmax))
 if (idust_opacity == 2 .and. .not. allocated(JKmuS_temp)) allocate (JKmuS_temp(n_nucleation,nlmax))

 ! the profile is computed on every MPI task, but written by the master task only
 do_write = write_files .and. id==master
 if (do_write) write (*,'("Saving 1D model to ",A)') trim(filename)
 if (rfill > 0.) then
    !set a large time_end so the time integration allows the particles to reach rfill
    time_end = 1e7*utime
 else
    time_end = tend
 endif
 if (iget_tdust == 4) then
    call get_initial_tau_lucy(params,time_end,tau_lucy_init)
    call init_wind(params,time_end,state,tau_lucy_init)
 else
    call init_wind(params,time_end,state)
 endif
 if (do_write) then
    open(newunit=iu,file=filename)
    call filewrite_header(iu,nwrite)
    call filewrite_state(iu,nwrite, state)
 endif

 eps       = 0.01
 iter      = 0
 itermax   = int(huge(itermax)/10.) !this number is huge but may be needed for RK6 solver
 tcross    = huge(0.)
 tfill     = -1.
 writeline = 0

 r_base     = state%r
 v_base     = state%v
 T_base     = state%Tg
 mu_base    = state%mu
 gamma_base = state%gamma
 time_base  = state%time+1e-4

 ! a supersonic wind that decelerates to the sound speed has no steady-state solution:
 ! the wind is bound and the profile beyond this radius is not physical
 supersonic = (state%v > state%c)
 r_bound    = -1.
 alpha_bound = 0.

 ! the first row is the state at injection, so that the profile at age zero is exact
 writeline = 1
 trvurho_temp(:,writeline) = (/state%time,state%r,state%v,state%u,state%rho/)
 if (idust_opacity == 2) JKmuS_temp(:,writeline) = (/state%JKmuS(1:n_nucleation)/)

 do while((state%r < rfill .or. state%time < time_end) .and. tfill < 0. .and. &
      iter < itermax .and. state%Tg > Tdust_stop .and. writeline < nlmax)
    iter = iter+1
    call wind_step(params,state)
    state%Tg = max(state%Tg,1.0001*Tdust_stop)

    r_incr     = state%r
    v_incr     = state%v
    T_incr     = state%Tg
    time_incr  = state%time
    mu_incr    = state%mu
    gamma_incr = state%gamma

    if (      ( abs((r_incr     -r_base)      /r_base)      > eps ) &
         .or. ( abs((v_incr     -v_base)      /v_base)      > eps ) &
         .or. ( abs((T_incr     -T_base)      /T_base)      > eps ) &
         .or. ( abs((gamma_incr -gamma_base)  /gamma_base)  > eps ) &
         .or. ( abs((time_incr  -time_base)   /time_base)   > 100.*eps ) &
         .or. ( abs((mu_incr    -mu_base)     /mu_base)     > eps ) ) then

       writeline = writeline + 1
       if (do_write) call filewrite_state(iu,nwrite,state)

       r_base     = state%r
       v_base     = state%v
       T_base     = state%Tg
       mu_base    = state%mu
       time_base  = state%time
       gamma_base = state%gamma
       trvurho_temp(:,writeline) = (/state%time,state%r,state%v,state%u,state%rho/)
       if (idust_opacity == 2) JKmuS_temp(:,writeline) = (/state%JKmuS(1:n_nucleation)/)

    endif
    if (state%r > rout)  tcross = min(state%time,tcross)
    if (state%r > rfill .and. rfill > 0.) tfill  = state%time
    if (supersonic .and. r_bound < 0. .and. state%v <= state%c) then
       r_bound     = state%r
       alpha_bound = state%alpha  ! radiative force factor applied by wind_step
    endif
 enddo
 if (r_bound > 0.) call warn_bound_wind(params,r_bound,alpha_bound)
 if (state%time/time_end < .3 .and. state%r < rfill) then
    cstop = 'undefined'
    if (state%Tg < Tdust_stop) cstop = 'temperature reached lower limit (Tdust_stop)'
    if (iter > itermax) cstop = 'maximum iteration reached (itermax)'
    if (nlmax < writeline) cstop = 'wind storage exceeds limit (nlmax)'
    if (state%time > time_end) cstop = 'integration time exceeds time_end'
    if (state%r > rfill) cstop = 'integration goes beyond rfill'
    write(*,'("[WARNING] wind integration failed because ",A," : t/tend = ",f7.5,", dt/tend = ",&
    &es10.3," Tgas = ",f6.0,", r/rout = ",f7.5,", iter = ",f5.3, "%")') trim(cstop), &
    state%time/time_end,state%dt/time_end,state%Tg,state%r/max(state%r,rout),(100.*iter/itermax)
 else
    print *,'integration successful, #',iter,' iterations required, rout = ',state%r/au
 endif
 if (do_write) close(iu)
 !stop 'save_windprofile'

 if (idust_opacity == 2) then
    call store_wind_profile(isink,writeline,trvurho_temp,JKmuS_temp)
    deallocate(JKmuS_temp)
 else
    call store_wind_profile(isink,writeline,trvurho_temp)
 endif
 deallocate(trvurho_temp)

end subroutine save_windprofile

!-----------------------------------------------------------------------
!
!  Warn that the 1D wind is bound (decelerates to the sound speed),
!  giving the escape velocity at the injection radius for comparison,
!  reduced by the radiative force factor alpha that was actually applied
!
!-----------------------------------------------------------------------
subroutine warn_bound_wind(params,r_bound,alpha)
 use physcon, only:au,km,gg
 use io,      only:warning
 type(wind_params), intent(in) :: params
 real,              intent(in) :: r_bound,alpha
 real :: vesc
 character(len=160) :: msg

 vesc = sqrt(2.*gg*params%Mstar*max(1.-alpha,0.)/params%Rinject)
 write(msg,"(a,f0.2,a,f0.1,a,f0.1,a)") 'v reaches the sound speed at r = ',r_bound/au,&
      ' au (v_wind = ',params%vwind/km,' km/s < v_esc = ',vesc/km,&
      ' km/s); increase wind velocity or alpha (and set isink_radiation)'
 call warning('wind is bound',trim(msg))

end subroutine warn_bound_wind

!-----------------------------------------------------------------------
!
!  write header for the wind profile file
!
!-----------------------------------------------------------------------
subroutine filewrite_header(iunit,nwrite)
 integer, intent(in)  :: iunit
 integer, intent(out) :: nwrite
 character(len=20) :: fmt

 nwrite = 23
 write(fmt,*) nwrite
 write(iunit,'('// adjustl(fmt) //'(a17))') 't','r','v','T','c','p','u','rho','alpha','a',&
       'mu','S','Jstar','K0','K1','K2','K3','tau_lucy','kappa','tau','Tdust','gamma','Q'
end subroutine filewrite_header

!-----------------------------------------------------------------------
!
! convert wind_state to array for writing to file
!
!-----------------------------------------------------------------------
subroutine state_to_array(state,array)
 use dust_formation, only:idust_opacity
 type(wind_state), intent(in)  :: state
 real,             intent(out) :: array(:)

 array(1)  = state%time
 array(2)  = state%r
 array(3)  = state%v
 array(4)  = state%Tg
 array(5)  = state%c
 array(6)  = state%p
 array(7)  = state%u
 array(8)  = state%rho
 array(9)  = state%alpha
 array(10) = state%a
 if (idust_opacity == 2) then
    array(11) = state%JKmuS(idmu)
 else
    array(11) = state%mu
 endif
 array(12) = state%JKmuS(idsat)
 array(13) = state%JKmuS(idJstar)
 array(14) = state%JKmuS(idK0)
 array(15) = state%JKmuS(idK1)
 array(16) = state%JKmuS(idK2)
 array(17) = state%JKmuS(idK3)
 array(18) = state%tau_lucy
 array(19) = state%kappa
 array(20) = state%tau
 array(21) = state%Tdust
 if (idust_opacity == 2) then
    array(22) = state%JKmuS(idgamma)
 else
    array(22) = state%gamma
 endif
 array(23) = state%Q

end subroutine state_to_array

!-----------------------------------------------------------------------
!
!  write wind_state to file
!
!-----------------------------------------------------------------------
subroutine filewrite_state(iunit,nwrite,state)
 integer,          intent(in) :: iunit,nwrite
 type(wind_state), intent(in) :: state

 real :: array(nwrite)
 character(len=20) :: fmt

 call state_to_array(state,array)
 write(fmt,*) nwrite
 write(iunit,'('// adjustl(fmt) //'(1x,es16.8E3:))') array(1:nwrite)
!  write(iunit, '(22(1x,es11.3E3:))') array(1:nwrite)

end subroutine filewrite_state

end module wind
