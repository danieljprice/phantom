!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module cooling_solver
!
! Generic module handling analytic cooling functions
!  with known derivatives. These can be solved either
!  explicitly, implicitly or with the Townsend (2009)
!  exact method. Implementation by Lionel Siess.
!
! :References:
!   Townsend (2009), ApJS 181, 391-397
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - T1_factor      : *factor by which T0 is increased (T1= T1_factor*T0)*
!   - bowen_Cprime   : *radiative cooling rate (g.s/cm³)*
!   - dust_collision : *dust collision (1=on/0=off)*
!   - excitation_HI  : *cooling via electron excitation of HI (1=on/0=off)*
!   - high_temp      : *radiative cooling for high temperatures (1=on/0=off)*
!   - lambda_shock   : *Cooling rate parameter for analytic shock solution*
!   - relax_bowen    : *Bowen (diffusive) relaxation (1=on/0=off)*
!   - relax_stefan   : *radiative relaxation (1=on/0=off)*
!   - shock_problem  : *piecewise formulation for analytic shock solution (1=on/0=off)*
!
! :Dependencies: cooling_functions, eos, infile_utils, io, physcon, timestep,
!   units
!
 use cooling_functions, only:bowen_Cprime,lambda_shock_cgs,T0_value,T1_factor
 implicit none
 character(len=*), parameter :: label = 'cooling_library'
 integer, public :: excitation_HI = 0, relax_Bowen = 0, dust_collision = 0, relax_Stefan = 0, shock_problem = 0
 integer, public :: icool_method  = 0, high_temp = 0
 integer, parameter :: nTg  = 64
 real :: Tref = 1.d7 !higher value of the temperature grid (for exact cooling)
 real :: Tgrid(nTg)

 public :: init_cooling_solver,read_options_cooling_solver,write_options_cooling_solver
 public :: energ_cooling_solver,calc_cooling_rate, calc_Q
 public :: testfunc,print_cooling_rates
 public :: T0_value,lambda_shock_cgs ! expose to cooling module
 logical, public :: Townsend_test = .false. !for analysis_cooling

 private
 real,    parameter :: Tcap = 1.d3 !Townsend cap temperature

contains
!-----------------------------------------------------------------------
!+
!   Initialise cooling functions and check mix of options are sensible
!+
!-----------------------------------------------------------------------
subroutine init_cooling_solver(ierr)
 use io,  only:error
 use eos, only:ieos,eos_is_non_ideal
 integer, intent(out) :: ierr

 ierr = 0
 !the solvers need u(rho,T), which is only implemented for these non-ideal equations of state
 if (eos_is_non_ideal(ieos) .and. all(ieos /= [10,12,20])) then
    call error(label,'cooling library not implemented for this equation of state',var='ieos',ival=ieos)
    ierr = 3
 endif
 !you can't have cool_relaxation_Stefan and cool_relaxation_Bowen at the same time
 if (relax_Bowen == 1 .and. relax_Stefan == 1) then
    call error(label,'you can"t have bowen and stefan cooling at the same time')
    ierr = 1
 endif
 !if no cooling flag activated, disable cooling
 if ( (excitation_HI+relax_Bowen+dust_collision+relax_Stefan+shock_problem+high_temp) == 0) then
    print *,'ERROR: no cooling prescription activated'
    ierr = 2
 endif
 call set_Tgrid()

end subroutine init_cooling_solver

!-----------------------------------------------------------------------
!+
!   Get right hand side of energy equation for the desired
!   cooling prescription and choice of solver. The Townsend (2009)
!   exact method assumes u is proportional to T, so for non-ideal
!   equations of state we use the implicit solver instead
!+
!-----------------------------------------------------------------------
subroutine energ_cooling_solver(ui,Tgas,dudt,rho,dt,mu,gamma,Tdust,K2,kappa,Xlocal,Zlocal)
 use eos, only:ieos,eos_is_non_ideal
 real, intent(in)  :: ui,rho,dt                ! in code units
 real, intent(in)  :: Tgas                     ! gas temperature from the equation of state
 real, intent(in)  :: Tdust,mu,gamma,K2,kappa  ! in cgs
 real, intent(in)  :: Xlocal,Zlocal            ! hydrogen and metal mass fractions
 real, intent(out) :: dudt                     ! in code units

 if (icool_method == 2 .and. .not.eos_is_non_ideal(ieos)) then
    call exact_cooling(ui,dudt,rho,dt,mu,gamma,Tdust,K2,kappa)
 elseif (icool_method == 1) then
    call explicit_cooling(ui,Tgas,dudt,rho,dt,mu,gamma,Tdust,K2,kappa,Xlocal,Zlocal)
 else
    call implicit_cooling(ui,Tgas,dudt,rho,dt,mu,gamma,Tdust,K2,kappa,Xlocal,Zlocal)
 endif

end subroutine energ_cooling_solver

!-----------------------------------------------------------------------
!+
!   explicit cooling
!+
!-----------------------------------------------------------------------
subroutine explicit_cooling(ui, Tgas, dudt, rho, dt, mu, gamma, Tdust, K2, kappa, Xlocal, Zlocal)
 use eos, only:ieos,get_u_from_rhoT
 real, intent(in)  :: ui, Tgas, rho, dt, Tdust, mu, gamma !code units
 real, intent(in)  :: K2, kappa, Xlocal, Zlocal
 real, intent(out) :: dudt                         !code units
 real              :: u,Q,dlnQ_dlnT

 call calc_cooling_rate(Q, dlnQ_dlnT, rho, Tgas, Tdust, mu, gamma, K2, kappa)
 if (ui + Q*dt < 0.) then   ! assume thermal equilibrium
    if (Townsend_test) then
       !special fix for Townsend benchmark
       u = get_u_from_rhoT(rho,Tcap,mu,ieos,gamma,Xlocal,Zlocal)
    else
       u = get_u_from_rhoT(rho,Tdust,mu,ieos,gamma,Xlocal,Zlocal)     ! set T=Tdust
    endif
    dudt = (u-ui)/dt
 else
    dudt = Q
 endif

end subroutine explicit_cooling

!-----------------------------------------------------------------------
!+
!   implicit (backward Euler) cooling. We solve for the new temperature
!   T such that f(T) = u(rho,T) - u^n - Q(T) dt = 0, with u(rho,T) from
!   the equation of state, so that energy absorbed or released by changes
!   in ionisation or dissociation is accounted for. The root is found
!   with Newton-Raphson, using the analytic dQ/dT and a secant estimate
!   of du/dT from the previous iterate, falling back to bisection if a
!   step leaves the interval known to contain the root
!+
!-----------------------------------------------------------------------
subroutine implicit_cooling(ui, Tgas, dudt, rho, dt, mu, gamma, Tdust, K2, kappa, Xlocal, Zlocal)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_nan
 use eos, only:ieos,get_u_from_rhoT
 use io,  only:warning
 real, intent(in)  :: ui, Tgas, rho, dt, mu, gamma
 real, intent(in)  :: Tdust, K2, kappa, Xlocal, Zlocal
 real, intent(out) :: dudt

 real, parameter    :: tol = 1.e-6, Tmin = 1.
 integer, parameter :: iter_max = 50
 real               :: u,Q,dlnQ_dlnT,T,Tlo,Thi,Tnew,f,du_dT,df_dT,T_last,u_last
 integer            :: iter
 logical            :: converged

 call calc_cooling_rate(Q,dlnQ_dlnT, rho, Tgas, Tdust, mu, gamma, K2, kappa)
 !cooling negligible, return
 if (abs(Q) < tiny(0.)) then
    dudt = 0.
    return
 endif

 !f(Tgas) = -Q dt, so the root lies below Tgas when cooling and above when heating
 if (Q < 0.) then
    Tlo = Tmin
    Thi = Tgas
 else
    Tlo = Tgas
    Thi = huge(Thi)
 endif
 !special fix for Townsend benchmark
 if (Townsend_test) Tlo = min(max(Tlo,Tcap),Thi)

 !initial guess from an explicit step, using the local T/u
 T = min(max(Tgas + Q*dt*Tgas/ui,Tlo),Thi)
 T_last = Tgas
 u_last = ui

 converged = .false.
 do iter=1,iter_max
    u = get_u_from_rhoT(rho,T,mu,ieos,gamma,Xlocal,Zlocal)
    call calc_cooling_rate(Q,dlnQ_dlnT, rho, T, Tdust, mu, gamma, K2, kappa)
    f = u - ui - Q*dt
    converged = (abs(f) < tol*u)
    if (converged) exit

    !shrink the interval containing the root
    if (f > 0.) then
       Thi = T
    else
       Tlo = T
    endif

    !Newton-Raphson step, with du/dT at fixed rho from the secant through the last iterate
    if (abs(T-T_last) > epsilon(T)*T) then
       du_dT = (u-u_last)/(T-T_last)
    else
       du_dT = u/T
    endif
    T_last = T
    u_last = u
    df_dT = du_dT - dt*Q*dlnQ_dlnT/T
    Tnew = T - f/df_dT

    !bisect if the Newton step fails (the interval is unbounded above when heating)
    if (df_dT <= 0. .or. Tnew <= Tlo .or. Tnew >= Thi) Tnew = 0.5*(Tlo + min(Thi,2.*Tlo))
    T = Tnew
 enddo

 if (.not.converged) call warning('implicit_cooling','solution did not converge',var='T',val=T)
 u = get_u_from_rhoT(rho,T,mu,ieos,gamma,Xlocal,Zlocal)
 dudt = (u-ui)/dt
 if (u < 0. .or. ieee_is_nan(u)) then
    print *,u
    stop '[implicit_cooling] u<0'
 endif

end subroutine implicit_cooling

!-----------------------------------------------------------------------
!+
!   cooling using Townsend (2009), ApJS 181, 391-397 method with
!   analytical cooling rate prescriptions
!+
!-----------------------------------------------------------------------
subroutine exact_cooling(ui, dudt, rho, dt, mu, gamma, Tdust, K2, kappa)

 use physcon, only:Rg
 use units,   only:unit_ergg

 real, intent(in)  :: ui, rho, dt, Tdust, mu, gamma
 real, intent(in)  :: K2, kappa
 real, intent(out) :: dudt

 real, parameter :: tol = 1.d-12
 real            :: Qref,dlnQref_dlnT,Q,dlnQ_dlnT,Y,Yk,Yinv,Temp,dy,T,T_on_u,T_floor,Qi
 integer         :: k

 if (Townsend_test) then
    T_floor = Tcap
 else
    T_floor = 10.
 endif
 T_on_u = (gamma-1.)*mu*unit_ergg/Rg
 T      = T_on_u*ui

 if (T < T_floor) then
    Temp = T_floor
 elseif (T > Tref) then
    call calc_cooling_rate(Q, dlnQ_dlnT, rho, T, Tdust, mu, gamma, K2, kappa)
    Temp = T+T_on_u*Q*dt
 else
    call calc_cooling_rate(Qref,dlnQref_dlnT, rho, Tref, Tdust, mu, gamma, K2, kappa)
    Qi = Qref
    Y         = 0.
    k         = nTg
    Q         = Qref          ! default value if Tgrid < T for all k
    dlnQ_dlnT = dlnQref_dlnT  ! default value if Tgrid < T for all k
    do while (Tgrid(k) > T)
       k = k-1
       call calc_cooling_rate(Q, dlnQ_dlnT, rho, Tgrid(k), Tdust, mu, gamma, K2, kappa)

       if ((Qi /= 0.) .and. (Q /= 0.)) then
          dlnQ_dlnT = log(Qi/Q)/log(Tgrid(k+1)/Tgrid(k))
          dlnQ_dlnT = sign(min(50.,abs(dlnQ_dlnT)),dlnQ_dlnT)
       else
          dlnQ_dlnT = 0.
       endif
       Q = Q-1.d-80 !enforce Q /=0

       Qi = Q
       ! eqs A6 to get Yk
       if (abs(dlnQ_dlnT-1.) < tol) then
          y = y - Qref*Tgrid(k)/(Q*Tref)*log(Tgrid(k)/Tgrid(k+1))
       else
          y = y - Qref*Tgrid(k)/(Q*Tref*(1.-dlnQ_dlnT))*(1.-(Tgrid(k)/Tgrid(k+1))**(dlnQ_dlnT-1.))
       endif
    enddo
    !eqs A5 for Y(T)
    yk = y
    if (abs(dlnQ_dlnT-1.) < tol) then
       y = yk + Qref*Tgrid(k)/(Q*Tref)*log(Tgrid(k)/T)
    else
       y = yk + Qref*Tgrid(k)/((Q*Tref)*(1.-dlnQ_dlnT))*(1.-(Tgrid(k)/T)**(dlnQ_dlnT-1.))
    endif
    !argument of Y^(-1) in eq 26
    dy = -Qref*dt*T_on_u/Tref
    y  = y + dy
    !find new k for eq A7 (not necessarily the same as k for eq A5)
    do while(y>yk .AND. k>1)
       k = k-1
       call calc_cooling_rate(Q, dlnQ_dlnT, rho, Tgrid(k), Tdust, mu, gamma, K2, kappa)

       if ((Qi /= 0.) .and. (Q /= 0.)) then
          dlnQ_dlnT = log(Qi/Q)/log(Tgrid(k+1)/Tgrid(k))
          dlnQ_dlnT = sign(min(50.,abs(dlnQ_dlnT)),dlnQ_dlnT)
       else
          dlnQ_dlnT = 0.
       endif
       Q = Q-1.d-80 !enforce Q /=0

       Qi = Q
       ! eqs A6 to get Yk
       if (abs(dlnQ_dlnT-1.) < tol) then
          yk = yk - Qref*Tgrid(k)/(Q*Tref)*log(Tgrid(k)/Tgrid(k+1))
       else
          yk = yk - Qref*Tgrid(k)/(Q*Tref*(1.-dlnQ_dlnT))*(1.-(Tgrid(k)/Tgrid(k+1))**(dlnQ_dlnT-1.))
       endif
    enddo
    !compute Yinv (eqs A7)
    if (abs(dlnQ_dlnT-1.) < tol) then
       Temp = max(Tgrid(k)*exp(-Q*Tref*(y-yk)/(Qref*Tgrid(k))),T_floor)
    else
       Yinv = 1.-(1.-dlnQ_dlnT)*Q*Tref/(Qref*Tgrid(k))*(y-yk)
       if (Yinv > 0.) then
          Temp = max(Tgrid(k)*(Yinv**(1./(1.-dlnQ_dlnT))),T_floor)
       else
          Temp = T_floor
       endif
    endif
 endif

 dudt = (Temp-T)/T_on_u/dt
 !note that u = Temp/T_on_u

end subroutine exact_cooling

!-----------------------------------------------------------------------
!+
!  calculate cooling rates
!+
!-----------------------------------------------------------------------
subroutine calc_cooling_rate(Q, dlnQ_dlnT, rho, T, Teq, mu, gamma, K2, kappa)
 use units,   only:unit_ergg,unit_density,utime
 use physcon, only:mass_proton_cgs
 use cooling_functions, only:cooling_neutral_hydrogen,&
     cooling_Bowen_relaxation,cooling_dust_collision,&
     cooling_radiative_relaxation,piecewise_law, &
     cooling_high_temp,testing_cooling_functions
 !use cooling_molecular, only:do_molecular_cooling,calc_cool_molecular

 real, intent(in)  :: rho, T, Teq     !rho in code units
 real, intent(in)  :: mu, gamma
 real, intent(in)  :: K2, kappa       !cgs
 real, intent(out) :: Q, dlnQ_dlnT    !code units

 real :: Q_cgs,Q_H0, Q_relax_Bowen, Q_col_dust, Q_relax_Stefan, Q_molec, Q_shock
 real :: dlnQ_H0, dlnQ_relax_Bowen, dlnQ_col_dust, dlnQ_relax_Stefan, dlnQ_molec, dlnQ_shock
 real :: Q_hightemp, dlnQ_hightemp
 real :: rho_cgs, ndens

 rho_cgs           = rho*unit_density
 ndens             = rho_cgs/mass_proton_cgs

 Q_H0              = 0.
 Q_relax_Bowen     = 0.
 Q_col_dust        = 0.
 Q_relax_Stefan    = 0.
 Q_shock           = 0.
 Q_molec           = 0.
 Q_hightemp        = 0.

 dlnQ_H0           = 0.
 dlnQ_relax_Bowen  = 0.
 dlnQ_col_dust     = 0.
 dlnQ_relax_Stefan = 0.
 dlnQ_shock        = 0.
 dlnQ_molec        = 0.
 dlnQ_hightemp     = 0.

 if (excitation_HI  == 1) call cooling_neutral_hydrogen(T, rho_cgs, Q_H0, dlnQ_H0)
 if (relax_Bowen    == 1) call cooling_Bowen_relaxation(T, Teq, rho_cgs, mu, gamma, &
                                                        Q_relax_Bowen, dlnQ_relax_Bowen)
 if (dust_collision == 1 .and. K2 > 0.) call cooling_dust_collision(T, Teq, rho_cgs, K2,&
                                                        mu, Q_col_dust, dlnQ_col_dust)
 if (relax_Stefan   == 1) call cooling_radiative_relaxation(T, Teq, kappa, Q_relax_Stefan,&
                                                        dlnQ_relax_Stefan)
 if (shock_problem  == 1) call piecewise_law(T, T0_value, rho_cgs, ndens, Q_H0, dlnQ_H0)
 if (high_temp      == 1) call cooling_high_temp(T, rho_cgs, Q_hightemp, dlnQ_hightemp)

 if (excitation_HI  == 99) call testing_cooling_functions(int(K2), T, Q_H0, dlnQ_H0)
 !if (do_molecular_cooling) call calc_cool_molecular(T, r, rho_cgs, Q_molec, dlnQ_molec)

 Q_cgs = Q_H0 + Q_relax_Bowen + Q_col_dust + Q_relax_Stefan + Q_molec + Q_shock + Q_hightemp
 if (Q_cgs == 0.) then
    dlnQ_dlnT = 0.
 else
    dlnQ_dlnT = (Q_H0*dlnQ_H0 + Q_relax_Bowen*dlnQ_relax_Bowen + Q_col_dust*dlnQ_col_dust&
   + Q_relax_Stefan*dlnQ_relax_Stefan + Q_molec*dlnQ_molec + Q_shock*dlnQ_shock&
   + Q_hightemp*dlnQ_hightemp)/Q_cgs
 endif
 !limit exponent to prevent overflow
 dlnQ_dlnT = sign(min(50.,abs(dlnQ_dlnT)),dlnQ_dlnT)
 Q         = Q_cgs/(unit_ergg/utime)

 !call testfunc()
 !call exit

end subroutine calc_cooling_rate

!-----------------------------------------------------------------------
!+
!  UTILITY: Total cooling function
!+
!-----------------------------------------------------------------------
real function calc_Q(T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                     T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)
 use cooling_functions
 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas
 real, intent(in) :: T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL

 calc_Q =  cool_dust_discrete_contact(T_gas, rho_gas, mu, T_dust, d2g, a, rho_grain, kappa_dust) &
!     + cool_dust_full_contact(T_gas, rho_gas, mu, T_dust, kappa_dust) &
!     + cool_dust_radiation(T_gas, kappa_gas, T_dust, kappa_dust) &
    + cool_coulomb(T_gas, rho_gas, mu, nH, nHe) &
    + cool_HI(T_gas, rho_gas, mu, nH, nHe) &
    + cool_H_ionisation(T_gas, rho_gas, mu, nH, nHe) &
    + cool_He_ionisation(T_gas, rho_gas, mu, nH, nHe) &
    + cool_H2_rovib(T_gas, nH, nH2) &
    + cool_H2_dissociation(T_gas, rho_gas, mu, nH, nH2) &
    + cool_CO_rovib(T_gas, rho_gas, mu, nH, nH2, nCO) &
    + cool_H2O_rovib(T_gas, rho_gas, mu, nH, nH2, nH2O) &
    + cool_OH_rot(T_gas, rho_gas, mu, nOH) &
    + cool_metal_ions(T_gas) &
    + cool_thermal_bremsstrahlung(T_gas) &
    - heat_recombination(T_gas) &
    - heat_Compton(T_gas, rho_gas) &
    - heat_dust_friction(rho_gas, v_drift, d2g, a, rho_grain, kappa_dust) &
    - heat_dust_photovoltaic_soft(T_gas, rho_gas, mu, nH, nHe, kappa_dust) &
!     - heat_dust_photovoltaic_hard(T_gas, nH, d2g, kappa_dust, JL) &
    - heat_CosmicRays(nH, nH2)
!     - heat_H2_recombination(T_gas, rho_gas, mu, nH, nH2, T_dust)

!  call print_cooling_rates(T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
!                     T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)

end function calc_Q

!-----------------------------------------------------------------------
!+
!  UTILITY: numerical estimate of dlnQ/dlnT
!+
!-----------------------------------------------------------------------
real function calc_dlnQdlnT(T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                            T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)

 use timestep, only:bignumber

 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas
 real, intent(in) :: T_dust, v_drift, d2g, a, rho_grain, kappa_dust
 real, intent(in) :: JL

 real, parameter    :: tolQ    = 1.d-4
 real               :: Qtot, dlnQ_dlnT, dT, Q1, Q2, dQdT
 integer, parameter :: itermax = 20
 integer            :: iter

 Qtot      = calc_Q(T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                    T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)
 dlnQ_dlnT = 0.

! centered finite order approximation for the numerical derivative
 dT = T_gas/100.
 Q1 = calc_Q(T_gas+dT, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
              T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)
 Q2 = calc_Q(T_gas-dT, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
              T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)

 iter    = 0
 do while ( abs(Q1/Qtot-1.) > tolQ .and. abs(Q2/Qtot-1.) > tolQ .and. iter < itermax )
    dT   = dT/2.
    Q1   = calc_Q(T_gas+dT, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                  T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)
    Q2   = calc_Q(T_gas-dT, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                  T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)
    iter = iter + 1
 enddo

 dQdT      = (Q1-Q2)/(2.*dT)
 dlnQ_dlnT = (T_gas/Qtot)*dQdT

! gradient can become large at discontinuous physical temperature boundaries (see e.g. atomic and chemical cooling)
 if (dlnQ_dlnT > bignumber) then
    dlnQ_dlnT = 0.
 endif

 calc_dlnQdlnT = dlnQ_dlnT

end function calc_dlnQdlnT

!-----------------------------------------------------------------------
!+
!  Set Temperature grid for exact cooling: between 10K and Tref
!+
!-----------------------------------------------------------------------
subroutine set_Tgrid
 integer :: i
 real    :: dlnT,T1

 logical, parameter :: logscale = .true.
 real :: Tmin = 10.

 if (shock_problem  == 1) then
    T1 =   T1_factor * T0_value
    Tref = T1 - (T1 - T0_value)/10000. !slightly below T1 so Qref /= 0
    !Tref = (T1_factor - (T1_factor - 1.))*T0_value/10000.
 endif

 if (logscale) then
    dlnT = log(Tref/Tmin)/(nTg-1)
    do i = 1,nTg
       Tgrid(i) = Tmin*exp((i-1)*dlnT)
       !print *,i,Tgrid(i)
    enddo
 else
    dlnT = (Tref-Tmin)/(nTg-1)
    do i = 1,nTg
       Tgrid(i) = Tmin+(i-1)*dlnT
       !print *,i,Tgrid(i)
    enddo
 endif
end subroutine set_Tgrid

!-----------------------------------------------------------------------
!+
!  writes input options to the input file
!+
!-----------------------------------------------------------------------
subroutine write_options_cooling_solver(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 !call write_options_molecularcooling(iunit)
 call write_inopt(icool_method,'icool_method',&
                 'integration method (0=implicit, 1=explicit, 2=exact solution)',iunit)
 call write_inopt(excitation_HI,'excitation_HI','cooling via electron excitation of HI (1=on/0=off)',iunit)
 call write_inopt(relax_bowen,'relax_bowen','Bowen (diffusive) relaxation (1=on/0=off)',iunit)
 call write_inopt(relax_stefan,'relax_stefan','radiative relaxation (1=on/0=off)',iunit)
 call write_inopt(dust_collision,'dust_collision','dust collision (1=on/0=off)',iunit)
 call write_inopt(shock_problem,'shock_problem','piecewise formulation for analytic shock solution (1=on/0=off)',iunit)
 call write_inopt(high_temp,'high_temp','radiative cooling for high temperatures (1=on/0=off)',iunit)
 if (shock_problem == 1) then
    call write_inopt(lambda_shock_cgs,'lambda_shock','Cooling rate parameter for analytic shock solution',iunit)
    call write_inopt(T1_factor,'T1_factor','factor by which T0 is increased (T1= T1_factor*T0)',iunit)
    call write_inopt(T0_value,'T0','temperature to cool towards (do not modify! set by setup)',iunit)
 endif
 call write_inopt(bowen_Cprime,'bowen_Cprime','radiative cooling rate (g.s/cm³)',iunit)

end subroutine write_options_cooling_solver

!-----------------------------------------------------------------------
!+
!  reads input options from the input file
!+
!-----------------------------------------------------------------------
subroutine read_options_cooling_solver(db,nerr)
 use infile_utils, only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

 call read_inopt(icool_method,'icool_method',db,errcount=nerr,min=0,max=2)
 call read_inopt(excitation_HI,'excitation_HI',db,errcount=nerr,min=0,max=1)
 call read_inopt(relax_bowen,'relax_bowen',db,errcount=nerr,min=0,max=1)
 call read_inopt(relax_stefan,'relax_stefan',db,errcount=nerr,min=0,max=1)
 call read_inopt(dust_collision,'dust_collision',db,errcount=nerr,min=0,max=1)
 call read_inopt(shock_problem,'shock_problem',db,errcount=nerr,min=0,max=1)
 call read_inopt(high_temp,'high_temp',db,errcount=nerr,min=0,max=1,default=high_temp)
 if (shock_problem == 1) then
    call read_inopt(lambda_shock_cgs,'lambda_shock',db,errcount=nerr,min=0.)
    call read_inopt(T1_factor,'T1_factor',db,errcount=nerr,min=0.)
    call read_inopt(T0_value,'T0',db,errcount=nerr,min=0.)
 endif
 call read_inopt(bowen_Cprime,'bowen_Cprime',db,errcount=nerr,min=0.,default=bowen_Cprime)

end subroutine read_options_cooling_solver

!=======================================================================
!=======================================================================
!=======================================================================
!\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\
!
!  Test routine for cooling functions
!
!\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\
!=======================================================================
!=======================================================================
!=======================================================================

subroutine testfunc()

 use physcon, only:mass_proton_cgs

 real :: T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas
 real :: T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL
 real :: n_gas

 ! evaluate parameters using plausible values to test the cooling functions

 T_gas      = 4000.
 rho_gas    = 2.d-16
 mu         = 1.78

 n_gas      = rho_gas/(mu*mass_proton_cgs)

 nH         = 0.5 *n_gas
 nH2        = 0.5 *n_gas
 nHe        = 0.1 *n_gas
 nCO        = 1.d-4*n_gas
 nH2O       = 5.d-5*n_gas
 nOH        = 1.d-7*n_gas
 kappa_gas  = 2.d-4

 T_dust     = 1500.
 v_drift    = 1.d6
 d2g        = 1./200.
 a          = 1.d-5
 rho_grain  = 2.
 kappa_dust = 1.d-4

 JL = 2.5d-12     ! Value taken from Barstow et al. 1997
 call print_cooling_rates(T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                     T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)

end subroutine testfunc

subroutine print_cooling_rates(T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                     T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)
 use cooling_functions
 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas
 real, intent(in) :: T_dust, v_drift, d2g, a, rho_grain, kappa_dust
 real, intent(in) :: JL
 real :: Q1, Q2, Q3, Q4, Q5, Q6, Q7, Q8, Q9, Q10, Q11, Q12, Q13, Q14, Q15, Q16, Q17, Qtot, dlnQ_dlnT, nH_tot

 !nH_tot = nH+2.*nH2
 nH_tot = 1.
 print*, ' '
 print*, ' '
 print*, '-----------------------------------------------------------------------------'
 print*, ' '
 print*, ' '
 Q1  = cool_dust_discrete_contact(T_gas, rho_gas, mu, T_dust, d2g, a, rho_grain, kappa_dust)
 print*, 'Q1   = ', Q1/nH_tot
 Q2  = cool_dust_full_contact(T_gas, rho_gas, mu, T_dust, kappa_dust)
 print*, 'Q2   = ', Q2/nH_tot
 Q3  = cool_dust_radiation(T_gas, kappa_gas, T_dust, kappa_dust)
 print*, 'Q3   = ', Q3/nH_tot
 Q4  = cool_coulomb(T_gas, rho_gas, mu, nH, nHe)
 print*, 'Q4   = ', Q4/nH_tot
 Q5  = cool_HI(T_gas, rho_gas, mu, nH, nHe)
 print*, 'Q5   = ', Q5/nH_tot
 Q6  = cool_H_ionisation(T_gas, rho_gas, mu, nH, nHe)
 print*, 'Q6   = ', Q6/nH_tot
 Q7  = cool_He_ionisation(T_gas, rho_gas, mu, nH, nHe)
 print*, 'Q7   = ', Q7/nH_tot
 Q8  = cool_H2_rovib(T_gas, nH, nH2)
 print*, 'Q8   = ', Q8/nH_tot
 Q9  = cool_H2_dissociation(T_gas, rho_gas, mu, nH, nH2)
 print*, 'Q9   = ', Q9/nH_tot
 Q10 = cool_CO_rovib(T_gas, rho_gas, mu, nH, nH2, nCO)
 print*, 'Q10  = ', Q10/nH_tot
 Q11 = cool_H2O_rovib(T_gas, rho_gas, mu, nH, nH2, nH2O)
 print*, 'Q11  = ', Q11/nH_tot
 Q12 = cool_OH_rot(T_gas, rho_gas, mu, nOH)
 print*, 'Q12  = ', Q12/nH_tot
 Q13 = heat_dust_friction(rho_gas, v_drift, d2g, a, rho_grain, kappa_dust)
 print*, 'Q13  = ', Q13/nH_tot
 Q14 = heat_dust_photovoltaic_soft(T_gas, rho_gas, mu, nH, nHe, kappa_dust)
 print*, 'Q14  = ', Q14/nH_tot
 Q15 = heat_dust_photovoltaic_hard(T_gas, nH, d2g, kappa_dust, JL)
 print*, 'Q15  = ', Q15/nH_tot
 Q16 = heat_CosmicRays(nH, nH2)
 print*, 'Q16  = ', Q16/nH_tot
 Q17 = heat_H2_recombination(T_gas, rho_gas, mu, nH, nH2, T_dust)
 print*, 'Q17  = ', Q17/nH_tot

 Qtot = calc_Q(T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                     T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)
 print*, 'Qtot = ', Qtot/nH_tot

 dlnQ_dlnT = calc_dlnQdlnT(T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                            T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)
 print*, 'dlnQdlnT = ', dlnQ_dlnT

 print*, ' '
 print*, ' '
 print*, '------------------- exit in calc_cooling_rate --------------------------------'
 print*, ' '
 print*, ' '

end subroutine print_cooling_rates

end module cooling_solver
