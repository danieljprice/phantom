!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module eos_gasradrec
!
! EoS from HORMONE that includes internal energy from ideal gas,
!  radiation, and recombination (H2, H, He) (Hirai et al., 2020)
!
! Optionally includes the pressure and energy of degenerate electrons,
! using the fits to the Fermi-Dirac integrals for arbitrary degeneracy
! by Eggleton, Faulkner & Flannery (1973), and of Coulomb interactions
! in fully ionised gas using the fit by Pols et al. (1995)
!
! :References: Appendix C, https://ui.adsabs.harvard.edu/abs/2020MNRAS.499.1154H/abstract
!   Eggleton, Faulkner & Flannery (1973), A&A 23, 325
!   Pols, Tout, Eggleton & Han (1995), MNRAS 274, 964
!
! :Owner: Not Committed Yet
!
! :Runtime parameters:
!   - degeneracy : *include degenerate electrons and Coulomb interactions*
!   - irecomb    : *recombination energy to include. 0=H2+H+He, 1=H+He, 2=He, 3=none*
!
! :Dependencies: infile_utils, io, ionization_mod, physcon
!
 implicit none
 integer, public :: irecomb = 0 ! types of recombination energy to include for ieos=20
 logical, public :: degeneracy = .false. ! include degenerate electrons and Coulomb interactions
 public :: equationofstate_gasradrec,calc_uT_from_rhoP_gasradrec,calc_uP_from_rhoT_gasradrec,&
           read_options_eos_gasradrec,write_options_eos_gasradrec,eos_info_gasradrec,init_eos_gasradrec
 public :: get_degeneracy_terms,get_coulomb_terms,get_dense_matter_terms,get_electron_entropy
 public :: get_entropy_gasradrec,calc_uPT_from_rhoS_gasradrec
 public :: solve_for_lnf,fermi_dirac_fit
 private
 real, parameter :: eoserr=2.e-15, W4err=1.e-2
 !
 ! coefficients of the fits to the Fermi-Dirac integrals for the electron density,
 ! pressure and internal energy from Table 5 of Eggleton, Faulkner & Flannery (1973).
 ! The fits are thermodynamically consistent: the density and energy coefficients follow
 ! from those for the pressure, via n_e kT = (dP/dpsi)_T and U = (dP/dln g)_f - P
 !
 real, parameter :: cfit(4,4,3) = reshape((/ &
 ! density
     2.315472,  7.128660,  7.504998,  2.665350, &
     7.837752, 23.507934, 23.311317,  7.987465, &
     9.215560, 26.834068, 25.082745,  8.020509, &
     3.693280, 10.333176,  9.168960,  2.668248, &
 ! pressure
     2.315472,  6.748104,  6.564912,  2.132280, &
     7.837752, 21.439740, 19.080088,  5.478100, &
     9.215560, 23.551504, 19.015888,  4.679944, &
     3.693280,  8.859868,  6.500712,  1.334124, &
 ! internal energy
     3.473208, 10.122156,  9.847368,  3.198420, &
    16.121172, 43.477194, 37.852852, 10.496830, &
    23.971040, 60.392810, 47.782844, 11.361074, &
    11.079840, 26.579604, 19.502136,  4.002372 &
    /),shape(cfit))
 real, parameter :: residerr = 1.e-10   ! tolerance on energy or pressure when electrons are degenerate
 real, parameter :: rho_coulomb_min = 1.  ! Coulomb terms switched on between this density and 10 times it [g/cm^3]
 real, parameter :: Tmin_dense = 3.e5   ! degeneracy and Coulomb terms held fixed below this temperature [K]
 real, parameter, public :: Tmin_degen = 1.  ! floor on T when the pressure is less than that of cold degenerate electrons

contains
!-----------------------------------------------------------------------
!+
!  EoS from HORMONE (Hirai et al., 2020).
!  Note: eint is internal energy per unit volume. With radiation
!  hydrodynamics the sound speed is for the gas only; the radiation
!  contribution to the signal speed is added in the force calculation
!+
!-----------------------------------------------------------------------
subroutine equationofstate_gasradrec(d,eint,T,imu,X,Y,p,cf,gamma_eff,cveff_out,do_radiation)
 use ionization_mod, only:get_erec_cveff,get_imurec
 use physcon,        only:radconst,Rg
 use io,             only:fatal
 real,    intent(in)    :: d,eint,X,Y
 real,    intent(inout) :: T,imu ! imu is 1/mu, an output
 real,    intent(out)   :: p,cf,gamma_eff
 logical, intent(in),  optional :: do_radiation
 real,    intent(out), optional :: cveff_out
 real                :: corr,erec,derecdT,Tdot,logd,dt,Tguess,cveff,dcveffdlnT,cs2
 real                :: pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,resid
 logical             :: do_radiation_local
 integer, parameter  :: nmax = 500
 integer :: n,nstart,ierr

 if (.not. present(do_radiation)) then
    do_radiation_local = .false.
 else
    do_radiation_local = do_radiation
 endif
 corr=huge(0.); Tdot=0.; logd=log10(d); dt=0.9; Tguess=T
 nstart = 1
 if (degeneracy) then
    ! the energy is nearly independent of temperature when the electrons are degenerate,
    ! so use a bracketed solve instead of the Newton-Raphson iterations below
    call solve_temperature(1,d,X,Y,do_radiation_local,eint/d,T,ierr)
    if (ierr /= 0) call fatal('eos_gasradrec','failed to solve for temperature from energy with degeneracy')
    nstart = nmax + 1  ! skip the iterations
    call get_erec_cveff(logd,T,X,Y,erec,cveff,derecdT,dcveffdlnT)
 endif

 do n = nstart,nmax
    call get_erec_cveff(logd,T,X,Y,erec,cveff,derecdT,dcveffdlnT)
    if (d*erec>=eint) then ! avoid negative thermal energy
       T = 0.9*T; Tdot=0.;cycle
    endif
    call get_dense_matter_terms(d,T,X,Y,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
    if (do_radiation_local) then
       resid = eint-d*(Rg*cveff*T+erec+edeg)
       corr = resid / ( -d*(Rg*(cveff+dcveffdlnT)+derecdT+dedegdT) )
    else
       resid = eint-(radconst*T**3+Rg*d*cveff)*T-d*(erec+edeg)
       corr = resid / ( -4.*radconst*T**3-d*(Rg*(cveff+dcveffdlnT)+derecdT+dedegdT) )
    endif
    ! the energy is nearly independent of temperature when the electrons are degenerate,
    ! so the temperature cannot be found more accurately than round-off error in the energy
    if (-corr > 10.*T) then  ! do not let temperature guess increase by more than a factor of 1000
       T = 10.*T
       Tdot = 0.
    elseif (abs(corr) > W4err*T) then
       T = T + Tdot*dt
       Tdot = (1.-2.*dt)*Tdot - dt*corr
    else
       T = T-corr*dt
       Tdot = 0.
       dt = 1.
    endif
    if (abs(corr)<max(eoserr*T,eoserr)) exit
    if (n>50) dt=0.5
    if (n>100) dt=0.25
 enddo
 call get_imurec(logd,T,X,Y,imu)
 if (n > nmax .and. nstart==1) then
    print*,'d=',d,'eint=',eint/d,'Tguess=',Tguess,'mu=',1./imu,'T=',T,'erec=',erec
    print*,'n = ',n,' nmax = ',n,' correction is ',abs(corr),' needs to be < ',eoserr*T
    call fatal('eos_gasradrec','Failed to converge on temperature in equationofstate_gasradrec')
 endif
 call get_dense_matter_terms(d,T,X,Y,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
 if (do_radiation_local) then
    p = Rg*imu*d*T + pdeg
 else
    p = ( Rg*imu*d + radconst*T**3/3. )*T + pdeg
 endif
 cs2 = get_cs2(d,T,X,Y,p,eint/d,do_radiation_local)
 gamma_eff=cs2*d/p
 cf = sqrt(cs2)
 if (present(cveff_out)) cveff_out = cveff

end subroutine equationofstate_gasradrec

!-----------------------------------------------------------------------
!+
!  To compute sound speed squared from d and T, given the pressure p and
!  specific internal energy u already computed at (d,T)
!+
!-----------------------------------------------------------------------
function get_cs2(d,T,X,Y,p,u,do_radiation) result(cs2)
 real,    intent(in) :: d,T,X,Y,p,u
 logical, intent(in), optional :: do_radiation
 real, parameter :: eps = 1.e-7
 logical :: do_radiation_local
 real    :: cs2,imu,u1,p1,dPdrho,dPdT,dudrho,dudT

 if (.not. present(do_radiation)) then
    do_radiation_local = .false.
 else
    do_radiation_local = do_radiation
 endif

 ! derivatives of P(rho,T) and u(rho,T) by one-sided differences
 call calc_uP_from_rhoT_gasradrec(d*(1.+eps),T,X,Y,u1,p1,imu,do_radiation_local)
 dPdrho = (p1-p)/(eps*d)
 dudrho = (u1-u)/(eps*d)
 call calc_uP_from_rhoT_gasradrec(d,T*(1.+eps),X,Y,u1,p1,imu,do_radiation_local)
 dPdT = (p1-p)/(eps*T)
 dudT = (u1-u)/(eps*T)

 ! adiabatic sound speed along du = P/rho^2 drho; unlike the usual expression
 ! for Gamma_1, this does not assume u(rho,T) and P(rho,T) are thermodynamically
 ! consistent, which the fits for the ionisation state are not
 cs2 = dPdrho + dPdT*(p/d**2 - dudrho)/dudT

end function get_cs2

!-----------------------------------------------------------------------
!+
!  Compute pressure, internal energy, and mean molecular weight from
!  density and temperature
!+
!-----------------------------------------------------------------------
subroutine calc_uP_from_rhoT_gasradrec(rho,T,X,Y,eint,p,imu,do_radiation)
 use ionization_mod, only:get_erec_cveff,get_imurec
 use physcon,        only:Rg,radconst
 real,    intent(in)  :: rho,T,X,Y
 real,    intent(out) :: eint,p,imu
 logical, intent(in), optional :: do_radiation
 real              :: logrho,erec,cveff,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd
 logical           :: do_radiation_local

 if (.not. present(do_radiation)) then
    do_radiation_local = .false.
 else
    do_radiation_local = do_radiation
 endif

 logrho = log10(rho)
 call get_erec_cveff(logrho,T,X,Y,erec,cveff)
 call get_imurec(logrho,T,X,Y,imu)

 call get_dense_matter_terms(rho,T,X,Y,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,need_derivs=.false.)
 if (do_radiation_local) then
    p = Rg*imu*rho*T + pdeg
    eint = Rg*cveff*T + erec + edeg
 else
    p = ( Rg*imu*rho + radconst*T**3/3. )*T + pdeg
    eint = (Rg*cveff + radconst*T**3/rho )*T + erec + edeg
 endif

end subroutine calc_uP_from_rhoT_gasradrec

!-----------------------------------------------------------------------
!+
!  Solve for u and T (and mu) from rho and P (ideal gas + radiation + recombination)
!  Inputs and outputs in cgs units
!+
!-----------------------------------------------------------------------
subroutine calc_uT_from_rhoP_gasradrec(rhoi,presi,X,Y,T,u,mui,ierr,do_radiation)
 use ionization_mod, only:get_imurec
 use physcon,        only: radconst,Rg
 real,    intent(in)    :: rhoi,presi,X,Y
 real,    intent(inout) :: T
 real,    intent(out)   :: u
 integer, intent(out)   :: ierr
 logical, intent(in),  optional :: do_radiation
 real,    intent(out), optional :: mui
 integer                       :: n
 real                          :: logrhoi,imu,dimurecdlnT,dT,Tdot,corr,p1
 real                          :: pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,resid
 logical                       :: do_radiation_local
 integer, parameter            :: nmax = 500

 if (.not. present(do_radiation)) then
    do_radiation_local = .false.
 else
    do_radiation_local = do_radiation
 endif

 if (T <= 0.) T = min((3.*presi/radconst)**0.25, presi/(rhoi*Rg))  ! initial guess for temperature
 ierr = 0
 if (degeneracy) then
    ! the pressure is nearly independent of temperature when the electrons are degenerate, so use
    ! a bracketed solve. If the pressure is less than that of cold degenerate matter there is no
    ! solution: the minimum temperature is returned for the calling routine to decide what to do
    call solve_temperature(2,rhoi,X,Y,do_radiation_local,presi,T,ierr)
    call calc_uP_from_rhoT_gasradrec(rhoi,T,X,Y,u,p1,imu,do_radiation_local)
    if (present(mui)) mui = 1./imu
    return
 endif
 corr = huge(0.)
 Tdot = 0.
 dT = 0.9
 logrhoi = log10(rhoi)
 do n = 1,nmax
    call get_imurec(logrhoi,T,X,Y,imu,dimurecdlnT)
    call get_dense_matter_terms(rhoi,T,X,Y,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
    if (do_radiation_local) then
       resid = presi - rhoi*Rg*imu*T - pdeg
       corr = resid / ( -rhoi*Rg * ( imu + dimurecdlnT ) - dpdegdT )
    else
       resid = presi - (rhoi*Rg*imu + radconst*T**3/3.)*T - pdeg
       corr = resid / ( -rhoi*Rg * ( imu + dimurecdlnT ) - 4.*radconst*T**3/3. - dpdegdT )
    endif
    if (corr >= T) then
       ! do not let the temperature become negative
       T = 0.5*T
       Tdot = 0.
    elseif (abs(corr)>W4err*T) then
       T = T + Tdot*dT
       Tdot = (1.-2.*dT)*Tdot - dT*corr
    else
       T = T - corr
       Tdot = 0.
    endif
    if (abs(corr) < eoserr*T) exit
    if (n > 50) dT = 0.5
 enddo
 if (n > nmax) then
    print*,'Error in calc_uT_from_rhoP_hormone'
    print*,'rho=',rhoi,'P=',presi,'mu=',1./imu
    ierr = 1
    return
 endif
 call calc_uP_from_rhoT_gasradrec(rhoi,T,X,Y,u,p1,imu,do_radiation_local)
 if (present(mui)) mui = 1./imu

end subroutine calc_uT_from_rhoP_gasradrec

!-----------------------------------------------------------------------
!+
!  Entropy per unit mass [erg/g/K] from density and temperature in cgs
!  units. This is the entropy of a mixture of ideal gases of H2, H, H+,
!  He, He+, He++ and electrons (Sackur-Tetrode entropy of each, with the
!  statistical weights of the ground states), with abundances from the
!  ionisation fractions, plus the rotation and vibration of H2, radiation
!  (unless do_radiation is true), and electron degeneracy and Coulomb
!  interactions if degeneracy is switched on. Metals are counted as
!  half a particle per unit atomic mass, as for the pressure.
!
!  The entropy is consistent with the pressure and internal energy, in
!  the sense that T ds = du - P/rho^2 drho, where the gas is neutral or
!  fully ionised. This is only approximately true in partial ionisation
!  zones, where the ionisation fractions are fits rather than solutions
!  of the Saha equation
!+
!-----------------------------------------------------------------------
real function get_entropy_gasradrec(d,T,X,Y,do_radiation) result(s)
 use ionization_mod, only:get_xion,smol
 use physcon,        only:pi,planckh,kboltz,avogadro,atomic_mass_unit,mass_electron_cgs,Rg,radconst
 real,    intent(in) :: d,T,X,Y
 logical, intent(in) :: do_radiation
 integer, parameter :: nsp = 8
 real, parameter :: gstat(nsp) = (/1.,2.,1.,1.,2.,1.,2.,1./)  ! statistical weights
 real, parameter :: amass(nsp) = (/2.,1.,1.,4.,4.,4.,0.,2./)  ! mass in atomic mass units (electrons set below)
 real    :: xion(4),xnu(nsp),mass(nsp),nq,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,sdeg
 integer :: i

 call get_xion(log10(d),T,Y,xion)
 !
 ! moles per gram of H2, H, H+, He, He+, He++, electrons and metals
 !
 xnu(1) = 0.5*X*(1. - xion(1))
 xnu(2) = X*max(xion(1) - xion(2),0.)
 xnu(3) = X*xion(2)
 xnu(4) = 0.25*Y*(1. - xion(3))
 xnu(5) = 0.25*Y*max(xion(3) - xion(4),0.)
 xnu(6) = 0.25*Y*xion(4)
 xnu(7) = X*xion(2) + 0.25*Y*(xion(3) + xion(4))
 xnu(8) = 0.5*(1. - X - Y)
 mass    = amass*real(atomic_mass_unit)
 mass(7) = real(mass_electron_cgs)

 s = 0.
 do i=1,nsp
    if (xnu(i) > tiny(0.)) then
       nq = real(2.*pi*mass(i)*kboltz/planckh**2*T)**1.5  ! quantum concentration
       s  = s + xnu(i)*(2.5 + log(gstat(i)*nq/(xnu(i)*d*real(avogadro))))
    endif
 enddo
 if (xnu(1) > tiny(0.)) s = s + xnu(1)*smol(log(T))
 s = s*real(Rg)
 if (.not.do_radiation) s = s + 4.*real(radconst)*T**3/(3.*d)

 call get_dense_matter_terms(d,T,X,Y,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,sdeg,need_derivs=.false.)
 s = s + sdeg

end function get_entropy_gasradrec

!-----------------------------------------------------------------------
!+
!  Solve for the temperature, and hence the specific internal energy
!  and pressure, from the density and entropy per unit mass.
!  Inputs and outputs in cgs units. T on input is the initial guess
!+
!-----------------------------------------------------------------------
subroutine calc_uPT_from_rhoS_gasradrec(rho,s,X,Y,u,p,T,ierr,do_radiation)
 real,    intent(in)    :: rho,s,X,Y
 real,    intent(inout) :: T
 real,    intent(out)   :: u,p
 integer, intent(out)   :: ierr
 logical, intent(in)    :: do_radiation
 real :: imu

 call solve_temperature(3,rho,X,Y,do_radiation,s,T,ierr)
 call calc_uP_from_rhoT_gasradrec(rho,T,X,Y,u,p,imu,do_radiation)

end subroutine calc_uPT_from_rhoS_gasradrec

!-----------------------------------------------------------------------
!+
!  Solve for the temperature giving either the specific energy
!  (itype=1) or the pressure (itype=2) at a given density, when
!  degeneracy is included, or the specific entropy (itype=3). All
!  increase monotonically with temperature, but the energy and pressure
!  are nearly independent of it when the electrons are degenerate, so
!  the root is bracketed and found by the Illinois variant of the false
!  position method in ln T. If the target is less than the value for
!  cold matter (at Tmin_degen) the minimum temperature is returned.
!  Returns ierr /= 0 if the root cannot be bracketed or the iterations
!  do not converge.
!  All in cgs units. T on input is used as the initial guess
!+
!-----------------------------------------------------------------------
subroutine solve_temperature(itype,d,X,Y,do_radiation,targetval,T,ierr)
 integer, intent(in)    :: itype
 real,    intent(in)    :: d,X,Y,targetval
 logical, intent(in)    :: do_radiation
 real,    intent(inout) :: T
 integer, intent(out)   :: ierr
 integer, parameter :: maxits = 200
 real,    parameter :: Tmax = 1.e15, xtol = 1.e-12
 real    :: xlo,xhi,flo,fhi,xnew,xold,fnew,fac,Tmin,tol
 integer :: its,iside

 ierr = 0
 Tmin = Tmin_degen
 tol  = residerr
 if (itype==3) tol = 1.e-14  ! entropy depends on temperature even when the electrons are degenerate
 !
 ! bracket the root, starting close to the initial guess as the temperature
 ! usually changes little between calls, and widening the search each time
 !
 if (.not.(T > Tmin .and. T < Tmax)) T = 1.e7
 xhi = log(T)
 fhi = temperature_residual(itype,d,xhi,X,Y,do_radiation,targetval)
 if (abs(fhi) < tol*abs(targetval)) return  ! initial guess is already the solution
 xlo = xhi
 flo = fhi
 fac = 1.e-3
 if (fhi < 0.) then
    do while (fhi < 0. .and. xhi < log(Tmax))
       xlo = xhi; flo = fhi
       xhi = xhi + fac
       fhi = temperature_residual(itype,d,xhi,X,Y,do_radiation,targetval)
       fac = 4.*fac
    enddo
    if (fhi < 0.) then
       ierr = 1
       return
    endif
 else
    do while (flo >= 0.)
       if (xlo <= log(Tmin)) then
          ! less than the value for cold matter: return the minimum temperature
          T = Tmin
          return
       endif
       xhi = xlo; fhi = flo
       xlo = max(xlo - fac,log(Tmin))
       flo = temperature_residual(itype,d,xlo,X,Y,do_radiation,targetval)
       fac = 4.*fac
    enddo
 endif
 !
 ! false position iterations
 !
 iside = 0
 xold = huge(xold)
 do its = 1,maxits
    xnew = (xlo*fhi - xhi*flo)/(fhi - flo)
    if (.not.(xnew > xlo .and. xnew < xhi)) xnew = 0.5*(xlo + xhi)
    fnew = temperature_residual(itype,d,xnew,X,Y,do_radiation,targetval)
    ! converged if the residual is small, or the estimate of the root has stopped changing
    if (abs(fnew) < tol*abs(targetval) .or. abs(xnew - xold) < xtol .or. xhi - xlo < xtol) exit
    xold = xnew
    if (fnew < 0.) then
       xlo = xnew; flo = fnew
       if (iside == -1) fhi = 0.5*fhi
       iside = -1
    else
       xhi = xnew; fhi = fnew
       if (iside == 1) flo = 0.5*flo
       iside = 1
    endif
 enddo
 T = exp(xnew)
 if (its > maxits) ierr = 2

end subroutine solve_temperature

!-----------------------------------------------------------------------
!+
!  difference between the specific energy (itype=1), pressure (itype=2)
!  or specific entropy (itype=3) at a given density and ln T, and a target value
!+
!-----------------------------------------------------------------------
real function temperature_residual(itype,d,lnT,X,Y,do_radiation,targetval) result(resid)
 integer, intent(in) :: itype
 real,    intent(in) :: d,lnT,X,Y,targetval
 logical, intent(in) :: do_radiation
 real :: eint,p,imu

 select case(itype)
 case(3)
    resid = get_entropy_gasradrec(d,exp(lnT),X,Y,do_radiation) - targetval
 case(1)
    call calc_uP_from_rhoT_gasradrec(d,exp(lnT),X,Y,eint,p,imu,do_radiation)
    resid = eint - targetval
 case default
    call calc_uP_from_rhoT_gasradrec(d,exp(lnT),X,Y,eint,p,imu,do_radiation)
    resid = p - targetval
 end select

end function temperature_residual

!-----------------------------------------------------------------------
!+
!  Pressure and specific energy of the electrons in excess of that of
!  an ideal gas, due to degeneracy, with derivatives with respect to
!  temperature and ln(density). All in cgs units.
!
!  Uses the fits to the Fermi-Dirac integrals for arbitrary degeneracy
!  and relativity by Eggleton, Faulkner & Flannery (1973), which are
!  accurate to about 0.1 per cent. The electron density, pressure and
!  energy are functions of temperature and a parameter f, related to
!  the degeneracy parameter psi by psi = ln f + 2(sqrt(1+f) - ln(1+sqrt(1+f))),
!  so f is found by iteration for the given electron density.
!
!  Electrons are assumed to come from fully ionised gas, which is the
!  case wherever they are degenerate. Where the gas is not degenerate the
!  terms returned here tend to zero, so the ionisation state of the
!  gas is as computed by the rest of the equation of state
!+
!-----------------------------------------------------------------------
pure subroutine get_degeneracy_terms(d,T,X,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,theta,dthetadlnd,dthetadlnT,sdeg)
 use physcon, only:pi,planckh,mass_electron_cgs,c,avogadro,kboltz
 real, intent(in)  :: d,T,X
 real, intent(out) :: pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd
 real, intent(out), optional :: theta,dthetadlnd,dthetadlnT  ! dln(n_e)/dpsi and its derivatives
 real, intent(out), optional :: sdeg                         ! entropy per unit mass
 real, parameter :: eps = 1.e-4
 real :: ne,nkt,crho,ct,lnf,dfit(3,3),dfit2(3,3)
 real :: f,wf,uf,g,re,ret,ref,pe,pet,pef,xe,ue,duedlnf,duedlnT,dlnfdlnT
 real :: th,dthdlnf,dthdlnT

 pdeg = 0.; edeg = 0.; dpdegdT = 0.; dedegdT = 0.; dpdegdlnd = 0.
 if (present(theta)) then
    theta = 1.; dthetadlnd = 0.; dthetadlnT = 0.
 endif
 if (present(sdeg)) sdeg = 0.
 if (.not.degeneracy) return

 ne   = d*real(avogadro)*0.5*(1. + X)                ! electrons per unit volume
 nkt  = ne*real(kboltz)*T
 crho = 8.*pi*real(mass_electron_cgs*c/planckh)**3   ! 8 pi / (Compton wavelength)^3
 ct   = real(kboltz/(mass_electron_cgs*c**2))
 !
 ! initial guess for f from the non-degenerate limit, where n_e is proportional to f.
 ! The terms are computed even where the electrons are very far from degenerate, since
 ! the energy of relativistic electrons differs from 3/2 kT whatever the degeneracy
 !
 lnf = log(ne/(crho*cfit(1,1,1)*(ct*T)**1.5))
 !
 ! solve n_e(f,T) = n_e for f
 !
 call solve_for_lnf(ne/crho,ct*T,lnf)
 f  = exp(lnf)
 wf = sqrt(1. + f)
 uf = f/(1. + f)
 g  = ct*T*wf
 call fermi_dirac_fit(f,ct*T,dfit)
 !
 ! density, pressure and internal energy functions (rho*, P* and U* in Eggleton et al. 1973)
 ! with their logarithmic derivatives with respect to T (at fixed f) and f (at fixed T)
 !
 re  = dfit(1,1)
 ret = dfit(2,1)
 ref = dfit(3,1)
 pe  = g*dfit(1,2)
 pet = dfit(2,2) + 1.
 pef = dfit(3,2) + 0.5*uf
 !
 ! pressure and energy per electron in units of kT, and the derivatives of
 ! the energy with respect to ln f and ln T
 !
 xe = pe/(re*ct*T)             ! P_e/(n_e k T)
 ue = g*dfit(1,3)/(re*ct*T)    ! U_e/(n_e k T)
 duedlnf  = ue*(dfit(3,3) + 0.5*uf - ref)
 duedlnT  = ue*(dfit(2,3) - ret)
 dlnfdlnT = -ret/ref  ! at fixed density
 !
 ! subtract the pressure and energy of an ideal gas of electrons
 !
 pdeg      = nkt*(xe - 1.)
 dpdegdT   = nkt/T*(xe*(pet + pef*dlnfdlnT) - 1.)
 dpdegdlnd = nkt*(xe*pef/ref - 1.)
 edeg      = nkt/d*(ue - 1.5)
 ! as for the entropy, where we subtract the Sackur-Tetrode entropy of an ideal gas of electrons
 if (present(sdeg)) sdeg = get_electron_entropy(d,T,X) - ne*real(kboltz)/d* &
                           (2.5 + log(2.*real(2.*pi*mass_electron_cgs*kboltz/planckh**2*T)**1.5/ne))
 dedegdT   = nkt/(d*T)*(ue + duedlnT + duedlnf*dlnfdlnT - 1.5)
 !
 ! theta = dln(n_e)/dpsi, which is 1 for non-degenerate electrons and tends to zero when
 ! they are degenerate: measures how well the electrons can screen the charge of the ions.
 ! Derivatives are found by finite differences of the fit
 !
 if (present(theta)) then
    th = ref/wf
    call fermi_dirac_fit(f*(1. + eps),ct*T,dfit2)
    dthdlnf = (dfit2(3,1)/sqrt(1. + f*(1. + eps)) - th)/eps
    call fermi_dirac_fit(f,ct*T*(1. + eps),dfit2)
    dthdlnT = (dfit2(3,1)/wf - th)/eps
    theta      = th
    dthetadlnd = dthdlnf/ref
    dthetadlnT = dthdlnT + dthdlnf*dlnfdlnT
 endif

end subroutine get_degeneracy_terms

!-----------------------------------------------------------------------
!+
!  Solve rho*(f,T) = n_e/crho for the parameter f of the fits to the
!  Fermi-Dirac integrals, by Newton-Raphson iteration in ln f, where
!  tkt = kT/(m_e c^2). Initial guess for ln f is required on input
!+
!-----------------------------------------------------------------------
pure subroutine solve_for_lnf(rhostar,tkt,lnf)
 real, intent(in)    :: rhostar,tkt
 real, intent(inout) :: lnf
 integer, parameter :: maxits = 50
 real,    parameter :: lnf_max = 80., tol = 1.e-14
 real    :: dlnf,dfit(3,3)
 integer :: its

 lnf = min(lnf,lnf_max)
 do its = 1,maxits
    call fermi_dirac_fit(exp(lnf),tkt,dfit)
    dlnf = (log(dfit(1,1)) - log(rhostar))/dfit(3,1)
    lnf  = min(lnf - dlnf,lnf_max)
    if (abs(dlnf) < tol) exit
 enddo

end subroutine solve_for_lnf

!-----------------------------------------------------------------------
!+
!  Entropy per unit mass of the electrons [erg/g/K] for arbitrary
!  degeneracy and relativity, from the fits of Eggleton, Faulkner &
!  Flannery (1973), assuming fully ionised gas. Input in cgs units.
!
!  The entropy per electron is s/k = (U + P)/(n_e kT) - psi. Both terms
!  are of order psi when the electrons are degenerate, while s/k is of
!  order 1/psi, so the difference is taken analytically (Pols et al. 1995):
!
!    s/k = sqrt(1+f) sum[(U_mn + P_mn - 2 rho_mn) f^m g^n]/sum[rho_mn f^m g^n]
!        + ln[(1 + sqrt(1+f))^2/f]
!
!  where U_mn, P_mn and rho_mn are the coefficients of the fits. The
!  terms in f^3 of the first sum cancel exactly, so that s tends to zero
!  for completely degenerate electrons
!+
!-----------------------------------------------------------------------
pure real function get_electron_entropy(d,T,X) result(s)
 use physcon, only:pi,planckh,mass_electron_cgs,c,avogadro,kboltz
 real, intent(in) :: d,T,X
 integer, parameter :: nc = 4
 real    :: ne,crho,ct,lnf,f,wf,g,gp,term,sr,sq
 integer :: j,k

 ne   = d*real(avogadro)*0.5*(1. + X)                ! electrons per unit volume
 crho = 8.*pi*real(mass_electron_cgs*c/planckh)**3   ! 8 pi / (Compton wavelength)^3
 ct   = real(kboltz/(mass_electron_cgs*c**2))

 lnf = log(ne/(crho*cfit(1,1,1)*(ct*T)**1.5))  ! non-degenerate limit as initial guess
 call solve_for_lnf(ne/crho,ct*T,lnf)
 f  = exp(lnf)
 wf = sqrt(1. + f)
 g  = ct*T*wf

 sr = 0.; sq = 0.
 gp = 1.
 do j=1,nc
    term = gp
    do k=1,nc
       sr = sr + cfit(k,j,1)*term
       if (k < nc) sq = sq + (cfit(k,j,3) + cfit(k,j,2) - 2.*cfit(k,j,1))*term
       term = term*f
    enddo
    gp = gp*g
 enddo
 s = ne*real(kboltz)/d*(wf*sq/sr + log((1. + wf)**2/f))

end function get_electron_entropy

!-----------------------------------------------------------------------
!+
!  Pressure and specific energy due to Coulomb interactions between
!  the ions and electrons of a fully ionised gas, with derivatives with
!  respect to temperature and ln(density). All in cgs units.
!
!  Uses the fit of Pols et al. (1995) to the free energy per ion,
!
!    F = -kT a1 Gamma/[(a1 sqrt(3/Gamma))^(1/a2) + (Gamma/(Gamma + a3))^(1/a2)]^a2
!
!  which reproduces the Debye-Huckel limit at small Gamma and the ion sphere
!  limit at large Gamma. Here Gamma is the plasma interaction parameter,
!  including screening by the electrons to the extent that they are not
!  degenerate (via theta, see get_degeneracy_terms). The ions are treated
!  as a single species with the mean charge of the mixture. Derivatives
!  neglect the variation of the logarithmic derivatives of Gamma.
!
!  Assumes the gas is fully ionised, so is switched on smoothly with density
!  between 1 and 10 g/cm^3, below which the corrections are small in stellar
!  interiors. The switch does not depend on temperature, so that the energy
!  increases monotonically with temperature at a given density. The switch
!  multiplies the free energy, so its derivative with density contributes
!  to the pressure, as required for thermodynamic consistency
!+
!-----------------------------------------------------------------------
pure subroutine get_coulomb_terms(d,T,X,Y,theta,dthetadlnd,dthetadlnT,pc,ec,dpcdT,decdT,dpcdlnd,sc)
 use physcon, only:pi,avogadro,kboltz,qe
 real, intent(in)  :: d,T,X,Y,theta,dthetadlnd,dthetadlnT
 real, intent(out) :: pc,ec,dpcdT,decdT,dpcdlnd
 real, intent(out), optional :: sc  ! entropy per unit mass
 real, parameter :: a1 = 0.89752, a2 = 0.768, a3 = 0.208
 real :: ne_on_ni,ni,nikt,thc,gam,bb,ee,be,eeg,beg,begg,phi,geg,phig,phigg,gamr,gamt
 real :: xc,wion,dwdlnd,d2wdlnd2,p0,a0

 pc = 0.; ec = 0.; dpcdT = 0.; decdT = 0.; dpcdlnd = 0.
 if (present(sc)) sc = 0.
 !
 ! switch on smoothly with density
 !
 xc   = min(max(log10(d/rho_coulomb_min),0.),1.)
 wion = smoothstep(xc)
 if (.not.degeneracy .or. wion <= 0.) return
 dwdlnd   = 6.*xc*(1. - xc)/log(10.)
 d2wdlnd2 = 0.
 if (xc < 1.) d2wdlnd2 = 6.*(1. - 2.*xc)/log(10.)**2
 !
 ! number of ions, and of electrons per ion, for fully ionised gas
 ! with 1/mu = 2X + 3/4 Y + 1/2 Z, of which (1 + X)/2 are electrons
 !
 ni = 2.*X + 0.75*Y + 0.5*(1. - X - Y) - 0.5*(1. + X)
 if (ni <= 0.) return
 ne_on_ni = 0.5*(1. + X)/ni
 ni   = d*real(avogadro)*ni
 nikt = ni*real(kboltz)*T
 !
 ! plasma interaction parameter
 !
 thc = theta + ne_on_ni
 gam = real(qe**2/kboltz)/T*(4.*pi*ni/3.)**(1./3.)*ne_on_ni*thc
 gamr = 1./3. + dthetadlnd/thc  ! dln(Gamma)/dln(rho)
 gamt = -1. + dthetadlnT/thc    ! dln(Gamma)/dln(T)
 !
 ! free energy per ion in units of -kT, with first and second derivatives with respect to ln(Gamma)
 !
 bb    = (a1*sqrt(3./gam))**(1./a2)
 ee    = (gam/(gam + a3))**(1./a2)
 be    = ee + bb
 eeg   = a3/(gam + a3)
 beg   = (eeg*ee - 0.5*bb)/be
 begg  = (eeg*eeg*(1. - gam*a2/a3)*ee + 0.25*bb)/be
 phi   = a1*gam/be**a2
 geg   = 1. - beg
 phig  = phi*geg
 phigg = phi*(geg*geg + (beg*beg - begg)/a2)
 !
 ! pressure and energy from the derivatives of the free energy with density and temperature
 !
 a0      = -nikt*phi        ! free energy per unit volume
 p0      = -nikt*phig*gamr  ! pressure without the switch
 pc      =  wion*p0 + dwdlnd*a0
 ec      =  wion*nikt/d*phig*gamt
 dpcdT   = (wion*p0*(1. + phigg/phig*gamt) + dwdlnd*a0*(1. + phig/phi*gamt))/T
 decdT   = ec/T*(1. + phigg/phig*gamt)
 dpcdlnd = wion*p0*(1. + phigg/phig*gamr) + dwdlnd*(a0 + 2.*p0) + d2wdlnd2*a0
 if (present(sc)) sc = wion*nikt/(d*T)*(phi + phig*gamt)  ! minus the derivative of the free energy with T

end subroutine get_coulomb_terms

!-----------------------------------------------------------------------
!+
!  smooth step function from 0 at x <= 0 to 1 at x >= 1
!+
!-----------------------------------------------------------------------
pure real function smoothstep(x)
 real, intent(in) :: x
 real :: xc

 xc = min(max(x,0.),1.)
 smoothstep = xc*xc*(3. - 2.*xc)

end function smoothstep

!-----------------------------------------------------------------------
!+
!  Corrections to the pressure and specific energy of an ideal gas
!  of ions and electrons in dense matter: degeneracy of the electrons
!  and Coulomb interactions, with derivatives with respect to
!  temperature and ln(density). All in cgs units.
!
!  The corrections assume fully ionised gas, so they are only computed
!  above the temperature Tmin_dense at which hydrogen and helium are
!  fully ionised. Below this the free energy is continued linearly in
!  temperature, F(rho,T) = F(rho,T0) - s(rho,T0) (T - T0), meaning that
!  the energy and entropy are held at their values at T0 and the pressure
!  is P(rho,T0) + dP/dT (T - T0). This keeps the pressure, energy and
!  entropy continuous and thermodynamically consistent, and matter that
!  is already degenerate keeps its pressure as it cools
!+
!-----------------------------------------------------------------------
pure subroutine get_dense_matter_terms(d,T,X,Y,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,sdeg,need_derivs)
 real, intent(in)  :: d,T,X,Y
 real, intent(out) :: pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd
 real,    intent(out), optional :: sdeg         ! correction to the entropy per unit mass
 logical, intent(in),  optional :: need_derivs  ! false if only the pressure, energy and entropy are needed
 real, parameter :: eps = 1.e-3
 real :: p2,e2,dpdT2,dpdT3,dedT2,dpdlnd2
 logical :: derivs

 if (.not.degeneracy) then
    pdeg = 0.; edeg = 0.; dpdegdT = 0.; dedegdT = 0.; dpdegdlnd = 0.
    if (present(sdeg)) sdeg = 0.
    return
 endif

 derivs = .true.
 if (present(need_derivs)) derivs = need_derivs

 ! the pressure below Tmin_dense needs dP/dT at Tmin_dense
 call get_dense_matter_terms_hot(d,max(T,Tmin_dense),X,Y,(derivs .or. T < Tmin_dense),&
                                 pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,sdeg)
 if (T < Tmin_dense) then
    pdeg    = pdeg + dpdegdT*(T - Tmin_dense)
    dedegdT = 0.
    if (derivs) then
       ! derivative of dP/dT with respect to ln(density) by central difference
       call get_dense_matter_terms_hot(d*(1. + eps),Tmin_dense,X,Y,.true.,p2,e2,dpdT2,dedT2,dpdlnd2)
       call get_dense_matter_terms_hot(d*(1. - eps),Tmin_dense,X,Y,.true.,p2,e2,dpdT3,dedT2,dpdlnd2)
       dpdegdlnd = dpdegdlnd + (dpdT2 - dpdT3)/(2.*eps)*(T - Tmin_dense)
    endif
 endif

end subroutine get_dense_matter_terms

!-----------------------------------------------------------------------
!+
!  as above, but for fully ionised gas (T > Tmin_dense). The derivatives
!  of the Coulomb terms are only accurate if derivs is true
!+
!-----------------------------------------------------------------------
pure subroutine get_dense_matter_terms_hot(d,T,X,Y,derivs,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,sdeg)
 real,    intent(in)  :: d,T,X,Y
 logical, intent(in)  :: derivs
 real, intent(out) :: pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd
 real, intent(out), optional :: sdeg  ! correction to the entropy per unit mass
 real, parameter :: eps = 1.e-4
 real :: theta,dthetadlnd,dthetadlnT,pc,ec,dpcdT,decdT,dpcdlnd,sc
 real :: theta2,dtheta2dlnd,dtheta2dlnT,pc2,ec2,pc3,ec3,dum(5)

 if (d <= rho_coulomb_min) then  ! Coulomb terms are switched off
    call get_degeneracy_terms(d,T,X,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,sdeg=sdeg)
    return
 endif
 call get_degeneracy_terms(d,T,X,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,theta,dthetadlnd,dthetadlnT,sdeg)
 call get_coulomb_terms(d,T,X,Y,theta,dthetadlnd,dthetadlnT,pc,ec,dpcdT,decdT,dpcdlnd,sc)
 !
 ! derivatives of the Coulomb terms by central differences, since those returned above
 ! neglect the second derivatives of theta, which matter for partially degenerate electrons
 !
 if (derivs) then
    call get_degeneracy_terms(d,T*(1. + eps),X,dum(1),dum(2),dum(3),dum(4),dum(5),theta2,dtheta2dlnd,dtheta2dlnT)
    call get_coulomb_terms(d,T*(1. + eps),X,Y,theta2,dtheta2dlnd,dtheta2dlnT,pc2,ec2,dum(1),dum(2),dum(3))
    call get_degeneracy_terms(d,T*(1. - eps),X,dum(1),dum(2),dum(3),dum(4),dum(5),theta2,dtheta2dlnd,dtheta2dlnT)
    call get_coulomb_terms(d,T*(1. - eps),X,Y,theta2,dtheta2dlnd,dtheta2dlnT,pc3,ec3,dum(1),dum(2),dum(3))
    dpcdT = (pc2 - pc3)/(2.*eps*T)
    decdT = (ec2 - ec3)/(2.*eps*T)
    call get_degeneracy_terms(d*(1. + eps),T,X,dum(1),dum(2),dum(3),dum(4),dum(5),theta2,dtheta2dlnd,dtheta2dlnT)
    call get_coulomb_terms(d*(1. + eps),T,X,Y,theta2,dtheta2dlnd,dtheta2dlnT,pc2,ec2,dum(1),dum(2),dum(3))
    call get_degeneracy_terms(d*(1. - eps),T,X,dum(1),dum(2),dum(3),dum(4),dum(5),theta2,dtheta2dlnd,dtheta2dlnT)
    call get_coulomb_terms(d*(1. - eps),T,X,Y,theta2,dtheta2dlnd,dtheta2dlnT,pc3,ec3,dum(1),dum(2),dum(3))
    dpcdlnd = (pc2 - pc3)/(2.*eps)
 endif
 if (present(sdeg)) sdeg = sdeg + sc
 pdeg      = pdeg + pc
 edeg      = edeg + ec
 dpdegdT   = dpdegdT + dpcdT
 dedegdT   = dedegdT + decdT
 dpdegdlnd = dpdegdlnd + dpcdlnd

end subroutine get_dense_matter_terms_hot

!-----------------------------------------------------------------------
!+
!  Fits to the Fermi-Dirac integrals by Eggleton, Faulkner & Flannery
!  (1973, A&A 23, 325): returns dfit(1,i), the functions rho*, P*/g
!  and U*/g for i=1,2,3, with dfit(2,i) and dfit(3,i) their logarithmic
!  derivatives with respect to temperature (at fixed f) and to f
!  (at fixed temperature). Here tkt = kT/(m_e c^2) and g = tkt*sqrt(1+f)
!+
!-----------------------------------------------------------------------
pure subroutine fermi_dirac_fit(f,tkt,dfit)
 real, intent(in)  :: f,tkt
 real, intent(out) :: dfit(3,3)
 integer, parameter :: nc = 4
 real    :: g,vf,vg,uf,ug,fdf,term,s,sg,sf,fp(nc),gp(nc)
 integer :: i,j,k

 g   = tkt*sqrt(1. + f)
 fp(1) = 1.; gp(1) = 1.
 do k=2,nc
    fp(k) = fp(k-1)*f
    gp(k) = gp(k-1)*g
 enddo
 vf  = 1./(1. + f)
 vg  = 1./(1. + g)
 uf  = f*vf
 ug  = g*vg
 fdf = uf*(g*g + g)*sqrt(g*g + g)*(vf*vg)**(nc-1)
 do i=1,3
    s = 0.; sg = 0.; sf = 0.
    do j=1,nc
       do k=1,nc
          term = cfit(k,j,i)*gp(j)*fp(k)
          s  = s  + term
          sg = sg + (j-1)*term
          sf = sf + (k-1)*term
       enddo
    enddo
    dfit(1,i) = fdf*s
    dfit(2,i) = sg/s + 1.5 + (2.5 - nc)*ug
    dfit(3,i) = sf/s + 1. + (0.5*dfit(2,i) - nc)*uf
 enddo

end subroutine fermi_dirac_fit

!-----------------------------------------------------------------------
!+
!  Initialise eos by setting ionisation energy array according to
!  irecomb option
!+
!-----------------------------------------------------------------------
subroutine init_eos_gasradrec(ierr)
 use ionization_mod, only:ionization_setup,eion
 integer, intent(out) :: ierr

 ierr = 0
 call ionization_setup
 if (irecomb == 1) then
    eion(1) = 0.  ! H and He recombination only (no recombination to H2)
 elseif (irecomb == 2) then
    eion(1:2) = 0.  ! He recombination only
 elseif (irecomb == 3) then
    eion(1:4) = 0.  ! No recombination energy
 elseif (irecomb < 0 .or. irecomb > 3) then
    ierr = 1
 endif
 write(*,'(1x,a,i1,a)') 'Initialising gas+rad+rec EoS (irecomb = ',irecomb,')'

end subroutine init_eos_gasradrec

!----------------------------------------------------------------
!+
!  print eos information
!+
!----------------------------------------------------------------
subroutine eos_info_gasradrec(iprint)
 integer, intent(in) :: iprint

 write(iprint,"(/,a,i1)") ' Gas+rad+rec EoS: irecomb = ',irecomb
 if (degeneracy) write(iprint,"(a)") ' Including degenerate electrons and Coulomb interactions'

end subroutine eos_info_gasradrec

!-----------------------------------------------------------------------
!+
!  reads equation of state options from the input file
!+
!-----------------------------------------------------------------------
subroutine read_options_eos_gasradrec(db,nerr)
 use infile_utils, only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

 call read_inopt(irecomb,'irecomb',db,errcount=nerr,min=0,max=3)
 call read_inopt(degeneracy,'degeneracy',db,default=.false.)

end subroutine read_options_eos_gasradrec

!-----------------------------------------------------------------------
!+
!  writes equation of state options to the input file
!+
!-----------------------------------------------------------------------
subroutine write_options_eos_gasradrec(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 call write_inopt(irecomb,'irecomb','recombination energy to include. 0=H2+H+He, 1=H+He, 2=He, 3=none',iunit)
 call write_inopt(degeneracy,'degeneracy','include degenerate electrons and Coulomb interactions',iunit)

end subroutine write_options_eos_gasradrec

end module eos_gasradrec
