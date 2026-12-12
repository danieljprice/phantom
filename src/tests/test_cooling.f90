!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testcooling
!
! Unit tests of the cooling module
!
! :References:
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: chem, cooling, cooling_ism, cooling_solver, eos, io, options, part,
!   physcon, testutils, units
!
 use testutils, only:checkval,update_test_scores
 use io,        only:id,master
 implicit none
 public :: test_cooling, test_cooling_rate, test_cooling_solver

 private

contains

!--------------------------------------------
!+
!  Various tests of the cooling module
!+
!--------------------------------------------
subroutine test_cooling(ntests,npass)
 use physcon, only:solarm,kpc
 use units,   only:set_units
 integer, intent(inout) :: ntests,npass
 !integer :: nfailed(10),ierr,iregime

 if (id==master) write(*,"(/,a)") '--> TESTING COOLING MODULE'

 call set_units(mass=1e7*solarm,dist=kpc,G=1.d0)

 !call test_cooling_rate(ntests,npass)
 call test_cooling_solver(ntests,npass)

 if (id==master) write(*,"(/,a)") '<-- COOLING TEST COMPLETE'

end subroutine test_cooling

!-----------------------------------------------------------------------
!+
!  Test the cooling library solvers against analytic solutions, for
!  both an ideal gas and the gas+radiation+recombination equation of
!  state, where cooling through the hydrogen recombination zone releases
!  latent heat. For constant Q the backward Euler update is exact, so
!  u^{n+1} = u^n + Q dt regardless of the equation of state
!+
!-----------------------------------------------------------------------
subroutine test_cooling_solver(ntests,npass)
 use cooling,        only:energ_cooling,apply_ufloor,Tfloor
 use cooling_solver, only:excitation_HI,icool_method,init_cooling_solver
 use eos,            only:ieos,gamma,gmw,icooling,init_eos,get_u_from_rhoT,get_temperature_from_u,use_var_comp
 use part,           only:eos_vars,imu,iX,iZ
 use physcon,        only:solarm,solarr,Rg
 use units,          only:set_units,unit_density,unit_ergg,utime
 integer, intent(inout) :: ntests,npass
 integer :: nfail(13),imethod,ierr,nfloor,ieos_prev,icooling_prev,iexcite_prev,imethod_prev
 real    :: gamma_prev,gmw_prev,rho,T0,T1,u0,u1,Q,dt,dudt,k,unew,Tnew
 real, parameter :: Xvar = 0.5, Zvar = 0.02  ! composition of a particle, when variable
 logical :: use_var_comp_prev
 real(kind=4), parameter :: divv = 0.
 real, parameter :: tol(0:2) = [1.e-5,1.e-8,1.e-8]  ! implicit solver converges to 1e-6

 if (id==master) write(*,"(/,a)") '--> testing cooling solvers'

 ieos_prev = ieos; icooling_prev = icooling; gamma_prev = gamma; gmw_prev = gmw
 use_var_comp_prev = use_var_comp
 iexcite_prev = excitation_HI; imethod_prev = icool_method
 nfail = 0

 call set_units(mass=solarm,dist=solarr,G=1.d0)
 icooling = 1
 excitation_HI = 99   ! analytic cooling functions, selected by K2
 call init_cooling_solver(ierr)
 gamma = 5./3.
 gmw   = 0.6
 rho   = 1.e-9/unit_density
 Q     = -1.e13/(unit_ergg/utime)   ! constant cooling rate for K2=0

 ! ideal gas: constant Q, implicit, explicit and exact solvers
 ieos = 2
 call init_eos(ieos,ierr)
 T0 = 1.e4
 u0 = get_u_from_rhoT(rho,T0,gmw,ieos)
 dt = -0.5*u0/Q
 do imethod=0,2
    icool_method = imethod
    call energ_cooling(0.,0.,0.,u0,rho,dt,divv,dudt,K2_in=0.)
    call checkval(u0+dudt*dt,0.5*u0,tol(imethod),nfail(1+imethod),'ideal gas, Q=const')
 enddo

 ! ideal gas: Q = -1e7 T, i.e. du/dt = -k u, with dt = 1/k
 k  = 1.e7*(gamma-1.)*gmw/Rg*utime
 dt = 1./k
 icool_method = 0
 call energ_cooling(0.,0.,0.,u0,rho,dt,divv,dudt,K2_in=1.)
 call checkval(u0+dudt*dt,0.5*u0,tol(0),nfail(4),'ideal gas, Q=-aT, implicit')
 icool_method = 2
 call energ_cooling(0.,0.,0.,u0,rho,dt,divv,dudt,K2_in=1.)
 call checkval(u0+dudt*dt,exp(-1.)*u0,1.e-8,nfail(5),'ideal gas, Q=-aT, exact')

 ! gas+radiation+recombination: one step from ionised to neutral hydrogen with constant Q;
 ! the exact solver is not valid here, so should fall back to implicit
 ieos = 20
 call init_eos(ieos,ierr)
 T0 = 3.e4
 T1 = 3.e3
 u0 = get_u_from_rhoT(rho,T0,gmw,ieos)
 u1 = get_u_from_rhoT(rho,T1,gmw,ieos)
 dt = (u1-u0)/Q
 do imethod=0,2,2
    icool_method = imethod
    call energ_cooling(0.,0.,0.,u0,rho,dt,divv,dudt,K2_in=0.)
    unew = u0 + dudt*dt
    Tnew = get_temperature_from_u(ieos,0.,0.,0.,rho,unew)
    call checkval(unew,u1,tol(0),nfail(6+imethod),'gasradrec, Q=const, u')
    call checkval(Tnew,T1,tol(0),nfail(7+imethod),'gasradrec, Q=const, T')
 enddo

 ! gas+radiation+recombination with Q = -1e7 T over one cooling time: the update
 ! should satisfy the backward Euler equation u1 = u0 + Q(T(u1)) dt
 icool_method = 0
 dt = u0/(1.e7*T0/(unit_ergg/utime))
 call energ_cooling(0.,0.,0.,u0,rho,dt,divv,dudt,K2_in=1.)
 unew = u0 + dudt*dt
 Tnew = get_temperature_from_u(ieos,0.,0.,0.,rho,unew)
 call checkval(unew,real(u0-1.e7*Tnew/(unit_ergg/utime)*dt),tol(0),nfail(10),'gasradrec, Q=-aT, implicit')

 ! temperature floor with gas+radiation+recombination: u below the floor is reset to u(rho,Tfloor)
 Tfloor = 1.e3
 nfloor = 0
 eos_vars(imu,1) = gmw
 unew = 0.5*get_u_from_rhoT(rho,Tfloor,gmw,ieos)
 call apply_ufloor(unew,rho,gmw,Xvar,Zvar,nfloor)
 Tnew = get_temperature_from_u(ieos,0.,0.,0.,rho,unew)
 call checkval(Tnew,Tfloor,tol(0),nfail(11),'gasradrec, temperature floor')

 ! as above but with variable composition: cooling and the floor should use the
 ! composition of the particle rather than the global one
 use_var_comp = .true.
 eos_vars(iX,1) = Xvar
 eos_vars(iZ,1) = Zvar
 u0 = get_u_from_rhoT(rho,T0,gmw,ieos,X=Xvar,Z=Zvar)
 u1 = get_u_from_rhoT(rho,T1,gmw,ieos,X=Xvar,Z=Zvar)
 dt = (u1-u0)/Q
 call energ_cooling(0.,0.,0.,u0,rho,dt,divv,dudt,K2_in=0.,X_local=Xvar,Z_local=Zvar)
 call checkval(u0+dudt*dt,u1,tol(0),nfail(12),'gasradrec, Q=const, variable composition')
 unew = 0.5*get_u_from_rhoT(rho,Tfloor,gmw,ieos,X=Xvar,Z=Zvar)
 call apply_ufloor(unew,rho,gmw,Xvar,Zvar,nfloor)
 Tnew = get_temperature_from_u(ieos,0.,0.,0.,rho,unew,Xi=Xvar,Zi=Zvar)
 call checkval(Tnew,Tfloor,tol(0),nfail(13),'gasradrec, temperature floor, variable composition')
 Tfloor = 0.

 call update_test_scores(ntests,nfail,npass)

 ieos = ieos_prev; icooling = icooling_prev; gamma = gamma_prev; gmw = gmw_prev
 excitation_HI = iexcite_prev; icool_method = imethod_prev
 use_var_comp = use_var_comp_prev
 call init_eos(ieos,ierr)

end subroutine test_cooling_solver

!--------------------------------------------
!+
!  Check that cooling function is continuous
!+
!--------------------------------------------
subroutine test_cooling_rate(ntests,npass)
 use cooling_ism, only:nrates,dphot0,init_cooling_ism,energ_cooling_ism,dphotflag,&
       abundsi,abundo,abunde,abundc,nabn
 !use cooling,     only:energ_cooling
 use cooling_solver, only:excitation_HI,icool_method
 use chem,        only:update_abundances,init_chem,get_dphot
 use part,        only:nabundances,iHI
 use physcon,     only:Rg,mass_proton_cgs
 use units,       only:unit_ergg,unit_density,udist,utime
 use options,     only:icooling
 use eos,         only:gamma,gmw
 real :: abundance(nabundances)
 !real :: ratesq(nrates)
 integer, intent(inout) :: ntests,npass
 integer, parameter :: nt = 400
 real :: logtmin,logtmax,logt,dlogt,t,crate
 real :: tempiso,ndens,xi,yi,zi,gmwvar,rhoi,ui,dt
 real :: h2ratio,dudti,dphot
 real(kind=4) :: divv_cgs
 integer :: i,ichem,iunit
 real    :: abundi(nabn)

 if (id==master) write(*,"(/,a)") '--> testing cooling_ism rate'

 logtmax = log10(1.e8)
 logtmin = log10(1.e0)
 abundance(:)   = 0.
 abundance(iHI) = 1.  ! assume all atomic hydrogen initially
 ichem = 0 ! don't do chemistry
 xi = 0.
 yi = 0.
 zi = 0.
 dt = 0.1
 rhoi = 2.3e-24/unit_density
 h2ratio = 0.
 gmwvar=1.4/1.1
 gmw = gmwvar
 gamma = 5./3.
 ndens = rhoi*unit_density/(gmwvar*mass_proton_cgs)
 print*,' rho = ',rhoi, ' ndens = ',ndens
 call init_chem()
 call init_cooling_ism()

 icooling = 1      ! use cooling solver
 excitation_HI = 1 ! H1 cooling
 icool_method = 1  ! explicit

 open(newunit=iunit,file='cooltable.txt',status='replace')
 write(iunit,"(a)") '#   T   \Lambda_E(T) erg s^{-1} cm^3   \Lambda erg s^{-1} cm^{-3}'
 dlogt = (logtmax - logtmin)/real(nt)
 divv_cgs = 0.
 do i=1,nt
    dudti = 0.
    logt = logtmin + (i-1)*dlogt
    t = 10**logt
    ui = 1.5*t*(Rg/gmwvar)/unit_ergg
    dphot = get_dphot(dphotflag,dphot0,xi,yi,zi)
    call update_abundances(ui,rhoi,abundance,nabundances,dphot,dt,abundi,nabn,gmwvar,abundc,abunde,abundo,abundsi)
    call energ_cooling_ism(ui,rhoi,divv_cgs,gmwvar,abundi,dudti)
    !print*,'t = ',t,' u = ',ui
    !call energ_cooling(xi,yi,zi,ui,dudti,rhoi,0.)

!call cool_func(tempiso,ndens,dlq,divv_cgs,abund,crate,ratesq)
    ndens = (rhoi*unit_density/mass_proton_cgs)*5.d0/7.d0
    crate = dudti*udist**2/utime**3*(rhoi*unit_density)
    if (abs(logt-7.) < dlogt) then
       print "(a,9(es10.3,1x))",' abundances= ',abundance(:)
       print*,'T = ',t,' Tiso = ',tempiso,' n = ',ndens,' cm^-3',&
       ' Lam = ',crate/ndens**2
    endif
    write(iunit,*) t,crate/ndens**2,crate
 enddo
 close(iunit)

end subroutine test_cooling_rate

end module testcooling
