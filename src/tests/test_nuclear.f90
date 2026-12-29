!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testnuclear
!
! Unit tests of the nuclear burning module
!
! :References:
!   Cyburt et al. (2010), ApJS 189, 240 (REACLIB reaction rates)
!   Timmes (1999), ApJS 124, 241 (aprox8 network used as a benchmark)
!   Kippenhahn, Weigert & Weiss (2012), Stellar Structure and Evolution,
!     chapter 18 (temperature sensitivity of hydrogen and helium burning)
!   Clayton (1983), Principles of Stellar Evolution and Nucleosynthesis,
!     chapter 4 (non-resonant reaction rates)
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: eos, io, nuclear_burning, nuclear_network, options, part,
!   physcon, testutils
!
 use testutils, only:checkval,update_test_scores
 use io,        only:id,master
 implicit none
 public :: test_nuclear

 private

contains

!--------------------------------------------
!+
!  Various tests of the nuclear burning module
!+
!--------------------------------------------
subroutine test_nuclear(ntests,npass)
 integer, intent(inout) :: ntests,npass

 if (id==master) write(*,"(/,a)") '--> TESTING NUCLEAR BURNING MODULE'

 call test_benchmark(ntests,npass)
 call test_temperature_sensitivity(ntests,npass)
 call test_pp_cno_transition(ntests,npass)
 call test_helium_burn(ntests,npass)
 call test_hydrogen_burn(ntests,npass)
 call test_reaction_energies(ntests,npass)
 call test_composition(ntests,npass)
 call test_can_burn(ntests,npass)
 call test_missing(ntests,npass)

 if (id==master) write(*,"(/,a)") '<-- NUCLEAR BURNING TEST COMPLETE'

end subroutine test_nuclear

!--------------------------------------------
!+
!  Check the energy generation rate against values computed with the
!  aprox8 network of F.X. Timmes (cococubed.com) for the same density,
!  temperature and composition. The two networks use different sources
!  for the reaction rates and for screening, and aprox8 does not subtract
!  the energy of the neutrinos, so agreement is expected to within 10%.
!  The alpha captures on n14 and o16 are not compared, since the rates
!  have been revised downwards by more than this since those in aprox8
!+
!--------------------------------------------
subroutine test_benchmark(ntests,npass)
 use nuclear_burning, only:get_enuc,nspecies
 use nuclear_network, only:ih1,ihe3,ihe4,ic12,in14,io16
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(7)
 real :: xmass(nspecies)
 real, parameter :: tol = 0.1

 if (id==master) write(*,"(/,a)") '--> testing energy generation rate against aprox8 network'
 nfailed = 0
 xmass = 0.
 xmass(ih1) = 0.7; xmass(ihe4) = 0.28; xmass(ic12) = 0.0005; xmass(in14) = 0.012; xmass(io16) = 0.0075
 call checkval(get_enuc(25.,5.5e7,xmass),5.96303e8,tol,nfailed(1),'CNO cycle at T=5.5e7 K')
 call checkval(get_enuc(10.,3.0e7,xmass),7.96107e4,tol,nfailed(2),'CNO cycle at T=3.0e7 K')

 xmass = 0.
 xmass(ih1) = 0.7; xmass(ihe3) = 3.e-5; xmass(ihe4) = 0.29997
 call checkval(get_enuc(100.,1.5e7,xmass),3.50797e1,tol,nfailed(3),'pp chain at T=1.5e7 K')

 xmass = 0.
 xmass(ihe4) = 1.
 call checkval(get_enuc(1.4e4,1.43e8,xmass),1.83405e6,tol,nfailed(4),'triple alpha at T=1.43e8 K')
 call checkval(get_enuc(1.e5,2.0e8,xmass),2.55999e11,tol,nfailed(5),'triple alpha at T=2.0e8 K')

 xmass = 0.
 xmass(ihe4) = 0.4; xmass(ic12) = 0.5; xmass(io16) = 0.1
 call checkval(get_enuc(1.4e4,1.43e8,xmass),1.36001e5,tol,nfailed(6),'helium burning shell')

 xmass = 0.
 xmass(ic12) = 1.
 call checkval(get_enuc(1.e6,8.0e8,xmass),1.89103e9,tol,nfailed(7),'carbon burning at T=8e8 K')
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_benchmark

!--------------------------------------------
!+
!  Check the temperature sensitivity of the energy generation rate,
!  nu = dln(eps)/dln(T), against the standard analytic results:
!
!  non-resonant reactions (p + p and the CNO cycle, limited by n14 + p):
!     nu = (tau - 2)/3, where tau = 3 (E_G/4kT)^(1/3) and
!     E_G = 2 m_r c^2 (pi alpha Z_1 Z_2)^2 is the Gamow energy
!     giving nu = 3.9 at 1.5e7 K for p + p and 16.7 at 2.5e7 K for n14 + p
!
!  triple alpha (resonant): nu = 4.4/T_9 - 3, i.e. 41 at 1e8 K
!
!  see e.g. Clayton (1983) or Kippenhahn, Weigert & Weiss (2012)
!+
!--------------------------------------------
subroutine test_temperature_sensitivity(ntests,npass)
 use nuclear_burning, only:get_enuc,nspecies
 use nuclear_network, only:ih1,ihe4,in14
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(4)
 real :: xmass(nspecies),xpp(nspecies),temp,nu
 real, parameter :: dlnt = 1.e-3

 if (id==master) write(*,"(/,a)") '--> testing temperature sensitivity of energy generation rate'
 nfailed = 0

 ! p + p: pure hydrogen, so that only p(p,e+ nu)d operates
 xpp = 0.
 xpp(ih1) = 1.
 temp = 1.5e7
 nu = log(get_enuc(1.,temp*(1. + dlnt),xpp)/get_enuc(1.,temp,xpp))/log(1. + dlnt)
 call checkval(nu,nu_gamow(1.,1.,1.,1.,temp),0.05,nfailed(1),'dln(eps)/dlnT for p + p at 1.5e7 K')

 ! CNO cycle: subtract the contribution from p + p
 xmass = xpp
 xmass(ih1)  = 0.99
 xmass(in14) = 0.01
 temp = 2.5e7
 nu = log((get_enuc(1.,temp*(1. + dlnt),xmass) - 0.99**2*get_enuc(1.,temp*(1. + dlnt),xpp)) &
         /(get_enuc(1.,temp,xmass) - 0.99**2*get_enuc(1.,temp,xpp)))/log(1. + dlnt)
 call checkval(nu,nu_gamow(1.,7.,1.,14.,temp),0.05,nfailed(2),'dln(eps)/dlnT for CNO cycle at 2.5e7 K')

 ! triple alpha
 xmass = 0.
 xmass(ihe4) = 1.
 temp = 1.e8
 nu = log(get_enuc(1.e3,temp*(1. + dlnt),xmass)/get_enuc(1.e3,temp,xmass))/log(1. + dlnt)
 call checkval(nu,4.4/(temp*1.e-9) - 3.,0.03,nfailed(3),'dln(eps)/dlnT for triple alpha at 1e8 K')
 temp = 2.e8
 nu = log(get_enuc(1.e3,temp*(1. + dlnt),xmass)/get_enuc(1.e3,temp,xmass))/log(1. + dlnt)
 call checkval(nu,4.4/(temp*1.e-9) - 3.,0.03,nfailed(4),'dln(eps)/dlnT for triple alpha at 2e8 K')
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_temperature_sensitivity

!--------------------------------------------
!+
!  temperature exponent of a non-resonant reaction rate between
!  nuclei of charge z1,z2 and mass number a1,a2
!+
!--------------------------------------------
real function nu_gamow(z1,z2,a1,a2,temp) result(nu)
 use physcon, only:pi,finestr,atomic_mass_unit,c,kboltz
 real, intent(in) :: z1,z2,a1,a2,temp
 real :: e_gamow,tau

 e_gamow = 2.*a1*a2/(a1 + a2)*real(atomic_mass_unit*c**2)*(pi*real(finestr)*z1*z2)**2
 tau = 3.*(e_gamow/(4.*real(kboltz)*temp))**(1./3.)
 nu  = (tau - 2.)/3.

end function nu_gamow

!--------------------------------------------
!+
!  Check that hydrogen burning changes from being dominated by the
!  pp chain to the CNO cycle at a temperature between 1.5e7 and 2.2e7 K
!  for a solar mixture (the well known result that the transition is
!  just above the central temperature of the Sun, e.g. Fig. 18.8 of
!  Kippenhahn, Weigert & Weiss 2012), and that he3 reaches equilibrium
!+
!--------------------------------------------
subroutine test_pp_cno_transition(ntests,npass)
 use nuclear_burning, only:get_enuc,burn,nspecies
 use nuclear_network, only:ih1,ihe3,ihe4,in14
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(4),ierr,i
 real :: xmass(nspecies),enuc,eps_pp(2),eps_cno(2),he3
 real, parameter :: rho = 100.,temp(2) = (/1.5e7,2.2e7/)

 if (id==master) write(*,"(/,a)") '--> testing transition from pp chain to CNO cycle'
 nfailed = 0
 do i=1,2
    ! burn hydrogen and helium only until he3 is in equilibrium
    xmass = 0.
    xmass(ih1)  = 0.7
    xmass(ihe4) = 0.3
    call burn(rho,temp(i),3.e13,xmass,enuc,ierr)
    he3 = xmass(ihe3)
    if (i==1) then
       call checkval(ierr,0,0,nfailed(1),'ierr = 0 from burn')
       ! equilibrium he3 mass fraction is of order 1e-5 at the centre of the Sun
       call checkval(he3 > 1.e-6 .and. he3 < 1.e-4,.true.,nfailed(2),'equilibrium abundance of he3')
    endif
    xmass = 0.
    xmass(ih1)  = 0.7
    xmass(ihe3) = he3
    xmass(ihe4) = 0.3 - he3
    eps_pp(i) = get_enuc(rho,temp(i),xmass)
    ! add CNO nuclei, which are mostly n14 when the cycle is in equilibrium
    xmass(ihe4) = xmass(ihe4) - 0.01
    xmass(in14) = 0.01
    eps_cno(i) = get_enuc(rho,temp(i),xmass) - eps_pp(i)
 enddo
 call checkval(eps_pp(1) > eps_cno(1),.true.,nfailed(3),'pp chain dominates at 1.5e7 K')
 call checkval(eps_cno(2) > eps_pp(2),.true.,nfailed(4),'CNO cycle dominates at 2.2e7 K')
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_pp_cno_transition

!--------------------------------------------
!+
!  Check helium burning: conservation of mass and the energy
!  released per gram of helium burnt to carbon
!+
!--------------------------------------------
subroutine test_helium_burn(ntests,npass)
 use nuclear_burning, only:burn,nspecies
 use nuclear_network, only:ihe4
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(4),ierr
 real :: xmass(nspecies),enuc,qburn
 real, parameter :: rho = 1.e5,temp = 2.e8,dt = 1.e5

 if (id==master) write(*,"(/,a)") '--> testing helium burning'
 nfailed = 0
 xmass = 0.
 xmass(ihe4) = 1.
 call burn(rho,temp,dt,xmass,enuc,ierr)
 call checkval(ierr,0,0,nfailed(1),'ierr = 0 from burn')
 call checkval(sum(xmass),1.,1.e-12,nfailed(2),'sum of mass fractions')
 call checkval(xmass(ihe4) < 0.99,.true.,nfailed(3),'helium has burnt')

 ! 3 he4 -> c12 releases 7.275 MeV, or 5.85e17 erg per gram of helium
 ! (slightly more with the small amount of c12 burnt to o16)
 qburn = enuc*dt/(1. - xmass(ihe4))
 call checkval(qburn,5.85e17,2.e-2,nfailed(4),'energy per gram of helium burnt')
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_helium_burn

!--------------------------------------------
!+
!  Check hydrogen burning by the CNO cycle: energy released per gram of
!  hydrogen burnt, conservation of mass and agreement between the
!  energy from the burn and the instantaneous energy generation rate
!+
!--------------------------------------------
subroutine test_hydrogen_burn(ntests,npass)
 use nuclear_burning, only:burn,get_enuc,species_from_xyz,nspecies
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(6),ierr
 real :: xmass(nspecies),x0(nspecies),enuc,enuc0,qburn
 real, parameter :: rho = 25.,temp = 5.5e7,dt = 1.e8

 if (id==master) write(*,"(/,a)") '--> testing hydrogen burning by the CNO cycle'
 nfailed = 0
 call species_from_xyz(0.7,0.02,x0)
 call checkval(sum(x0),1.,1.e-14,nfailed(1),'sum of mass fractions from X and Z')

 ! burn for long enough that the CNO cycle reaches equilibrium
 xmass = x0
 call burn(rho,temp,1.e11,xmass,enuc,ierr)
 x0 = xmass
 enuc0 = get_enuc(rho,temp,x0)
 call burn(rho,temp,dt,xmass,enuc,ierr)
 call checkval(ierr,0,0,nfailed(2),'ierr = 0 from burn')
 call checkval(sum(xmass),1.,1.e-12,nfailed(3),'sum of mass fractions')
 call checkval(enuc,enuc0,3.e-2,nfailed(4),'energy from burn = rate x time')

 ! 4p -> he4 releases 26.73 MeV, of which 1.70 MeV is lost to neutrinos
 ! in the CNO cycle, giving 25.03 MeV or 6.04e18 erg per gram of hydrogen
 qburn = enuc*dt/(x0(1) - xmass(1))
 call checkval(qburn,6.04e18,2.e-2,nfailed(5),'energy per gram of hydrogen burnt')

 ! no burning at low temperature
 call checkval(get_enuc(rho,1.e5,x0),0.,tiny(0.),nfailed(6),'no burning at low temperature')
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_hydrogen_burn

!--------------------------------------------
!+
!  Check the tabulated energy of each reaction against the change in
!  rest mass less the energy lost to neutrinos, and that each
!  reaction conserves mass number
!+
!--------------------------------------------
subroutine test_reaction_energies(ntests,npass)
 use nuclear_network, only:nreac,q_mev,mass_excess,stoich,q_neutrino,aion
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(2)
 real :: q(nreac)

 if (id==master) write(*,"(/,a)") '--> testing energy and mass conservation of each reaction'
 nfailed = 0
 q = -matmul(mass_excess,stoich) - q_neutrino
 call checkval(nreac,q_mev,q,1.e-8,nfailed(1),'energy of each reaction')
 call checkval(maxval(abs(matmul(aion,stoich))),0.,tiny(0.),nfailed(2),'mass number conserved by each reaction')
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_reaction_energies

!--------------------------------------------
!+
!  Check the composition variables derived from the species
!+
!--------------------------------------------
subroutine test_composition(ntests,npass)
 use nuclear_burning, only:get_composition_from_species,get_z_for_eos,nspecies
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(6)
 real :: xmass(nspecies),X,Z,mu,zeos

 if (id==master) write(*,"(/,a)") '--> testing composition from nuclear species'
 nfailed = 0
 ! pure helium
 xmass = 0.
 xmass(3) = 1.
 call get_composition_from_species(xmass,X,Z,mu)
 call checkval(X,0.,tiny(0.),nfailed(1),'X for pure helium')
 call checkval(Z,0.,tiny(0.),nfailed(2),'Z for pure helium')
 call checkval(mu,4./3.,1.e-14,nfailed(3),'mu for pure helium')

 ! equal mix of carbon and oxygen
 xmass = 0.
 xmass(4) = 0.5
 xmass(6) = 0.5
 call get_composition_from_species(xmass,X,Z,mu)
 call checkval(Z,1.,1.e-14,nfailed(4),'Z for carbon-oxygen mix')
 call checkval(mu,1./(0.5*7./12. + 0.5*9./16.),1.e-14,nfailed(5),'mu for carbon-oxygen mix')

 ! metallicity sent to the equation of state should reproduce the mean molecular weight
 zeos = get_z_for_eos(X,Z,mu,.true.)
 call checkval(2.*X + 0.75*(1. - X - zeos) + 0.5*zeos,1./mu,1.e-14,nfailed(6),'1/mu from X and Z sent to eos')
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_composition

!--------------------------------------------
!+
!  Check that burning is switched off inside the softening
!  radius of a sink particle
!+
!--------------------------------------------
subroutine test_can_burn(ntests,npass)
 use nuclear_burning, only:can_burn
 use part,            only:ihsoft,nsinkproperties
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(3)
 real :: xyzmh_ptmass(nsinkproperties,1)

 if (id==master) write(*,"(/,a)") '--> testing no burning inside sink softening radius'
 nfailed = 0
 xyzmh_ptmass = 0.
 xyzmh_ptmass(4,1) = 1.
 xyzmh_ptmass(ihsoft,1) = 0.5
 call checkval(can_burn(0.9,0.,0.,1,xyzmh_ptmass),.false.,nfailed(1),'no burning inside softening radius')
 call checkval(can_burn(1.1,0.,0.,1,xyzmh_ptmass),.true.,nfailed(2),'burning outside softening radius')
 call checkval(can_burn(0.,0.,0.,0,xyzmh_ptmass),.true.,nfailed(3),'burning with no sink particles')
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_can_burn

!--------------------------------------------
!+
!  Check that species are set from X and Z only on particles where
!  they have not been set, as needed for injected particles, that
!  X and Z are recovered from the species, and that particles with
!  unset species or below the minimum temperature do not burn
!+
!--------------------------------------------
subroutine test_missing(ntests,npass)
 use nuclear_burning, only:inuclear,set_missing_species,species_from_xyz,get_composition_from_species,&
                           energ_nuclear,update_composition,nspecies
 use nuclear_network, only:ih1,ihe4,temp_min_burn
 use part,            only:xspecies,allocate_species,eos_vars,iX,iZ
 use options,         only:use_var_comp
 use eos,             only:X_in
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(9),nset,inuclear_prev
 real    :: xmass(nspecies),xhe(nspecies),X,Z,mu
 real, parameter :: tol = 10.*epsilon(0.)
 logical :: use_var_comp_prev,was_allocated

 if (id==master) write(*,"(/,a)") '--> testing species set from X and Z where missing'
 nfailed = 0
 inuclear_prev     = inuclear
 use_var_comp_prev = use_var_comp
 was_allocated     = allocated(xspecies)

 ! X and Z should be recovered from the species
 call species_from_xyz(0.6,0.03,xmass)
 call get_composition_from_species(xmass,X,Z,mu)
 call checkval(X,0.6,tol,nfailed(1),'X recovered from species')
 call checkval(Z,0.03,tol,nfailed(2),'Z recovered from species')

 ! three particles, the second with species already set to pure helium
 inuclear = 1
 use_var_comp = .true.
 call allocate_species(nspecies)
 xhe = 0.
 xhe(ihe4) = 1.
 xspecies(:,1:3) = -1.
 xspecies(:,2)   = xhe
 eos_vars(iX,1:3) = 0.6
 eos_vars(iZ,1:3) = 0.03
 call checkval(energ_nuclear(1.,1.e8,xspecies(:,1)),0.,tiny(0.),nfailed(3),'no burning if species not set')

 call set_missing_species(1,3,nset)
 call checkval(nset,2,0,nfailed(4),'number of particles with species set')
 call checkval(nspecies,xspecies(:,1),xmass,tol,nfailed(5),'species set from X and Z of particle')
 call checkval(nspecies,xspecies(:,2),xhe,tiny(0.),nfailed(6),'existing species not changed')

 ! without variable composition the global X and Z are used
 use_var_comp = .false.
 xspecies(:,3) = -1.
 call set_missing_species(1,3,nset)
 call checkval(xspecies(ih1,3),X_in,tol,nfailed(7),'species set from X of equation of state')

 ! no change in composition below the minimum temperature for burning
 xmass = xspecies(:,1)
 call update_composition(1.,0.5*temp_min_burn,1.,xmass,X,Z)
 call checkval(nspecies,xmass,xspecies(:,1),tiny(0.),nfailed(8),'species not changed at low temperature')
 call checkval(X,0.6,tol,nfailed(9),'X returned from species')
 call update_test_scores(ntests,nfailed,npass)

 inuclear     = inuclear_prev
 use_var_comp = use_var_comp_prev
 if (.not.was_allocated) deallocate(xspecies)

end subroutine test_missing

end module testnuclear
