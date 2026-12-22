!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module eos
!
! This module contains stuff to do with the equation of state
!  Current options:
!     1 = isothermal eos
!     2 = Ideal gas or polytropic eos
!     3 = eos for a locally isothermal disc as in Lodato & Pringle (2007)
!     4 = GR isothermal
!     5 = polytropic EOS with varying mu and gamma depending on H2 formation
!     6 = eos for a locally isothermal disc as in Lodato & Pringle (2007),
!         centered on a sink particle
!     7 = z-dependent locally isothermal eos
!     8 = Barotropic eos
!     9 = Piecewise polytrope
!    10 = MESA EoS
!    11 = isothermal eos with zero pressure
!    12 = ideal gas with radiation pressure
!    13 = locally isothermal prescription from Farris et al. (2014) generalised for generic hierarchical systems
!    14 = locally isothermal prescription from Farris et al. (2014) for binary system
!    15 = Helmholtz free energy eos
!    16 = Shen eos
!    20 = Ideal gas + radiation + various forms of recombination energy from HORMONE (Hirai et al., 2020)
!    23 = Hypervelocity Impact of solids-fluids from Tillotson EOS (Tillotson 1962 - implemented by Brundage A. 2013
!    24 = read tabulated eos (for use with icooling == 9)
!    25 = zero temperature eos (simplified eos for white dwarfs, Helmholtz is the better choice)
!    26 = two-phase locally isothermal/atomic warm neutral EOS
!
! :References:
!    Lodato & Pringle (2007)
!    Hirai et al. (2020)
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - T_warm             : *temperature of atomic warm neutral background in K*
!   - X                  : *H mass fraction (composition of the ionised gas)*
!   - Z                  : *metallicity (composition of the ionised gas)*
!   - ien_type           : *energy variable (0=auto,1=entropy,2=entropy_s)*
!   - ieos               : *eqn of state (1=isoth;2=adiab;3=locally iso;8=barotropic)*
!   - ipdv_heating       : *heating from PdV work (0=off, 1=on)*
!   - iresistive_heating : *resistive heating (0=off, 1=on)*
!   - ishock_heating     : *shock heating (0=off, 1=on)*
!   - isink              : *sink used as centre of locally isothermal EOS*
!   - metallicity        : *metallicity*
!   - mu                 : *mean molecular weight*
!   - mu_warm            : *mean molecular weight of atomic warm neutral background*
!   - rho_branch_cgs     : *density threshold for warm branch in g cm^-3*
!
! :Dependencies: dim, dump_utils, eos_HIIR, eos_barotropic, eos_gasradrec,
!   eos_helmholtz, eos_idealplusrad, eos_mesa, eos_piecewise, eos_shen,
!   eos_stamatellos, eos_stratified, eos_tillotson, eos_zerotemp,
!   infile_utils, io, ionization_mod, mesa_microphysics, part, physcon,
!   units
!
 use part,          only:ien_entropy,ien_entropy_s,ien_type
 use dim,           only:gr,do_radiation
 use eos_gasradrec, only:irecomb
 implicit none
 integer, parameter, public :: maxeos = 26
 real,               public :: polyk, polyk2, gamma
 real,               public :: qfacdisc = 0.75, qfacdisc2 = 0.75
 real,               public :: cs_min = 0.0
 logical,            public :: extract_eos_from_hdr = .false.
 integer,            public :: isink = 0.

 public  :: equationofstate,setpolyk,eosinfo,get_mean_molecular_weight
 public  :: get_TempPresCs,get_spsound,get_temperature,get_pressure,get_cv
 public  :: eos_is_non_ideal,eos_outputs_mu,eos_outputs_gamma,eos_outputs_gasP
 public  :: eos_outputs_temp,get_local_u_internal,get_temperature_from_u
 public  :: calc_temp_and_ene,entropy,get_rho_from_p_s,get_u_from_rhoT,get_u_from_rho_s
 public  :: calc_rho_from_PT,get_entropy,get_p_from_rho_s,correct_entropy_derivative,get_gamma1
 public  :: init_eos,finish_eos
 public  :: write_options_eos,read_options_eos,set_defaults_eos
 public  :: write_headeropts_eos,read_headeropts_eos
 public  :: eos_requires_isothermal,eos_works_with_radiation,eos_requires_polyk,eos_conserves_energy
 public  :: eos_works_with_gr
 public  :: eos_allows_shock_and_work,eos_is_not_implemented,eos_has_pressure_without_u

 public :: irecomb  ! propagated from eos_gasradrec

 private

 integer, public :: ieos          = 1
 integer, public :: iopacity_type = 0      ! used for radiation
 real,    public :: gmw           = 2.381  ! default mean molecular weight
 real,    public :: T_warm        = 1.42e3  ! temperature of warm neutral medium (ieos=26)
 real,    public :: mu_warm       = 1.17    ! mean molecular weight of warm medium (ieos=26)
 real,    public :: rho_branch_cgs = 5.0e-19 ! density below which gas is warm (ieos=26)
 real,    public :: X_in          = 0.74   ! default metallicities
 real,    public :: Z_in          = 0.02   ! default metallicities
 logical, public :: use_var_comp  = .false. ! use variable composition
 real,    public :: temperature_coef
 !
 ! options for heating and cooling
 !
 integer, public :: ishock_heating,ipdv_heating,icooling,iresistive_heating

 logical, public :: done_init_eos = .false.
 logical :: ien_type_auto = .true.  ! ien_type=0: choose GR energy variable from the eos

 !
 ! error codes for calls to init_eos
 !
 integer, public, parameter :: &
    ierr_file_not_found  = 1, &
    ierr_option_conflict = 2, &
    ierr_units_not_set   = 3, &
    ierr_isink_not_set   = 4

! integer parameters for eos type
 integer, parameter, public :: &
    ieos_isothermal = 1, &
    ieos_idealgas = 2, &
    ieos_idealplusrad = 12, &
    ieos_helmholtz = 15

!
! Default temperature prescription for vertical stratification (0=MAPS, 1=Dartois)
!
 integer, public :: istrat = 0.
!
! 2D temperature structure fit parameters for HD 163296
!
 real, public :: z0      = 1.
 real, public :: alpha_z = 3.01
 real, public :: beta_z  = 0.42

contains

!----------------------------------------------------------------
!+
!  subroutine returns pressure/density as a function of density
!  (and position in the case of the isothermal disc)
!+
!----------------------------------------------------------------
subroutine equationofstate(eos_type,ponrhoi,spsoundi,rhoi,xi,yi,zi,tempi,eni,gamma_local,mu_local,Xlocal,Zlocal)
 use io,            only:fatal,error,warning
 use part,          only:xyzmh_ptmass, nptmass
 use units,         only:unit_density,unit_pressure,unit_ergg,unit_velocity
 use physcon,       only:Rg,radconst,kb_on_mh
 use eos_mesa,      only:get_eos_pressure_temp_gamma1_mesa,get_eos_1overmu_mesa
 use eos_helmholtz, only:eos_helmholtz_pres_sound,eos_helmholtz_compute_pres_sound,eos_helmholtz_energy_from_rhoT
 use eos_shen,      only:eos_shen_NL3
 use eos_idealplusrad, only:get_idealplusrad_pres,get_idealplusrad_temp,get_idealplusrad_spsoundi
 use eos_gasradrec,    only:equationofstate_gasradrec
 use eos_stratified,   only:get_eos_stratified
 use eos_barotropic,   only:get_eos_barotropic
 use eos_piecewise,    only:get_eos_piecewise
 use eos_tillotson,    only:equationofstate_tillotson
 use eos_stamatellos
 use eos_HIIR,         only:get_eos_HIIR
 use eos_zerotemp,     only:get_zerotemp_pressure,get_zerotemp_spsoundi
 integer, intent(in)    :: eos_type
 real,    intent(in)    :: rhoi,xi,yi,zi
 real,    intent(out)   :: ponrhoi,spsoundi
 real,    intent(inout) :: tempi
 real,    intent(in),    optional :: eni
 real,    intent(inout), optional :: mu_local,gamma_local
 real,    intent(in),    optional :: Xlocal,Zlocal
 integer :: ierr, i
 real    :: r1,r2
 real    :: mass_r, mass ! defined for generalised Farris prescription
 real    :: gammai,temperaturei,mui,imui,X_i,Z_i
 real    :: cgsrhoi,cgseni,cgspresi,presi,gam1,cgsspsoundi
 real    :: uthermconst,kappaBar,kappaPart
 real    :: enthi,pondensi
 !
 ! Check to see if equation of state is compatible with GR cons2prim routines
 !
 if (gr .and. .not.eos_works_with_gr(eos_type)) then
    ponrhoi = 0.; spsoundi = 0. ! avoid compiler warning
    call fatal('eos','GR currently only works for ieos=2,4,10,12 or 11',&
         var='eos_type',val=real(eos_type))
 endif

 gammai = gamma
 mui    = gmw
 X_i    = X_in
 Z_i    = Z_in
 ! gamma_local / mu_local are inputs for most eos, but for eos that compute
 ! them (eos_outputs_gamma / eos_outputs_mu) they are outputs only — do not read
 if (present(gamma_local) .and. .not.eos_outputs_gamma(eos_type)) gammai = gamma_local
 if (present(mu_local) .and. .not.eos_outputs_mu(eos_type)) mui = mu_local
 if (present(Xlocal)) X_i = Xlocal
 if (present(Zlocal)) Z_i = Zlocal

 select case(eos_type)
 case(1)
!
!--Isothermal eos
!
!  :math:`P = c_s^2 \rho`
!
!  where :math:`c_s^2 \equiv K` is a constant stored in the dump file header
!
    ponrhoi  = polyk
    spsoundi = sqrt(ponrhoi)
    tempi    = temperature_coef*mui*ponrhoi

 case(2,5)
!
!--Ideal gas equation of state (code default)
!
!  :math:`P = (\gamma - 1) \rho u`
!
!  if the code is compiled with ISOTHERMAL=yes, ieos=2 gives a polytropic eos:
!
!  :math:`P = K \rho^\gamma`
!
!  where K is a global constant specified in the dump header
!
    if (gammai < tiny(gammai)) call fatal('eos','gamma not set for ideal gas eos',var='gamma',val=gammai)

    if (gr) then
       if (.not. present(eni)) call fatal('eos','GR call to equationofstate requires thermal energy as input!')
       if (eni < 0.) call fatal('eos','utherm < 0',var='u',val=eni)
       if (gammai <= 1.) then
          spsoundi = 0.; ponrhoi = 0. ! avoid compiler warning
          call fatal('eos','GR not compatible with isothermal equation of state, yet...',var='gamma',val=gammai)
       elseif (gammai > 1.0001) then
          pondensi = (gammai-1.)*eni   ! eni is the thermal energy
          enthi = 1. + eni + pondensi    ! enthalpy
          spsoundi = sqrt(gammai*pondensi/enthi)
          ponrhoi = pondensi ! With GR this routine actually outputs pondensi (i.e. pressure on primitive density, not conserved.)
       endif
    else
       if (present(eni)) then
          if (eni < 0.) then
             !write(iprint,'(a,Es18.4,a,4Es18.4)')'Warning: eos: u = ',eni,' < 0 at {x,y,z,rho} = ',xi,yi,zi,rhoi
             call fatal('eos','utherm < 0',var='u',val=eni)
          endif
          if (gammai > 1.0001) then
             ponrhoi = (gammai-1.)*eni   ! use this if en is thermal energy
          else
             ponrhoi = 2./3.*eni ! en is thermal energy and gamma = 1
          endif
       else
          ponrhoi = polyk*rhoi**(gammai-1.)
       endif
       spsoundi = sqrt(gammai*ponrhoi)
    endif

    tempi = temperature_coef*mui*ponrhoi

 case(3,26)
!
!--Locally isothermal disc as in Lodato & Pringle (2007) where
!
!  :math:`P = c_s^2 (r) \rho`
!
!  sound speed (temperature) is prescribed as a function of radius using:
!
!  :math:`c_s = c_{s,0} r^{-q}` where :math:`r = \sqrt{x^2 + y^2 + z^2}`
!

    if (eos_type==26 .and. rhoi*unit_density < rho_branch_cgs) then
       !--two-phase eos: low density gas is a warm neutral medium at fixed T
       mui      = mu_warm
       ponrhoi  = kb_on_mh*T_warm/mui/unit_velocity**2
       tempi    = T_warm
       if (present(mu_local)) mu_local = mui
    else
       ponrhoi  = polyk*(xi**2 + yi**2 + zi**2)**(-qfacdisc) ! polyk is cs^2, so this is (R^2)^(-q)
       ponrhoi  = max(ponrhoi, cs_min*cs_min)
       tempi    = temperature_coef*mui*ponrhoi
    endif
    spsoundi = sqrt(ponrhoi)

 case(4)
!
!--Isothermal equation of state for GR, enforcing cs = constant
!
!  .. WARNING:: this is experimental: use with caution
!
    uthermconst = polyk
    ponrhoi  = (gammai-1.)*uthermconst
    spsoundi = sqrt(ponrhoi/(1.+uthermconst))
    tempi    = temperature_coef*mui*ponrhoi

 case(6)
!
!--Locally isothermal disc centred on sink particle
!
!  As in ieos=3 but in this version radius is taken with respect to a designated
!  sink particle (by default the first sink particle in the simulation)
!
    ponrhoi  = polyk*((xi-xyzmh_ptmass(1,isink))**2 + (yi-xyzmh_ptmass(2,isink))**2 + &
                      (zi-xyzmh_ptmass(3,isink))**2)**(-qfacdisc) ! polyk is cs^2, so this is (R^2)^(-q)
    ponrhoi = max(ponrhoi, cs_min*cs_min)
    spsoundi = sqrt(ponrhoi)
    tempi = temperature_coef*mui*ponrhoi

 case(7)
!
!--Vertically stratified equation of state
!
!  sound speed is prescribed as a function of (cylindrical) radius R and
!  height z above the x-y plane
!
!  .. WARNING:: should not be used for misaligned discs
!
    call get_eos_stratified(istrat,xi,yi,zi,polyk,polyk2,qfacdisc,qfacdisc2,alpha_z,beta_z,z0,ponrhoi,spsoundi)
    ponrhoi = max(ponrhoi, cs_min*cs_min)
    spsoundi = sqrt(ponrhoi)
    tempi    = temperature_coef*mui*ponrhoi

 case(8)
!
!--Barotropic equation of state
!
!  :math:`P = K \rho^\gamma`
!
!  where the value of gamma (and K) are prescribed functions of density
!
    call get_eos_barotropic(rhoi,polyk,polyk2,ponrhoi,spsoundi,gammai)
    tempi = temperature_coef*mui*ponrhoi

 case(9)
!
!--Piecewise Polytropic equation of state
!
!  :math:`P = K \rho^\gamma`
!
!  where the value of gamma (and K) are a prescribed function of density.
!  Similar to ieos=8 but with different defaults and slightly different
!  functional form
!
    call get_eos_piecewise(rhoi,ponrhoi,spsoundi,gammai)
    tempi = temperature_coef*mui*ponrhoi

 case(10)
!
!--MESA equation of state
!
!  a tabulated equation of state including gas, radiation pressure
!  and ionisation/dissociation. MESA is a stellar evolution code, so
!  this equation of state is designed for matter inside stars
!
    cgsrhoi = rhoi * unit_density
    cgseni  = eni * unit_ergg
    call get_eos_pressure_temp_gamma1_mesa(cgsrhoi,cgseni,cgspresi,temperaturei,gam1,ierr)
    presi = cgspresi / unit_pressure

    ponrhoi  = presi / rhoi
    spsoundi = sqrt(gam1*ponrhoi)
    if (gr) spsoundi = spsoundi/sqrt(1. + eni + ponrhoi)  ! divide by specific enthalpy in GR
    tempi    = temperaturei
    if (present(gamma_local)) gamma_local = gam1 ! gamma is an output
    if (present(mu_local)) mu_local = 1./get_eos_1overmu_mesa(cgsrhoi,cgseni)
    if (ierr /= 0) call warning('eos_mesa','extrapolating off tables')

 case(11)
!
!--Equation of state with pressure and temperature equal to zero
!
!  :math:`P = 0`
!
!  useful for simulating test particle dynamics using SPH particles
!
    ponrhoi  = 0.
    spsoundi = sqrt(polyk)
    tempi    = 0.

 case(12)
!
!--Ideal gas plus radiation pressure
!
!  :math:`P = (\gamma - 1) \rho u`
!
!  but solved by first solving the quartic equation:
!
!  :math:`u = \frac32 \frac{k_b T}{\mu m_H} + \frac{a T^4}{\rho}`
!
!  for temperature (given u), then solving for pressure using
!
!  :math:`P = \frac{k_b T}{\mu m_H} + \frac13 a T^4`
!
!  hence in this equation of state gamma (and temperature) are an output
!
    temperaturei = tempi  ! Required as initial guess
    cgsrhoi      = rhoi * unit_density
    cgseni       = eni * unit_ergg
    call get_idealplusrad_temp(cgsrhoi,cgseni,mui,temperaturei,ierr)
    call get_idealplusrad_pres(cgsrhoi,temperaturei,mui,cgspresi)
    call get_idealplusrad_spsoundi(cgsrhoi,cgspresi,cgseni,temperaturei,mui,spsoundi,gammai)
    if (present(gamma_local)) gamma_local = gammai ! gamma is an output
    spsoundi = spsoundi / unit_velocity
    presi    = cgspresi / unit_pressure
    ponrhoi  = presi / rhoi
    if (gr) spsoundi = spsoundi/sqrt(1. + eni + ponrhoi)  ! divide by specific enthalpy in GR
    tempi    = temperaturei
    if (ierr /= 0) call warning('eos_idealplusrad','temperature iteration did not converge')

 case(13)
!
!--Locally isothermal eos for generic hierarchical system
!
!  Assuming all sink particles are stars.
!  Generalisation of Farris et al. (2014; for binaries) to N stars.
!  For two sink particles this is identical to ieos=14
!
    mass_r = 0
    mass = 0

    do i=1,nptmass
       mass_r = mass_r+xyzmh_ptmass(4,i)/sqrt((xi-xyzmh_ptmass(1,i))**2 + (yi-xyzmh_ptmass(2,i))**2 + (zi-xyzmh_ptmass(3,i))**2)
       mass = mass + xyzmh_ptmass(4,i)
    enddo
    ponrhoi=polyk*(mass_r)**(2*qfacdisc)/mass**(2*qfacdisc)
    ponrhoi = max(ponrhoi, cs_min*cs_min)
    spsoundi = sqrt(ponrhoi)
    tempi = temperature_coef*mui*ponrhoi

 case(14)
!
!--Locally isothermal eos from Farris et al. (2014) for binary system
!
!  uses the locations of the first two sink particles
!
    r1 = sqrt((xi-xyzmh_ptmass(1,1))**2+(yi-xyzmh_ptmass(2,1))**2 + (zi-xyzmh_ptmass(3,1))**2)
    r2 = sqrt((xi-xyzmh_ptmass(1,2))**2+(yi-xyzmh_ptmass(2,2))**2 + (zi-xyzmh_ptmass(3,2))**2)
    ponrhoi=polyk*(xyzmh_ptmass(4,1)/r1+xyzmh_ptmass(4,2)/r2)**(2*qfacdisc)/(xyzmh_ptmass(4,1)+xyzmh_ptmass(4,2))**(2*qfacdisc)
    ponrhoi = max(ponrhoi, cs_min*cs_min)
    spsoundi = sqrt(ponrhoi)
    tempi = temperature_coef*mui*ponrhoi

 case(15)
!
!--Helmholtz equation of state for fully ionized gas
!
!  .. WARNING:: not widely tested in phantom, better to use ieos=10
!
    call eos_helmholtz_pres_sound(tempi, rhoi, ponrhoi, spsoundi, eni)

 case(16)
!
!--Shen (2012) equation of state for neutron stars
!
!  this equation of state requires evolving temperature as the energy variable
!
!  .. WARNING:: not tested: use with caution
!
    if (present(eni)) then
       cgsrhoi = rhoi * unit_density
       !note eni is actually tempi
       call eos_shen_NL3(cgsrhoi,eni,0.05,cgspresi,cgsspsoundi)
       spsoundi=cgsspsoundi / unit_velocity
       presi = cgspresi / unit_pressure
       ponrhoi = presi / rhoi
       tempi = eni
       call warning('eos','Not sure if this is correct now that temperature is always passed into eos')
    else
       spsoundi = 0.; presi = 0.; ponrhoi = 0.; tempi = 0. ! to avoid compiler warnings
       call fatal('eos','tried to call NL3 eos without passing temperature')
    endif

 case(20)
!
!--Gas + radiation + various forms of recombination
!
!  from HORMONE, Hirai+2020, as used in Lau+2022b
!
!  optionally with degenerate electrons (Eggleton, Faulkner & Flannery 1973)
!  and Coulomb interactions (Pols et al. 1995), if degeneracy = T
!
    cgsrhoi = rhoi * unit_density
    cgseni  = eni * unit_ergg
    imui    = 1./mui
    if (tempi > 0.) then
       temperaturei = tempi
    else
       temperaturei = min(0.67 * cgseni * mui / Rg, (cgseni*cgsrhoi/radconst)**0.25)
    endif
    call equationofstate_gasradrec(cgsrhoi,cgseni*cgsrhoi,temperaturei,imui,X_i,1.-X_i-Z_i,&
                                   cgspresi,cgsspsoundi,gammai,do_radiation=do_radiation)
    ponrhoi  = real(cgspresi / (unit_pressure * rhoi))
    spsoundi = real(cgsspsoundi / unit_velocity)
    if (gr) spsoundi = spsoundi/sqrt(1. + eni + ponrhoi)  ! divide by specific enthalpy in GR
    tempi    = temperaturei
    if (present(mu_local)) mu_local = 1./imui
    if (present(gamma_local)) gamma_local = gammai

 case(21)
!
!--HII region two temperature "equation of state"
!
!  two isothermal phases, adiabatic gas at the ionisation front (with iH2R > 0)
!
    if (.not.present(eni)) call fatal('eos','ieos=21 requires the thermal energy as input')
    call get_eos_HIIR(polyk,temperature_coef,mui,gammai,eni,tempi,ponrhoi,spsoundi)
 case(23)
!
!--Tillotson (1962) equation of state for solids (basalt, granite, ice, etc.)
!
!  Implementation from Benz et al. (1986), Asphaug & Melosh (1993) and Kegerreis et al. (2019)
!
!  In the compressed (:math:`\rho > \rho_0`) or cold (:math:`u < u_{\rm iv}`) state gives
!
!  :math:`P_c = \left[a + \frac{b}{(u/(u_0 \eta^2) + 1}\right]\rho u + A \mu + B\mu^2`
!
!  where :math:`\eta = rho/rho_0`, :math:`\mu = \eta - 1`, u is the specific internal energy
!  and a,b,A,B and :math:`u_0` are input parameters chosen for a particular material
!
!  In the hot, expanded state (:math:`\rho < \rho_0` and :math:`u > u_{\rm iv}`) gives
!
!  :math:`P_e = a\rho u + \left[\frac{b\rho u}{u/(u_0 \eta^2) + 1} + A\mu \exp{-\beta \nu} \right] \exp(-\alpha \nu^2)`
!
!  where :math:`\nu = \rho/\rho_0 - 1`. In the intermediate state pressure is interpolated using
!
!  :math:`P = \frac{(u - u_{\rm iv}) P_e + (u_{\rm cv} - u) P_c}{u_{\rm cv} - u_{\rm iv}}.`
!
!  When using this equation of state bodies should be set up with uniform density equal, or close to the
!  reference density :math:`\rho_0`, e.g. 2.7 g/cm^3 for basalt
!
    cgsrhoi = rhoi * unit_density
    cgseni  = eni * unit_ergg
    call equationofstate_tillotson(cgsrhoi,cgseni,cgspresi,cgsspsoundi,gammai)
    ponrhoi  = real(cgspresi / (unit_pressure * rhoi))
    spsoundi = real(cgsspsoundi / unit_velocity)
    !  tempi    = 0. !temperaturei
 case (24)
!
!  Tabulated equation of state with opacities from Lombardi et al. 2015. For use
!  with icooling = 9, the radiative cooling approximation (Young et al. 2024).
!
    if (eni < 0.) then
       call fatal('eos (stamatellos)','utherm < 0',var='u',val=eni)
    endif
    cgsrhoi = rhoi * unit_density
    cgseni = eni * unit_ergg
    call getopac_opdep(cgseni,cgsrhoi,kappaBar,kappaPart,tempi,mui)
    cgspresi = kb_on_mh*cgsrhoi*tempi/mui
    presi = cgspresi/unit_pressure
    ponrhoi = presi/rhoi
    gammai = 1.d0 + presi/(eni*rhoi)
    spsoundi = sqrt(gammai*ponrhoi)
 case (25) ! zero temperature EOS
    cgsrhoi = rhoi * unit_density

    call get_zerotemp_pressure(cgsrhoi,cgspresi)
    call get_zerotemp_spsoundi(cgsrhoi,cgsspsoundi)

    presi = cgspresi/unit_pressure
    ponrhoi = presi/rhoi
    spsoundi = cgsspsoundi / unit_velocity
    tempi = 0.
 case default
    spsoundi = 0. ! avoids compiler warnings
    ponrhoi  = 0.
    tempi    = 0.
    call fatal('eos','unknown equation of state')
 end select

end subroutine equationofstate

!-----------------------------------------------------------------------
!+
!  initialise equation of state (read tables etc.)
!+
!-----------------------------------------------------------------------
subroutine init_eos(eos_type,ierr)
 use units,          only:unit_velocity
 use physcon,        only:Rg
 use io,             only:error,warning
 use eos_mesa,       only:init_eos_mesa
 use eos_helmholtz,  only:eos_helmholtz_init
 use eos_piecewise,  only:init_eos_piecewise
 use eos_barotropic, only:init_eos_barotropic
 use eos_shen,       only:init_eos_shen_NL3
 use eos_gasradrec,  only:init_eos_gasradrec
 use eos_stamatellos,only:read_optab,init_coolra,eos_file
 use eos_HIIR,       only:init_eos_HIIR
 use dim,            only:maxvxyzu,do_radiation
 use eos_tillotson,  only:init_eos_tillotson
 use eos_zerotemp,   only:eos_zerotemp_init
 integer, intent(in)  :: eos_type
 integer, intent(out) :: ierr
 integer              :: ierr_mesakapp,ierr_ra

 ierr = 0
 !
 !--Set coefficient to convert P/rho into temperature
 !  calculation will be in cgs; the mean molecular weight, gmw, will be
 !  included in the function call rather than here
 !  c_s^2 = gamma*P/rho = gamma*kT/(gmw*m_p) -> T = P/rho * (gmw*m_p)/k
 !
 temperature_coef = unit_velocity**2  / Rg

 select case(eos_type)
 case(6)
    !
    !--Check that if using ieos=6, then isink is set properly
    !
    if (isink==0) then
       call error('eos','ieos=6, but isink is not set, setting to 1')
       isink = 1
    endif

 case(8)
    !
    ! barotropic equation of state
    !
    call init_eos_barotropic(polyk,polyk2,ierr)

 case(9)
    !
    ! piecewise polytropic equation of state (similar to barotropic)
    !
    call init_eos_piecewise(ierr)

 case(10)
    !
    !--MESA EoS initialisation
    !
    write(*,'(1x,a,f7.5,a,f7.5)') 'Initialising MESA EoS with X = ',X_in,', Z = ',Z_in
    call init_eos_mesa(X_in,Z_in,ierr)
    if (use_var_comp) then
       call error('eos','ieos=10, variable composition not supported from MESA EoS')
       ierr=ierr_option_conflict ! can only read EoS table for fixed composition at the moment
    endif

 case(12)
    !
    ! ideal plus radiation
    !
    write(*,'(1x,a,f7.5)') 'Using ideal plus radiation EoS with mu = ',gmw

 case(15)

    call eos_helmholtz_init(ierr)

 case(16)

    call init_eos_shen_NL3(ierr)

 case(20)

    call init_eos_gasradrec(ierr)
    if (.not. use_var_comp) then
       write(*,'(a,f7.5,a,f7.5)') 'Assuming fixed composition X = ',X_in,', Z = ',Z_in
    endif

 case(21)

    call init_eos_HIIR(gamma,polyk,gmw,temperature_coef,X_in,Z_in,ierr)

 case(23)
    call init_eos_tillotson(ierr)

 case(24)
    call read_optab(eos_file,ierr_ra)
    if (ierr_ra > 0) call warning('init_eos','Failed to read EOS file')
    call init_coolra

 case(25)
    !
    ! zero temperature
    !
    call eos_zerotemp_init(ierr)

 end select
 done_init_eos = .true.
 if (gr .and. ien_type_auto) ien_type = get_auto_ien_type(eos_type)

 if (do_radiation) then
    if (.not. eos_works_with_radiation(eos_type)) then
       call error('eos','eos is incompatible with radiation')
       ierr = ierr_option_conflict
       return
    endif

    if (iopacity_type==1) then
       write(*,'(1x,a,f7.5,a,f7.5)') 'Using radiation with MESA opacities. Initialising MESA EoS with X = ',X_in,', Z = ',Z_in
       call init_eos_mesa(X_in,Z_in,ierr_mesakapp)
       ierr = max(ierr,ierr_mesakapp)
    endif
 endif

end subroutine init_eos

!-----------------------------------------------------------------------
!+
!  finish equation of state
!+
!-----------------------------------------------------------------------
subroutine finish_eos(eos_type,ierr)
 use eos_mesa,       only:finish_eos_mesa
 use eos_helmholtz,  only:eos_helmholtz_finish
 use eos_stamatellos,only:finish_coolra
 integer, intent(in)  :: eos_type
 integer, intent(out) :: ierr

 ierr = 0

 select case(eos_type)
 case(15)
    !
    !--Helmholtz eos deallocation
    !
    call eos_helmholtz_finish(ierr)
 case(10)
    !
    !--MESA EoS deallocation
    !
    call finish_eos_mesa
 case(24)
    ! Stamatellos deallocation
    call finish_coolra
 end select
 done_init_eos=.false.

end subroutine finish_eos

!-----------------------------------------------------------------------
!+
!  Calculate gas temperature, sound speed, and pressure.
!  This will be required for various analysis routines if eos_vars
!  is not saved in the dump files
!+
!-----------------------------------------------------------------------
subroutine get_TempPresCs(eos_type,xyzi,vxyzui,rhoi,tempi,presi,spsoundi,gammai,mui,Xi,Zi)
 use dim, only:maxvxyzu
 use io,  only:warning
 integer, intent(in)    :: eos_type
 real,    intent(in)    :: vxyzui(:),xyzi(:),rhoi
 real,    intent(inout) :: tempi
 real,    intent(out),   optional :: presi,spsoundi
 real,    intent(inout), optional :: gammai,mui
 real,    intent(in),    optional :: Xi,Zi
 real                             :: csi,ponrhoi,mu,X,Z
 logical                          :: use_gamma

 mu = gmw
 X  = X_in
 Z  = Z_in
 if (present(mui)) mu = mui
 if (present(Xi))  X = Xi
 if (present(Zi))  Z = Zi
 use_gamma = .false.
 if (present(gammai)) then
    if (gammai > 0.) use_gamma = .true.
 endif

 if (maxvxyzu==4) then
    if (vxyzui(4) < 0.) call warning('eos','ui negative in eos')
    if (use_gamma) then
       call equationofstate(eos_type,ponrhoi,csi,rhoi,xyzi(1),xyzi(2),xyzi(3),tempi,vxyzui(4),&
                            gamma_local=gammai,mu_local=mu,Xlocal=X,Zlocal=Z)
    else
       call equationofstate(eos_type,ponrhoi,csi,rhoi,xyzi(1),xyzi(2),xyzi(3),tempi,vxyzui(4),&
                            mu_local=mu,Xlocal=X,Zlocal=Z)
    endif
 else
    call equationofstate(eos_type,ponrhoi,csi,rhoi,xyzi(1),xyzi(2),xyzi(3),tempi,mu_local=mu)
 endif

 if (present(presi))    presi    = ponrhoi*rhoi
 if (present(spsoundi)) spsoundi = csi
 if (present(mui))     mui = mu
 if (present(gammai)) gammai = gamma

end subroutine get_TempPresCs

!-----------------------------------------------------------------------
!+
!  Wrapper function to calculate sound speed
!+
!-----------------------------------------------------------------------
real function get_spsound(eos_type,xyzi,rhoi,vxyzui,gammai,mui,Xi,Zi)
 integer, intent(in) :: eos_type
 real,    intent(in) :: xyzi(:),rhoi
 real,    intent(in) :: vxyzui(:)
 real,    intent(in),    optional :: Xi,Zi
 real,    intent(inout), optional :: gammai,mui
 real                            :: spsoundi,tempi,gam,mu,X,Z

 !set defaults for variables not passed in
 mu    = gmw
 X     = X_in
 Z     = Z_in
 tempi = -1.  ! needed because temperature is an in/out to some equations of state, -ve == use own guess
 gam   = -1.  ! to indicate gamma is not being passed in
 if (present(Xi))  X  = Xi
 if (present(Zi))  Z  = Zi
 if (present(gammai)) gam = gammai
 if (present(mui))    mu = mui

 call get_TempPresCs(eos_type,xyzi,vxyzui,rhoi,tempi,spsoundi=spsoundi,gammai=gam,mui=mu,Xi=X,Zi=Z)

 get_spsound = spsoundi

 if (present(mui))    mui = mu
 if (present(gammai)) gammai = gam

end function get_spsound

!-----------------------------------------------------------------------
!+
!  Wrapper function to calculate temperature
!+
!-----------------------------------------------------------------------
real function get_temperature(eos_type,xyzi,rhoi,vxyzui,gammai,mui,Xi,Zi)
 integer, intent(in) :: eos_type
 real,    intent(in) :: xyzi(:),rhoi
 real,    intent(in) :: vxyzui(:)
 real,    intent(in),    optional :: Xi,Zi
 real,    intent(inout), optional :: gammai,mui
 real                            :: tempi,gam,mu,X,Z

 !set defaults for variables not passed in
 mu    = gmw
 X     = X_in
 Z     = Z_in
 tempi = -1.  ! needed because temperature is an in/out to some equations of state, -ve == use own guess
 gam   = -1.  ! to indicate gamma is not being passed in
 if (present(Xi))  X  = Xi
 if (present(Zi))  Z  = Zi
 if (present(gammai)) gam = gammai
 if (present(mui)) mu = mui

 call get_TempPresCs(eos_type,xyzi,vxyzui,rhoi,tempi,gammai=gam,mui=mu,Xi=X,Zi=Z)

 get_temperature = tempi

 if (present(mui))    mui = mu
 if (present(gammai)) gammai = gam

end function get_temperature

!-----------------------------------------------------------------------
!+
!  Wrapper function to calculate temperature
!+
!-----------------------------------------------------------------------
real function get_temperature_from_u(eos_type,xpi,ypi,zpi,rhoi,ui,gammai,mui,Xi,Zi)
 integer, intent(in) :: eos_type
 real,    intent(in) :: xpi,ypi,zpi,rhoi
 real,    intent(in) :: ui
 real,    intent(in),    optional :: Xi,Zi
 real,    intent(inout), optional :: gammai,mui
 real                            :: tempi,gam,mu,X,Z
 real :: vxyzui(4),xyzi(3)

 !set defaults for variables not passed in
 mu    = gmw
 X     = X_in
 Z     = Z_in
 tempi = -1.  ! needed because temperature is an in/out to some equations of state, -ve == use own guess
 gam   = -1.  ! to indicate gamma is not being passed in
 if (present(Xi))  X  = Xi
 if (present(Zi))  Z  = Zi
 if (present(gammai)) gam = gammai
 if (present(mui)) mu = mui

 vxyzui = (/0.,0.,0.,ui/)
 xyzi = (/xpi,ypi,zpi/)
 call get_TempPresCs(eos_type,xyzi,vxyzui,rhoi,tempi,gammai=gam,mui=mu,Xi=X,Zi=Z)

 get_temperature_from_u = tempi

 if (present(mui))    mui = mu
 if (present(gammai)) gammai = gam

end function get_temperature_from_u

!-----------------------------------------------------------------------
!+
!  Wrapper function to calculate pressure
!+
!-----------------------------------------------------------------------
real function get_pressure(eos_type,xyzi,rhoi,vxyzui,gammai,mui,Xi,Zi)
 integer, intent(in) :: eos_type
 real,    intent(in) :: xyzi(:),rhoi,vxyzui(:)
 real,    intent(in),    optional :: Xi,Zi
 real,    intent(inout), optional :: gammai,mui
 real                            :: presi,tempi,gam,mu,X,Z

 !set defaults for variables not passed in
 mu    = gmw
 X     = X_in
 Z     = Z_in
 tempi = -1.  ! needed because temperature is an in/out to some equations of state, -ve == use own guess
 gam   = -1.  ! to indicate gamma is not being passed in
 if (present(mui)) mu = mui
 if (present(Xi))  X  = Xi
 if (present(Zi))  Z  = Zi
 if (present(gammai)) gam = gammai
 if (present(mui)) mu = mui

 call get_TempPresCs(eos_type,xyzi,vxyzui,rhoi,tempi,presi=presi,gammai=gam,mui=mu,Xi=X,Zi=Z)

 get_pressure = presi

 if (present(mui))    mui = mu
 if (present(gammai)) gammai = gam

end function get_pressure

!-----------------------------------------------------------------------
!+
!  query function to return the internal energy for calculations with a
!  local mean molecular weight and local adiabatic index
!+
!-----------------------------------------------------------------------
real function get_local_u_internal(gammai, gmwi, gas_temp_local)
 real, intent(in) :: gammai, gmwi, gas_temp_local
 real             :: ponrhoi

 ponrhoi              = gas_temp_local/(gmwi*temperature_coef)
 get_local_u_internal = ponrhoi/(gammai-1.)

end function get_local_u_internal

!-----------------------------------------------------------------------
!+
!  get u from rho, T and mean molecular weight. Optional gamma_local,
!  X and Z override the global adiabatic index and composition
!+
!-----------------------------------------------------------------------
real function get_u_from_rhoT(rho,temp,mu,eos_type,gamma_local,X,Z) result(u)
 use eos_mesa,         only:get_eos_u_from_rhoT_mesa
 use eos_idealplusrad, only:get_idealplusrad_enfromtemp
 use eos_gasradrec,    only:calc_uP_from_rhoT_gasradrec
 use units,            only:unit_density,unit_ergg
 integer, intent(in) :: eos_type
 real,    intent(in) :: rho,temp,mu
 real,    intent(in), optional :: gamma_local,X,Z
 real :: pres_cgs,imu,gam,Xfrac,Zfrac

 gam   = gamma
 Xfrac = X_in
 Zfrac = Z_in
 if (present(gamma_local)) gam   = gamma_local
 if (present(X))           Xfrac = X
 if (present(Z))           Zfrac = Z

 ! rho and u are in code units, temperature in K
 select case (eos_type)
 case(10) ! MESA EoS, tables are in cgs units
    call get_eos_u_from_rhoT_mesa(real(rho*unit_density),temp,u)
    u = u/unit_ergg

 case(12) ! ideal gas plus radiation
    call get_idealplusrad_enfromtemp(real(rho*unit_density),temp,mu,u)
    u = u/unit_ergg

 case(20) ! gas + radiation + recombination
    call calc_uP_from_rhoT_gasradrec(real(rho*unit_density),temp,Xfrac,1.-Xfrac-Zfrac,u,pres_cgs,imu,&
                                     do_radiation=do_radiation)
    u = u/unit_ergg

 case default
    u = temp/(mu*temperature_coef*(gam-1.))
 end select

end function get_u_from_rhoT

!-----------------------------------------------------------------------
!+
!  Calculate temperature and specific internal energy from
!  pressure and density. Inputs and outputs are in cgs units.
!
!  Note on composition:
!  For ieos=2, 5 and 12, mu_local is an input, X & Z are not used
!  For ieos=10,25 mu_local is not used
!  For ieos=20, mu_local is not used but available as an output
!+
!-----------------------------------------------------------------------
subroutine calc_temp_and_ene(eos_type,rho,pres,ene,temp,ierr,guesseint,mu_local,X_local,Z_local,radhydro)
 use physcon,          only:Rg
 use eos_idealplusrad, only:get_idealgasplusrad_tempfrompres,get_idealplusrad_enfromtemp
 use eos_mesa,         only:get_eos_eT_from_rhop_mesa
 use eos_gasradrec,    only:calc_uT_from_rhoP_gasradrec
 use eos_stamatellos,  only:getintenerg_opdep
 use eos_helmholtz,   only:eos_helmholtz_energy_from_rhoT
 use eos_zerotemp,    only:get_zerotemp_u
 integer, intent(in)    :: eos_type
 real,    intent(in)    :: rho,pres
 real,    intent(inout) :: ene,temp
 integer, intent(out)   :: ierr
 real,    intent(in),    optional :: guesseint,X_local,Z_local
 logical, intent(in),    optional :: radhydro
 real,    intent(inout), optional :: mu_local
 real                             :: mu,X,Z
 logical                          :: do_radiation_local

 ierr = 0
 mu   = gmw
 X    = X_in
 Z    = Z_in
 if (present(mu_local)) mu = mu_local
 if (present(X_local))  X  = X_local
 if (present(Z_local))  Z  = Z_local
 if (present(radhydro)) then
    do_radiation_local = radhydro
 else
    do_radiation_local = do_radiation
 endif
 select case(eos_type)
 case(2,5) ! Ideal gas
    temp = pres / (rho * Rg) * mu
    ene = pres / ( (gamma-1.) * rho)
 case(12) ! Ideal gas + radiation
    call get_idealgasplusrad_tempfrompres(pres,rho,mu,temp)
    call get_idealplusrad_enfromtemp(rho,temp,mu,ene)
 case(10) ! MESA EoS
    call get_eos_eT_from_rhop_mesa(rho,pres,ene,temp,guesseint)
 case(15) ! Helmholtz EOS
    call eos_helmholtz_energy_from_rhoT(rho,temp,ene)
 case(20) ! Ideal gas + radiation + recombination (from HORMONE, Hirai et al., 2020)
    call calc_uT_from_rhoP_gasradrec(rho,pres,X,1.-X-Z,temp,ene,mu,ierr,do_radiation_local)
    if (present(mu_local)) mu_local = mu
 case(24) ! Stamatellos
    temp = pres /(rho * Rg) * mu
    call getintenerg_opdep(temp, rho, ene)
 case(25) ! zero temp eos
    call get_zerotemp_u(rho,ene)
    temp = 0
 case default
    ierr = 1
 end select

end subroutine calc_temp_and_ene

!-----------------------------------------------------------------------
!+
!  Calculate density from pressure and temperature. Inputs and outputs
!  are in cgs units.
!
!  Note on composition:
!  For ieos=2, 5 and 12, mu_local is an input, X & Z are not used
!  For ieos=10,25 mu_local is not used
!  For ieos=20, mu_local is not used but available as an output
!+
!-----------------------------------------------------------------------
subroutine calc_rho_from_PT(eos_type,pres,temp,rho,ierr,mu_local,X_local,Z_local)
 use physcon,          only:Rg
 use eos_idealplusrad, only:get_idealplusrad_rhofrompresT
 use eos_mesa,         only:get_eos_eT_from_rhop_mesa
 use eos_gasradrec,    only:calc_uT_from_rhoP_gasradrec
 use eos_zerotemp,     only:get_zerotemp_rhofrompres
 integer, intent(in)    :: eos_type
 real,    intent(in)    :: pres,temp
 real,    intent(inout) :: rho
 integer, intent(out)   :: ierr
 real,    intent(in),    optional :: X_local,Z_local
 real,    intent(inout), optional :: mu_local
 real                             :: mu,X,Z

 ierr = 0
 mu   = gmw
 X    = X_in
 Z    = Z_in
 if (present(mu_local)) mu = mu_local
 if (present(X_local))  X  = X_local
 if (present(Z_local))  Z  = Z_local
 select case(eos_type)
 case(2) ! Ideal gas
    rho = pres / (temp * Rg) * mu
 case(12) ! Ideal gas + radiation
    call get_idealplusrad_rhofrompresT(pres,temp,mu,rho)
 case(25) ! zero temperature eos
    call get_zerotemp_rhofrompres(pres,rho,ierr)
 case default
    ierr = 1
 end select

end subroutine calc_rho_from_PT

!-----------------------------------------------------------------------
!+
!  Calculates specific entropy (gas + radiation + recombination)
!  up to an additive integration constant, from density and pressure.
!+
!-----------------------------------------------------------------------
function entropy(rho,pres,mu_in,ientropy,eint_in,ierr,T_in,Trad_in)
 use io,                only:fatal,warning
 use physcon,           only:radconst,Rg,kboltz
 use eos_idealplusrad,  only:get_idealgasplusrad_tempfrompres
 use eos_mesa,          only:get_eos_eT_from_rhop_mesa,mesa_tables_initialised
 use mesa_microphysics, only:getvalue_mesa
 real,    intent(in) :: rho,pres,mu_in
 integer, intent(in) :: ientropy
 real,    intent(in),  optional :: eint_in,T_in,Trad_in
 integer, intent(out), optional :: ierr
 real                           :: mu,entropy,temp,Trad,eint

 if (present(ierr)) ierr=0

 mu = mu_in
 if (present(T_in)) then  ! is gas temperature specified?
    temp = T_in
 else
    temp = pres * mu / (rho * Rg)  ! used as initial guess for case 2
 endif

 select case(ientropy)
 case(1) ! Only include gas contribution
    ! check temp
    if (temp < tiny(0.)) call warning('entropy','temperature = 0 will give minus infinity with s entropy')
    entropy = Rg / mu * log(temp**1.5/rho)

 case(2) ! Include both gas and radiation contributions (up to additive constants)
    if (present(T_in)) then
       temp = T_in
       if (present(Trad_in)) then
          Trad = Trad_in
       else
          Trad = temp
       endif
    else
       call get_idealgasplusrad_tempfrompres(pres,rho,mu,temp) ! First solve for temp from rho and pres
       Trad = temp
    endif
    ! check temp
    if (temp < tiny(0.)) call warning('entropy','temperature = 0 will give minus infinity with s entropy')
    entropy = Rg / mu * log(temp**1.5/rho) + 4.*radconst*Trad**3 / (3.*rho)

 case(3) ! Get entropy from MESA tables if using MESA EoS
    if (.not.mesa_tables_initialised()) &
       call fatal('eos','Using MESA tables to calculate S from rho and pres, but MESA EoS not initialised')

    if (present(eint_in)) then
       eint = eint_in
    else
       call get_eos_eT_from_rhop_mesa(rho,pres,eint,temp)
    endif

    ! Get entropy from rho and eint from MESA tables (output is not logs, it is S in erg/g/K)

    if (present(ierr)) then
       call getvalue_mesa(rho,eint,9,entropy,ierr)
    else
       call getvalue_mesa(rho,eint,9,entropy)
    endif
 case default
    entropy = 0.
    call fatal('eos','Unknown ientropy (can only be 1, 2, or 3)')
 end select

end function entropy

! input and output are in code units. entropy is in erg/g/K
real function get_entropy(rho,pres,mu_in,ieos)
 use units,         only:unit_density,unit_pressure,unit_ergg
 use physcon,       only:kboltz
 use io,            only:fatal
 use eos_gasradrec, only:calc_uT_from_rhoP_gasradrec,get_entropy_gasradrec
 integer, intent(in) :: ieos
 real,    intent(in) :: rho,pres,mu_in
 real                :: cgsrho,cgspres,cgss,temp,cgsu
 integer             :: ierr

 cgsrho = rho * unit_density
 cgspres = pres * unit_pressure
 select case (ieos)
 case (12)
    cgss = entropy(cgsrho,cgspres,mu_in,2)
 case (20)
    temp = 0.  ! use the default initial guess
    call calc_uT_from_rhoP_gasradrec(cgsrho,cgspres,X_in,1.-X_in-Z_in,temp,cgsu,ierr=ierr,do_radiation=do_radiation)
    if (ierr /= 0) call fatal('eos','[get_entropy] could not solve for temperature from pressure')
    cgss = get_entropy_gasradrec(cgsrho,temp,X_in,1.-X_in-Z_in,do_radiation)
 case (10)
    cgss = entropy(cgsrho,cgspres,mu_in,3)
 case default
    cgss = entropy(cgsrho,cgspres,mu_in,1)
 end select
 cgss = cgss/kboltz ! s/kb

 get_entropy = cgss/unit_ergg ! units in erg/grK, here it turns to code units

end function get_entropy

!-----------------------------------------------------------------------
!+
!  adiabatic index Gamma_1 = cs^2 rho/P given density and pressure in
!  code units, obtained by inverting the equation of state for the
!  internal energy and computing the sound speed. Returns ierr /= 0
!  if the equation of state cannot be inverted or Gamma_1 is invalid.
!  Composition is as in calc_temp_and_ene (defaults to gmw, X_in, Z_in)
!+
!-----------------------------------------------------------------------
real function get_gamma1(eos_type,rho,pres,ierr,mu_local,X_local,Z_local) result(gamma1)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_finite
 use units,   only:unit_density,unit_pressure,unit_ergg
 use physcon, only:Rg,radconst
 use dim,     only:gr
 integer, intent(in)  :: eos_type
 real,    intent(in)  :: rho,pres
 integer, intent(out) :: ierr
 real,    intent(in), optional :: mu_local,X_local,Z_local
 real :: rho_cgs,p_cgs,mu,X,Z,tempi,eni,ponrhoi,spsoundi

 gamma1 = -1.
 ierr = 1
 if (rho <= 0. .or. pres <= 0.) return
 ! calc_temp_and_ene does not invert the Helmholtz eos for the temperature given P
 if (eos_type == 15) return

 mu = gmw
 X  = X_in
 Z  = Z_in
 if (present(mu_local)) mu = mu_local
 if (present(X_local))  X  = X_local
 if (present(Z_local))  Z  = Z_local
 rho_cgs = rho*unit_density
 p_cgs   = pres*unit_pressure
 tempi   = min((3.*p_cgs/radconst)**0.25, p_cgs*mu/(rho_cgs*Rg))  ! temperature guess
 call calc_temp_and_ene(eos_type,rho_cgs,p_cgs,eni,tempi,ierr,mu_local=mu,X_local=X,Z_local=Z)
 if (ierr /= 0) return

 call equationofstate(eos_type,ponrhoi,spsoundi,rho,0.,0.,0.,tempi,real(eni/unit_ergg),mu_local=mu,Xlocal=X,Zlocal=Z)
 gamma1 = spsoundi**2/ponrhoi
 ! in GR the sound speed is divided by the specific enthalpy h = 1 + u + P/rho (c=1)
 if (gr) gamma1 = gamma1*(1. + eni/unit_ergg + ponrhoi)
 if (.not.ieee_is_finite(gamma1) .or. gamma1 <= 0.) ierr = 2

end function get_gamma1

!-----------------------------------------------------------------------
!+
!  Correct the time derivative of the GR entropy variable so that an
!  explicit step of length dt gives a physical change in u. Input x is
!  dt*(du/dt)/u, the fractional change in u implied by dsdt.
!
!  As for u in the non-GR code, cooling that would make u negative is
!  limited. For K entropy u is proportional to K at fixed density, so
!  nothing else is needed. For s entropy an Euler step ds = du/(kT)
!  overshoots when cold gas is strongly heated, overflowing T(s), so for
!  large |x| we instead return the derivative that gives the entropy of
!  the state with internal energy u(1+x) at fixed density from the eos
!+
!-----------------------------------------------------------------------
real function correct_entropy_derivative(ien,x,dsdt,dt,eos_type,xyzi,dens,u,pres) result(dsdt_new)
 integer, intent(in) :: ien,eos_type
 real,    intent(in) :: x,dsdt,dt,xyzi(3),dens,u,pres
 real, parameter :: xmin = 1.e-2  ! below this an Euler step in s is accurate
 real :: xlim,pnew,vxyzui(4)

 ! limit cooling so that u stays positive
 if (x <= -1.) then
    xlim = x/(1. - x)
 else
    xlim = x
 endif

 dsdt_new = dsdt
 select case(ien)
 case(ien_entropy)
    if (x <= -1.) dsdt_new = dsdt*xlim/x
 case(ien_entropy_s)
    if (abs(x) > xmin) then
       vxyzui(1:3) = 0.
       vxyzui(4)   = u*(1. + xlim)
       pnew = get_pressure(eos_type,xyzi,dens,vxyzui)
       dsdt_new = (get_entropy(dens,pnew,gmw,eos_type) - get_entropy(dens,pres,gmw,eos_type))/dt
    endif
 end select

end function correct_entropy_derivative

!-----------------------------------------------------------------------
!+
!  Calculate density given pressure and entropy using Newton-Raphson
!  method
!+
!-----------------------------------------------------------------------
subroutine get_rho_from_p_s(pres,S,rho,mu,rhoguess,ientropy)
 real,    intent(in)    :: pres,S,mu,rhoguess
 real,    intent(inout) :: rho
 integer, intent(in)    :: ientropy
 real                :: srho,srho_plus_dsrho,S_plus_dS,dSdsrho
 real(kind=8)        :: corr
 real,    parameter  :: eoserr=1e-9,dfac=1e-12

 ! We apply the Newton-Raphson method directly to rho^1/2 ("srho") instead
 ! of rho since S(rho) cannot take a negative argument.
 srho = sqrt(rhoguess) ! Initial guess
 corr = huge(corr);
 do while (abs(corr) > eoserr*abs(srho))
    ! First calculate dS/dsrho
    srho_plus_dsrho = srho * (1. + dfac)
    S_plus_dS = entropy(srho_plus_dsrho**2,pres,mu,ientropy)
    dSdsrho = (S_plus_dS - entropy(srho**2,pres,mu,ientropy)) / (srho_plus_dsrho - srho)
    corr = ( entropy(srho**2,pres,mu,ientropy) - S ) / dSdsrho
    srho = srho - corr
 enddo
 rho = srho**2

end subroutine get_rho_from_p_s

!-----------------------------------------------------------------------
!+
!  Calculate temperature and pressure given density and entropy using Newton-Raphson
!  method (for EOS MESA it is only used in the GR case, and they are only read from the tables)
!+
!-----------------------------------------------------------------------
subroutine get_p_from_rho_s(ieos,S,rho,mu,P,temp,niter_out)
 use physcon, only:Rg,kboltz
 use io,      only:fatal
 use eos_idealplusrad, only:get_idealgasplusrad_tempfrompres,get_idealplusrad_pres,&
                            get_idealplusrad_tempfromrhoS
 use eos_mesa,          only: get_eos_ptemp_from_rhos_mesa_gr
 use eos_gasradrec,     only:calc_uPT_from_rhoS_gasradrec
 use units,   only:unit_density,unit_pressure,unit_ergg
 real,    intent(in)    :: S,mu,rho
 real,    intent(inout) :: temp
 real,    intent(out)   :: P
 integer, intent(in)    :: ieos
 integer, intent(out), optional :: niter_out
 real,    parameter  :: eoserr=1e-12
 integer, parameter  :: nitermax = 1000
 real                :: cgsrho,cgspres,cgss,cgsu
 integer             :: ierr

 ! change to cgs unit
 cgsrho = rho*unit_density
 cgss   = S*unit_ergg
 if (present(niter_out)) niter_out = 0

 select case (ieos)
 case (2,5)
    temp = (cgsrho * exp(mu*cgss*kboltz/Rg))**(2./3.)
    cgspres = cgsrho*Rg*temp / mu
 case(10)
    ! cgss is s/kB (see get_entropy) but the GR table lookup takes s as returned by entropy()
    call get_eos_ptemp_from_rhos_mesa_gr(cgsrho,real(cgss*kboltz),cgspres,temp)
 case (12)
    call get_idealplusrad_tempfromrhoS(cgsrho,cgss,mu,temp,cgspres,niter_out)
 case (20)
    ! cgss is s/kB (see get_entropy)
    call calc_uPT_from_rhoS_gasradrec(cgsrho,real(cgss*kboltz),X_in,1.-X_in-Z_in,cgsu,cgspres,temp,ierr,do_radiation)
    if (ierr /= 0) call fatal('eos','[get_p_from_rho_s] could not solve for temperature from entropy')
 case default
    cgspres = 0.
    call fatal('eos','[get_p_from_rho_s] only implemented for eos 2, 10, 12 and 20')
 end select

 ! check temp
 if (temp > huge(0.)) call fatal('entropy','entropy too large gives infinite temperature')

 ! change back to code unit
 P = cgspres / unit_pressure

end subroutine get_p_from_rho_s

!-----------------------------------------------------------------------
!+
!  Calculate temperature given density and entropy using EOS MESA tables for GR case
!+
!-----------------------------------------------------------------------
subroutine get_u_from_rho_s(ieos,S,rho,u)
 use io,      only:fatal
 use physcon, only:kboltz
 use units,   only:unit_density,unit_ergg
 use eos_mesa,          only: get_eos_u_from_rhos_mesa_gr
 real,    intent(in)  :: S,rho
 real,    intent(out) :: u
 integer, intent(in)  :: ieos
 real                :: cgsrho,cgss, cgsu

 ! change to cgs unit
 cgsrho = rho*unit_density
 cgss   = S*unit_ergg

 select case (ieos)
 case(10)
    ! cgss is s/kB (see get_entropy) but the GR table lookup takes s as returned by entropy()
    call get_eos_u_from_rhos_mesa_gr(cgsrho,real(cgss*kboltz),cgsu)

 case default
    cgsu = 0.
    call fatal('eos','[get_u_from_rho_s] only implemented for eos 10')
 end select

 ! change back to code unit
 u = cgsu / unit_ergg

end subroutine get_u_from_rho_s

!-----------------------------------------------------------------------
!+
!  Calculate mean molecular weight from X and Z, assuming complete
!  ionisation
!+
!-----------------------------------------------------------------------
real function get_mean_molecular_weight(XX,ZZ) result(mu)
 real, intent(in) :: XX,ZZ
 real :: YY

 YY = 1.-XX-ZZ
 mu = 1./(2.*XX + 0.75*YY + 0.5*ZZ)

end function get_mean_molecular_weight

!---------------------------------------------------------
!+
! return effective cv (u/T) from rho, u in code units
! (see comments for definition of u)
!+
!---------------------------------------------------------
real function get_cv(cv_type,rho,u,mu,X_local,Z_local,gamma_local,temp_guess) result(cv)
 use mesa_microphysics, only:getvalue_mesa
 use units,             only:unit_ergg,unit_density
 use physcon,           only:Rg,radconst
 use eos_gasradrec,     only:equationofstate_gasradrec
 use ionization_mod,    only:get_erec_cveff
 integer, intent(in) :: cv_type
 real,    intent(in) :: rho,u,mu
 real,    intent(in), optional :: X_local,Z_local,gamma_local
 real,    intent(in), optional :: temp_guess  ! initial guess for the temperature, if known
 real :: rho_cgs,u_cgs,temp,imu,X,Z,pres_cgs,cs_cgs,gamma_eff,u_gasrec,cveff,erec,gam

 X = X_in
 Z = Z_in
 gam = gamma
 if (present(X_local)) X = X_local
 if (present(Z_local)) Z = Z_local
 if (present(gamma_local)) gam = gamma_local

 select case (cv_type)
 case(1)  ! MESA EoS, assumes u is full internal energy (gas + radiation + ionisation + etc.)
    rho_cgs = rho*unit_density
    u_cgs = u*unit_ergg
    call getvalue_mesa(rho_cgs,u_cgs,4,temp)
    cv = u/temp
 case(20)  ! gas+rad+rec EoS, gamma and mu not used
    rho_cgs = rho*unit_density
    u_cgs = u*unit_ergg
    temp = min(0.67*u_cgs*gmw/Rg, (u_cgs*rho_cgs/radconst)**0.25)  ! guess
    if (present(temp_guess)) then
       if (temp_guess > 0.) temp = temp_guess
    endif
    call equationofstate_gasradrec(rho_cgs,rho_cgs*u_cgs,temp,imu,X,1.-X-Z,pres_cgs,&
                                   cs_cgs,gamma_eff,cveff,do_radiation=do_radiation)

    ! cv is technically (∂u/∂T)_s, but we return u/T as this is needed for the radiation module)
    if (do_radiation) then  ! assumes input u only contains gas (+ ionisation) energy components
       cv = u/temp
    else  ! cannot use u directly as it includes radiation component
       call get_erec_cveff(log10(rho_cgs),temp,X,1.-X-Z,erec,cveff)
       u_gasrec = (cveff*Rg*temp + erec)/unit_ergg
       cv = u_gasrec/temp
    endif
 case default  ! constant cv
    cv = Rg/((gam-1.)*mu*unit_ergg)
 end select

end function get_cv

!-----------------------------------------------------------------------
!+
!  subroutine sets polyk based on utherm/positions
!  read from an sphNG dump file
!+
!-----------------------------------------------------------------------
subroutine setpolyk(eos_type,iprint,utherm,xyzhi,npart)
 use part, only:xyzmh_ptmass
 use io,   only:id,master
 integer, intent(in) :: eos_type,iprint
 real,    intent(in) :: utherm(:)
 real,    intent(in) :: xyzhi(:,:)
 integer, intent(in) :: npart
 integer :: ipart
 real    :: r2,polykalt

 !-- pick a random particle from which to extract polyk
 ipart = npart/2

 select case(eos_type)
 case(1,8)
!
!--isothermal eos
!
    polykalt = 2./3.*utherm(ipart)
    !--check all other utherms identical
    if (any(utherm(1:npart) /= utherm(ipart)) .and. id==master) then
       write(iprint,*) 'WARNING! different utherms but run is isothermal'
    endif

 case(2,5)
!
!--ideal gas or polytropic eos
!  this routine is ONLY called if utherm is NOT stored, so polyk matters
!
    if (id==master) write(iprint,*) 'Using polytropic equation of state, gamma = ',gamma
    polykalt = 2./3.*utherm(ipart)
    if (gamma <= 1.00000001) then
       stop 'silly to use gamma==1 without using isothermal eos'
    endif

 case(3)
!
!--locally isothermal disc as in Lodato & Pringle (2007)
!   cs = cs_0*R^(-q) -- polyk is cs^2, so this is (R^2)^(-q)
!
    r2 = xyzhi(1,ipart)*xyzhi(1,ipart) + xyzhi(2,ipart)*xyzhi(2,ipart) &
       + xyzhi(3,ipart)*xyzhi(3,ipart)
    polykalt = 2./3.*utherm(ipart)*r2**qfacdisc

 case(6)
!
!--locally isothermal disc as in Lodato & Pringle (2007), centered on specified sink particle
!   cs = cs_0*R^(-q) -- polyk is cs^2, so this is (R^2)^(-q)
!
    r2 = (xyzhi(1,ipart)-xyzmh_ptmass(1,isink))**2 + &
         (xyzhi(2,ipart)-xyzmh_ptmass(2,isink))**2 + &
         (xyzhi(3,ipart)-xyzmh_ptmass(3,isink))**2

    polykalt = 2./3.*utherm(ipart)*r2**qfacdisc
 case default
!
!--don't die in this routine as it can be called from readdump
!  (ie. not necessarily as part of a run)
!
    if (id==master) write(iprint,*) ' WARNING! unknown equation of state in setpolyk'
    polykalt = polyk

 end select

 if (diff(polykalt,polyk) .and. id==master) then
    write(iprint,*) 'WARNING! polyk set using RK2 in dump differs from that set using thermal energy'
    write(iprint,*) 'using polyk = ',polykalt, ' (from RK2 = ',polyk,')'
 endif
 polyk = polykalt
!
!--warn if polyk is zero, die if negative
!
 if (polyk < 0.) then
    write(iprint,*) 'ERROR: polyk < 0 in setting equation of state'
    stop
 elseif (polyk < tiny(polyk) .and. id==master) then
    write(iprint,*) 'WARNING: polyk = 0 in equation of state'
 endif

end subroutine setpolyk

!-----------------------------------------------------------------------
!+
!  small utility returns whether two real numbers differ
!+
!-----------------------------------------------------------------------
logical pure function diff(r1,r2)
 real, intent(in) :: r1,r2

 diff = abs(r1-r2) > tiny(r1)

end function diff

!-----------------------------------------------------------------------
!+
!  Query function to return whether an EoS is non-ideal
!  Mainly used to decide whether it is necessary to write
!  things like pressure and temperature in the dump file or not
!+
!-----------------------------------------------------------------------
logical function eos_is_non_ideal(ieos)
 integer, intent(in) :: ieos

 select case(ieos)
 case(10,12,15,20,25)
    eos_is_non_ideal = .true.
 case default
    eos_is_non_ideal = .false.
 end select

end function eos_is_non_ideal

!-----------------------------------------------------------------------
!+
!  Query function to return whether an EoS outputs mean molecular weight
!+
!-----------------------------------------------------------------------
logical function eos_outputs_mu(ieos)
 integer, intent(in) :: ieos

 select case(ieos)
 case(20,24)
    eos_outputs_mu = .true.
 case default
    eos_outputs_mu = .false.
 end select

end function eos_outputs_mu

!-----------------------------------------------------------------------
!+
!  Query function to return whether an EoS outputs the adiabatic index
!+
!-----------------------------------------------------------------------
logical function eos_outputs_gamma(ieos)
 integer, intent(in) :: ieos

 ! true if equationofstate computes gamma as an output (ieos=5 stores
 ! gamma via update_muGamma from H2 chemistry, but uses it as an input)
 select case(ieos)
 case(10,20)
    eos_outputs_gamma = .true.
 case default
    eos_outputs_gamma = .false.
 end select

end function eos_outputs_gamma

!-----------------------------------------------------------------------
!+
!  Query function to whether to print pressure to dump file
!+
!-----------------------------------------------------------------------
logical function eos_outputs_gasP(ieos)
 integer, intent(in) :: ieos

 select case(ieos)
 case(8,9,10,15,23)
    eos_outputs_gasP = .true.
 case default
    eos_outputs_gasP = .false.
 end select

end function eos_outputs_gasP

!-----------------------------------------------------------------------
!+
!  Query function to whether to print temperature to dump file
!+
!-----------------------------------------------------------------------
logical function eos_outputs_temp(ieos)
 integer, intent(in) :: ieos

 select case(ieos)
 case(21)
    eos_outputs_temp = .true.
 case default
    eos_outputs_temp = eos_is_non_ideal(ieos)
 end select

end function eos_outputs_temp

!-----------------------------------------------------------------------
!+
!  Query function for whether the equation of state is compatible
!  with radiation transport
!+
!-----------------------------------------------------------------------
logical function eos_works_with_radiation(ieos)
 integer, intent(in) :: ieos

 select case(ieos)
 case(2,20)
    eos_works_with_radiation = .true.
 case default
    eos_works_with_radiation = .false.
 end select

end function eos_works_with_radiation

!-----------------------------------------------------------------------
!+
!  Query function for whether the equation of state is compatible
!  with the GR cons2prim routines
!+
!-----------------------------------------------------------------------
logical function eos_works_with_gr(ieos)
 integer, intent(in) :: ieos

 select case(ieos)
 case(2,4,10,11,12,20)
    eos_works_with_gr = .true.
 case default
    eos_works_with_gr = .false.
 end select

end function eos_works_with_gr

!-----------------------------------------------------------------------
!+
!  Query function for whether total energy should be conserved:
!  adiabatic eos with no cooling and all heating terms included
!+
!-----------------------------------------------------------------------
logical function eos_conserves_energy()
 use dim, only:mhd,maxvxyzu

 eos_conserves_energy = (maxvxyzu==4 .and. ieos==2 .and. icooling==0 .and. &
                         ipdv_heating==1 .and. ishock_heating==1 .and. &
                         (.not.mhd .or. iresistive_heating==1))

end function eos_conserves_energy

!-----------------------------------------------------------------------
!+
!  Query function for whether the equation of state requires
!  the code to be compiled without a thermal energy variable
!+
!-----------------------------------------------------------------------
logical function eos_requires_isothermal(ieos)
 integer, intent(in) :: ieos

 select case(ieos)
 case(1,3,6,7,8,13,14,26)
    eos_requires_isothermal = .true.
 case default
    !case(2,5,4,10,11,12,15,16,20,23,24,25,9)
    eos_requires_isothermal = .false.
 end select

end function eos_requires_isothermal

!-----------------------------------------------------------------------
!+
!  Query function for whether the equation of state allows
!  for shock and work contributions
!+
!-----------------------------------------------------------------------
logical function eos_allows_shock_and_work(ieos)
 integer, intent(in) :: ieos

 select case(ieos)
 case(2,5,10,12,15,16,20,21,24,25)
    eos_allows_shock_and_work = .true.
 case default
    eos_allows_shock_and_work = .false.
 end select

end function eos_allows_shock_and_work

!-----------------------------------------------------------------------
!+
!  Query function for whether the equation of state requires
!  the polyk variable to be set
!+
!-----------------------------------------------------------------------
logical function eos_requires_polyk(ieos)
 integer, intent(in) :: ieos

 eos_requires_polyk = eos_requires_isothermal(ieos) .or. ieos==9 .or. ieos==21

end function eos_requires_polyk

!-----------------------------------------------------------------------
!+
!  Query function for whether the equation of state can get
!  a non-zero pressure even if no thermal energy is set
!+
!-----------------------------------------------------------------------
logical function eos_has_pressure_without_u(ieos)
 integer, intent(in) :: ieos

 eos_has_pressure_without_u = eos_requires_isothermal(ieos) .or. &
                              ieos==9 .or. ieos==16 .or. &
                              ieos == 23 .or. ieos == 25

end function eos_has_pressure_without_u

!-----------------------------------------------------------------------
!+
!  function to skip unimplemented eos choices
!+
!-----------------------------------------------------------------------
logical function eos_is_not_implemented(ieos)
 integer, intent(in) :: ieos

 select case(ieos)
 case(17,18,19,22)
    eos_is_not_implemented = .true.
 case default
    eos_is_not_implemented = .false.
 end select

end function eos_is_not_implemented

!-----------------------------------------------------------------------
!+
!  prints equation of state info in the run header
!+
!-----------------------------------------------------------------------
subroutine eosinfo(eos_type,iprint)
 use dim,            only:maxvxyzu
 use io,             only:fatal,id,master
 use eos_helmholtz,  only:eos_helmholtz_eosinfo
 use eos_barotropic, only:eos_info_barotropic
 use eos_piecewise,  only:eos_info_piecewise
 use eos_gasradrec,  only:eos_info_gasradrec
 use eos_stamatellos,only:eos_file
 use eos_tillotson,  only:eos_info_tillotson
 use eos_zerotemp,   only:eos_zerotemp_eosinfo
 integer, intent(in) :: eos_type,iprint

 if (id/=master) return

 select case(eos_type)
 case(1,11)
    if (1.0d-5 < polyk .and. polyk < 1.0d3) then
       write(iprint,"(/,a,f10.6)")  ' Isothermal equation of state:     cs^2 = ',polyk
    else
       write(iprint,"(/,a,Es13.6)") ' Isothermal equation of state:     cs^2 = ',polyk
    endif
    if (eos_type==11) write(iprint,*) ' (ZERO PRESSURE) '
 case(2)
    if (maxvxyzu >= 4) then
       write(iprint,"(/,a,f10.6,a,f10.6)") ' Ideal gas equation of state: P = (gamma-1)*rho*u, gamma = ',&
                                              gamma,' gmw = ',gmw
    else
       write(iprint,"(/,a,f10.6,a,f10.6,a,f10.6)") ' Polytropic equation of state: P = ',polyk,'*rho^',gamma,' gmw = ',gmw
    endif
 case(3)
    write(iprint,"(/,a,f10.6,a,f10.6)") ' Locally isothermal eq of state (R_sph): cs^2_0 = ',polyk,' qfac = ',qfacdisc
 case(26)
    write(iprint,"(/,a,f10.6,a,f10.6)") ' Two-phase eos: cs^2_0 = ',polyk,' qfac = ',qfacdisc
    write(iprint,"(a,es10.3,2(a,f8.2))") ' warm if rho < ',rho_branch_cgs,' g/cc: T=',T_warm,' K, mu=',mu_warm
 case(5)
    if (maxvxyzu >= 4) then
       write(iprint,"(' Adiabatic equation of state: P = (gamma-1)*rho*u, where gamma & mu depend on the formation of H2')")
    else
       write(iprint,*) 'ERROR: eos = 5 cannot assume isothermal conditions'
    endif
 case(6)
    write(iprint,"(/,a,i2,a,f10.6,a,f10.6)") ' Locally (on sink ',isink, &
          ') isothermal eos (R_sph): cs^2_0 = ',polyk,' qfac = ',qfacdisc
 case(8)
    call eos_info_barotropic(polyk,polyk2,iprint)
 case(9)
    call eos_info_piecewise(iprint)
 case(10)
    write(iprint,"(/,a,f10.6,a,f10.6,a,f10.6,a)") ' MESA EoS: X = ',X_in,' Z = ',Z_in,' (1-X-Z = ',1.-X_in-Z_in,')'
 case(12)
    write(iprint,"(/,a,f10.6,a,f10.6)") ' Gas + radiation equation of state: gmw = ',gmw,' gamma = ',gamma
 case(15)
    call eos_helmholtz_eosinfo(iprint)
 case(20)
    call eos_info_gasradrec(iprint)
    if (use_var_comp) then
       write(*,'(1x,a,i1,a)') 'Using variable composition'
    else
       write(*,'(1x,a,f10.6,a,f10.6)') 'Using fixed composition X = ',X_in,", Z = ",Z_in
    endif
 case(23)
    call eos_info_tillotson(iprint)

 case(24)
    write(iprint,"(/,a,a)") 'Using tabulated Eos from file:', eos_file, 'and calculated gamma.'
 case(25)
    call eos_zerotemp_eosinfo(iprint)

 end select
 write(iprint,*)

end subroutine eosinfo

!-----------------------------------------------------------------------
!+
!  write relevant options to the header of the dump file
!+
!-----------------------------------------------------------------------
subroutine write_headeropts_eos(ieos,hdr,ierr)
 use dump_utils,        only:dump_h,add_to_rheader,add_to_iheader
 integer,      intent(in)    :: ieos
 type(dump_h), intent(inout) :: hdr
 integer,      intent(out)   :: ierr

 call add_to_iheader(isink,'isink',hdr,ierr)
 call add_to_rheader(gamma,'gamma',hdr,ierr)
 call add_to_rheader(1.5*polyk,'RK2',hdr,ierr)
 call add_to_rheader(polyk2,'polyk2',hdr,ierr)
 call add_to_rheader(qfacdisc,'qfacdisc',hdr,ierr)
 call add_to_rheader(qfacdisc2,'qfacdisc2',hdr,ierr)
 call add_to_rheader(cs_min,'cs_min',hdr,ierr)

 if (ieos==7) then
    call add_to_iheader(istrat,'istrat',hdr,ierr)
    call add_to_rheader(alpha_z,'alpha_z',hdr,ierr)
    call add_to_rheader(beta_z,'beta_z',hdr,ierr)
    call add_to_rheader(z0,'z0',hdr,ierr)
 endif

 if (ieos==26) then
    call add_to_rheader(T_warm,'T_warm',hdr,ierr)
    call add_to_rheader(mu_warm,'mu_warm',hdr,ierr)
    call add_to_rheader(rho_branch_cgs,'rho_branch_cgs',hdr,ierr)
 endif

end subroutine write_headeropts_eos

!-----------------------------------------------------------------------
!+
!  read relevant options from the header of the dump file
!+
!-----------------------------------------------------------------------
subroutine read_headeropts_eos(ieos,hdr,ierr)
 use dump_utils,        only:dump_h, extract
 use io,                only:iprint,id,master,iverbose
 use dim,               only:use_krome,maxvxyzu
 integer,      intent(in)  :: ieos
 type(dump_h), intent(in)  :: hdr
 integer,      intent(out) :: ierr
 real :: RK2

 call extract('gamma',gamma,hdr,ierr)
 call extract('RK2',rk2,hdr,ierr)
 polyk = 2./3.*rk2
 if (id==master) then
    if (maxvxyzu >= 4) then
       if (use_krome) then
          if (iverbose >= 0) write(iprint,*) 'KROME eos: initial gamma = 1.666667'
       else
          if (iverbose >= 0) write(iprint,*) 'adiabatic eos: gamma = ',gamma
       endif
    else
       if (iverbose >= 0) write(iprint,*) 'setting isothermal sound speed^2 (polyk) = ',polyk,' gamma = ',gamma
       if (polyk <= tiny(polyk)) write(iprint,*) 'WARNING! sound speed zero in dump!, polyk = ',polyk
    endif
 endif
 call extract('polyk2',polyk2,hdr,ierr)
 call extract('qfacdisc',qfacdisc,hdr,ierr)
 call extract('qfacdisc2',qfacdisc2,hdr,ierr)
 call extract('isink',isink,hdr,ierr)
 call extract('cs_min',cs_min,hdr,ierr)

 if (abs(gamma-1.) > tiny(gamma) .and. maxvxyzu < 4) then
    write(*,*) 'WARNING! compiled for isothermal equation of state but gamma /= 1, gamma=',gamma
 endif

 ierr = 0
 if (ieos==3 .or. ieos==6 .or. ieos==7 .or. ieos==26) then
    if (qfacdisc <= tiny(qfacdisc)) then
       if (id==master) write(iprint,*) 'ERROR: qfacdisc <= 0'
       ierr = 2
    else
       if (id==master .and. iverbose >= 0) write(iprint,*) 'qfacdisc = ',qfacdisc
    endif
 endif

 if (ieos==7) then
    call extract('istrat',istrat,hdr,ierr)
    call extract('alpha_z',alpha_z,hdr,ierr)
    call extract('beta_z', beta_z, hdr,ierr)
    call extract('z0',z0,hdr,ierr)
    if (abs(qfacdisc2) <= tiny(qfacdisc2)) then
       if (id==master) write(iprint,*) 'ERROR: qfacdisc2 == 0'
       ierr = 2
    else
       if (id==master .and. iverbose >= 0) write(iprint,*) 'qfacdisc2 = ',qfacdisc2
    endif
 endif

 if (ieos==26) then
    call extract('T_warm',T_warm,hdr,ierr)
    call extract('mu_warm',mu_warm,hdr,ierr)
    call extract('rho_branch_cgs',rho_branch_cgs,hdr,ierr)
 endif

end subroutine read_headeropts_eos

!-----------------------------------------------------------------------
!+
!  writes equation of state options to the input file
!+
!-----------------------------------------------------------------------
subroutine write_options_eos(iunit)
 use dim,            only:use_krome,isothermal,mhd
 use infile_utils,   only:write_inopt
 use eos_helmholtz,  only:write_options_eos_helmholtz
 use eos_barotropic, only:write_options_eos_barotropic
 use eos_piecewise,  only:write_options_eos_piecewise
 use eos_gasradrec,  only:write_options_eos_gasradrec
 use eos_tillotson,  only:write_options_eos_tillotson
 use eos_zerotemp,   only:write_options_eos_zerotemp
 integer, intent(in) :: iunit

 write(iunit,"(/,a)") '# options controlling equation of state'
 call write_inopt(ieos,'ieos','eqn of state (1=isoth;2=adiab;3=locally iso;8=barotropic)',iunit)

 if (.not. (use_krome .or. eos_outputs_mu(ieos) .or. use_var_comp)) then
    call write_inopt(gmw,'mu','mean molecular weight',iunit)
 endif
 if (ieos == 6) call write_inopt(isink,'isink','sink used as centre of locally isothermal EOS',iunit)

 select case(ieos)
 case(8)
    call write_options_eos_barotropic(iunit)
 case(9)
    call write_options_eos_piecewise(iunit)
 case(10)
    call write_inopt(X_in,'X','hydrogen mass fraction',iunit)
    call write_inopt(Z_in,'Z','metallicity',iunit)
 case(15) ! helmholtz eos
    call write_options_eos_helmholtz(iunit)
 case(20)
    call write_options_eos_gasradrec(iunit)
    if (.not. use_var_comp) then
       call write_inopt(X_in,'X','H mass fraction (ignored if variable composition)',iunit)
       call write_inopt(Z_in,'Z','metallicity (ignored if variable composition)',iunit)
    endif
 case(21)
    call write_inopt(X_in,'X','H mass fraction (composition of the ionised gas)',iunit)
    call write_inopt(Z_in,'Z','metallicity (composition of the ionised gas)',iunit)
 case(23)
    call write_options_eos_tillotson(iunit)
 case(25)
    call write_options_eos_zerotemp(iunit)
 case(26)
    call write_inopt(T_warm,'T_warm','temperature of atomic warm neutral background in K',iunit)
    call write_inopt(mu_warm,'mu_warm','mean molecular weight of atomic warm neutral background',iunit)
    call write_inopt(rho_branch_cgs,'rho_branch_cgs','density threshold for warm branch in g cm^-3',iunit)
 end select

 if (.not.isothermal .and. eos_allows_shock_and_work(ieos)) then
    call write_inopt(ipdv_heating,'ipdv_heating','heating from PdV work (0=off, 1=on)',iunit)
    call write_inopt(ishock_heating,'ishock_heating','shock heating (0=off, 1=on)',iunit)
    if (mhd) call write_inopt(iresistive_heating,'iresistive_heating','resistive heating (0=off, 1=on)',iunit)
    if (gr) then
       if (ien_type_auto) then
          call write_inopt(0,'ien_type','energy variable (0=auto,1=entropy,2=entropy_s)',iunit)
       else
          call write_inopt(ien_type,'ien_type','energy variable (0=auto,1=entropy,2=entropy_s)',iunit)
       endif
    endif
 endif

end subroutine write_options_eos

!-----------------------------------------------------------------------
!+
!  reads equation of state options from the input file
!+
!-----------------------------------------------------------------------
subroutine read_options_eos(db,nerr)
 use infile_utils,   only:inopts,read_inopt
 use dim,            only:store_dust_temperature,update_muGamma,compiled_with_mcfost,isothermal,mhd
 use io,             only:error
 use eos_barotropic, only:read_options_eos_barotropic
 use eos_piecewise,  only:read_options_eos_piecewise
 use eos_gasradrec,  only:read_options_eos_gasradrec
 use eos_helmholtz,  only:read_options_eos_helmholtz
 use eos_tillotson,  only:read_options_eos_tillotson
 use eos_zerotemp,   only:read_options_eos_zerotemp
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr
 character(len=*), parameter  :: label = 'read_infile'

 call read_inopt(ieos,'ieos',db,errcount=nerr,min=1,max=maxeos)
 if (ieos == 5) then
    store_dust_temperature = .true.
    update_muGamma = .true.
 endif
 if (.not.compiled_with_mcfost) then
    if (.not.isothermal .and. eos_requires_isothermal(ieos)) then
       call error(label,'storing thermal energy but eos choice requires ISOTHERMAL=yes')
       nerr = nerr + 1
    endif
 endif

 call read_inopt(gmw,'mu',db,errcount=nerr,min=0.,default=gmw)
 if (ieos == 6) call read_inopt(isink,'isink',db,errcount=nerr,min=1,default=isink)
 call read_inopt(X_in,'X',db,errcount=nerr,min=0.,max=1.,default=X_in)
 call read_inopt(Z_in,'Z',db,errcount=nerr,min=0.,max=1.,default=Z_in)
 if (.not.isothermal .and. eos_allows_shock_and_work(ieos)) then
    call read_inopt(ipdv_heating,'ipdv_heating',db,errcount=nerr,min=0,max=1,default=ipdv_heating)
    call read_inopt(ishock_heating,'ishock_heating',db,errcount=nerr,min=0,max=1,default=ishock_heating)
    if (mhd) call read_inopt(iresistive_heating,'iresistive_heating',db,errcount=nerr,min=0,max=1,default=iresistive_heating)
    if (gr) then
       if (ien_type_auto) ien_type = 0
       call read_inopt(ien_type,'ien_type',db,errcount=nerr,min=0,max=2,default=ien_type)
       ien_type_auto = (ien_type == 0)
       if (ien_type_auto) ien_type = get_auto_ien_type(ieos)
    endif
 endif

 if (ieos== 8) call read_options_eos_barotropic(db,nerr)
 if (ieos== 9) call read_options_eos_piecewise(db,nerr)
 if (ieos==15) call read_options_eos_helmholtz(db,nerr)
 if (ieos==20) call read_options_eos_gasradrec(db,nerr)
 if (ieos==22) then
    call error(label,'ieos=22 is replaced by ieos=21 (HII regions)')
    nerr = nerr + 1
 endif
 if (ieos==23) call read_options_eos_tillotson(db,nerr)
 if (ieos==25) call read_options_eos_zerotemp(db,nerr)
 if (ieos==26) then
    call read_inopt(T_warm,'T_warm',db,errcount=nerr,min=0.,default=T_warm)
    call read_inopt(mu_warm,'mu_warm',db,errcount=nerr,min=0.1,default=mu_warm)
    call read_inopt(rho_branch_cgs,'rho_branch_cgs',db,errcount=nerr,min=0.,default=rho_branch_cgs)
 endif

end subroutine read_options_eos

!-----------------------------------------------------------------------
!+
!  automatic choice of the energy variable in GR:
!  entropy K = P/rho^gamma for an ideal gas, entropy s for
!  equations of state that are not a simple ideal gas
!  (gas + radiation, MESA, gas + radiation + recombination)
!+
!-----------------------------------------------------------------------
pure integer function get_auto_ien_type(eos_type) result(ien)
 integer, intent(in) :: eos_type

 select case(eos_type)
 case(10,12,20)
    ien = ien_entropy_s
 case default
    ien = ien_entropy
 end select

end function get_auto_ien_type

!------------------------------------------
!+
!  set default equation of state options
!+
!------------------------------------------
subroutine set_defaults_eos
 use dim, only:isothermal

 if (.not.isothermal) then
    ieos = 2
 else
    ieos = 1
 endif
 ishock_heating     = 1
 ipdv_heating       = 1
 iresistive_heating = 1
 icooling           = 0
 ien_type           = 0
 ien_type_auto      = .true.
 if (gr) ien_type   = get_auto_ien_type(ieos)
 polyk2             = 0. ! only used for ieos=8
 use_var_comp = .false.  ! variable composition
 T_warm         = 1.42e3
 mu_warm        = 1.17
 rho_branch_cgs = 5.0e-19

end subroutine set_defaults_eos

end module eos
