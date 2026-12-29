!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module nuclear_network
!
! Nuclear reaction network for hydrogen and helium burning, with 8 species:
! h1, he3, he4, c12, n14, o16, ne20 and mg24
!
! The reactions are the pp chains, the CNO cycles, the triple-alpha
! reaction and alpha captures up to mg24, plus c12 + c12. Short-lived
! intermediate nuclei are assumed to be in equilibrium, so each reaction
! in the network is a chain proceeding at the rate of its slowest link:
!
!   3 h1 -> he3                  at the rate of p(p,e+ nu)d
!   2 he3 -> he4 + 2 h1          he3(he3,2p)he4
!   he3 + he4 + h1 -> 2 he4      he3(he4,g)be7
!   c12 + 2 h1 -> n14            c12(p,g)n13
!   n14 + 2 h1 -> c12 + he4      n14(p,g)o15, then n15(p,a)c12
!   n14 + 2 h1 -> o16            n14(p,g)o15, then n15(p,g)o16
!   o16 + 2 h1 -> n14 + he4      o16(p,g)f17
!   3 he4 -> c12                 triple-alpha
!   c12 + he4 -> o16             c12(a,g)o16
!   n14 + 3/2 he4 -> ne20        n14(a,g)f18 (products counted as ne20)
!   o16 + he4 -> ne20            o16(a,g)ne20
!   ne20 + he4 -> mg24           ne20(a,g)mg24
!   2 c12 -> ne20 + he4          c12 + c12, all channels
!
! Reaction rates are the fits from the JINA REACLIB database, with
! screening by the weak (Debye-Huckel) or strong (ion sphere) formula,
! whichever is smaller. Reverse reactions are not included, so the
! network is not valid above 1e9 K: at higher temperatures the rates are
! evaluated at 1e9 K. The energy released is the change in rest mass,
! less the mean energy of the neutrinos emitted
!
! The burn at fixed density and temperature is integrated with a
! linearly implicit (backward Euler) method with adaptive sub-stepping
!
! :References:
!   Cyburt et al. (2010), ApJS 189, 240 (REACLIB)
!   Salpeter (1954), Aust. J. Phys. 7, 373 (screening)
!   Wang et al. (2021), Chinese Phys. C 45, 030003 (atomic masses)
!   Paxton et al. (2011), ApJS 192, 3 (mean neutrino energies, as in MESA)
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: linalg, physcon
!
 use physcon, only:avogadro,eV
 implicit none
 integer, parameter, public :: nspecies = 8
 integer, parameter, public :: ih1   = 1, &
                               ihe3  = 2, &
                               ihe4  = 3, &
                               ic12  = 4, &
                               in14  = 5, &
                               io16  = 6, &
                               ine20 = 7, &
                               img24 = 8
 character(len=5), parameter, public :: species_label(nspecies) = &
    (/'h1   ','he3  ','he4  ','c12  ','n14  ','o16  ','ne20 ','mg24 '/)
 real, parameter, public :: aion(nspecies) = (/1.,3.,4.,12.,14.,16.,20.,24./) ! mass number
 real, parameter, public :: zion(nspecies) = (/1.,2.,2.,6.,7.,8.,10.,12./)    ! charge
 real, parameter, public :: temp_min_burn = 1.e6  ! no burning below this temperature [K]
 real, parameter, public :: temp_max_burn = 1.e9  ! rates are evaluated at this temperature if hotter [K]

 public :: burn,get_enuc

 private

 ! atomic mass excess of each species in MeV (AME2020)
 real, parameter, public :: mass_excess(nspecies) = &
    (/7.288971064,14.93121888,2.42491587,0.,2.8634168,-4.7370021,-7.0419322,-13.933578/)
 !
 ! reactions in the network: change in the number of each species,
 ! the (up to three) reactants, the number of reactants, the factor
 ! for identical reactants and the mean energy lost to neutrinos in MeV
 !
 integer, parameter, public :: nreac = 13
 integer, parameter :: jpp     = 1, &
                       jhe3he3 = 2, &
                       jhe3he4 = 3, &
                       jc12p   = 4, &
                       jn14pa  = 5, &
                       jn14pg  = 6, &
                       jo16p   = 7, &
                       j3a     = 8, &
                       jc12a   = 9, &
                       jn14a   = 10,&
                       jo16a   = 11,&
                       jne20a  = 12,&
                       jc12c12 = 13

 real, parameter, public :: stoich(nspecies,nreac) = reshape((/ &
 ! h1  he3  he4  c12  n14  o16 ne20 mg24
    -3.,  1.,  0.,  0.,  0.,  0.,  0.,  0., & ! 3 h1 -> he3
     2., -2.,  1.,  0.,  0.,  0.,  0.,  0., & ! 2 he3 -> he4 + 2 h1
    -1., -1.,  1.,  0.,  0.,  0.,  0.,  0., & ! he3 + he4 + h1 -> 2 he4
    -2.,  0.,  0., -1.,  1.,  0.,  0.,  0., & ! c12 + 2 h1 -> n14
    -2.,  0.,  1.,  1., -1.,  0.,  0.,  0., & ! n14 + 2 h1 -> c12 + he4
    -2.,  0.,  0.,  0., -1.,  1.,  0.,  0., & ! n14 + 2 h1 -> o16
    -2.,  0.,  1.,  0.,  1., -1.,  0.,  0., & ! o16 + 2 h1 -> n14 + he4
     0.,  0., -3.,  1.,  0.,  0.,  0.,  0., & ! 3 he4 -> c12
     0.,  0., -1., -1.,  0.,  1.,  0.,  0., & ! c12 + he4 -> o16
     0.,  0.,-1.5,  0., -1.,  0.,  1.,  0., & ! n14 + 3/2 he4 -> ne20
     0.,  0., -1.,  0.,  0., -1.,  1.,  0., & ! o16 + he4 -> ne20
     0.,  0., -1.,  0.,  0.,  0., -1.,  1., & ! ne20 + he4 -> mg24
     0.,  0.,  1., -2.,  0.,  0.,  1.,  0.  & ! 2 c12 -> ne20 + he4
    /),shape(stoich))

 integer, parameter :: ireactant(3,nreac) = reshape((/ &
        ih1,ih1,0, &
        ihe3,ihe3,0, &
        ihe3,ihe4,0, &
        ic12,ih1,0,&
        in14,ih1,0, &
        in14,ih1,0, &
        io16,ih1,0, &
        ihe4,ihe4,ihe4, &
        ic12,ihe4,0, &
        in14,ihe4,0, &
        io16,ihe4,0, &
        ine20,ihe4,0, &
        ic12,ic12,0/),shape(ireactant))

 integer, parameter :: nreactant(nreac) = (/2,2,2,2,2,2,2,3,2,2,2,2,2/)
 real,    parameter :: fac_identical(nreac) = (/0.5,0.5,1.,1.,1.,1.,1.,1./6.,1.,1.,1.,1.,0.5/)
 real,    parameter, public :: q_neutrino(nreac) = (/0.2668,0.,0.814,0.706,0.9964,0.9964,1.0132,0.,0.,0.5561,0.,0.,0./)
 !
 ! energy released by each reaction in MeV: the change in rest mass less the energy lost
 ! to neutrinos, i.e. -matmul(mass_excess,stoich) - q_neutrino. Written out since not all
 ! compilers allow matmul in the definition of a parameter (checked in the unit tests)
 !
 real, parameter, public :: q_mev(nreac) = &
    (/ 6.668894312,12.859579762,18.981274074,11.008525328,14.020043058,21.181961028, 3.539407358, &
       7.274747610, 7.161917970,12.986622805, 4.729845970, 9.316561670, 4.617016330/)
 real, parameter :: q(nreac) = real(avogadro*1.e6*eV)*q_mev  ! in erg/mol
 !
 ! coefficients of the REACLIB fits to each rate: the rate is the sum over
 ! the sets iset(i):iset(i+1)-1 for rate i of
 !
 !  exp(a1 + a2/T9 + a3/T9^(1/3) + a4*T9^(1/3) + a5*T9 + a6*T9^(5/3) + a7*ln(T9))
 !
 ! Labels in square brackets are the sources of each fit given in REACLIB.
 ! This table was written by scripts/reaclib2phantom.py from the
 ! reaclib_default2_20250330 library
 !
 integer, parameter :: nrates = 14, nsets = 35
 integer, parameter :: ipp = 1,ihe3he3 = 2,ihe3he4 = 3,ic12pg = 4,in14pg = 5,in15pg = 6,in15pa = 7,&
                       io16pg = 8,i3a = 9,ic12ag = 10,in14ag = 11,io16ag = 12,ine20ag = 13,ic12c12 = 14
 integer, parameter :: iset(nrates+1) = (/1,2,3,5,7,11,14,18,19,22,24,27,30,34,36/)
 real, parameter :: coeff(7,nsets) = reshape((/ &
 ! p(p,e+ nu)d [bet+]
    -3.478630e+01, 0.000000e+00, -3.511930e+00, 3.100860e+00, &
    -1.983140e-01, 1.262510e-02, -1.025170e+00, &
 ! he3(he3,2p)he4 [nacr]
    2.477880e+01, 0.000000e+00, -1.227700e+01, -1.036990e-01, &
    -6.499670e-02, 1.681910e-02, -6.666670e-01, &
 ! he3(he4,g)be7 [cd08]
    1.770750e+01, 0.000000e+00, -1.282710e+01, -3.812600e+00, &
    9.422850e-02, -3.010180e-03, 1.333330e+00, &
    1.560990e+01, 0.000000e+00, -1.282710e+01, -3.082250e-02, &
    -6.546850e-01, 8.963310e-02, -6.666670e-01, &
 ! c12(p,g)n13 [ls09]
    1.714820e+01, 0.000000e+00, -1.369200e+01, -2.308810e-01, &
    4.443620e+00, -3.158980e+00, -6.666670e-01, &
    1.754280e+01, -3.778490e+00, -5.107350e+00, -2.241110e+00, &
    1.488830e-01, 0.000000e+00, -1.500000e+00, &
 ! n14(p,g)o15 [im05]
    6.735780e+00, -4.891000e+00, 0.000000e+00, 0.000000e+00, &
    0.000000e+00, 0.000000e+00, 6.820000e-02, &
    7.654440e+00, -2.998000e+00, 0.000000e+00, 0.000000e+00, &
    0.000000e+00, 0.000000e+00, -1.500000e+00, &
    2.011690e+01, 0.000000e+00, -1.519300e+01, -4.639750e+00, &
    9.734580e+00, -9.550510e+00, 3.333330e-01, &
    1.701000e+01, 0.000000e+00, -1.519300e+01, -1.619540e-01, &
    -7.521230e+00, -9.875650e-01, -6.666670e-01, &
 ! n15(p,g)o16 [li10]
    1.454440e+01, -1.022950e+01, 0.000000e+00, 0.000000e+00, &
    4.590370e-02, 0.000000e+00, -1.500000e+00, &
    6.590560e+00, -2.923150e+00, 0.000000e+00, 0.000000e+00, &
    0.000000e+00, 0.000000e+00, -1.500000e+00, &
    2.001760e+01, 0.000000e+00, -1.524000e+01, 3.349260e-01, &
    4.590880e+00, -4.784680e+00, -6.666670e-01, &
 ! n15(p,a)c12 [nacr]
    2.747640e+01, 0.000000e+00, -1.525300e+01, 1.593180e+00, &
    2.447900e+00, -2.197080e+00, -6.666670e-01, &
    -6.575220e+00, -1.163800e+00, 0.000000e+00, 2.271050e+01, &
    -2.907070e+00, 2.057540e-01, -1.500000e+00, &
    2.089720e+01, -7.406000e+00, 0.000000e+00, 0.000000e+00, &
    0.000000e+00, 0.000000e+00, -1.500000e+00, &
    -4.873470e+00, -2.021170e+00, 0.000000e+00, 3.084970e+01, &
    -8.504330e+00, -1.544260e+00, -1.500000e+00, &
 ! o16(p,g)f17 [ia08]
    1.909040e+01, 0.000000e+00, -1.669600e+01, -1.162520e+00, &
    2.677030e-01, -3.384110e-02, -6.666670e-01, &
 ! he4(2a,g)c12 [fy05]
    -1.178840e+01, -1.024460e+00, -2.357000e+01, 2.048860e+01, &
    -1.298820e+01, -2.000000e+01, -2.166670e+00, &
    -9.710520e-01, 0.000000e+00, -3.706000e+01, 2.934930e+01, &
    -1.155070e+02, -1.000000e+01, -1.333330e+00, &
    -2.435050e+01, -4.126560e+00, -1.349000e+01, 2.142590e+01, &
    -1.347690e+00, 8.798160e-02, -1.316530e+01, &
 ! c12(a,g)o16 [nac2]
    2.546340e+02, -1.840970e+00, 1.034110e+02, -4.205670e+02, &
    6.408740e+01, -1.246240e+01, 1.373030e+02, &
    6.965260e+01, -1.392540e+00, 5.891280e+01, -1.482730e+02, &
    9.083240e+00, -5.410410e-01, 7.035540e+01, &
 ! n14(a,g)f18 [il10]
    1.389950e+01, -1.096560e+01, -5.622700e+00, 0.000000e+00, &
    0.000000e+00, 0.000000e+00, -1.500000e+00, &
    1.968380e-01, -5.160340e+00, 0.000000e+00, 0.000000e+00, &
    0.000000e+00, 0.000000e+00, -1.500000e+00, &
    2.153390e+01, 0.000000e+00, -3.625040e+01, 0.000000e+00, &
    0.000000e+00, -5.000000e+00, -6.666670e-01, &
 ! o16(a,g)ne20 [co10]
    3.885710e+00, -1.035850e+01, 0.000000e+00, 0.000000e+00, &
    0.000000e+00, 0.000000e+00, -1.500000e+00, &
    2.390300e+01, 0.000000e+00, -3.972620e+01, -2.107990e-01, &
    4.428790e-01, -7.977530e-02, -6.666670e-01, &
    9.508480e+00, -1.276430e+01, 0.000000e+00, -3.659250e+00, &
    7.142240e-01, -1.075080e-03, -1.500000e+00, &
 ! ne20(a,g)mg24 [il10]
    -8.798270e+00, -1.278090e+01, 0.000000e+00, 1.692290e+01, &
    -2.573250e+00, 2.089970e-01, -1.500000e+00, &
    1.983070e+00, -9.220260e+00, 0.000000e+00, 0.000000e+00, &
    0.000000e+00, 0.000000e+00, -1.500000e+00, &
    -3.870550e+01, -2.506050e+00, 0.000000e+00, 0.000000e+00, &
    0.000000e+00, 0.000000e+00, -1.500000e+00, &
    2.450580e+01, 0.000000e+00, -4.625250e+01, 5.589010e+00, &
    7.618430e+00, -3.683000e+00, -6.666670e-01, &
 ! c12(c12,a)ne20 + c12(c12,p)na23 [cf88]
    6.096490e+01, 0.000000e+00, -8.416500e+01, -1.419100e+00, &
    -1.146190e-01, -7.030700e-02, -6.666670e-01, &
    6.128630e+01, 0.000000e+00, -8.416500e+01, -1.566270e+00, &
    -7.360840e-02, -7.279700e-02, -6.666670e-01 &
    /),shape(coeff))

contains
!-----------------------------------------------------------------------
!+
!  evolve the mass fractions over a time dt at fixed density and
!  temperature, returning the mean energy generation rate in erg/g/s
!  all quantities are in cgs units
!
!  if the maximum number of sub-steps is reached, ierr = 1 is returned
!  and the mass fractions are only advanced over part of the step, with
!  enuc the mean energy generation rate over that part
!+
!-----------------------------------------------------------------------
subroutine burn(rho,temp,dt,xmass,enuc,ierr)
 use linalg, only:inverse
 real,    intent(in)    :: rho,temp,dt
 real,    intent(inout) :: xmass(nspecies)
 real,    intent(out)   :: enuc
 integer, intent(out)   :: ierr
 integer, parameter :: maxsub = 10000
 real,    parameter :: dymax = 0.1,ysmall = 1.e-10
 real    :: y(nspecies),ynew(nspecies),dydt(nspecies),dfdy(nspecies,nspecies)
 real    :: amat(nspecies,nspecies),dy(nspecies),rate(nreac),rreac(nreac),rreac_new(nreac)
 real    :: t,dtsub,change
 integer :: i,nsub
 logical :: singular

 enuc = 0.
 ierr = 0
 if (temp < temp_min_burn .or. dt <= 0.) return

 y = xmass/aion
 call get_rate_coefficients(rho,temp,y,rate)

 t = 0.
 dtsub = dt
 nsub  = 0
 do while (t < dt .and. nsub < maxsub)
    nsub = nsub + 1
    dtsub = min(dtsub,dt - t)
    call get_derivs(rate,y,dydt,rreac,dfdy)
    !
    ! linearly implicit step: (1 - dt J) dy = dt f
    !
    amat = -dtsub*dfdy
    do i=1,nspecies
       amat(i,i) = 1. + amat(i,i)
    enddo
    dy = matmul(inverse(amat,nspecies),dtsub*dydt)
    singular = .not.all(abs(dy) <= huge(dy))  ! true if any NaN or infinite
    ynew = y + dy
    !
    ! accept the step if abundances have not changed by too much, otherwise retry
    !
    change = maxval(abs(dy)/(y + ysmall))
    if (singular .or. change > 2.*dymax .or. any(ynew < -ysmall)) then
       dtsub = 0.25*dtsub
       cycle
    endif
    !
    ! energy released, from the mean of the reaction rates over the step
    !
    y = max(ynew,1.e-30)
    call get_derivs(rate,y,dydt,rreac_new)
    enuc = enuc + dtsub*sum(q*0.5*(rreac + rreac_new))
    t = t + dtsub
    if (change < 0.5*dymax) dtsub = 2.*dtsub
 enddo
 if (t < dt) ierr = 1
 if (t > 0.) enuc = enuc/t
 xmass = y*aion

end subroutine burn

!-----------------------------------------------------------------------
!+
!  instantaneous energy generation rate in erg/g/s for a given
!  density, temperature (cgs) and composition
!+
!-----------------------------------------------------------------------
real function get_enuc(rho,temp,xmass) result(enuc)
 real, intent(in) :: rho,temp,xmass(nspecies)
 real :: y(nspecies),dydt(nspecies),rate(nreac),rreac(nreac)

 enuc = 0.
 if (temp < temp_min_burn) return

 y = xmass/aion
 call get_rate_coefficients(rho,temp,y,rate)
 call get_derivs(rate,y,dydt,rreac)
 enuc = sum(q*rreac)

end function get_enuc

!-----------------------------------------------------------------------
!+
!  rate of change of the molar abundances, dY/dt, the rate of each
!  reaction in mol/g/s and (optionally) the Jacobian d(dY_i/dt)/dY_j,
!  given the rate coefficients from get_rate_coefficients
!+
!-----------------------------------------------------------------------
pure subroutine get_derivs(rate,y,dydt,rreac,dfdy)
 real, intent(in)  :: rate(nreac),y(nspecies)
 real, intent(out) :: dydt(nspecies),rreac(nreac)
 real, intent(out), optional :: dfdy(nspecies,nspecies)
 integer :: k,m,n,ir(3)
 real    :: drdy

 dydt = 0.
 if (present(dfdy)) dfdy = 0.
 do k=1,nreac
    n  = nreactant(k)
    ir = ireactant(:,k)
    rreac(k) = rate(k)*product(y(ir(1:n)))
    dydt = dydt + stoich(:,k)*rreac(k)
    if (present(dfdy)) then
       do m=1,n
          ! derivative with respect to the mth reactant: product of the others
          drdy = rate(k)*product(y(ir(1:m-1)))*product(y(ir(m+1:n)))
          dfdy(:,ir(m)) = dfdy(:,ir(m)) + stoich(:,k)*drdy
       enddo
    endif
 enddo

end subroutine get_derivs

!-----------------------------------------------------------------------
!+
!  rate coefficient of each reaction in the network, such that the
!  reaction rate in mol/g/s is the coefficient multiplied by the molar
!  abundances Y = X/A of the reactants. Includes screening
!+
!-----------------------------------------------------------------------
pure subroutine get_rate_coefficients(rho,temp,y,rate)
 real, intent(in)  :: rho,temp,y(nspecies)
 real, intent(out) :: rate(nreac)
 real :: rr(nrates),zeta,ye,frac_pa
 integer :: k,n

 ! without reverse reactions the network is not valid above temp_max_burn
 call get_reaclib_rates(min(temp,temp_max_burn),rr)
 !
 ! chains proceed at the rate of their slowest reaction
 !
 rate(jpp)     = rr(ipp)
 rate(jhe3he3) = rr(ihe3he3)
 rate(jhe3he4) = rr(ihe3he4)
 rate(jc12p)   = rr(ic12pg)
 ! branching of the CN cycle: fraction of n15 + p giving c12 + he4 rather than o16
 frac_pa = rr(in15pa)/(rr(in15pa) + rr(in15pg))
 rate(jn14pa)  = rr(in14pg)*frac_pa
 rate(jn14pg)  = rr(in14pg)*(1. - frac_pa)
 rate(jo16p)   = rr(io16pg)
 rate(j3a)     = rr(i3a)
 rate(jc12a)   = rr(ic12ag)
 rate(jn14a)   = rr(in14ag)
 rate(jo16a)   = rr(io16ag)
 rate(jne20a)  = rr(ine20ag)
 rate(jc12c12) = rr(ic12c12)
 !
 ! density dependence, identical particles and screening
 !
 zeta = sum((zion**2 + zion)*y)
 ye   = sum(zion*y)
 do k=1,nreac
    n = nreactant(k)
    rate(k) = rate(k)*fac_identical(k)*rho**(n-1)
    if (n==3) then
       ! triple-alpha proceeds via be8, so is screened as he4 + he4 followed by be8 + he4
       rate(k) = rate(k)*exp(screening(2.,2.,rho,temp,zeta,ye) + screening(2.,4.,rho,temp,zeta,ye))
    else
       rate(k) = rate(k)*exp(screening(zion(ireactant(1,k)),zion(ireactant(2,k)),rho,temp,zeta,ye))
    endif
 enddo

end subroutine get_rate_coefficients

!-----------------------------------------------------------------------
!+
!  reaction rates N_A <sigma v> (two-body, cm^3/mol/s) and
!  N_A^2 <sigma v> (three-body, cm^6/mol^2/s) from the REACLIB fits
!+
!-----------------------------------------------------------------------
pure subroutine get_reaclib_rates(temp,rr)
 real, intent(in)  :: temp
 real, intent(out) :: rr(nrates)
 real    :: t9,t913,tfac(7)
 integer :: i,j

 t9   = temp*1.e-9
 t913 = t9**(1./3.)
 tfac = (/1.,1./t9,1./t913,t913,t9,t913**5,log(t9)/)
 do i=1,nrates
    rr(i) = 0.
    do j=iset(i),iset(i+1)-1
       rr(i) = rr(i) + exp(dot_product(coeff(:,j),tfac))
    enddo
 enddo

end subroutine get_reaclib_rates

!-----------------------------------------------------------------------
!+
!  screening of the reaction between nuclei of charge z1 and z2: the
!  rate is enhanced by a factor exp(h), where h is the smaller of
!
!  weak screening:   h = z1 z2 e^2/(lambda_D kT) with Debye length
!                    lambda_D of the ions and non-degenerate electrons
!  strong screening: h from the difference in electrostatic energy
!                    of the ion spheres before and after the reaction
!
!  zeta is the sum of (Z^2 + Z) Y and ye the sum of Z Y over species
!+
!-----------------------------------------------------------------------
pure real function screening(z1,z2,rho,temp,zeta,ye) result(h)
 use physcon, only:qe,kboltz,avogadro,pi
 real, intent(in) :: z1,z2,rho,temp,zeta,ye
 real :: e2_on_kt,lambda_debye,a_e,h_weak,h_strong

 e2_on_kt     = real(qe**2/kboltz)/temp
 lambda_debye = 1./sqrt(4.*pi*e2_on_kt*rho*real(avogadro)*zeta)
 h_weak       = z1*z2*e2_on_kt/lambda_debye

 a_e      = (3./(4.*pi*rho*real(avogadro)*ye))**(1./3.)  ! radius of sphere containing one electron
 h_strong = 0.9*e2_on_kt/a_e*((z1 + z2)**(5./3.) - z1**(5./3.) - z2**(5./3.))

 h = min(h_weak,h_strong)

end function screening

end module nuclear_network
