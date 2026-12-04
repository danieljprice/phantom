!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module ionization_mod
!
! ionization_mod
!
! :References: None
!
! :Owner: Mike Lau
!
! :Runtime parameters: None
!
! :Dependencies: dim, eos_idealplusrad, io, part, physcon, units,
!   vectorutils
!
 implicit none

 real, allocatable, public :: eion(:)
 logical, public                          :: done_ion_setup = .false.
 real, allocatable, private :: logeion(:),arec(:),brec(:),crec(:),drec(:),arec1c(:),brec1c(:)
 real, private                            :: frec,edge,tanh_c,dtanh_c,Trot,Tvib,sigrot,sigvib
 real, parameter, private                 :: sigm_edge = 1.43713233658279d0, &
                                             dlog=1.e-4
 real, private :: tanh_edge
 !
 ! pressure ionisation: hydrogen and helium are fully ionised above these densities
 ! whatever the temperature, switching on smoothly over the given ranges in log10(rho).
 ! The range for hydrogen is calibrated against a stellar equation of state that includes
 ! pressure ionisation; the range for helium is a rough estimate
 !
 logical, public :: pressure_ionisation = .false.  ! set via the degeneracy option for ieos=20
 real, parameter, private :: logrho_pi(2,2) = reshape((/-0.7,0.1, 1.0,2.5/),(/2,2/))  ! (start,end) for H, He

 public:: cvmol,smol,smoothstep
 private::rapid_tanh,rapid_dtanh,arec1,brec1,rapid_sigm,get_cveff,imurec1

contains

!-----------------------------------------------------------------------
!+
!  Rapid hyperbolic tangent function for scalars
!+
!-----------------------------------------------------------------------
elemental function rapid_tanh(x)
 real, intent(in) :: x
 real :: a,b,x2,rapid_tanh

 if (abs(x)>=tanh_edge) then
    rapid_tanh = sign(1.,x)-tanh_c/x
 else
    x2 = x*x
    a = ((x2+105.)*x2+945.)*x
    b = ((x2+28.)*x2+63.)*15.
    rapid_tanh = a/b
 endif

end function rapid_tanh

!-----------------------------------------------------------------------
!+
!  Rapid hyperbolic tangent derivative (1/cosh^2))
!+
!-----------------------------------------------------------------------
elemental function rapid_dtanh(x)
 real, intent(in) :: x
 real :: a,b,x2,rapid_dtanh

 x2 = x*x
 if (abs(x) >= tanh_edge) then
    rapid_dtanh = dtanh_c/x2
 else
    a = (((x2-21.)*x2+420.)*x2-6615.)*x2+59535.
    b = (x2+28.)*x2+63.
    rapid_dtanh = a/(15.*b**2)
 endif

end function rapid_dtanh

!-----------------------------------------------------------------------
!+
!  Solve for rapid_tanh(x) = 1 using Newton-Raphson method. Solution should
!  be close to 3.6467385953295328
!+
!-----------------------------------------------------------------------
subroutine solve_tanh_edge(sol)
 real, intent(out) :: sol
 real :: tol=1.e-16,corr,x,x2,num,denom

 x = 3.646738
 corr = huge(1.)
 do while (corr/x > tol)
    x2 = x*x
    num = 1. - (((x2+105.)*x2+945.)*x)/(((x2+28.)*x2+63.)*15.)
    denom = -((((x2-21.)*x2+420.)*x2-6615.)*x2+59535.)/(15.*((x2+28.)*x2+63.)**2)
    corr = num/denom
    x = x - corr
 enddo
 sol = x

end subroutine solve_tanh_edge

!-----------------------------------------------------------------------
!+
!  Rapid sigmoidal function x/(1+|x|^n)^(1/n)
!+
!-----------------------------------------------------------------------
function rapid_sigm(x)
 real, intent(in) :: x
 real             :: a,b,x2,rapid_sigm

 if (abs(x) >= sigm_edge) then
    rapid_sigm = sign(1.,x)
 else
    x2=x*x
    a = 1.01892853+(0.61598944+0.12291505*x2)*x2
    b = 1.+(0.481799+0.480846*x2)*x2
    rapid_sigm = x*a/b
 endif

end function rapid_sigm

!-----------------------------------------------------------------------
!+
!  smooth step function from 0 at x <= 0 to 1 at x >= 1
!+
!-----------------------------------------------------------------------
elemental real function smoothstep(x)
 real, intent(in) :: x
 real :: xc

 xc = min(max(x,0.),1.)
 smoothstep = xc*xc*(3. - 2.*xc)

end function smoothstep

!-----------------------------------------------------------------------
!+
!  Set up all fitting coefficients
!+
!-----------------------------------------------------------------------
subroutine ionization_setup
 use physcon, only:Rg
 real :: x

 if (.not. done_ion_setup) then
    allocate(eion(1:4),arec(2:4),brec(2:4),crec(1:4),drec(1:4),&
             arec1c(1:2),brec1c(1:2),logeion(1:4))
 endif

 call solve_tanh_edge(tanh_edge)

 eion(1) = 4.36e12   ! H2   [erg/mol]
 eion(2) = 1.312e13  ! HI   [erg/mol]
 eion(3) = 2.3723e13 ! HeI  [erg/mol]
 eion(4) = 5.2505e13 ! HeII [erg/mol]
 logeion(1:4) = log10(eion(1:4)/Rg)

 ! These fitting parameters are tuned for eosDT in the range X=0.6-0.8
 frec = 0.005
 arec(2:4) = (/ 0.821, 0.829, 0.846 /)
 brec(2:4) = (/ 0.055, 0.055, 0.055 /)
 crec(1:4) = (/ 0.02, 0.025, 0.015, 0.015 /)
 drec(1:4) = (/ 0.05, 0.05, 0.05, 0.05 /)

 arec1c(1:2) = (/ log10(3500.)/logeion(1), 0.753 /)
 brec1c(1:2) = (/ 0., 0.055 /)
 edge = -9.4

 ! Parameter for rapid tanh function
 x=tanh_edge
 tanh_c = x*(1.-((x*x+105.)*x*x+945.)*x/(((x*x+28.)*x*x+63.)*15.))
 dtanh_c= x*x*((((x*x-21.)*x*x+420.)*x*x-6615.)*x*x+59535.)&
               / (15.*((x*x+28.)*x*x+63.)**2)

 ! Parameters for molecular hydrogen specific heat capacity
 Trot = log(130.)  ! Rotation temperature
 Tvib = log(2000.) ! Vibration temperature
 sigrot = 0.7
 sigvib = 0.7

 done_ion_setup = .true.

end subroutine ionization_setup

!-----------------------------------------------------------------------
!+
!  Molecular hydrogen fit coefficients
!+
!-----------------------------------------------------------------------
real function arec1(x)
 real, intent(in) :: x ! logd

 if (x<edge) then
    arec1 = arec1c(1)
 else
    arec1 = arec1c(2)
 endif
end function arec1

real function brec1(x)
 real, intent(in) :: x

 if (x<edge) then
    brec1 = brec1c(1)
 else
    brec1 = brec1c(2)
 endif
end function brec1

!-----------------------------------------------------------------------
!+
!  molecular hydrogen specific heat capacity.
!+
!-----------------------------------------------------------------------
function cvmol(lnT)
 real, intent(in) :: lnT
 real             :: cvmol
 cvmol = 0.5 * ( rapid_sigm((lnT-Trot)/sigrot) &
                 + rapid_sigm((lnT-Tvib)/sigvib) &
                 + 5. )
end function cvmol

!-----------------------------------------------------------------------
!+
!  entropy of the rotation and vibration of molecular hydrogen, in units
!  of Rgas per mole of H2. Since cvmol is defined such that the energy
!  is u = cvmol*Rgas*T, the heat capacity is du/dT = Rgas*(cvmol + dcvmol/dlnT),
!  so the entropy is the integral of this over ln T, in excess of the
!  3/2 for translation
!+
!-----------------------------------------------------------------------
real function smol(lnT)
 real, intent(in) :: lnT

 smol = 0.5*(sigrot*int_sigm((lnT-Trot)/sigrot) + sigvib*int_sigm((lnT-Tvib)/sigvib)) &
        + cvmol(lnT) - 1.5

end function smol

!-----------------------------------------------------------------------
!+
!  Integral of 1 + rapid_sigm from minus infinity to x
!+
!-----------------------------------------------------------------------
pure real function int_sigm(x)
 real, intent(in) :: x

 if (x <= -sigm_edge) then
    int_sigm = 0.
 elseif (x >= sigm_edge) then
    int_sigm = 2.*x
 else
    int_sigm = x + sigm_edge + int_rapid_sigm(x) - int_rapid_sigm(sigm_edge)
 endif

end function int_sigm

!-----------------------------------------------------------------------
!+
!  Indefinite integral of the rational function used in rapid_sigm
!+
!-----------------------------------------------------------------------
pure real function int_rapid_sigm(x)
 real, intent(in) :: x
 real, parameter :: a0 = 1.01892853, a1 = 0.61598944, a2 = 0.12291505
 real, parameter :: b1 = 0.481799, b2 = 0.480846
 real :: y,q,alpha,beta

 y     = x*x
 q     = sqrt(4.*b2 - b1*b1)
 alpha = a1 - a2*b1/b2
 beta  = a0 - a2/b2
 int_rapid_sigm = 0.5*(a2/b2*y + 0.5*alpha/b2*log(1. + (b1 + b2*y)*y) &
                     + (beta - 0.5*alpha*b1/b2)*2./q*atan((2.*b2*y + b1)/q))

end function int_rapid_sigm

!-----------------------------------------------------------------------
!+
!  Compute Cv/(mu*Rgas). Becomes complicated when H2 is present.
!+
!-----------------------------------------------------------------------
function get_cveff(lnT,xion,X,Y) result(cveff)
 real, intent(in) :: lnT,xion(1:4),X,Y
 real           :: cveff,imup,Xmol,Xbar,Ybar

 if (xion(1) < 1.) then
    Xmol = (1.-xion(1))*X
    Xbar = xion(1)*X/(1.-Xmol) ! Hydrogen mass fraction of monatomic part
    Ybar = Y/(1.-Xmol)         ! Helium mass fraction of monatomic part
    imup = 0.5*(1.+2.*xion(2))*Xbar+0.25d0*(xion(3)+xion(4)-1.)*Ybar+0.5
    cveff = cvmol(lnT)/2.*Xmol+1.5*imup*(1.-Xmol)
 else
    imup = 0.5*(xion(1)+2.*xion(2))*X+0.25*(xion(3)+xion(4)-1.)*Y+0.5
    cveff = 1.5*imup
 endif

end function get_cveff

!-----------------------------------------------------------------------
!+
!  Get ionization fractions (and dxdT) given rho and T
!+
!-----------------------------------------------------------------------
subroutine get_xion(logd,T,Y,xion,dxion)
 use io, only:fatal
 real, intent(in)  :: logd,T,Y
 real, intent(out) :: xion(1:4)
 real, intent(out), optional :: dxion(1:4)
 real                        :: logQ,logT,Yfac
 real :: Ttra(1:4),width(1:4),arg(1:4),wpi(1:4)

 logT = log10(T)
 logQ = max(-14.,logd)-2.*logT+12.

 Yfac = 1.-frec*Y

 Ttra (1)   = arec1(logd)*logeion(1)+brec1(logd)*logQ
 Ttra (2:4) = Yfac*arec(2:4)*logeion(2:4)+brec(2:4)*logQ
 width(1:4) = Ttra(1:4)*crec(1:4)*(1.+drec(1:4)*logQ)
 arg  (1:4) = (logT-Ttra(1:4))/width(1:4)

 xion(1:4) = 0.5*(rapid_tanh(arg(1:4))+1.)

 ! dense gas is pressure ionised (the derivatives below are at fixed density)
 wpi(:) = 0.
 if (pressure_ionisation) then
    call get_wpi(logd,wpi(1),wpi(3))
    wpi(2) = wpi(1)
    wpi(4) = wpi(3)
    xion(1:4) = 1. - (1. - xion(1:4))*(1. - wpi(1:4))
 endif

 if (present(dxion)) then
    dxion(1) = ( width(1)*(1.+2.*brec1(logd)) &
                + 2.*crec(1)*(logT-Ttra(1))&
                  *(brec1(logd)*(1.+drec(1)*logQ)+drec(1)*Ttra(1)) )&
              / (2.*T*width(1)*width(1)) * rapid_dtanh(arg(1))
    dxion(2:4) = ( width(2:4)*(1.+2.*brec(2:4)) &
                 + 2.*crec(2:4)*(logT-Ttra(2:4))&
                   *(brec(2:4)*(1.+drec(2:4)*logQ)+drec(2:4)*Ttra(2:4)) )&
                / (2.*T*width(2:4)*width(2:4)) * rapid_dtanh(arg(2:4))
    dxion(1:4) = dxion(1:4)*(1. - wpi(1:4))
 endif

 if (any(xion<0)) then
    print*,xion
    call fatal('ionization','negative ionization fraction')
 endif

end subroutine get_xion

!-----------------------------------------------------------------------
!+
!  weights from 0 to 1 for the pressure ionisation of hydrogen and helium
!+
!-----------------------------------------------------------------------
pure subroutine get_wpi(logd,wH,wHe)
 real, intent(in)  :: logd
 real, intent(out) :: wH,wHe

 wH  = smoothstep((logd - logrho_pi(1,1))/(logrho_pi(2,1) - logrho_pi(1,1)))
 wHe = smoothstep((logd - logrho_pi(1,2))/(logrho_pi(2,2) - logrho_pi(1,2)))

end subroutine get_wpi

!-----------------------------------------------------------------------
!+
!  Get recombination energy and cv_eff=Cv/mu/Rgas given rho and T
!+
!-----------------------------------------------------------------------
subroutine get_erec_cveff(logd,T,X,Y,erec,cveff,derecdT,dcveffdlnT)
 real, intent(in)  :: logd,T,X,Y
 real, intent(out) :: erec,cveff
 real, intent(out), optional :: derecdT,dcveffdlnT
 real :: e(1:4),xi(1:4),zi(1:4)
 real                        :: lnT,cveff2

! CAUTION: This is only a poor man's way of implementing recombination energy.
!          It only should be used for -3.5<logQ<-6 where logQ=logrho-2logT+12.

 e(1) = eion(1)*X*0.5
 e(2) = eion(2)*X
 e(3) = eion(3)*Y*0.25
 e(4) = eion(4)*Y*0.25

 if (present(derecdT).or.present(dcveffdlnT)) then
    call get_xion(logd,T,Y,xi,zi)
 else
    call get_xion(logd,T,Y,xi)
 endif

 erec = sum(e(1:4)*xi(1:4))
 if (present(derecdT)) then
    derecdT = sum(e(1:4)*zi(1:4))
 endif

 lnT = log(T)
 cveff = get_cveff(lnT,xi,X,Y)
 if (present(dcveffdlnT)) then
    cveff2 = get_cveff(lnT+dlog,xi,X,Y)
    dcveffdlnT = (cveff2-cveff)/dlog
 endif
end subroutine get_erec_cveff

!-----------------------------------------------------------------------
!+
!  Compute mean molecular weight given ionisation fractions
!+
!-----------------------------------------------------------------------
pure function imurec1(xi,X,Y)
 real, intent(in) :: xi(1:4),X,Y
 real             :: imurec1

 imurec1 = (0.5*xi(1)+xi(2))*X+0.25*(xi(3)+xi(4)-1.)*Y+0.5

end function imurec1

!-----------------------------------------------------------------------
!+
!  Get the mean molecular weight for partially ionised plasma
!+
!-----------------------------------------------------------------------
subroutine get_imurec(logd,T,X,Y,imurec,dimurecdlnT,dimurecdlnd)
 real, intent(in)  :: logd,T,X,Y
 real, intent(out) :: imurec
 real, intent(out), optional :: dimurecdlnT,dimurecdlnd
 real :: xi(1:4),zi(1:4)
 real                        :: imurec2

! CAUTION: This is only a poor man's way of implementing recombination energy.
!          It only should be used for -3.5<logQ<-6 where logQ=logrho-2logT+12.

 if (present(dimurecdlnT)) then
    call get_xion(logd,T,Y,xi,zi)
 else
    call get_xion(logd,T,Y,xi)
 endif

 imurec = imurec1(xi,X,Y)
 if (present(dimurecdlnT)) then
    dimurecdlnT = T*((0.5*zi(1)+zi(2))*X+0.25*(zi(3)+zi(4))*Y)
 endif
 if (present(dimurecdlnd)) then
    call get_xion(logd+dlog,T,Y,xi)
    imurec2 = imurec1(xi,X,Y)
    dimurecdlnd = (imurec2-imurec)/(dlog*log(10.))  ! logd is log10(rho), so convert to d/dln(rho)
 endif

end subroutine get_imurec

!-----------------------------------------------------------------------
!+
!  Get recombination energy given rho and T
!+
!-----------------------------------------------------------------------
real function get_erec(logd,T,X,Y)
 real, intent(in) :: logd,T,X,Y
 real :: e(1:4),xi(1:4)

! CAUTION: This is only a poor man's way of implementing recombination energy.
!          It only should be used for -3.5<logQ<-6 where logQ=logrho-2logT+12.

 e(1) = eion(1)*X*0.5
 e(2) = eion(2)*X
 e(3) = eion(3)*Y*0.25
 e(4) = eion(4)*Y*0.25

 call get_xion(logd,T,Y,xi)

 get_erec = sum(e(1:4)*xi(1:4))

end function get_erec

!-----------------------------------------------------------------------
!+
!  Get recombination energy components
!+
!-----------------------------------------------------------------------
subroutine get_erec_components(logd,T,X,Y,erec)
 real, intent(in)  :: logd,T,X,Y
 real, intent(out) :: erec(4)
 real :: e(1:4),xi(1:4)

 e(1) = eion(1)*X*0.5
 e(2) = eion(2)*X
 e(3) = eion(3)*Y*0.25
 e(4) = eion(4)*Y*0.25

 call get_xion(logd,T,Y,xi)
 erec = e*xi

end subroutine get_erec_components

!----------------------------------------------------------------
!+
!  Calculate thermal (gas + radiation internal energy) energy of a
!  gas particle. Inputs and outputs in code units
!+
!----------------------------------------------------------------
subroutine calc_thermal_energy(particlemass,ieos,vxyzu,presi,tempi,ethi,densi,rad)
 use dim,              only:do_radiation
 use part,             only:iradxi
 use eos_idealplusrad, only:get_idealgasplusrad_tempfrompres,get_idealplusrad_enfromtemp
 use physcon,          only:radconst,Rg
 use units,            only:unit_density,unit_pressure,unit_ergg,unit_pressure
 integer, intent(in)  :: ieos
 real,    intent(in)  :: particlemass,presi,tempi,vxyzu(4),densi
 real,    intent(out) :: ethi
 real,    intent(in), optional :: rad(:)
 real                :: densi_cgs,mui

 select case (ieos)
 case(10,20) ! calculate just gas + radiation thermal energy
    densi_cgs = densi*unit_density
    mui = densi_cgs * Rg * tempi / (presi*unit_pressure - radconst * tempi**4 / 3.) ! Get mu from pres and temp
    call get_idealplusrad_enfromtemp(densi_cgs,tempi,mui,ethi)
    ethi = particlemass * ethi / unit_ergg
 case default ! assuming internal energy = thermal energy
    ethi = particlemass * vxyzu(4)
    if (do_radiation) ethi  = ethi + particlemass*rad(iradxi)
 end select

end subroutine calc_thermal_energy

!----------------------------------------------------------------
!+
!  Solves three Saha equations simultaneously to return ion
!  fractions of hydrogen and helium. Assumes inputs in cgs units
!+
!----------------------------------------------------------------
subroutine ionisation_fraction(dens,temp,X,Y,xh0,xh1,xhe0,xhe1,xhe2)
 use physcon,     only:twopi,kboltz,eV,planckh,mass_electron_cgs,mass_proton_cgs
 use vectorutils, only:matrixinvert3D
 use io,          only:fatal
 real, intent(in)  :: dens,temp,X,Y
 real, intent(out) :: xh0,xh1,xhe0,xhe1,xhe2
 real                 :: n,nh,nhe
 real                 :: A,B,C,const
 real                 :: xh1g,xhe1g,xhe2g
 real                 :: f,g,h
 real, parameter      :: chih0=13.598,chihe0=24.587,chihe1=54.418
 real :: M(3,3),M_inv(3,3)
 real :: dx(3)
 integer              :: i,ierr

 nh = X * dens / mass_proton_cgs
 nhe = Y * dens / (4. * mass_proton_cgs)
 n = nh + nhe

 const = (sqrt(twopi * mass_electron_cgs * kboltz) / planckh)**3 / n

 A = 1. * const * temp**(1.5) * exp(-chih0 * eV / (kboltz * temp))
 B = 4. * const * temp**(1.5) * exp(-chihe0 * eV / (kboltz * temp))
 C = 1. * const * temp**(1.5) * exp(-chihe1 * eV / (kboltz * temp))

 xh1g = 0.4
 xhe1g = 0.3
 xhe2g = 0.2

 do i=1,50
    f = xh1g * (xh1g + xhe1g + 2*xhe2g) - A * ((nh/n) - xh1g)
    g = xhe1g * (xh1g + xhe1g + 2*xhe2g) - B * ((nhe/n) - xhe1g - xhe2g)
    h = xhe2g * (xh1g + xhe1g + 2*xhe2g) - C * xhe1g

    M(1,:) = (/ 2*xh1g + xhe1g + 2*xhe2g + A, xh1g, 2*xh1g /)
    M(2,:) = (/ xhe1g, xh1g + 2*xhe1g + 2*xhe2g + B, 2*xhe1g + B /)
    M(3,:) = (/ xhe2g, xhe2g - C, xh1g + xhe1g + 4*xhe2g /)

    call matrixinvert3D(M,M_inv,ierr)
    if (ierr /= 0) call fatal("ionisation_fraction","Error inverting matrix")

    dx = matmul(M_inv, (/ -f, -g, -h/))

    xh1g = xh1g + dx(1)
    xhe1g = xhe1g + dx(2)
    xhe2g = xhe2g + dx(3)
 enddo

 xh1 = max(xh1g * n / nh,1.e-99)
 xhe1 = max(xhe1g * n / nhe,1.e-99)
 xhe2 = max(xhe2g * n / nhe,1.e-99)
 xh0 = ((nh/n) - xh1g) * n / nh
 xhe0 = ((nhe/n) - xhe1g - xhe2g) * n / nhe

end subroutine ionisation_fraction

end module ionization_mod
