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

 real, allocatable, public  :: eion(:)
 logical, public            :: done_ion_setup = .false.
 real, allocatable, private :: logeion(:),arec(:),brec(:),crec(:),drec(:)
 real, private              :: frec,Trot,Tvib,sigrot,sigvib

 public:: cvmol
 private::rapid_tanh,rapid_dtanh,rapid_sigm,rapid_dsigm,&
          dcvmoldlnT,get_cveff,get_dcveffdlnT,imurec1

contains

!-----------------------------------------------------------------------
!+
!  Rapid hyperbolic tangent function for scalars
!+
!-----------------------------------------------------------------------
elemental function rapid_tanh(x)
 real, intent(in) :: x
 real             :: u,u2,t,rapid_tanh

 u = abs(x)*(72./55.)

 if (u <= 1.) then
    u2 = u*u
    rapid_tanh = x*(1.-u2*(2./11.-7./275.*u2))
 elseif (u < 5.) then
    t = 5.-u
    rapid_tanh = sign(1.-t**5/2880.,x)
 else
    rapid_tanh = sign(1.,x)
 endif

end function rapid_tanh

!-----------------------------------------------------------------------
!+
!  Rapid hyperbolic tangent derivative (1/cosh^2))
!+
!-----------------------------------------------------------------------
elemental function rapid_dtanh(x)
 real, intent(in) :: x
 real             :: u,u2,rapid_dtanh

 u = abs(x)*(72./55.)

 if (u <= 1.) then
    u2 = u*u
    rapid_dtanh = 1.-u2*(6./11.-7./55.*u2)
 elseif (u < 5.) then
    rapid_dtanh = (5.-u)**4/440.
 else
    rapid_dtanh = 0.
 endif

end function rapid_dtanh

!-----------------------------------------------------------------------
!+
!  Rapid sigmoidal function x/(1+|x|^n)^(1/n)
!+
!-----------------------------------------------------------------------
function rapid_sigm(x)
 real, intent(in) :: x
 real             :: ax,t,rapid_sigm

 ax = abs(x)

 if (ax <= 0.5) then
    rapid_sigm = x
 elseif (ax < 1.5) then
    t = 1.5-ax
    rapid_sigm = sign(1.-t**3*(1.-0.5*t),x)
 else
    rapid_sigm = sign(1.,x)
 endif

end function rapid_sigm

!-----------------------------------------------------------------------
!+
!  Rapid sigmoidal derivative
!+
!-----------------------------------------------------------------------
elemental function rapid_dsigm(x)
 real, intent(in) :: x
 real :: ax,t,rapid_dsigm

 ax = abs(x)

 if (ax <= 0.5) then
    rapid_dsigm = 1.
 elseif (ax < 1.5) then
    t = 1.5 - ax
    rapid_dsigm = t*t*(3.-2.*t)
 else
    rapid_dsigm = 0.
 endif

end function rapid_dsigm

!-----------------------------------------------------------------------
!+
!  Set up all fitting coefficients
!+
!-----------------------------------------------------------------------
subroutine ionization_setup
 use physcon, only:Rg

 if (.not. done_ion_setup) then
    allocate(eion(1:4),arec(1:4),brec(1:4),crec(1:4),drec(1:4),logeion(1:4))
 endif

 eion(1) = 4.36e12   ! H2   [erg/mol]
 eion(2) = 1.312e13  ! HI   [erg/mol]
 eion(3) = 2.3723e13 ! HeI  [erg/mol]
 eion(4) = 5.2505e13 ! HeII [erg/mol]
 logeion(1:4) = log10(eion(1:4)/Rg)

 ! These fitting parameters are tuned for eosDT in the range X=0.6-0.8
 frec = 0.005
 arec(1:4) = (/ 0.753, 0.821, 0.829, 0.846 /)
 brec(1:4) = (/ 0.055, 0.055, 0.055, 0.055 /)
 crec(1:4) = (/ 0.02, 0.025, 0.015, 0.015 /)
 drec(1:4) = (/ 0.05, 0.05, 0.05, 0.05 /)

 ! Parameters for molecular hydrogen specific heat capacity
 Trot = log(130.)  ! Rotation temperature
 Tvib = log(2000.) ! Vibration temperature
 sigrot = 0.7
 sigvib = 0.7

 done_ion_setup = .true.

end subroutine ionization_setup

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
!  Get d(cvmol)/dlnT
!+
!-----------------------------------------------------------------------
function dcvmoldlnT(lnT)
 real, intent(in) :: lnT
 real             :: dcvmoldlnT

 dcvmoldlnT = 0.5*( rapid_dsigm((lnT-Trot)/sigrot)/sigrot &
                  + rapid_dsigm((lnT-Tvib)/sigvib)/sigvib )

end function dcvmoldlnT

!-----------------------------------------------------------------------
!+
!  Compute Cv/(mu*Rgas). Becomes complicated when H2 is present.
!+
!-----------------------------------------------------------------------
function get_cveff(lnT,xion,X,Y) result(cveff)
 real, intent(in) :: lnT,xion(1:4),X,Y
 real             :: cveff,Xmol

 Xmol = (1.-xion(1))*X

 cveff = 1.5*( 0.5 *(1.+2.*xion(2))*xion(1)*X &
                + 0.25*(xion(3)+xion(4)-1.)*Y &
                + 0.5 *(1.-Xmol) )

 if (Xmol > 0.) cveff = cveff + 0.5*cvmol(lnT)*Xmol

end function get_cveff

!-----------------------------------------------------------------------
!+
!  Get ionisation fractions and their derivatives given rho and T
!+
!-----------------------------------------------------------------------
subroutine get_xion(logd,T,Y,xion,dxiondlnT,dxiondlnd)
 use io, only:fatal
 real, intent(in)     :: logd,T,Y
 real, intent(out)    :: xion(1:4)
 real, intent(out), optional :: dxiondlnT(1:4),dxiondlnd(1:4)
 real                        :: logQ,logT,Yfac
 real, dimension(1:4) :: Ttra,width,arg,dwidthdQ,dargdQ,dxdarg
 real, parameter      :: iln10 = 1./log(10.)

 logT = log10(T)
 logQ = max(-14.,logd)-2.*logT+12.

 Yfac = 1.-frec*Y

 Ttra (1:4) = Yfac*arec(1:4)*logeion(1:4)+brec(1:4)*logQ
 width(1:4) = Ttra(1:4)*crec(1:4)*(1.+drec(1:4)*logQ)
 arg  (1:4) = (logT-Ttra(1:4))/width(1:4)

 xion(1:4) = 0.5*(rapid_tanh(arg(1:4)) + 1.)

 if (present(dxiondlnT) .or. present(dxiondlnd)) then
    dwidthdQ(1:4) = crec(1:4)*( brec(1:4)*(1.+drec(1:4)*logQ) &
                             + drec(1:4)*Ttra(1:4) )
    dargdQ(1:4) = -(brec(1:4)+arg(1:4)*dwidthdQ(1:4)) / width(1:4)
    dxdarg(1:4) = rapid_dtanh(arg(1:4))*0.5

    if (present(dxiondlnT)) then
       dxiondlnT(1:4) = dxdarg(1:4) &
               * (1./width(1:4)-2.*dargdQ(1:4)) &
               * (iln10/T)
    endif

    if (present(dxiondlnd)) then
       if (logd > -14.) then
          dxiondlnd(1:4) = dxdarg(1:4)*dargdQ(1:4)*iln10
       else
          dxiondlnd(1:4) = 0.
       endif
    endif
 endif

 if (any(xion<0)) then
    print*,xion
    call fatal('ionization','negative ionization fraction')
 endif

end subroutine get_xion

!-----------------------------------------------------------------------
!+
!  Get d(cv_eff) / dlnT
!+
!-----------------------------------------------------------------------
function get_dcveffdlnT(lnT,xion,q,X,Y) result(dcveff)
 real, intent(in) :: lnT,xion(1:4),q(1:4),X,Y
 real             :: dcveff,Xmol

 dcveff = 1.5*( X*xion(1)*q(2) + 0.25*Y*(q(3)+q(4)) )

 if (xion(1) < 1.) then
    Xmol = (1.-xion(1))*X

    dcveff = dcveff &
          + X*q(1)*(1.5*(1.+xion(2))-0.5*cvmol(lnT)) &
          + 0.5*Xmol*dcvmoldlnT(lnT)
 endif

end function get_dcveffdlnT

!-----------------------------------------------------------------------
!+
!  Get recombination energy and cv_eff=Cv/mu/Rgas given rho and T
!+
!-----------------------------------------------------------------------
subroutine get_erec_cveff(logd,T,X,Y,erec,cveff,derecdT,dcveffdlnT)
 real, intent(in)  :: logd,T,X,Y
 real, intent(out) :: erec,cveff
 real, intent(out), optional :: derecdT,dcveffdlnT
 real :: lnT,e(1:4),xi(1:4),zi(1:4)

! CAUTION: This is only a poor man's way of implementing recombination energy.
!          It only should be used for -8<logQ<-3.5 where logQ=logrho-2logT+12.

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
 if (present(derecdT)) derecdT = sum(e(1:4)*zi(1:4))

 lnT = log(T)
 cveff = get_cveff(lnT,xi,X,Y)
 if (present(dcveffdlnT)) dcveffdlnT = get_dcveffdlnT(lnT,xi,T*zi,X,Y)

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
 real, dimension(1:4) :: xi,zi,zid

 if (present(dimurecdlnT) .and. present(dimurecdlnd)) then
    call get_xion(logd,T,Y,xi,dxiondlnT=zi,dxiondlnd=zid)
 elseif (present(dimurecdlnT)) then
    call get_xion(logd,T,Y,xi,dxiondlnT=zi)
 elseif (present(dimurecdlnd)) then
    call get_xion(logd,T,Y,xi,dxiondlnd=zid)
 else
    call get_xion(logd,T,Y,xi)
 endif

 imurec = imurec1(xi,X,Y)
 if (present(dimurecdlnT)) then
    dimurecdlnT = T*((0.5*zi(1)+zi(2))*X+0.25*(zi(3)+zi(4))*Y)
 endif

 if (present(dimurecdlnd)) then
    dimurecdlnd = (0.5*zid(1)+zid(2))*X + 0.25*(zid(3)+zid(4))*Y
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
