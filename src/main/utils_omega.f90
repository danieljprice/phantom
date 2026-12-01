!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module orbital_freq
!
! Characteristic (Keplerian) orbital frequency Omega at a given position,
! used by physics that needs a local dynamical timescale, e.g. the
! Stokes number in dust growth or the cooling time in Gammie cooling
!
! :References: None
!
! :Owner: Not Committed Yet
!
! :Runtime parameters:
!   - iomega      : *Omega from (0=origin,1=one sink,2=all sinks,3=stellar wind)*
!   - isink_omega : *sink used for Omega*
!
! :Dependencies: infile_utils, part
!
 implicit none

 integer, parameter, public :: iomega_origin = 0, &  ! Keplerian about central mass at the origin
                               iomega_sink   = 1, &  ! Keplerian about sink isink_omega
                               iomega_sinks  = 2, &  ! Omega^2 = sum_i M_i/|r - r_i|^3 over all sinks
                               iomega_wind   = 3     ! v_wind/R_eff of sink isink_omega (stellar winds)

 integer, public :: iomega      = iomega_origin
 integer, public :: isink_omega = 1

 public :: get_omega,check_omega_options,write_options_omega,read_options_omega

 private

contains

!-----------------------------------------------------------------------
!+
!  Orbital frequency at position (xi,yi,zi), in code units with G=1.
!  Summing Omega^2 over all sinks gives Keplerian rotation about the
!  nearest star close to each star, and about the total mass far
!  from a multiple system (e.g. circumbinary discs).
!  Methods using sinks fall back to Keplerian rotation about the
!  central mass mcentral at the origin if there are no sinks
!+
!-----------------------------------------------------------------------
real function get_omega(xi,yi,zi,xyzmh_ptmass,nptmass,mcentral) result(omega)
 use part, only:ivwind,iReff
 real,    intent(in) :: xi,yi,zi,xyzmh_ptmass(:,:),mcentral
 integer, intent(in) :: nptmass
 real    :: omega2
 integer :: i,isink,imethod

 isink = min(max(isink_omega,1),nptmass)
 imethod = iomega
 if (nptmass < 1) imethod = iomega_origin

 omega = 0.
 select case(imethod)
 case(iomega_sink)
    omega = omega_kep(xi,yi,zi,xyzmh_ptmass(1,isink),xyzmh_ptmass(2,isink),&
                      xyzmh_ptmass(3,isink),xyzmh_ptmass(4,isink))
 case(iomega_sinks)
    omega2 = 0.
    do i=1,nptmass
       omega2 = omega2 + omega_kep(xi,yi,zi,xyzmh_ptmass(1,i),xyzmh_ptmass(2,i),&
                                   xyzmh_ptmass(3,i),xyzmh_ptmass(4,i))**2
    enddo
    omega = sqrt(omega2)
 case(iomega_wind)
    if (xyzmh_ptmass(iReff,isink) > 0.) omega = xyzmh_ptmass(ivwind,isink)/xyzmh_ptmass(iReff,isink)
 case default
    omega = omega_kep(xi,yi,zi,0.,0.,0.,mcentral)
 end select

end function get_omega

!-----------------------------------------------------------------------
!+
!  Keplerian frequency at (xi,yi,zi) about a point mass m at (x0,y0,z0)
!+
!-----------------------------------------------------------------------
pure real function omega_kep(xi,yi,zi,x0,y0,z0,m) result(omega)
 real, intent(in) :: xi,yi,zi,x0,y0,z0,m
 real :: r2

 r2 = (xi-x0)**2 + (yi-y0)**2 + (zi-z0)**2
 if (r2 > 0. .and. m > 0.) then
    omega = sqrt(m)*r2**(-0.75)
 else
    omega = 0.
 endif

end function omega_kep

!-----------------------------------------------------------------------
!+
!  sanity checks on the method used to compute Omega
!+
!-----------------------------------------------------------------------
subroutine check_omega_options(nptmass,mcentral,nerror,nwarn)
 integer, intent(in)    :: nptmass
 real,    intent(in)    :: mcentral
 integer, intent(inout) :: nerror,nwarn

 if (iomega == iomega_origin .and. nptmass > 0) then
    print "(a)",' WARNING: Omega computed about the origin (iomega=0) but sink particles are present'
    nwarn = nwarn + 1
 endif
 if ((iomega == iomega_origin .or. nptmass < 1) .and. mcentral <= 0.) then
    print "(a)",' ERROR: Omega is zero: no sink particles and central mass mass1 <= 0'
    nerror = nerror + 1
 endif
 if ((iomega == iomega_sink .or. iomega == iomega_wind) .and. nptmass > 0 .and. isink_omega > nptmass) then
    print "(a,i0,a,i0,a)",' ERROR: isink_omega = ',isink_omega,' but only ',nptmass,' sink particles'
    nerror = nerror + 1
 endif

end subroutine check_omega_options

!-----------------------------------------------------------------------
!+
!  write options to the input file
!+
!-----------------------------------------------------------------------
subroutine write_options_omega(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 write(iunit,"(/,a)") '# how to calculate the orbital frequency Omega'
 call write_inopt(iomega,'iomega','Omega from (0=origin,1=one sink,2=all sinks,3=stellar wind)',iunit)
 if (iomega == iomega_sink .or. iomega == iomega_wind) call write_inopt(isink_omega,'isink_omega','sink used for Omega',iunit)

end subroutine write_options_omega

!-----------------------------------------------------------------------
!+
!  read options from the input file
!+
!-----------------------------------------------------------------------
subroutine read_options_omega(db,nerr)
 use infile_utils, only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

 call read_inopt(iomega,'iomega',db,errcount=nerr,min=0,max=3,default=iomega)
 call read_inopt(isink_omega,'isink_omega',db,errcount=nerr,min=1,default=isink_omega)

end subroutine read_options_omega

end module orbital_freq
