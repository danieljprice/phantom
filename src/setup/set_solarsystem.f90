!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setsolarsystem
!
! Setup asteroid orbits using data from the IAU Minor Planet Center
!
! :References: https://minorplanetcenter.net/data
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: datautils, ephemeris, fileutils, mpc, orbits, part,
!   physcon, setasteroid, setbinary, units, vectorutils
!
 implicit none
 !
 ! bodies added by add_sun_and_planets, in this order
 !
 integer,          parameter, public :: nplanets = 10
 character(len=*), parameter, public :: planet_name(nplanets) = &
     (/'sun    ',&
       'mercury', &
       'venus  ', &
       'earth  ', &
       'moon   ', &
       'mars   ', &
       'jupiter', &
       'saturn ', &
       'uranus ', &
       'neptune'/)

 public :: set_minor_planets
 public :: add_body,add_sun_and_planets,add_dwarf_planets,print_encounter
 public :: print_obliquity,ecliptic_vector,get_spin_period,print_spin

 private

contains
!----------------------------------------------------------------
!+
!  set up asteroids as a population of dust particles
!+
!----------------------------------------------------------------
subroutine set_minor_planets(npart,npartoftype,massoftype,xyzh,vxyzu,mtot,itype,sample_orbits)
 use part,      only:set_particle_type,nsinkproperties
 use physcon,   only:au
 use units,     only:udist
 use datautils, only:find_datafile
 use mpc,       only:read_mpc,mpc_entry
 use setbinary, only:set_binary
 integer, intent(inout) :: npart,npartoftype(:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:),massoftype(:)
 real,    intent(in)    :: mtot
 integer, intent(in)    :: itype
 logical, intent(in), optional :: sample_orbits
 integer :: nbodies,nsample,n,i,j,nptmass,ierr
 real    :: xyzmh_ptmass(nsinkproperties,2),vxyz_ptmass(3,2),hpart
 character(len=120) :: filename
 type(mpc_entry), allocatable :: dat(:)

 nsample = 1
 if (present(sample_orbits)) then
    ! can place many particles evenly sampling the orbit if desired
    if (sample_orbits) nsample = 100
 endif

 nbodies = 0
 filename = find_datafile('Distant.txt',url='https://www.minorplanetcenter.net/iau/MPCORB/')
 call read_mpc(filename,nbodies,dat=dat)
 print "(a,i0,a)",' read orbital data for ',nbodies,' minor planets'

 n = 0
 hpart  = 1.*au/udist/nsample

 do i=1,nbodies
    !
    ! for each solar system object get the xyz positions from the orbital parameters
    !
    !print*,i,'aeiOwM=',dat(i)%a,dat(i)%ecc,dat(i)%inc,dat(i)%O,dat(i)%w,dat(i)%M
    do j=1,nsample
       nptmass = 0
       n = n + 1
       if (nsample==1) then
          call set_binary(mtot,epsilon(0.),dat(i)%a,dat(i)%ecc,0.02,1.e-15,&
                    xyzmh_ptmass,vxyz_ptmass,nptmass,ierr,incl=dat(i)%inc,&
                    arg_peri=dat(i)%w,posang_ascnode=dat(i)%O,&
                    mean_anomaly=dat(i)%M,verbose=.false.)
       else
          call set_binary(mtot,epsilon(0.),dat(i)%a,dat(i)%ecc,0.02,1.e-15,&
                    xyzmh_ptmass,vxyz_ptmass,nptmass,ierr,incl=dat(i)%inc,&
                    arg_peri=dat(i)%w,posang_ascnode=dat(i)%O,&
                    f=360.*(n-1)/nsample,verbose=.false.)
       endif
       !
       ! now delete the point masses but set a dust particle as the secondary
       !
       xyzh(1:3,n)  = xyzmh_ptmass(1:3,2)
       xyzh(4,n)    = hpart  ! give a random length scale as the smoothing length
       vxyzu(1:3,n) = vxyz_ptmass(1:3,2)
       call set_particle_type(n,itype)
    enddo

 enddo
 !
 ! set mass of all the minor bodies equal
 !
 print "(a)"
 npart = npart + nbodies*nsample
 npartoftype(itype) = npartoftype(itype) + nbodies*nsample
 massoftype(itype) = 1.e-20

end subroutine set_minor_planets

!----------------------------------------------------------------
!+
!  setup the solar system planets by querying their ephemeris
!  from the JPL server
!+
!----------------------------------------------------------------
subroutine add_sun_and_planets(nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,nerr,epoch)
 integer,          intent(inout) :: nptmass
 real,             intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,             intent(in)    :: mtot
 integer,          intent(out)   :: nerr
 character(len=*), intent(in), optional :: epoch
 integer :: i,ierr

 nerr = 0
 do i=1,nplanets
    if (present(epoch)) then
       call add_body(planet_name(i),nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,ierr,epoch=epoch)
    else
       call add_body(planet_name(i),nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,ierr)
    endif
    nerr = nerr + ierr
 enddo

end subroutine add_sun_and_planets

!----------------------------------------------------------------
!+
!  setup the solar system dwarf planets by querying their ephemeris
!  from the JPL server
!+
!----------------------------------------------------------------
subroutine add_dwarf_planets(nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,nerr,epoch)
 integer,          intent(inout) :: nptmass
 real,             intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,             intent(in)    :: mtot
 integer,          intent(out)   :: nerr
 character(len=*), intent(in), optional :: epoch
 integer,          parameter :: nbodies = 5
 character(len=*), parameter :: planet_name(nbodies) = &
       (/'ceres   ',&
         'pluto   ', &
         'eris    ', &
         'makemake', &
         'haumea  '/)
 integer :: i,ierr

 nerr = 0
 do i=1,nbodies
    if (present(epoch)) then
       call add_body(planet_name(i),nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,ierr,epoch=epoch)
    else
       call add_body(planet_name(i),nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,ierr)
    endif
    nerr = nerr + ierr
 enddo

end subroutine add_dwarf_planets

!----------------------------------------------------------------
!+
!  setup a body in the solar system by querying their ephemeris
!  from the JPL server
!+
!----------------------------------------------------------------
subroutine add_body(body_name,nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,ierr,epoch,rotper,J2,moi)
 use ephemeris, only:get_ephemeris,get_ephemeris_vectors,nelem,nstate,irotper,iJ2el,imoi,irotrate
 use units,     only:umass,udist,unit_velocity
 use physcon,   only:gg,km,solarm,solarr,earthm,au,pi
 use setbinary, only:set_binary
 use fileutils, only:lcase
 character(len=*), intent(in)    :: body_name
 integer,          intent(inout) :: nptmass
 real,             intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,             intent(in)    :: mtot
 integer,          intent(out)   :: ierr
 character(len=*), intent(in), optional :: epoch
 real,             intent(out), optional :: rotper  ! rotation period in hours (0 if unknown, < 0 if retrograde)
 real,             intent(out), optional :: J2      ! J2 gravitational moment (0 if unknown)
 real,             intent(out), optional :: moi     ! moment of inertia factor C/(MR^2) (0 if unknown)
 real    :: elems(nelem)
 real    :: state(nstate)
 real    :: xyz_tmp(size(xyzmh_ptmass(:,1)),2),vxyz_tmp(3,2),gm_cgs
 real    :: mbody,rbody,a,e,inc,O,w,f
 integer :: ntmp
 logical :: got_elem(nelem),got_state(nstate)
 character(len=20) :: obj
 logical :: is_satellite

 ierr = 0
 if (present(rotper)) rotper = 0.
 if (present(J2)) J2 = 0.
 if (present(moi)) moi = 0.
 obj = trim(adjustl(lcase(body_name)))
 is_satellite = (obj=='phobos' .or. obj=='deimos')
 if (obj=='sun') then
    !
    ! add the Sun, ideally would add here its motion
    ! around the solar system barycentre
    !
    nptmass = nptmass + 1
    xyzmh_ptmass(:,nptmass) = 0.
    xyzmh_ptmass(4,nptmass) = solarm/umass
    xyzmh_ptmass(5,nptmass) = solarr/udist
    vxyz_ptmass(:,nptmass) = 0.
    return
 endif

 if (present(epoch)) then
    elems = get_ephemeris(obj,got_elem,ierr,epoch=epoch)
 else
    elems = get_ephemeris(obj,got_elem,ierr)
 endif
 if (ierr > 0 .or. .not.any(got_elem)) then
    print "(a)",' ERROR: could not read ephemeris data for '//body_name
    ierr = 1
    return ! skip if error reading ephemeris file
 endif
 if (present(rotper)) then
    if (got_elem(irotper)) then
       rotper = elems(irotper)
    elseif (got_elem(irotrate) .and. abs(elems(irotrate)) > 0.) then
       rotper = 2.*pi/elems(irotrate)/3600.  ! negative for retrograde rotation
    endif
 endif
 if (present(J2) .and. got_elem(iJ2el)) J2 = elems(iJ2el)
 if (present(moi) .and. got_elem(imoi)) moi = elems(imoi)

 !
 ! natural satellites: heliocentric osculating elements are not valid
 ! Keplerian orbits about the Sun, so use heliocentric state vectors
 ! from Horizons (same Sun-centred frame as the planets and Apophis)
 !
 if (is_satellite) then
    gm_cgs = elems(7)*km**3
    if (got_elem(7) .and. gm_cgs > 0.) then
       mbody = (gm_cgs/gg)/umass
    else
       mbody = 0.
    endif
    if (got_elem(8)) then
       rbody = elems(8)*km/udist
    else
       rbody = 0.01
    endif
    if (present(epoch)) then
       state = get_ephemeris_vectors(obj,'10',got_state,ierr,epoch=epoch)
    else
       state = get_ephemeris_vectors(obj,'10',got_state,ierr)
    endif
    if (ierr > 0 .or. .not.all(got_state)) then
       print "(a)",' ERROR: could not read heliocentric state for '//body_name
       ierr = 1
       return
    endif
    nptmass = nptmass + 1
    xyzmh_ptmass(1:3,nptmass) = state(1:3)*km/udist
    xyzmh_ptmass(4,nptmass) = mbody
    xyzmh_ptmass(5,nptmass) = rbody
    vxyz_ptmass(1:3,nptmass) = state(4:6)*km/unit_velocity
    print "(1x,a,1pg11.4,a)", '           radius = ',elems(8),' km'
    print "(1x,a,3(1x,1pg10.3))",' x = ',xyzmh_ptmass(1:3,nptmass)
    print "(1x,a,3(1x,1pg10.3))",' v = ',vxyz_ptmass(1:3,nptmass)
    return
 endif

 a   = elems(1)*km/udist
 e   = elems(2)
 inc = elems(3)
 O   = elems(4)
 w   = elems(5)
 f   = elems(6)
 gm_cgs = elems(7)*km**3
 mbody  = (gm_cgs/gg)/umass
 rbody = elems(8)*km/udist
 print "(1x,a,1pg11.4)",   '           m/msun = ',mbody*umass/solarm
 print "(1x,a,1pg11.4)",   '         m/mearth = ',mbody*umass/earthm
 print "(1x,a,1pg11.4,a)", '                a = ',a*udist/au,' au'
 print "(1x,a,1pg11.4,a)", '           radius = ',elems(8),' km'
 print "(1x,a,1pg11.4,a)", '          density = ',elems(9),' g/cm^3'
 !
 ! set_binary measures Omega as a position angle (from the y axis), but
 ! ecliptic elements measure it from the x axis (vernal equinox): subtract
 ! 90 deg so element-based bodies share the frame of the state vectors
 !
 ntmp = 0
 call set_binary(mtot,0.,a,e,0.01,rbody,&
      xyz_tmp,vxyz_tmp,ntmp,ierr,incl=inc,&
      arg_peri=w,posang_ascnode=O-90.,f=f,verbose=.false.)

 ! add a point mass for each body
 nptmass = nptmass + 1
 xyzmh_ptmass(1:3,nptmass) = xyz_tmp(1:3,2)
 xyzmh_ptmass(4,nptmass) = mbody
 xyzmh_ptmass(5,nptmass) = rbody
 vxyz_ptmass(1:3,nptmass) = vxyz_tmp(1:3,2)
 print "(1x,a,3(1x,1pg10.3))",' x = ',xyz_tmp(1:3,2)
 print "(1x,a,3(1x,1pg10.3))",' v = ',vxyz_tmp(1:3,2)

end subroutine add_body

!----------------------------------------------------------------
!+
!  print the encounter of a small body with a body of mass mp and
!  radius rp, given the separation dr and relative velocity dv
!+
!----------------------------------------------------------------
subroutine print_encounter(name,mp,rp,dr,dv)
 use orbits,  only:get_pericentre_distance,get_eccentricity
 use units,   only:udist,in_units
 use physcon, only:km
 character(len=*), intent(in) :: name
 real,             intent(in) :: mp,rp,dr(3),dv(3)
 real :: rperi,sep

 rperi = get_pericentre_distance(mp,dr,dv)
 sep   = norm2(dr)
 print "(a)",' encounter with '//trim(name)//':'
 print "(a,1pg10.3,a,1pg10.3,a)",' pericentre distance = ',rperi*udist/km,' km (',rperi/rp,' radii)'
 print "(a,1pg10.3)",' eccentricity = ',get_eccentricity(mp,dr,dv)
 print "(a,1pg10.3,a,1pg10.3,a)",' separation (initial) = ',sep*udist/km,' km (',sep/rp,' radii)'
 print "(a,1pg10.3,a)",' relative velocity = ',in_units(norm2(dv),'km/s'),' km/s'

end subroutine print_encounter

!----------------------------------------------------------------
!+
!  print the angle between a spin axis and the normal to the orbit
!  about a body, given the separation dr and relative velocity dv
!  (0 = prograde spin, > 90 deg = retrograde)
!+
!----------------------------------------------------------------
subroutine print_obliquity(name,spin_axis,dr,dv)
 use vectorutils, only:cross_product,unitvec
 use physcon,     only:pi
 character(len=*), intent(in) :: name
 real,             intent(in) :: spin_axis(3),dr(3),dv(3)
 real :: cosobl

 cosobl = dot_product(unitvec(spin_axis),unitvec(cross_product(dr,dv)))
 print "(a,f7.2,a)",' angle between spin axis and orbit normal about '//trim(name)//' = ',&
       acos(max(-1.,min(1.,cosobl)))*180./pi,' deg'

end subroutine print_obliquity

!----------------------------------------------------------------
!+
!  unit vector in the ecliptic frame of the ephemeris (x towards the
!  vernal equinox) from ecliptic longitude and latitude in degrees
!+
!----------------------------------------------------------------
pure function ecliptic_vector(lambda,beta) result(n)
 use physcon, only:pi
 real, intent(in) :: lambda,beta
 real :: n(3),lam,bet

 lam = lambda*pi/180.
 bet = beta*pi/180.
 n = (/cos(bet)*cos(lam),cos(bet)*sin(lam),sin(bet)/)

end function ecliptic_vector

!----------------------------------------------------------------
!+
!  spin period in code units: the rotation period from the ephemeris
!  (rotper_hrs) if 'auto', else a time (e.g. 30.56 hr; code units if no units)
!+
!----------------------------------------------------------------
real function get_spin_period(string,rotper_hrs,ierr) result(period)
 use units,   only:utime,in_code_units
 use physcon, only:hours
 character(len=*), intent(in)  :: string
 real,             intent(in)  :: rotper_hrs
 integer,          intent(out) :: ierr

 if (trim(adjustl(string))=='auto') then
    ierr = 0
    period = abs(rotper_hrs)*hours/utime
    if (period <= 0.) print "(a)",' WARNING: no rotation period in the ephemeris: no spin'
 else
    period = in_code_units(string,ierr,unit_type='time')
 endif

end function get_spin_period

!----------------------------------------------------------------
!+
!  print the spin of sink ibody, and the angle between its spin axis
!  and its orbit normal about the Sun and, if there are planets,
!  about planet iplanet (without planets the Sun is absent and the
!  body orbits the origin)
!+
!----------------------------------------------------------------
subroutine print_spin(name,period_s,spin_axis,m_body,r_body,ibody,iplanet,planets,xyzmh_ptmass,vxyz_ptmass)
 use setasteroid, only:print_spin_period
 character(len=*), intent(in) :: name
 real,             intent(in) :: period_s,spin_axis(3),m_body,r_body
 integer,          intent(in) :: ibody,iplanet
 logical,          intent(in) :: planets
 real,             intent(in) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 integer, parameter :: isun = 1
 real :: x0(3),v0(3)

 call print_spin_period(name,period_s,spin_axis,m_body,r_body)
 x0 = 0.
 v0 = 0.
 if (planets) then
    x0 = xyzmh_ptmass(1:3,isun)
    v0 = vxyz_ptmass(1:3,isun)
 endif
 call print_obliquity(planet_name(isun),spin_axis,xyzmh_ptmass(1:3,ibody)-x0,vxyz_ptmass(1:3,ibody)-v0)
 if (planets) call print_obliquity(planet_name(iplanet),spin_axis,&
    xyzmh_ptmass(1:3,ibody)-xyzmh_ptmass(1:3,iplanet),vxyz_ptmass(1:3,ibody)-vxyz_ptmass(1:3,iplanet))

end subroutine print_spin

end module setsolarsystem
