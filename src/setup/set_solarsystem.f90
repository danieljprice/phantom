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
!   physcon, setbinary, units, vectorutils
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
 integer, parameter, public :: iearth = 4  ! index of the Earth in planet_name
 !
 ! equatorial radius (km), J2 and moment of inertia factor C/(MR^2)
 ! of the planets and the Moon, from the NASA planetary fact sheets
 ! (zero for the Sun, which is not made oblate)
 !
 real, parameter :: planet_req(nplanets) = &
    (/0.,      &  ! sun
      2440.5,  &  ! mercury
      6051.8,  &  ! venus
      6378.137,&  ! earth
      1738.1,  &  ! moon
      3396.2,  &  ! mars
      71492.,  &  ! jupiter
      60268.,  &  ! saturn
      25559.,  &  ! uranus
      24764./)    ! neptune
 real, parameter :: planet_J2(nplanets) = &
    (/0.,         &  ! sun
      5.03e-5,    &  ! mercury
      4.458e-6,   &  ! venus
      1.08263e-3, &  ! earth
      2.027e-4,   &  ! moon
      1.96045e-3, &  ! mars
      1.4736e-2,  &  ! jupiter
      1.6298e-2,  &  ! saturn
      3.34343e-3, &  ! uranus
      3.411e-3/)     ! neptune
 real, parameter :: planet_moi(nplanets) = &
    (/0.,     &  ! sun
      0.346,  &  ! mercury
      0.33,   &  ! venus
      0.3308, &  ! earth
      0.394,  &  ! moon
      0.366,  &  ! mars
      0.254,  &  ! jupiter
      0.210,  &  ! saturn
      0.225,  &  ! uranus
      0.23/)     ! neptune
 !
 ! right ascension and declination (deg, ICRF) of the north pole at
 ! J2000 (Archinal et al. 2018)
 !
 real, parameter :: planet_pole(2,nplanets) = reshape( &
    (/286.13,    63.87,     &  ! sun
      281.0103,  61.4155,   &  ! mercury
      272.76,    67.16,     &  ! venus
      0.,        90.,       &  ! earth
      269.9949,  66.5392,   &  ! moon
      317.269202,54.432516, &  ! mars
      268.056595,64.495303, &  ! jupiter
      40.589,    83.537,    &  ! saturn
      257.311,   -15.175,   &  ! uranus
      299.36,    43.46/),   &  ! neptune
    (/2,nplanets/))

 public :: set_minor_planets
 public :: add_body,add_sun_and_planets,add_dwarf_planets,print_encounter
 public :: ecliptic_vector,get_spin_period,print_spin
 public :: set_orbit_ecliptic

 private

contains
!----------------------------------------------------------------
!+
!  set up asteroids as a population of dust particles
!+
!----------------------------------------------------------------
subroutine set_minor_planets(npart,npartoftype,massoftype,xyzh,vxyzu,mtot,itype,sample_orbits)
 use part,      only:set_particle_type
 use physcon,   only:au
 use units,     only:udist
 use datautils, only:find_datafile
 use mpc,       only:read_mpc,mpc_entry
 integer, intent(inout) :: npart,npartoftype(:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:),massoftype(:)
 real,    intent(in)    :: mtot
 integer, intent(in)    :: itype
 logical, intent(in), optional :: sample_orbits
 integer :: nbodies,nsample,n,i,j,ierr
 real    :: x(3),v(3),hpart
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
       n = n + 1
       if (nsample==1) then
          call set_orbit_ecliptic(mtot,dat(i)%a,dat(i)%ecc,dat(i)%inc,dat(i)%O,dat(i)%w,&
                                  x,v,ierr,mean_anomaly=dat(i)%M)
       else
          call set_orbit_ecliptic(mtot,dat(i)%a,dat(i)%ecc,dat(i)%inc,dat(i)%O,dat(i)%w,&
                                  x,v,ierr,f=360.*(n-1)/nsample)
       endif
       !
       ! set a dust particle on this orbit
       !
       xyzh(1:3,n)  = x
       xyzh(4,n)    = hpart  ! give a random length scale as the smoothing length
       vxyzu(1:3,n) = v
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
subroutine add_sun_and_planets(nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,nerr,epoch,oblate)
 integer,          intent(inout) :: nptmass
 real,             intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,             intent(in)    :: mtot
 integer,          intent(out)   :: nerr
 character(len=*), intent(in), optional :: epoch
 logical,          intent(in), optional :: oblate
 integer :: i,ierr
 real    :: rotper,J2,moi
 logical :: add_J2

 add_J2 = .false.
 if (present(oblate)) add_J2 = oblate
 nerr = 0
 do i=1,nplanets
    call add_body(planet_name(i),nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,ierr,epoch=epoch,&
                  rotper=rotper,J2=J2,moi=moi)
    nerr = nerr + ierr
    ! planets (not the Sun) spin about their poles, with their J2 moment
    if (add_J2 .and. ierr==0 .and. i > 1) call set_planet_spin(i,xyzmh_ptmass(:,nptmass),rotper,J2,moi)
 enddo

end subroutine add_sun_and_planets

!----------------------------------------------------------------
!+
!  give planet i its spin angular momentum C*omega about its north
!  pole, its J2 moment and its equatorial radius (the reference
!  radius for J2). The rotation period rotper (hours, negative if
!  retrograde), J2 and C/(MR^2) are from the ephemeris where given,
!  else from the tables above
!+
!----------------------------------------------------------------
subroutine set_planet_spin(i,xyzmh,rotper,J2_in,moi_in)
 use part,    only:ispinx,ispinz,iReff,iJ2
 use units,   only:utime,udist
 use physcon, only:twopi,hours,km
 integer, intent(in)    :: i
 real,    intent(inout) :: xyzmh(:)
 real,    intent(in)    :: rotper,J2_in,moi_in
 real :: J2,moi,omega(3)

 J2  = planet_J2(i)
 moi = planet_moi(i)
 if (J2_in > 0.)  J2  = J2_in
 if (moi_in > 0.) moi = moi_in
 if (abs(rotper) <= 0. .or. J2 <= 0.) return

 omega = twopi/(rotper*hours/utime)*radec_to_ecliptic(planet_pole(1,i),planet_pole(2,i))
 xyzmh(iReff) = planet_req(i)*km/udist
 xyzmh(ispinx:ispinz) = moi*xyzmh(4)*xyzmh(iReff)**2*omega
 xyzmh(iJ2) = J2
 print "(1x,a,es10.3,a,f6.3,a,1pg10.3,a)",trim(planet_name(i))//': J2 = ',J2,', C/MR^2 = ',moi,&
       ', rotation period = ',rotper,' hr'

end subroutine set_planet_spin

!----------------------------------------------------------------
!+
!  unit vector in the ecliptic frame of the ephemeris for a direction
!  given by right ascension and declination in deg (ICRF), using the
!  IAU76 obliquity of 84381.448 arcsec, as in Horizons
!+
!----------------------------------------------------------------
function radec_to_ecliptic(ra,dec) result(n)
 use physcon, only:pi
 real, intent(in) :: ra,dec
 real :: n(3),neq(3),eps
 real, parameter :: deg = pi/180.

 eps = 84381.448/3600.*deg
 neq = (/cos(dec*deg)*cos(ra*deg),cos(dec*deg)*sin(ra*deg),sin(dec*deg)/)
 n = (/neq(1),cos(eps)*neq(2) + sin(eps)*neq(3),-sin(eps)*neq(2) + cos(eps)*neq(3)/)

end function radec_to_ecliptic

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
    call add_body(planet_name(i),nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,ierr,epoch=epoch)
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
 use ephemeris, only:get_ephemeris,get_ephemeris_vectors,nelem,nstate,irotper,iJ2el,imoi,irotrate,&
                      imasskg,iaxes
 use units,     only:umass,udist,unit_velocity
 use physcon,   only:gg,km,solarm,solarr,earthm,au,pi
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
 real    :: x(3),v(3),gm_cgs
 real    :: mbody,rbody,a,e,inc,O,w,f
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

 elems = get_ephemeris(obj,got_elem,ierr,epoch=epoch)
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
    elseif (got_elem(imasskg)) then
       mbody = elems(imasskg)*1.e3/umass
    else
       mbody = 0.
    endif
    if (got_elem(8)) then
       rbody = elems(8)*km/udist
    elseif (got_elem(iaxes)) then
       ! volume-equivalent radius of the triaxial body
       rbody = product(elems(iaxes:iaxes+2))**(1./3.)*km/udist
    else
       rbody = 0.01
    endif
    state = get_ephemeris_vectors(obj,'10',got_state,ierr,epoch=epoch)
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
    print "(1x,a,1pg11.4)",   '           m/msun = ',mbody*umass/solarm
    print "(1x,a,1pg11.4,a)", '           radius = ',rbody*udist/km,' km'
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

 call set_orbit_ecliptic(mtot,a,e,inc,O,w,x,v,ierr,f=f)

 ! add a point mass for each body
 nptmass = nptmass + 1
 xyzmh_ptmass(1:3,nptmass) = x
 xyzmh_ptmass(4,nptmass) = mbody
 xyzmh_ptmass(5,nptmass) = rbody
 vxyz_ptmass(1:3,nptmass) = v
 print "(1x,a,3(1x,1pg10.3))",' x = ',x
 print "(1x,a,3(1x,1pg10.3))",' v = ',v

end subroutine add_body

!----------------------------------------------------------------
!+
!  position x and velocity v of a massless body orbiting a mass
!  mtot at the origin, from orbital elements in the ecliptic frame:
!  the longitude of ascending node O is measured from the x axis
!  (vernal equinox) and all angles are in degrees
!+
!----------------------------------------------------------------
subroutine set_orbit_ecliptic(mtot,a,e,inc,O,w,x,v,ierr,f,mean_anomaly)
 use part,      only:nsinkproperties
 use setbinary, only:set_binary
 real,    intent(in)  :: mtot,a,e,inc,O,w
 real,    intent(out) :: x(3),v(3)
 integer, intent(out) :: ierr
 real,    intent(in), optional :: f,mean_anomaly
 real    :: xyzmh_tmp(nsinkproperties,2),vxyz_tmp(3,2)
 integer :: ntmp
 !
 ! set_binary measures Omega as a position angle (from the y axis),
 ! so subtract 90 deg to measure it from the x axis instead
 !
 ntmp = 0
 call set_binary(mtot,0.,a,e,0.,0.,xyzmh_tmp,vxyz_tmp,ntmp,ierr,incl=inc,&
                 arg_peri=w,posang_ascnode=O-90.,f=f,mean_anomaly=mean_anomaly,verbose=.false.)
 x = xyzmh_tmp(1:3,2)
 v = vxyz_tmp(1:3,2)

end subroutine set_orbit_ecliptic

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

!----------------------------------------------------------------
!+
!  print the spin of a body, and how close it is to the spin
!  limit of a fluid body
!+
!----------------------------------------------------------------
subroutine print_spin_period(name,period_s,spin_axis,m_body,r_body)
 use units,   only:utime
 use physcon, only:twopi,hours
 character(len=*), intent(in) :: name
 real,             intent(in) :: period_s,spin_axis(3),m_body,r_body
 real :: omega,omega_crit,period_crit_s

 omega = twopi/(period_s/utime)
 omega_crit = sqrt(m_body/r_body**3)
 period_crit_s = twopi/omega_crit*utime
 print "(a,1pg10.3,a,1pg10.3,a)",' '//trim(name)//' spin period = ',period_s,' s (',period_s/hours,' hrs)'
 print "(a,3(1x,1pg10.3))",' '//trim(name)//' spin axis   = ',spin_axis
 print "(a,1pg10.3,a)",' '//trim(name)//' spin rate   = ',omega/utime,' rad/s'
 print "(a,1pg10.3)",' omega/omega_crit (fluid spin limit) = ',omega/omega_crit
 print "(a,1pg10.3,a,1pg10.3,a)",' fluid spin-limit period = ',period_crit_s,' s (',period_crit_s/hours,' hrs)'

end subroutine print_spin_period

end module setsolarsystem
