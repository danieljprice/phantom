!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setup
!
! Setup asteroid orbits using data from the IAU Minor Planet Center
!
! :References: https://minorplanetcenter.net/data
!
! :Owner: Mia Eng
!
! :Runtime parameters:
!   - add_mars_moons      : *add Phobos and Deimos as point masses*
!   - apophis_only        : *only add apophis*
!   - apophis_shape_file  : *sphere or .obj file*
!   - apophis_spin_lat    : *ecliptic latitude of the spin axis (deg)*
!   - apophis_spin_long   : *ecliptic longitude of the spin axis (deg)*
!   - apophis_spin_period : *spin period (auto=from ephemeris; 0=no spin; e.g. 30.56 hr)*
!   - asteroids           : *add distant minor bodies as km-sized dust particles*
!   - dtmax_in            : *time between dumps (e.g. 1 hr)*
!   - epoch               : *epoch to query ephemeris, YYYY-MMM-DD HH:MM:SS.fff, blank = today*
!   - np_apophis          : *number of particles used to represent apophis (0=none; 1=sink; n=particles)*
!   - oblate_planets      : *planets spin about their poles with their J2 moment*
!   - relax               : *relax apophis into equilibrium*
!   - rho_apophis         : *apophis bulk density in g/cm^3*
!   - rperi_apophis       : *pericentre distance from the Earth, keeping v_inf (0=ephemeris; e.g. 6 earthr)*
!   - tmax_in             : *end time of simulation (e.g. 3 days)*
!   - use_dem             : *make apophis from dem grains instead of SPH particles*
!
! :Dependencies: centreofmass, eos, eos_tillotson, infile_utils, io,
!   kernel, mpidomain, options, orbits, part, physcon, setasteroid,
!   setshape, setsolarsystem, setstar, setup_params, timestep, units,
!   vectorutils
!
 use setstar, only:relax
 implicit none
 public :: setpart

 integer :: np_apophis
 logical :: add_mars_moons ! new runtime parameter, default .true or .false
 logical :: asteroids,use_dem,apophis_only,oblate_planets
 character(len=20)  :: epoch,tmax_in,dtmax_in
 character(len=20)  :: rperi_apophis        ! pericentre distance from the Earth (0 = from the ephemeris)
 character(len=20)  :: apophis_spin_period  ! 'auto' = rotation period from the ephemeris
 character(len=120) :: apophis_shape_file
 real :: rho_apophis
 real :: apophis_spin_long,apophis_spin_lat ! ecliptic longitude and latitude of the spin axis (deg)

 private

contains
!----------------------------------------------------------------
!+
!  setup for solar system orbits
!+
!----------------------------------------------------------------
subroutine setpart(id,npart,npartoftype,xyzh,massoftype,vxyzu,polyk,gamma,hfact,time,fileprefix)
 use part,          only:nptmass,xyzmh_ptmass,vxyz_ptmass,idust,grainsize,graindens,&
                         ndustlarge,ndusttypes,ndustsmall,ispinx,ispinz
 use units,         only:set_units,umass,udist,unit_density,unit_velocity,utime,in_code_units,in_units
 use physcon,       only:solarm,pi,au,km,ceresm
 use io,            only:master,fatal,warning
 use timestep,      only:tmax,dtmax
 use centreofmass,  only:reset_centreofmass
 use setsolarsystem,only:set_minor_planets,add_sun_and_planets,add_body,print_encounter,&
                         ecliptic_vector,get_spin_period,print_spin
 use kernel,        only:hfact_default
 use eos_tillotson, only:rho_0,A
 use options,       only:ieos
 use setup_params,  only:npart_total
 use orbits,        only:set_pericentre_distance
 use setasteroid,   only:asteroid_t,set_asteroid
 use setshape,      only:ishape_sphere,ishape_mesh
 use infile_utils,  only:get_options
 integer,           intent(in)    :: id
 integer,           intent(inout) :: npart
 integer,           intent(out)   :: npartoftype(:)
 real,              intent(out)   :: xyzh(:,:)
 real,              intent(inout) :: massoftype(:)
 real,              intent(inout) :: polyk,gamma,hfact
 real,              intent(inout) :: time
 character(len=*),  intent(in)    :: fileprefix
 real,              intent(out)   :: vxyzu(:,:)
 integer :: ierr,nerr,iapophis
 integer, parameter :: iearth = 4  ! Earth sink index when apophis_only=F
 !integer :: values(8),year,month,day
 real    :: period,semia,mtot
 real    :: r_apophis,m_apophis,vol_apophis,rtidal,spsoundmin,rperi
 real    :: dr(3),dv(3),x0(3),v0(3),omega(3),spin_axis(3)
 real    :: rotper_hrs,spin_period
 type(asteroid_t) :: ast
!
! default runtime parameters
!
 tmax_in = '1000 yr'
 dtmax_in = '1 yr'
 asteroids = .false.
 np_apophis = 0
 use_dem = .false.
 apophis_only = .false.
 add_mars_moons = .false.
 oblate_planets = .true.
 !call date_and_time(values=values)
 !year = values(1); month = values(2); day = values(3)
 !write(epoch,"(i4.4,'-',i2.2,'-',i2.2)") year,month,day
 epoch='2029-04-10'   ! encounter is on Friday 13th April
 rperi_apophis = '0 km'
 rho_apophis=2.7
 apophis_shape_file='sphere'
 apophis_spin_period = 'auto'
 !
 ! angular momentum of the tumbling rotation of Apophis (Pravec et al. 2014)
 !
 apophis_spin_long = 250.
 apophis_spin_lat  = -75.
!
! read runtime parameters from setup file
!
 if (id==master) print "(/,65('-'),1(/,a),/,65('-'),/)",&
   ' Welcome to the Superb Solar System Setup'

 call get_options(trim(fileprefix)//'.setup',id==master,ierr,&
                  read_setupfile,write_setupfile)
 if (ierr /= 0) stop 'rerun phantomsetup after editing .setup file'
!
! set units
!
 call set_units(mass=solarm,dist=km,G=1.d0)
!
! general parameters
!
 time  = 0.
 polyk = 0.
 gamma = 1.
 hfact = hfact_default
!
!--space available for injected gas particles
!
 npart = 0
 npart_total = 0
 npartoftype(:) = 0
 xyzh(:,:)  = 0.
 vxyzu(:,:) = 0.
 nptmass = 0

 semia  = 1.*au/udist  !  Earth
 mtot   = solarm/umass !  mass around which all bodies should orbit

 period = 2.*pi*sqrt(semia**3/mtot)
 tmax   = in_code_units(tmax_in,ierr,unit_type='time')
 if (ierr /= 0) call fatal('setup_solarsystem',' could not parse tmax')
 dtmax  = in_code_units(dtmax_in,ierr,unit_type='time')
 if (ierr /= 0) call fatal('setup_solarsystem',' could not parse dtmax')

 if (asteroids .and. .not.apophis_only) then
    call set_minor_planets(npart,npartoftype,massoftype,xyzh,vxyzu,&
                           mtot,itype=idust,sample_orbits=.false.)
    print*,'npart = ',npart,' npartoftype = ',npartoftype(idust)
    !
    ! treat minor bodies as km-sized dust particles
    !
    ndustlarge = 1
    ndustsmall = 0
    ndusttypes = 1
    grainsize(ndustlarge) = km/udist         ! assume km-sized bodies
    graindens(ndustlarge) = 2./unit_density  ! 2 g/cm^3
 endif
 !
 ! add the planets
 !
 ierr = 0
 call add_sun_and_planets(nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,nerr,epoch,oblate=oblate_planets)
 if (nerr > 0) ierr = ierr + nerr

 if (apophis_only) then
    xyzmh_ptmass(:,1:nptmass) = 0.
    vxyz_ptmass(:,1:nptmass) = 0.
    nptmass = 0
 endif
 !
 ! add mars moons
 !
 if (add_mars_moons .and. .not.apophis_only) then
    call add_body('phobos',nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,nerr,epoch)
    xyzmh_ptmass(4,nptmass) = 1.08e16/umass ! mass in code units
    xyzmh_ptmass(5,nptmass) = 11.1 ! radius in code units (km)
    !override mass & radius
    call add_body('deimos',nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,nerr,epoch)
    xyzmh_ptmass(4,nptmass) = 1.8e15/umass
    xyzmh_ptmass(5,nptmass) = 6.0
    !override mass & radius
 endif
 !
 ! add the bringer of death
 !
 if (np_apophis > 0) then
    call add_body('apophis',nptmass,xyzmh_ptmass,vxyz_ptmass,mtot,nerr,epoch,rotper=rotper_hrs)
    if (nerr > 0) call warning('apophis','missing some information')
    iapophis = nptmass

    r_apophis = xyzmh_ptmass(5,iapophis)
    !
    ! the encounter with the Earth, made closer or wider by changing only the impact parameter
    !
    if (.not.apophis_only) then
       rperi = in_code_units(rperi_apophis,ierr,unit_type='length')
       if (ierr /= 0) call fatal('setup_solarsystem','could not parse rperi_apophis')
       dr = xyzmh_ptmass(1:3,iapophis) - xyzmh_ptmass(1:3,iearth)
       dv = vxyz_ptmass(1:3,iapophis) - vxyz_ptmass(1:3,iearth)
       if (rperi > 0.) then
          call set_pericentre_distance(xyzmh_ptmass(4,iearth),dr,dv,rperi,ierr)
          if (ierr /= 0) call fatal('setup_solarsystem','rperi_apophis cannot be reached from the initial separation')
          vxyz_ptmass(1:3,iapophis) = vxyz_ptmass(1:3,iearth) + dv
       endif
       call print_encounter('Earth',xyzmh_ptmass(4,iearth),xyzmh_ptmass(5,iearth),dr,dv)
    endif
    !
    ! volume of apophis, with r_apophis the volume-equivalent radius of the shape
    !
    vol_apophis = 4./3.*pi*r_apophis**3
    !
    ! mass from the bulk density and the volume
    !
    m_apophis = (rho_apophis/unit_density)*vol_apophis
    xyzmh_ptmass(4,iapophis) = m_apophis
    print "(a,2(es10.3,a))",' mass of apophis is ',m_apophis*umass,&
                            ' g or ',m_apophis*umass/ceresm,' ceres masses'
    print "(a,1pg10.3,a)",' density is ',m_apophis/vol_apophis*unit_density,' g/cm^3'
    if (.not.apophis_only) then
       rtidal = (2.)**(1./3.)*r_apophis*(xyzmh_ptmass(4,iearth)/m_apophis)**(1./3.)
       print "(2(a,1pg10.3),a)",' fluid Roche limit of Earth is ',&
            rtidal*udist/km,' km, or ',rtidal/xyzmh_ptmass(5,iearth),' radii'
    endif
    !
    ! spin period (from the ephemeris by default) about the given pole
    !
    omega = 0.
    spin_period = get_spin_period(apophis_spin_period,rotper_hrs,ierr)
    if (ierr /= 0) call fatal('setup_solarsystem','could not read spin period '//trim(apophis_spin_period))
    if (spin_period > 0.) then
       spin_axis = ecliptic_vector(apophis_spin_long,apophis_spin_lat)
       omega = 2.*pi/spin_period*spin_axis
       if (id==master) call print_spin('Apophis',spin_period*utime,spin_axis,m_apophis,r_apophis,&
                                        iapophis,iearth,.not.apophis_only,xyzmh_ptmass,vxyz_ptmass)
    endif

    if (np_apophis > 1) then
       !
       ! replace the point mass with a ball of SPH particles or dem grains
       !
       ast%shape%ishape = ishape_sphere
       if (index(apophis_shape_file,'.obj') > 0) ast%shape%ishape = ishape_mesh
       ast%shape%file = apophis_shape_file
       write(ast%r,"(es14.7)") r_apophis
       write(ast%m,"(es14.7)") m_apophis
       ast%np  = np_apophis
       ast%dem = use_dem
       if (.not.use_dem) ieos = 23
       x0 = xyzmh_ptmass(1:3,iapophis)
       v0 = vxyz_ptmass(1:3,iapophis)
       call set_asteroid(id,master,ast,relax,npart,npartoftype,massoftype,xyzh,vxyzu,&
                         xyzmh_ptmass,nptmass,ierr,x0=x0,v0=v0,omega=omega)
       if (ierr /= 0) call fatal('setup_solarsystem','could not set up apophis with particles')
       xyzmh_ptmass(:,iapophis) = 0.
       vxyz_ptmass(:,iapophis) = 0.
       nptmass = nptmass - 1
       !
       ! print quantities from the equation of state to give an idea of the timestep
       !
       if (ieos==23 .and. .not.use_dem) then
          spsoundmin = sqrt(A/rho_0)/unit_velocity
          print "(a,1pg11.4,a)",'     sound speed min = ',spsoundmin*unit_velocity/km,' km/s'
          print "(a,1pg10.3,a)",' sound crossing time = ',(r_apophis/spsoundmin)*utime,' seconds'
       endif
    else
       ! spin angular momentum of a uniform sphere
       xyzmh_ptmass(ispinx:ispinz,iapophis) = 0.4*m_apophis*r_apophis**2*omega
    endif
 endif
 !
 ! set centre of mass as the origin
 !
 call reset_centreofmass(npart,xyzh,vxyzu,nptmass,xyzmh_ptmass,vxyz_ptmass)

 if (ierr /= 0) call fatal('setup','ERRORS during setup')

end subroutine setpart

!----------------------------------------------------------------
!+
!  write setup parameters to file
!+
!----------------------------------------------------------------
subroutine write_setupfile(filename)
 use infile_utils, only:write_inopt
 character(len=*), intent(in) :: filename
 integer, parameter :: iunit = 20

 print "(a)",' writing setup options file '//trim(filename)
 open(unit=iunit,file=filename,status='replace',form='formatted')

 write(iunit,"(a)") '# input file for solar system setup routines'
 call write_inopt(tmax_in,'tmax_in','end time of simulation (e.g. 3 days)',iunit)
 call write_inopt(dtmax_in,'dtmax_in','time between dumps (e.g. 1 hr)',iunit)
 call write_inopt(epoch,'epoch','epoch to query ephemeris, YYYY-MMM-DD HH:MM:SS.fff, blank = today',iunit)
 call write_inopt(np_apophis,'np_apophis','number of particles used to represent apophis (0=none; 1=sink; n=particles)',iunit)
 if (np_apophis > 0) call write_inopt(apophis_only,'apophis_only','only add apophis',iunit)
 if (.not.apophis_only) then
    call write_inopt(asteroids,'asteroids','add distant minor bodies as km-sized dust particles',iunit)
    call write_inopt(add_mars_moons,'add_mars_moons','add Phobos and Deimos as point masses',iunit)
    call write_inopt(oblate_planets,'oblate_planets','planets spin about their poles with their J2 moment',iunit)
 endif

 if (np_apophis > 0) then
    write(iunit,"(/,a)") '# apophis'
    if (.not.apophis_only) call write_inopt(rperi_apophis,'rperi_apophis',&
       'pericentre distance from the Earth, keeping v_inf (0=ephemeris; e.g. 6 earthr)',iunit)
    call write_inopt(rho_apophis,'rho_apophis','apophis bulk density in g/cm^3',iunit)
    call write_inopt(apophis_spin_period,'apophis_spin_period','spin period (auto=from ephemeris; 0=no spin; e.g. 30.56 hr)',iunit)
    call write_inopt(apophis_spin_long,'apophis_spin_long','ecliptic longitude of the spin axis (deg)',iunit)
    call write_inopt(apophis_spin_lat,'apophis_spin_lat','ecliptic latitude of the spin axis (deg)',iunit)
 endif
 if (np_apophis > 1) then
    call write_inopt(apophis_shape_file,'apophis_shape_file','sphere or .obj file',iunit)
    call write_inopt(use_dem,'use_dem','make apophis from dem grains instead of SPH particles',iunit)
    call write_inopt(relax,'relax','relax apophis into equilibrium',iunit)
 endif

 close(iunit)

end subroutine write_setupfile

!----------------------------------------------------------------
!+
!  read setup parameters from file
!+
!----------------------------------------------------------------
subroutine read_setupfile(filename,ierr)
 use infile_utils, only:open_db_from_file,inopts,read_inopt,close_db
 use io,           only:error
 character(len=*), intent(in)  :: filename
 integer,          intent(out) :: ierr
 integer, parameter :: iunit = 21
 integer :: nerr
 type(inopts), allocatable :: db(:)

 nerr = 0
 ierr = 0
 call open_db_from_file(db,filename,iunit,ierr)
 call read_inopt(tmax_in, 'tmax_in',db,errcount=nerr)
 call read_inopt(dtmax_in,'dtmax_in',db,errcount=nerr)
 call read_inopt(epoch,'epoch',db,errcount=nerr)
 call read_inopt(np_apophis,'np_apophis',db,min=0,errcount=nerr)
 if (np_apophis > 0) call read_inopt(apophis_only,'apophis_only',db,errcount=nerr)
 if (.not.apophis_only) then
    call read_inopt(asteroids,'asteroids',db,errcount=nerr)
    call read_inopt(add_mars_moons,'add_mars_moons',db,errcount=nerr)
    call read_inopt(oblate_planets,'oblate_planets',db,default=oblate_planets,errcount=nerr)
 endif

 if (np_apophis > 0) then
    if (.not.apophis_only) call read_inopt(rperi_apophis,'rperi_apophis',db,default='0 km',errcount=nerr)
    call read_inopt(rho_apophis,'rho_apophis',db,min=0.,default=rho_apophis,errcount=nerr)
    call read_inopt(apophis_spin_period,'apophis_spin_period',db,default='auto',errcount=nerr)
    call read_inopt(apophis_spin_long,'apophis_spin_long',db,default=apophis_spin_long,errcount=nerr)
    call read_inopt(apophis_spin_lat,'apophis_spin_lat',db,min=-90.,max=90.,default=apophis_spin_lat,errcount=nerr)
 endif
 if (np_apophis > 1) then
    call read_inopt(apophis_shape_file,'apophis_shape_file',db,default='sphere',errcount=nerr)
    call read_inopt(use_dem,'use_dem',db,errcount=nerr)
    call read_inopt(relax,'relax',db,errcount=nerr)
 endif

 call close_db(db)

 if (nerr > 0) then
    print "(1x,i2,a)",nerr,' error(s) during read of setup file: re-writing...'
    ierr = nerr
 endif

end subroutine read_setupfile

end module setup
