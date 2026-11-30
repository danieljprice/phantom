!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setup
!
! initial conditions for binary wind accretion / AGB star wind injection,
! from a single star, a binary or a hierarchical system of stars. The
! stars are point masses (sink particles) set up with set_stars, using
! presets for stars with and without winds
!
! :References:
!   Siess et al. 2022, A&A, 667, 75
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - T_wind              : *wind temperature (K)*
!   - iresolution         : *particle mass from 0=mass,1=particles_per_shell,2=sonic point*
!   - iwind               : *isothermal wind: 2=constant temperature, 3=T(r) profile*
!   - mass_of_particles   : *particle mass (Msun)*
!   - nstar               : *number of stars (1=single, 2=binary, >=3 hierarchical system)*
!   - nzones_sonic_point  : *particle spacings from injection radius to sonic point*
!   - particles_per_shell : *number of particles per shell of the first star with a wind*
!   - temp_exponent       : *temperature profile T(r) = T_wind*(r/Reff)^(-temp_exponent)*
!   - wind_gamma          : *adiabatic index (initial if Krome chemistry used)*
!
! :Dependencies: dim, eos, infile_utils, inject, io, kernel, part, physcon,
!   prompting, ptmass_radiation, sethier_utils, sethierarchical, setorbit,
!   units, wind
!
 use dim,           only:isothermal
 use setorbit,      only:orbit_t
 use setstar,       only:star_t
 use sethier_utils, only:max_hier_levels
 implicit none
 public :: setpart

 private
 real    :: wind_gamma,T_wind,temp_exponent
 integer :: nstar,iwind
 type(orbit_t) :: orbit
 ! particles outside this radius are removed (rkill in the .in file), if not set there
 real, parameter :: rkill_default_au = 30.

 ! presets for the stars
 integer, parameter :: itype_agb = 1, itype_transsonic = 2, itype_ms = 3

 integer, parameter :: maxstars = max_hier_levels
 type(star_t) :: star(maxstars)

contains
!----------------------------------------------------------------
!+
!  default parameter choices
!+
!----------------------------------------------------------------
subroutine set_default_parameters_wind()
 use setorbit, only:set_defaults_orbit
 integer :: i

 wind_gamma = 5./3.
 if (isothermal) then
    T_wind        = 100000.
    temp_exponent = 0.5
    iwind         = 2
 else
    T_wind = 3000.
    iwind  = 1
 endif
 nstar = 1
 !
 ! an AGB star with a wind, and main-sequence companions without a wind
 !
 call set_star_type(star(1),itype_agb)
 do i=2,maxstars
    call set_star_type(star(i),itype_ms)
 enddo
 !
 ! binary orbit, with the periapsis along the x-axis and starting at apastron
 !
 call set_defaults_orbit(orbit)
 orbit%elems%a = '4.0'
 orbit%e = 0.
 orbit%w = 0.
 orbit%f = 180.

end subroutine set_default_parameters_wind

!----------------------------------------------------------------
!+
!  presets for the stars: an AGB star, a hot star with a
!  trans-sonic wind or a main-sequence star without a wind,
!  all point masses
!+
!----------------------------------------------------------------
subroutine set_star_type(s,itype)
 use setstar, only:set_defaults_star
 type(star_t), intent(out) :: s
 integer,      intent(in)  :: itype

 call set_defaults_star(s)
 s%iprofile = 0
 s%hsoft    = '0'
 select case(itype)
 case(itype_transsonic)
    s%m     = '1.2 msun'
    s%hacc  = '1 au'
    s%lum   = '2e4 lsun'
    s%r     = '2 au'
    s%mdot  = '1e-5 msun/yr'
    s%vwind = '0 km/s'
    s%Twind = 5.e4
    wind_gamma = 1.4
 case(itype_ms)
    s%m    = '1 msun'
    s%hacc = '0.1 au'
    s%lum  = '1 lsun'
    s%r    = '1 rsun'
 case default
    s%m     = '1.2 msun'
    s%hacc  = '0.2568 au'
    s%Teff  = 3000.
    s%r     = '1 au'
    s%mdot  = '1e-7 msun/yr'
    s%vwind = '10 km/s'
    s%Twind = 3000.
 end select

end subroutine set_star_type

!----------------------------------------------------------------
!+
!  setup of point mass stars with winds
!+
!----------------------------------------------------------------
subroutine setpart(id,npart,npartoftype,xyzh,massoftype,vxyzu,polyk,gamma,hfact,time,fileprefix)
 use part,             only:xyzmh_ptmass,vxyz_ptmass,nptmass,imloss,iTeff,&
                            eos_vars,rad,nsinkproperties
 use physcon,          only:au,solarm
 use units,            only:set_units,udist
 use injection,        only:rkill
 use setorbit,         only:set_orbits
 use setstar,          only:set_stars,shift_stars,set_sink_star_properties
 use setup_params,     only:rhozero,npart_total,ihavesetupB
 use mpidomain,        only:i_belong
 use io,               only:master,fatal
 use eos,              only:ieos,X_in,Z_in,use_var_comp
 use infile_utils,     only:get_options
 use kernel,           only:hfact_default
 use ptmass_radiation, only:isink_radiation
 integer,          intent(in)    :: id
 integer,          intent(inout) :: npart
 integer,          intent(out)   :: npartoftype(:)
 real,             intent(out)   :: xyzh(:,:)
 real,             intent(out)   :: vxyzu(:,:)
 real,             intent(out)   :: massoftype(:)
 real,             intent(out)   :: polyk,gamma,hfact
 real,             intent(inout) :: time
 character(len=*), intent(in)    :: fileprefix
 integer :: ierr,i,nptmass_in
 real :: m(maxstars),hacc(maxstars),xyzmh_ptmass_in(nsinkproperties,maxstars),vxyz_ptmass_in(3,maxstars)
 real :: xyzmh_star1(nsinkproperties)

 hfact = hfact_default
 call set_units(dist=au,mass=solarm,G=1.d0)
 call set_default_parameters_wind()

!
!--general parameters
!
 time = 0.
 if (id==master) print "(/,65('-'),1(/,a),/,65('-'),/)",' Wind setup'
 call get_options(trim(fileprefix)//'.setup',id==master,ierr,&
      read_setupfile,write_setupfile,setup_interactive)
 if (ierr /= 0) stop 'rerun phantomsetup after editing .setup file'

 if (any(star(1:nstar)%iprofile /= 0)) call fatal('setup',&
    'stars in the wind setup are point masses (iprofile = 0): use SETUP=binary for stars made of gas')

!
!--the wind alpha parameters are ignored unless radiation pressure from sinks is switched on
!
 if (any(star(1:nstar)%alpha > 0.) .and. isink_radiation == 0) then
    isink_radiation = 1
    if (id==master) print "(a)",' wind alpha > 0: setting isink_radiation = 1 in the .in file'
 endif

!
!--space available for injected gas particles
!
 npart = 0
 npartoftype(:) = 0
 massoftype(:) = 0.
 xyzh(:,:)  = 0.
 vxyz_ptmass(:,:) = 0.
 vxyzu(:,:) = 0.
 xyzmh_ptmass(:,:) = 0.
 nptmass = 0

!
!--equation of state, needed for the 1D wind solutions, using the effective
!  temperature of the first star (which may be derived from L and R)
!
 xyzmh_star1 = 0.
 ierr = 0
 call set_sink_star_properties(star(1),0.,xyzmh_star1,ierr)
 call set_wind_eos(xyzmh_star1(iTeff),gamma,polyk)

!
!--point mass stars, and the particle mass of their winds
!
 call set_stars(id,master,nstar,star,xyzh,vxyzu,eos_vars,rad,npart,npartoftype,&
                massoftype,hfact,xyzmh_ptmass,vxyz_ptmass,nptmass,ieos,gamma,&
                X_in,Z_in,use_var_comp,rhozero,npart_total,i_belong,ierr)
 if (ierr /= 0) call fatal('setup','error setting up the stars')

!
!--place the stars on their orbits: star i is sink particle i
!
 do i=1,nstar
    m(i)    = star(i)%m_code
    hacc(i) = star(i)%hacc_code
 enddo
 xyzmh_ptmass_in = 0.
 vxyz_ptmass_in  = 0.
 nptmass_in = 0
 call set_orbits(nstar,m,hacc,orbit,fileprefix,xyzmh_ptmass_in,vxyz_ptmass_in,nptmass_in,id==master,ierr)
 if (ierr /= 0) call fatal('setup','error placing stars on their orbits')

 call shift_stars(nstar,star(1:nstar),xyzmh_ptmass_in,vxyz_ptmass_in,xyzh,vxyzu,&
                  xyzmh_ptmass,vxyz_ptmass,npart,npartoftype,nptmass)
 if (all(xyzmh_ptmass(imloss,1:nptmass) <= 0.)) call fatal('setup',&
    'no winds in the simulation: set mdot > 0 for at least one star')

!
!--particles far from the stars are removed (unless rkill is set in the .in file)
!
 if (rkill <= 0.) rkill = rkill_default_au * (au / udist)

!
!--the magnetic field is that of the winds, set on the wind particles
!
 ihavesetupB = .true.

end subroutine setpart

!----------------------------------------------------------------
!+
!  set the equation of state of the wind: adiabatic, isothermal or
!  with a T(r) profile starting from the effective temperature Teff
!+
!----------------------------------------------------------------
subroutine set_wind_eos(Teff,gamma,polyk)
 use physcon, only:mass_proton_cgs,kboltz
 use units,   only:unit_velocity
 use eos,     only:gmw,ieos,isink,qfacdisc,init_eos
 use io,      only:fatal
 real, intent(in)  :: Teff
 real, intent(out) :: gamma,polyk
 integer :: ierr

 if (isothermal) then
    gamma = 1.
    isink = 1
    if (iwind == 3) then
       ieos = 6
       qfacdisc = 0.5*temp_exponent
       T_wind = Teff
    else
       ieos = 1
    endif
 else
    T_wind = 0.
    gamma = wind_gamma
 endif
 polyk = kboltz*T_wind/(mass_proton_cgs * gmw * unit_velocity**2)
 call init_eos(ieos,ierr)
 if (ierr /= 0) call fatal('setup','error initialising equation of state')

end subroutine set_wind_eos

!----------------------------------------------------------------
!+
!  set up interactively: the number of stars, then the properties
!  of each star, starting from a preset, then the orbit and resolution
!+
!----------------------------------------------------------------
subroutine setup_interactive()
 use prompting, only:prompt
 use io,        only:fatal
 use setstar,   only:set_particle_mass_interactive
 integer :: i

 nstar = 1
 call prompt('Number of stars (1=single, 2=binary, >=3 hierarchical system)',nstar,1,maxstars)
 if (isothermal) then
    call prompt('Type of wind:  2=isoT, 3=T(r)',iwind,2,3)
 else
    ! the other types need an isothermal build, so this tells the user how to get them
    iwind = 1
    call prompt('Type of wind:  1=adia, 2=isoT, 3=T(r)',iwind,1,3)
    if (iwind == 2 .or. iwind == 3) then
       call fatal('setup','If you choose options 2 or 3, the code must be compiled with SETUP=isowind')
    endif
 endif

 do i=1,nstar
    call get_star(star(i),i)
 enddo

 call get_orbits()
 call set_particle_mass_interactive()

end subroutine setup_interactive

!----------------------------------------------------------------
!+
!  prompt for the properties of a star. The preset sets the
!  defaults for the values asked for afterwards
!+
!----------------------------------------------------------------
subroutine get_star(s,i)
 use prompting, only:prompt
 use units,     only:in_code_units
 type(star_t), intent(inout) :: s
 integer,      intent(in)    :: i
 integer :: itype,ierr
 real    :: spin
 logical :: wind

 print "(/,a,i0,a)",'star ',i,' parameters'
 itype = itype_agb
 if (i > 1) itype = itype_ms
 print "(a)",' 1: AGB star (1.2 Msun, racc=0.2568 au, Teff=3000 K, Rstar=1 au, Mdot=1e-7 Msun/yr)',&
             ' 2: hot star with a trans-sonic wind (1.2 Msun, racc=1 au, L=2e4 Lsun, Rstar=2 au, Mdot=1e-5 Msun/yr)',&
             ' 3: main-sequence star without a wind (1 Msun, racc=0.1 au, L=1 Lsun, Rstar=1 Rsun)'
 call prompt('select type of star',itype,1,3)
 call set_star_type(s,itype)
 call prompt('enter mass (e.g. 1.2 msun)',s%m)
 call prompt('enter accretion radius (e.g. 0.25 au)',s%hacc)
 print "(a)",' set two of the luminosity, effective temperature and stellar radius (0 = derived)'
 call prompt('enter luminosity (e.g. 1e4 lsun)',s%lum)
 call prompt('enter effective temperature (K)',s%Teff,0.)
 call prompt('enter stellar radius (e.g. 1 au)',s%r)
 call prompt('enter wind mass loss rate (e.g. 1e-7 msun/yr, 0=no wind)',s%mdot)
 wind = in_code_units(s%mdot,ierr,unit_type='mdot',default=0.) > 0.
 if (.not.wind) return
 call prompt('enter wind velocity (e.g. 10 km/s, 0=trans-sonic)',s%vwind)
 call prompt('enter wind temperature (K, 0=use Teff)',s%Twind,0.,1.e7)
 call prompt('enter wind acceleration parameter alpha (0.0=no accel,1.0=free wind)',s%alpha,0.,10.)
 call prompt('enter rotation velocity of star at equator (e.g. 10 km/s)',s%veq)
 if (in_code_units(s%veq,ierr,default=0.) /= 0.) then
    call prompt('enter x-component of spin axis',s%spin_axis(1),-1.,1.)
    call prompt('enter y-component of spin axis',s%spin_axis(2),-1.,1.)
    call prompt('enter z-component of spin axis',s%spin_axis(3),-1.,1.)
    ! renormalize vector, using the z-axis if a zero vector is given
    spin = sqrt(sum(s%spin_axis**2))
    if (spin > 0.) then
       s%spin_axis = s%spin_axis/spin
    else
       print "(a)",' WARNING: zero spin axis given, using the z-axis'
       s%spin_axis = (/0.,0.,1./)
    endif
 endif
 call prompt('enter half opening angle of polar jets (deg, 0=no jets)',s%jet_angle,0.,90.)
 if (s%jet_angle > 0.) call prompt('enter velocity at the edge of the jets (e.g. 100 km/s)',s%vjet)

end subroutine get_star

!----------------------------------------------------------------
!+
!  prompt for the orbit of a binary; a hierarchical system gets
!  default orbits, to be edited in the .setup file
!+
!----------------------------------------------------------------
subroutine get_orbits()
 use prompting,       only:prompt
 use sethierarchical, only:generate_hierarchy_string,set_hierarchical_default_options,hs
 integer :: i
 real :: a_au

 if (nstar == 2) then
    print "(/,a)",'Orbital parameters'
    a_au    = 3.7
    orbit%e = 0.
    orbit%f = 180.
    call prompt('enter semi-major axis in au',a_au,0.)
    call prompt('enter eccentricity',orbit%e,0.)
    call prompt('enter true anomaly (180=apastron)',orbit%f,0.,360.)
    write(orbit%elems%a,"(g13.6)") a_au
    orbit%elems%a = adjustl(orbit%elems%a)
 elseif (nstar >= 3) then
    call generate_hierarchy_string(nstar)
    call set_hierarchical_default_options()
    ! each orbit is 8 times wider than the one inside it, the innermost being 3.7 au
    do i=1,hs%labels%hl_num
       hs%levels(i)%a = 3.7*8.**(nstar-1-len_trim(hs%labels%hl(i)))
    enddo
    print "(/,a)",' using default orbits for the hierarchical system: edit the .setup file to change them'
 endif

end subroutine get_orbits

!----------------------------------------------------------------
!+
!  write parameters to setup file
!+
!----------------------------------------------------------------
subroutine write_setupfile(filename)
 use infile_utils, only:write_inopt
 use setorbit,     only:write_options_orbits
 use setstar,      only:write_options_stars
 use eos,          only:ieos
 character(len=*), intent(in) :: filename
 integer, parameter           :: iunit = 20

 print "(a)",' writing setup options file '//trim(filename)
 open(unit=iunit,file=filename,status='replace',form='formatted')
 write(iunit,"(a)") '# input file for wind setup routine'
 write(iunit,"(a)") '# stars are point masses: set two of lum, Teff and Rstar (the third is derived)'

 call write_options_stars(star,ieos,iunit,nstar)
 call write_options_orbits(nstar,orbit,iunit)

 write(iunit,"(/,a)") '# equation of state'
 if (isothermal) then
    wind_gamma = 1.
    call write_inopt(iwind,'iwind','isothermal wind: 2=constant temperature, 3=T(r) profile from Teff of star 1',iunit)
    if (iwind == 3) then
       call write_inopt(temp_exponent,'temp_exponent','temperature profile T(r) = Teff*(r/Rinj)^(-temp_exponent)',iunit)
    else
       call write_inopt(T_wind,'T_wind','wind temperature (K)',iunit)
    endif
 else
    call write_inopt(wind_gamma,'wind_gamma','adiabatic index (initial if Krome chemistry used)',iunit)
 endif
 close(iunit)

end subroutine write_setupfile

!----------------------------------------------------------------
!+
!  Read parameters from setup file
!+
!----------------------------------------------------------------
subroutine read_setupfile(filename,ierr)
 use infile_utils, only:open_db_from_file,inopts,read_inopt,close_db
 use setorbit,     only:read_options_orbits
 use setstar,      only:read_options_stars
 use units,        only:in_code_units
 use eos,          only:ieos
 use ptmass_wind,  only:stop_if_old_wind_options
 character(len=*), intent(in)  :: filename
 integer,          intent(out) :: ierr
 integer, parameter            :: iunit = 21
 type(inopts), allocatable     :: db(:)
 integer :: nerr,i
 real :: m(maxstars)

 nerr = 0
 print "(a)",' reading setup options from '//trim(filename)
 call open_db_from_file(db,filename,iunit,ierr)
 call stop_if_old_wind_options(db,filename)

 call read_options_stars(star,ieos,db,nerr,nstar)
 if (nstar < 1) then
    print "(a)",' ERROR: nstars must be at least 1'
    nerr = nerr + 1
 endif
 do i=1,nstar
    m(i) = in_code_units(star(i)%m,ierr,unit_type='mass')
 enddo
 call read_options_orbits(nstar,orbit,m,db,nerr)

 if (isothermal) then
    wind_gamma = 1.
    call read_inopt(iwind,'iwind',db,min=2,max=3,errcount=nerr)
    if (iwind == 3) then
       call read_inopt(temp_exponent,'temp_exponent',db,min=0.,max=5.,errcount=nerr)
    else
       call read_inopt(T_wind,'T_wind',db,min=0.,errcount=nerr)
    endif
 else
    call read_inopt(wind_gamma,'wind_gamma',db,min=1.,max=4.,errcount=nerr)
 endif
 call close_db(db)
 ierr = nerr

end subroutine read_setupfile

end module setup
