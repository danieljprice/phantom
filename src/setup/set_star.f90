!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setstar
!
! General routine for setting up a 3D star from a 1D profile
! This is the main functionality from setup_star but in a single routine
! that can also be called from other setups. Also contains
! routines to setup multiple stars
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - EOSopt              : *EOS: 1=APR3,2=SLy,3=MS1,4=ENG (from Read et al 2009)*
!   - X                   : *hydrogen mass fraction*
!   - gamma               : *Adiabatic index*
!   - ieos                : *1=isothermal,2=idealgas,10=MESA,12=idealplusrad,23=Tillotson*
!   - irecomb             : *Species to include in recombination (0:H2+H+He, 1:H+He, 2:He, 3:none)*
!   - metallicity         : *metallicity*
!   - mu                  : *mean molecular weight*
!   - nstars              : *number of bodies to add (0-'//trim(int_to_string(size(star)))//')*
!   - nzones_sonic_point  : *particle spacings from injection radius to sonic point*
!   - particle_mass       : *particle mass (e.g. 1e-10 msun)*
!   - particles_per_shell : *number of particles per shell*
!   - relax               : *relax bodies into equilibrium*
!   - rfill_domain        : *outer radius of the background wind set at t=0 (e.g. 10 au, 0=none)*
!   - use_var_comp        : *Use variable composition (X, Z, mu)*
!   - wind_shell_spacing  : *desired ratio of shell spacing to particle spacing*
!   - write_rho_to_file   : *write density profile(s) to file*
!
! :Dependencies: centreofmass, dim, eos, eos_piecewise, eos_tillotson,
!   extern_densprofile, gravwaveutils, infile_utils, io, kernel, mpiutils,
!   options, part, physcon, prompting, ptmass_radiation, ptmass_wind,
!   readwrite_mesa, relaxstar, setshape, setstar_utils, unifdis, units,
!   vectorutils, wind
!
 use setstar_utils, only:ikepler,imesa,iaton,ibpwpoly,ipoly,iuniform,ifromfile,ievrard,&
                         need_polyk,need_mu,has_var_comp
 use setshape,      only:shape_t
 implicit none

 !
 ! define a data type with all the options needed
 ! to setup star (these are per-star, not per-simulation options)
 !
 type star_t
    integer :: iprofile
    integer :: isoftcore
    logical :: isinkcore
    integer :: isofteningopt
    integer :: np
    character(len=20) :: m,r,rcore,mcore,lcore,hsoft,hacc
    character(len=20) :: spin_period = '0 hr'
    type(shape_t) :: shape  ! shape of a uniform-density body
    logical :: dem = .false.  ! make a uniform-density body from dem grains instead of SPH particles
    real :: r_code,m_code,rcore_code,mcore_code,hsoft_code,lcore_code,hacc_code
    real :: ui_coef
    real :: polyk
    real :: initialtemp
    character(len=120) :: input_profile,dens_profile,compfile
    character(len=120) :: outputfilename ! outputfilename is the path to the cored profile
    character(len=2) :: label ! used to rename relax_star snapshots to relax1, relax2 etc.
    ! wind from a point mass star (sink particle), off if mdot is zero;
    ! two of lum, Teff and the stellar radius r are given, the third is derived
    character(len=20) :: mdot,vwind,Rinj,lum
    real :: Teff,Twind,alpha
    ! rotation (equatorial velocity and spin axis), pulsation, polar jets
    ! (half opening angle in degrees) and radial magnetic field (G) of the wind
    character(len=20) :: veq,Ppuls,vpuls,vjet
    real :: spin_axis(3),jet_angle,B_r
 end type star_t

 ! resolution of the winds of point mass stars: the particle mass (used if no star
 ! is made of gas particles) is set directly (iresolution=0), from the number of
 ! particles per shell (1) or the particle spacings to the sonic point (2) of the
 ! first star with a wind. Background shells fill the domain out to rfill_domain
 integer, public :: iresolution = 0
 integer, public :: particles_per_shell = 1000
 integer, public :: nzones_sonic_point = 8
 character(len=20), public :: particle_mass = '1.e-10 msun'
 character(len=20), public :: rfill_domain = '0 au'

 ! relax the stars made of gas into equilibrium, and write their density profiles to file
 logical, public :: relax = .true.
 logical, public :: write_rho_to_file = .true.

 public :: star_t
 public :: set_star,set_stars
 public :: set_defaults_star,set_defaults_stars
 public :: shift_star,shift_stars
 public :: write_options_star,write_options_stars
 public :: read_options_star,read_options_stars
 public :: set_stars_interactive,set_particle_mass_interactive
 public :: set_sink_star_properties
 public :: ikepler,imesa,iaton,ibpwpoly,ipoly,iuniform,ifromfile,ievrard
 public :: need_polyk

 integer, parameter :: istar_offset = 3 ! offset for particle type to distinguish particles
 ! placed in stars from other particles in the simulation

 integer, parameter, public :: ierr_sink_profile = 1, &
                               ierr_part = 2, &
                               ierr_unbound = 3, &
                               ierr_radiation_conflict = 4

 integer, private :: EOSopt = 1

 private

contains
!--------------------------------------------------------------------------
!+
!  default options for a particular star
!  (see also set_defaults_given_profile which selects defaults
!   based on the value of iprofile)
!+
!--------------------------------------------------------------------------
subroutine set_defaults_star(star)
 use setstar_utils, only:get_softened_profile_filename
 type(star_t), intent(out) :: star

 star%iprofile    = 2
 star%r           = '1.0 rsun'
 star%m           = '1.0 msun'
 star%ui_coef     = 0.05
 star%polyk       = 0.
 star%initialtemp = 1.0e7
 star%spin_period = '0 hr'
 star%shape       = shape_t()
 star%dem         = .false.
 star%isoftcore   = 0
 star%isinkcore   = .false.
 star%hsoft          = '1.0'
 star%hacc           = '0.0'
 star%rcore          = '0.0'
 star%mcore          = '0.0'
 star%lcore          = '0 lsun'
 star%isofteningopt  = 1 ! By default, specify rcore
 star%np             = 1000
 star%input_profile  = 'P12_Phantom_Profile.data'
 star%outputfilename = get_softened_profile_filename(star%input_profile)
 star%dens_profile   = 'density.profile'
 star%compfile       = 'kepler.comp'
 star%label          = ''
 star%mdot           = '0'
 star%vwind          = '0'
 star%Rinj           = '0'
 star%lum            = '0 lsun'
 star%Teff           = 0.
 star%Twind          = 0.
 star%alpha          = 0.
 star%veq            = '0 km/s'
 star%spin_axis      = (/0.,0.,1./)
 star%Ppuls          = '0 days'
 star%vpuls          = '0 km/s'
 star%jet_angle      = 0.
 star%vjet           = '0 km/s'
 star%B_r            = 0.

end subroutine set_defaults_star

!--------------------------------------------------------------------------
!+
!  same as above but does it for multiple stars
!+
!--------------------------------------------------------------------------
subroutine set_defaults_stars(stars)
 use eos, only:use_var_comp,gmw,X_in,Z_in
 type(star_t), intent(out) :: stars(:)
 integer :: i

 EOSopt      = 1
 gmw         = 0.5988
 X_in        = 0.74
 Z_in        = 0.02
 use_var_comp = .false.
 do i=1,size(stars)
    call set_defaults_star(stars(i))
 enddo

end subroutine set_defaults_stars

!--------------------------------------------------------------------------
!+
!  utility routine to convert the stellar properties to code units
!+
!--------------------------------------------------------------------------
subroutine get_star_properties_in_code_units(star,rstar,mstar,rcore,mcore,hsoft,lcore,hacc,nerr,omega)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_finite
 use units,    only:is_density_unit,check_and_convert
 use physcon,  only:pi
 use io,       only:error
 use setshape, only:shape_volume,get_shape_dims
 type(star_t), intent(in)    :: star
 real,         intent(out)   :: rstar,mstar,rcore,mcore,hsoft,lcore,hacc
 integer,      intent(inout) :: nerr
 real, optional, intent(out) :: omega
 real :: rho0,period,angular_speed,dims(3)

 call check_and_convert(star%r,'radius','length',rstar,nerr)
 dims = (/rstar,0.,0./)
 if (star%iprofile==iuniform) call get_shape_dims(star%shape,rstar,dims,nerr)
 if (is_density_unit(star%m)) then
    call check_and_convert(star%m,'density','density',rho0,nerr)
    mstar = rho0*shape_volume(star%shape%ishape,dims)
 else
    call check_and_convert(star%m,'mass','mass',mstar,nerr)
 endif
 call check_and_convert(star%rcore,'rcore','length',rcore,nerr)
 call check_and_convert(star%mcore,'mcore','mass',mcore,nerr)
 call check_and_convert(star%hsoft,'core softening','length',hsoft,nerr)
 call check_and_convert(star%lcore,'core luminosity','luminosity',lcore,nerr)
 call check_and_convert(star%hacc,'accretion radius','length',hacc,nerr)
 call check_and_convert(star%spin_period,'spin period','time',period,nerr)
 if (nerr /= 0) then
    if (present(omega)) omega = 0.
    return
 endif
 angular_speed = 0.
 if (.not.ieee_is_finite(period)) then
    call error('set_star','spin period must be finite')
    nerr = nerr + 1
 elseif (abs(period) > 2.*pi/huge(period)) then
    angular_speed = 2.*pi/period
    if (.not.ieee_is_finite(angular_speed)) then
       call error('set_star','spin period is too small')
       nerr = nerr + 1
    endif
 elseif (period /= 0.) then
    call error('set_star','spin period is too small')
    nerr = nerr + 1
 endif
 if (present(omega)) omega = angular_speed

end subroutine get_star_properties_in_code_units

!--------------------------------------------------------------------------
!+
!  Master routine to setup a star from a specified file or density profile
!+
!--------------------------------------------------------------------------
subroutine set_star(id,master,star,xyzh,vxyzu,eos_vars,rad,&
                    npart,npartoftype,massoftype,hfact,&
                    xyzmh_ptmass,vxyz_ptmass,nptmass,ieos,gamma,X_in,Z_in,&
                    relax,use_var_comp,write_rho_to_file,&
                    rhozero,npart_total,mask,ierr,x0,v0,itype,&
                    write_files,density_error,energy_error)
 use setshape,           only:get_shape_dims,shape_volume,shape_extent,crop_particles,ishape_sphere,&
                              get_shape_file
 use centreofmass,       only:reset_centreofmass
 use dim,                only:gr,gravity,maxvxyzu,do_radiation
 use io,                 only:fatal,error,warning
 use eos,                only:eos_works_with_radiation,eos_outputs_mu,polyk_eos=>polyk,gmw,&
                              X_eos=>X_in,Z_eos=>Z_in
 use setstar_utils,      only:set_stellar_core,read_star_profile,set_star_density, &
                              set_star_composition,set_star_thermalenergy,set_star_species,&
                              write_kepler_comp,check_convective_stability
 use relaxstar,          only:relax_star
 use setrubblepile,      only:set_rubblepile
 use part,               only:ihsoft,igas,idem,imu,ilum
 use extern_densprofile, only:write_rhotab
 use unifdis,            only:mask_prototype
 use physcon,            only:pi
 use units,              only:umass,udist,utime,unit_density
 use mpiutils,           only:reduceall_mpi
 use options,            only:iexternalforce
 use eos_tillotson,      only:rho_0
 type(star_t),    intent(inout) :: star
 integer,         intent(in)    :: id,master
 integer,         intent(inout) :: npart,npartoftype(:),nptmass
 real,            intent(inout) :: xyzh(:,:),vxyzu(:,:),eos_vars(:,:),rad(:,:)
 real,            intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,            intent(inout) :: massoftype(:)
 real,            intent(in)    :: hfact
 logical,         intent(in)    :: relax,use_var_comp,write_rho_to_file
 integer,         intent(in)    :: ieos
 real,            intent(inout) :: gamma
 real,            intent(in)    :: X_in,Z_in
 real,            intent(out)   :: rhozero
 integer(kind=8), intent(out)   :: npart_total
 integer,         intent(out)   :: ierr
 real,            intent(in),  optional :: x0(3),v0(3)
 integer,         intent(in),  optional :: itype
 logical,         intent(in),  optional :: write_files
 real,            intent(out), optional :: density_error,energy_error
 procedure(mask_prototype)      :: mask
 integer                        :: npts,ierr_relax,nerr,ierr_species
 integer                        :: ncols_compo,npart_old,iptmass_core,nptmass_old,nunstable
 integer                        :: ishape,np,nsphere  ! shape and number of particles to fill
 real, allocatable              :: r(:),den(:),pres(:),temp(:),en(:),mtab(:),Xfrac(:),Yfrac(:),mu(:)
 real, allocatable              :: composition(:,:),m_compo(:)
 real                           :: rmin,rhocentre,rmserr,en_err
 real                           :: mstar,omega,rinner,dims(3),rbody,mbody
 character(len=20), allocatable :: comp_label(:)
 character(len=30)              :: lattice  ! The lattice type if stretchmap is used
 character(len=:), allocatable  :: meshfile
 logical                        :: use_exactN,composition_exists,write_dumps,relax_shape,mass_is_set

 use_exactN = .true.
 composition_exists = .false.
 ierr_relax = 0
 rhozero = 0.
 npart_old = npart
 nptmass_old = nptmass
 write_dumps = .true.
 ierr = 0
 if (present(write_files)) write_dumps = write_files
 !
 ! perform unit conversion on input quantities (if necessary)
 !
 nerr = 0
 call get_star_properties_in_code_units(star,star%r_code,mstar,star%rcore_code,star%mcore_code,&
                                        star%hsoft_code,star%lcore_code,star%hacc_code,nerr,omega)
 dims = (/star%r_code,0.,0./)
 if (star%iprofile==iuniform) call get_shape_dims(star%shape,star%r_code,dims,nerr)
 if (omega /= 0. .and. .not.(relax .or. star%dem)) then
    call error('set_star','non-zero spin_period requires automatic relaxation (relax=T)')
    nerr = nerr + 1
 endif
 if (omega /= 0. .and. relax .and. (gr .or. .not.gravity .or. iexternalforce > 0)) then
    call error('set_star','rotating relaxation requires Newtonian gravity without external forces')
    nerr = nerr + 1
 endif
 meshfile = get_shape_file(star%shape)
 call check_shape(star,meshfile,nerr)
 if (nerr /= 0) then
    ierr = ierr_part
    return
 endif

 !
 ! do nothing if iprofile is invalid or zero (sink particle)
 !
 if (star%iprofile <= 0) then
    star%m_code = mstar
    call write_mass('Sink particle with mass = ',star%m_code,umass)
    ierr = ierr_sink_profile
    return
 endif
 !
 ! throw error if equation of state is incompatible with radiation
 !
 if (do_radiation .and. (.not. eos_works_with_radiation(ieos))) then
    call error('set_star','radiation is not supported with the chosen equation of state')
    ierr = ierr_radiation_conflict
    return
 endif
 !
 ! a body made of dem grains needs no density or thermal profile
 !
 if (star%dem) then
    call set_rubblepile(id,master,star%shape,dims,mstar,star%np,relax,omega,npart,npartoftype,&
                      massoftype,xyzh,vxyzu,xyzmh_ptmass,nptmass,star%m_code,ierr)
    if (ierr /= 0) return
    npart_total = reduceall_mpi('+',int(npart,kind=8))
    rhozero = star%m_code/shape_volume(star%shape%ishape,dims)
    if (omega /= 0.) call set_star_spin(npart_old,npart,xyzh,vxyzu,omega,star%spin_axis)
    call move_star(npart_old,npart,xyzh,vxyzu,npartoftype,idem,x0,v0,itype)
    return
 endif
 !
 ! a body of another shape is relaxed as a uniform sphere enclosing
 ! the shape, then cut to the shape
 !
 relax_shape = relax .and. star%iprofile==iuniform .and. star%shape%ishape /= ishape_sphere
 ishape = star%shape%ishape
 rbody  = star%r_code
 mbody  = mstar
 np     = star%np
 if (relax_shape) then
    ishape = ishape_sphere
    rbody  = shape_extent(star%shape%ishape,dims,ierr,meshfile=meshfile)
    if (ierr /= 0) then
       call error('set_star','could not read shape file '//trim(star%shape%file))
       return
    endif
    mbody  = mstar*(4./3.*pi*rbody**3)/shape_volume(star%shape%ishape,dims)
    np     = nint(star%np*mbody/mstar)
 endif
 !
 ! get the desired tables of density, pressure, temperature and composition
 ! as a function of radius / mass fraction
 !
 call read_star_profile(star%iprofile,ieos,star%input_profile,gamma,star%polyk,&
                        star%ui_coef,r,den,pres,temp,en,mtab,X_in,Z_in,Xfrac,Yfrac,mu,&
                        npts,rmin,rbody,mbody,rhocentre,&
                        star%isoftcore,star%isofteningopt,star%rcore_code,star%mcore_code,&
                        star%hsoft_code,star%outputfilename,composition,&
                        comp_label,ncols_compo,star%np,hfact,m_compo)
 ! the profile can set the radius and mass, e.g. from a file
 if (.not.relax_shape) then
    star%r_code = rbody
    mstar = mbody
 endif

 star%m_code = mstar + star%mcore_code
 !
 ! set up particles to represent the desired stellar profile
 !
 lattice = 'closepacked'
 if (relax) lattice='random'
 if (star%np < 1 .and. npart_old==0) then
    call fatal('set_star','cannot set up a star with zero particles')
    ierr = ierr_part
    return
 endif
 if (mstar < 0.) then
    call fatal('set_star','cannot set up a star with negative mass!')
    ierr = ierr_part
    return
 endif
 mass_is_set = (massoftype(igas) > tiny(0.))
 call set_star_density(lattice,id,master,rmin,rbody,mbody,hfact,&
                       npts,den,r,npart,npartoftype,massoftype,xyzh,use_exactN,&
                       np,rhozero,npart_total,mask,ishape,dims,meshfile)
 !
 ! a uniform body with the Tillotson equation of state starts at zero
 ! pressure, neither in tension nor compressed
 !
 if (star%iprofile==iuniform .and. ieos==23) then
    rho_0 = real(rhozero*unit_density)
    if (id==master) print "(1x,a,1pg10.3,a)",'setting Tillotson rho_0 = ',rho_0,' g/cm^3, the density of the body'
 endif
 !
 ! die if stupid things done with GR
 !
 if (gr) then
    if (star%r_code < 6.*star%m_code) call fatal('set_star','R < 6GM/c^2 for star in GR violates weak field assumption')
 endif

 !
 ! add sink particle stellar core
 !
 iptmass_core = 0
 if (star%isinkcore) call set_stellar_core(nptmass,xyzmh_ptmass,vxyz_ptmass,ihsoft,&
                                           star%mcore_code,star%hsoft_code,ilum,star%lcore_code,iptmass_core,ierr)
 if (ierr==1) call fatal('set_stellar_core','mcore <= 0')
 if (ierr==2) call fatal('set_stellar_core','hsoft <= 0')
 if (ierr==3) call fatal('set_stellar_core','lcore < 0')
 if (iptmass_core > 0) then
    if (id==master) print*,'Star '//trim(star%label)//' has sink particle core with mass ',xyzmh_ptmass(4,iptmass_core)
 endif
 !
 ! Write the desired profile to file (do this before relaxation)
 !
 if (write_rho_to_file) call write_rhotab(star%dens_profile,&
                                          r,den,npts,star%polyk,gamma,rhocentre,ierr)
 !
 ! mask any existing particles as accreted so they are
 ! excluded from the centre of mass and relax_star calculations
 !
 if (npart_old > 0) xyzh(4,1:npart_old) = -abs(xyzh(4,1:npart_old))
 if (nptmass_old > 0) xyzmh_ptmass(4,1:nptmass_old) = -abs(xyzmh_ptmass(4,1:nptmass_old))
 !
 ! relax the density profile to achieve nice hydrostatic equilibrium
 !
 if (relax) then
    if (reduceall_mpi('+',npart)==npart) then
       polyk_eos = star%polyk

       if (star%iprofile == imesa .or. star%iprofile == ikepler .or. star%iprofile == iaton) then
          !
          ! if a MESA profile is used, we supply the mtab array for the
          ! mass profile in relax_star rather than integrating it manually
          !
          call relax_star(npts,den,pres,temp,r,npart,xyzh,use_var_comp,Xfrac,Yfrac,&
                          mu,iptmass_core,xyzmh_ptmass,ierr_relax,&
                          npin=npart_old,label=star%label,&
                          write_dumps=write_dumps,density_error=rmserr,energy_error=en_err,mtab=mtab,omega=omega)
       else
          call relax_star(npts,den,pres,temp,r,npart,xyzh,use_var_comp,Xfrac,Yfrac,&
                          mu,iptmass_core,xyzmh_ptmass,ierr_relax,&
                          npin=npart_old,label=star%label,&
                          write_dumps=write_dumps,density_error=rmserr,energy_error=en_err,omega=omega)
       endif

       if (present(density_error)) density_error = rmserr
       if (present(energy_error)) energy_error = en_err
    else
       call error('setup_star','cannot run relaxation with MPI setup, please run setup on ONE MPI thread')
    endif
 endif
 !
 ! cut the relaxed sphere to the shape, keeping the mass of the body
 !
 if (relax_shape) then
    nsphere = npart
    call crop_particles(star%shape%ishape,dims,npart_old,npart,xyzh,ierr,meshfile=meshfile)
    if (ierr /= 0) return
    npartoftype(igas) = npartoftype(igas) - (nsphere - npart)
    npart_total = reduceall_mpi('+',int(npart,kind=8))
    if (.not.mass_is_set) massoftype(igas) = mstar/real(npart - npart_old)
 endif
 !
 ! Reset centre of mass (again)
 !
 call reset_centreofmass(npart,xyzh,vxyzu)

 !
 ! restore previous particles
 !
 if (npart_old > 0) xyzh(4,1:npart_old) = abs(xyzh(4,1:npart_old))
 if (nptmass_old > 0) xyzmh_ptmass(4,1:nptmass_old) = abs(xyzmh_ptmass(4,1:nptmass_old))
 !
 ! the relaxation leaves the star spinning about z: set the spin again if
 ! particles were removed by the cut, or if the spin axis is not the z axis
 !
 if (omega /= 0. .and. (relax_shape .or. any(star%spin_axis(1:2) /= 0.) .or. star%spin_axis(3) < 0.)) then
    call set_star_spin(npart_old,npart,xyzh,vxyzu,omega,star%spin_axis)
 endif

 !
 ! set composition (X,Z,mu, if using variable composition)
 ! of each particle by interpolating from table
 !
 if (use_var_comp .or. eos_outputs_mu(ieos)) then
    call set_star_composition(eos_outputs_mu(ieos),npart,xyzh,Xfrac,Yfrac,&
                              mu,mtab,eos_vars,npin=npart_old)
    !
    ! set mass fractions of the species in the nuclear network, if present in the file
    !
    if (use_var_comp .and. allocated(composition) .and. allocated(m_compo)) then
       ! the core is only removed from the profile mass coordinate if the core is softened
       call set_star_species(composition,comp_label,m_compo,merge(star%mcore_code,0.,star%isoftcore > 0),&
                             eos_outputs_mu(ieos),npart,xyzh,eos_vars,ierr_species,npin=npart_old)
       if (ierr_species == 0) then
          write(*,"(a)") ' set composition of nuclear species from '//trim(star%input_profile)
       else
          write(*,"(a)") ' no h1, he4 and metal mass fractions in '//trim(star%input_profile)//&
                         ': nuclear species will be set from X and Z'
       endif
    endif
 endif
 !
 ! Write .comp file containing composition of each particle after interpolation
 !
 if (star%iprofile==iKepler .and. write_dumps) then
    call write_kepler_comp(star%compfile,composition,comp_label,ncols_compo,r,&
                           xyzh,npart,npts,composition_exists,npin=npart_old)
 endif
 !
 ! set the internal energy and temperature
 !
 if (maxvxyzu==4) call set_star_thermalenergy(ieos,den,pres,temp,r,npts,npart,&
                       xyzh,vxyzu,rad,eos_vars,relax,use_var_comp,star%initialtemp,&
                       star%polyk,npin=npart_old)
 !
 ! shift star to requested position and velocity
 !
 if (iptmass_core > 0) then
    if (present(x0)) xyzmh_ptmass(1:3,iptmass_core) = xyzmh_ptmass(1:3,iptmass_core) + x0(:)
    if (present(v0)) vxyz_ptmass(1:3,iptmass_core) = vxyz_ptmass(1:3,iptmass_core) + v0(:)
 endif
 call move_star(npart_old,npart,xyzh,vxyzu,npartoftype,igas,x0,v0,itype)
 !
 ! Print summary to screen
 !
 if (id==master) then
    write(*,"(70('='))")
    if (ieos /= 9) then
       write(*,'(1x,a,f12.5)')       'gamma               = ', gamma
    endif
    if (maxvxyzu <= 4 .and. need_polyk(star%iprofile)) then
       write(*,'(1x,a,f12.5)')       'polyk               = ', star%polyk
       write(*,'(1x,a,f12.6,a)')     'specific int. energ = ', star%polyk*star%r_code/star%m_code,' GM/R'
    endif
    call write_mass('particle mass       = ',massoftype(igas),umass)
    call write_dist('Radius              = ',star%r_code,udist)
    call write_mass('Mass                = ',star%m_code,umass)
    if (star%iprofile==ipoly) then
       write(*,'(1x,a,g0,a)') 'rho_central         = ', rhocentre*unit_density,' g/cm^3'
    endif
    write(*,'(1x,a,i12)')         'N                   = ', npart_total-npart_old
    write(*,'(1x,a,2(es12.5,a))') 'rho_mean            = ', rhozero*unit_density,  ' g/cm^3 = '&
                                                          , rhozero,               ' code units'
    write(*,'(1x,a,es12.5,a)')    'free fall time      = ', sqrt(3.*pi/(32.*rhozero))*utime,' s'
    write(*,"(70('='))")
 endif

 if ( (star%iprofile==iuniform .and. .not.gravity) .or. star%iprofile==ifromfile) then
    call warning('setup_star','This setup may not be stable')
 endif

 if (ierr_relax /= 0) call warning('setup_star','ERRORS DURING RELAXATION, SEE ABOVE!!')
 !
 ! check whether the thermal energy profile obtained by inverting P(rho)
 ! with the chosen equation of state is convectively stable
 !
 if (id==master .and. maxvxyzu==4 .and. .not.do_radiation) then
    ! without variable composition the equation of state uses the global composition
    if (.not.use_var_comp) then
       mu    = gmw
       Xfrac = X_eos
       Yfrac = 1. - X_eos - Z_eos
    endif
    call check_convective_stability(ieos,r(1:npts),den(1:npts),pres(1:npts),mu(1:npts),&
                                    Xfrac(1:npts),Yfrac(1:npts),mtab(1:npts),star%mcore_code,&
                                    nunstable,rinner)
 endif

end subroutine set_star

!--------------------------------------------------------------------------
!+
!  shift particles i1+1..npart, of type iptype, to position x0 and
!  velocity v0. If itype is given the particles are tagged with a
!  temporary particle type, so that the stars can later be told apart
!  and shifted into position by shift_star
!+
!--------------------------------------------------------------------------
subroutine move_star(i1,npart,xyzh,vxyzu,npartoftype,iptype,x0,v0,itype)
 use part, only:set_particle_type
 integer, intent(in)    :: i1,npart,iptype
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 integer, intent(inout) :: npartoftype(:)
 real,    intent(in), optional :: x0(3),v0(3)
 integer, intent(in), optional :: itype
 integer :: i

 do i=i1+1,npart
    if (present(x0)) xyzh(1:3,i) = xyzh(1:3,i) + x0(:)
    if (present(v0)) vxyzu(1:3,i) = vxyzu(1:3,i) + v0(:)
    if (present(itype)) call set_particle_type(i,itype+istar_offset)
 enddo
 if (present(itype)) then
    npartoftype(itype+istar_offset) = npartoftype(itype+istar_offset) + npart - i1
    npartoftype(iptype) = npartoftype(iptype) - (npart - i1)
 endif

end subroutine move_star

!--------------------------------------------------------------------------
!+
!  solid-body rotation of particles i1+1..npart with angular speed
!  omega about the given axis, turning the body so that its z axis
!  lies along the axis
!+
!--------------------------------------------------------------------------
subroutine set_star_spin(i1,npart,xyzh,vxyzu,omega,axis)
 use setrubblepile, only:align_z_axis,set_body_spin
 use vectorutils, only:unitvec
 integer, intent(in)    :: i1,npart
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 real,    intent(in)    :: omega,axis(3)
 real :: spin(3)

 spin = omega*unitvec(axis)
 call align_z_axis(i1,npart,xyzh,spin)
 vxyzu(1:3,i1+1:npart) = 0.
 call set_body_spin(i1,npart,xyzh,vxyzu,spin)

end subroutine set_star_spin

!--------------------------------------------------------------------------
!+
!  check the shape options: shapes other than a sphere are only for
!  uniform-density bodies
!+
!--------------------------------------------------------------------------
subroutine check_shape(star,meshfile,nerr)
 use io,       only:error
 use setshape, only:ishape_sphere,ishape_mesh,nshape_opts
 type(star_t),     intent(in)    :: star
 character(len=*), intent(in)    :: meshfile
 integer,          intent(inout) :: nerr
 logical :: iexist

 if (star%dem .and. star%iprofile /= iuniform) then
    call error('set_star','a body made of dem grains requires a uniform density profile')
    nerr = nerr + 1
 endif
 if (star%shape%ishape==ishape_sphere) return
 if (star%shape%ishape < 0 .or. star%shape%ishape > nshape_opts) then
    call error('set_star','unknown shape')
    nerr = nerr + 1
 endif
 if (star%iprofile /= iuniform) then
    call error('set_star','a non-spherical shape requires a uniform density profile')
    nerr = nerr + 1
 endif
 if (star%shape%ishape==ishape_mesh) then
    inquire(file=meshfile,exist=iexist)
    if (.not.iexist) then
       call error('set_star','shape file '//trim(star%shape%file)//' not found')
       nerr = nerr + 1
    endif
 endif

end subroutine check_shape

!--------------------------------------------------------------------------
!+
!  As above but loops over all stars
!+
!--------------------------------------------------------------------------
subroutine set_stars(id,master,nstars,star,xyzh,vxyzu,eos_vars,rad,&
                     npart,npartoftype,massoftype,hfact,&
                     xyzmh_ptmass,vxyz_ptmass,nptmass,ieos,gamma,X_in,Z_in,&
                     use_var_comp,rhozero,npart_total,mask,ierr,x0,v0)
 use unifdis,       only:mask_prototype
 use eos,           only:init_eos,finish_eos
 use eos_piecewise, only:init_eos_piecewise_preset
 use io,            only:error
 use part,          only:igas
 use gravwaveutils, only:calc_gravitwaves
 use ptmass_radiation, only:isink_radiation
 type(star_t),    intent(inout) :: star(:)
 integer,         intent(in)    :: id,master,nstars
 integer,         intent(inout) :: npart,npartoftype(:),nptmass
 real,            intent(inout) :: xyzh(:,:),vxyzu(:,:),eos_vars(:,:),rad(:,:)
 real,            intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,            intent(inout) :: massoftype(:)
 real,            intent(in)    :: hfact
 logical,         intent(in)    :: use_var_comp
 integer,         intent(in)    :: ieos
 real,            intent(inout) :: gamma
 real,            intent(in)    :: X_in,Z_in
 real,            intent(out)   :: rhozero
 integer(kind=8), intent(out)   :: npart_total
 integer,         intent(out)   :: ierr
 real,            intent(in), optional :: x0(:,:),v0(:,:)
 procedure(mask_prototype)    :: mask
 integer  :: i,ierr_eos
 real     :: xstar(3),vstar(3)

 ! initialise piecewise polytropic equation of state if piecewise polytrope used
 if (ieos==9 .or. any(star(:)%iprofile==ibpwpoly)) call init_eos_piecewise_preset(EOSopt)
 if (any(star(:)%iprofile==ibpwpoly)) call init_eos(9,ierr)

 call init_eos(ieos,ierr)
 if (ierr /= 0) then
    call error('setup','could not initialise equation of state')
    return
 endif
 xstar = 0.
 vstar = 0.
 do i=1,min(nstars,size(star))
    if (star(i)%iprofile >= 0) then
       print "(/,a,i0,a)",' --- STAR ',i,' ---'
       if (present(x0)) xstar = x0(1:3,i)
       if (present(v0)) vstar = v0(1:3,i)
       call set_star(id,master,star(i),xyzh,vxyzu,eos_vars,rad,npart,npartoftype,&
                     massoftype,hfact,xyzmh_ptmass,vxyz_ptmass,nptmass,ieos,gamma,&
                     X_in,Z_in,relax,use_var_comp,write_rho_to_file,&
                     rhozero,npart_total,mask,ierr,itype=i,x0=xstar,v0=vstar)
       ! a point mass star is not an error: set_star has no particles to set
       if (ierr == ierr_sink_profile) ierr = 0
       if (ierr /= 0) exit
    endif
 enddo

 ! finish the equation of state even if a star failed, but keep the first error
 call finish_eos(ieos,ierr_eos)
 if (ierr == 0) ierr = ierr_eos
 if (ierr /= 0) return

 ! the wind acceleration parameter alpha needs radiation pressure from the sinks,
 ! which also sets the wind solution used for the particle mass
 if (any(star(1:nstars)%alpha > 0.) .and. isink_radiation == 0) then
    isink_radiation = 1
    if (id==master) print "(a)",' wind alpha > 0: setting isink_radiation = 1 in the .in file'
 endif

 call set_particle_mass(nstars,star,massoftype(igas),ierr)

 ! calculate the gravitational wave strain from the stars by default (gw = T in the .in file)
 if (nstars > 0) calc_gravitwaves = .true.

end subroutine set_stars

!--------------------------------------------------------------------------
!+
!  the winds of point mass stars use the mass of the gas particles,
!  which is set here if no star is made of gas particles: directly, or
!  from the resolution of the wind of the first star with a wind
!+
!--------------------------------------------------------------------------
subroutine set_particle_mass(nstars,star,pmass,ierr)
 use units,       only:check_and_convert
 use part,        only:nsinkproperties
 use wind,        only:get_wind_particle_mass
 use ptmass_wind, only:get_wind_type
 integer,      intent(in)    :: nstars
 type(star_t), intent(in)    :: star(:)
 real,         intent(inout) :: pmass
 integer,      intent(inout) :: ierr
 real :: xyzmh_ptmassi(nsinkproperties),rstar,mstar,rcore,mcore,hsoft,lcore,hacc
 integer :: iref

 if (.not.need_particle_mass(min(nstars,size(star)),star)) return
 ! gas particles already set up (e.g. a disc) set the particle mass
 if (pmass > 0.) return

 if (iresolution == 0) then
    call check_and_convert(particle_mass,'particle_mass','mass',pmass,ierr)
    return
 endif

 ! sink particle of the first star with a wind
 iref = first_wind(nstars,star)
 call get_star_properties_in_code_units(star(iref),rstar,mstar,rcore,mcore,hsoft,lcore,hacc,ierr)
 xyzmh_ptmassi = 0.
 xyzmh_ptmassi(4) = mstar
 call set_sink_star_properties(star(iref),hacc,xyzmh_ptmassi,ierr)

 if (iresolution == 1) then
    pmass = get_wind_particle_mass(xyzmh_ptmassi,get_wind_type(xyzmh_ptmassi),particles_per_shell,0)
 else
    pmass = get_wind_particle_mass(xyzmh_ptmassi,get_wind_type(xyzmh_ptmassi),0,nzones_sonic_point)
 endif

end subroutine set_particle_mass

!--------------------------------------------------------------------------
!+
!  set the number of particles per shell of the winds of the sink
!  particles, and the number of background shells laid down when each
!  wind starts, once the particle mass and the sinks are set
!+
!--------------------------------------------------------------------------
subroutine set_winds_resolution(xyzmh_ptmass,nptmass)
 use units,       only:in_code_units
 use part,        only:massoftype,igas
 use eos,         only:gamma
 use ptmass_wind, only:set_wind_resolution
 real,    intent(inout) :: xyzmh_ptmass(:,:)
 integer, intent(in)    :: nptmass
 integer :: ierr

 call set_wind_resolution(xyzmh_ptmass,nptmass,massoftype(igas),gamma,&
                          in_code_units(rfill_domain,ierr,unit_type='length',default=0.))

end subroutine set_winds_resolution

!--------------------------------------------------------------------------
!+
!  the first star with a wind (0 if none)
!+
!--------------------------------------------------------------------------
integer function first_wind(nstars,star)
 integer,      intent(in) :: nstars
 type(star_t), intent(in) :: star(:)
 integer :: i

 first_wind = 0
 do i=nstars,1,-1
    if (has_wind(star(i))) first_wind = i
 enddo

end function first_wind

!--------------------------------------------------------------------------
!+
!  whether the particle mass must be given: if no star is made of
!  gas particles and at least one star has a wind
!+
!--------------------------------------------------------------------------
logical function need_particle_mass(nstars,star)
 integer,      intent(in) :: nstars
 type(star_t), intent(in) :: star(:)

 need_particle_mass = .false.
 if (nstars < 1) return
 need_particle_mass = all(star(1:nstars)%iprofile <= 0) .and. first_wind(nstars,star) > 0

end function need_particle_mass

!--------------------------------------------------------------------------
!+
!  whether a star has a wind (mass loss rate > 0)
!+
!--------------------------------------------------------------------------
logical function has_wind(star)
 use units, only:in_code_units
 type(star_t), intent(in) :: star
 integer :: ierr

 has_wind = in_code_units(star%mdot,ierr,unit_type='mdot',default=0.) > 0.

end function has_wind

!--------------------------------------------------------------------------
!+
!  whether the luminosity, effective temperature and radius of a point
!  mass star are needed: for its wind, or for radiation from the sinks
!+
!--------------------------------------------------------------------------
logical function needs_lum(star)
 use ptmass_radiation, only:isink_radiation
 type(star_t), intent(in) :: star

 needs_lum = has_wind(star) .or. isink_radiation > 0

end function needs_lum

!--------------------------------------------------------------------------
!+
!  set the luminosity, effective temperature and radius of the sink
!  particle of a point mass star (if it has a wind, or if the sinks
!  radiate), and its wind
!+
!--------------------------------------------------------------------------
subroutine set_sink_star_properties(star,hacc,xyzmh_ptmassi,ierr)
 use part,    only:imloss,ivwind,iReff,iTeff,iTwind,ilum,iwalpha,ispinx,ispinz,&
                   iPpuls,ivpuls,ijetang,ivjet,iBwind
 use units,   only:check_and_convert,unit_Bfield
 use physcon, only:deg_to_rad
 type(star_t), intent(in)    :: star
 real,         intent(in)    :: hacc
 real,         intent(inout) :: xyzmh_ptmassi(:)
 integer,      intent(inout) :: ierr
 real :: rinj,rstar,Teff,veq

 if (.not.needs_lum(star)) return

 ! luminosity, effective temperature and radius of the star
 call check_and_convert(star%lum,'luminosity','luminosity',xyzmh_ptmassi(ilum),ierr)
 call check_and_convert(star%r,'stellar radius','length',rstar,ierr)
 Teff = star%Teff
 call get_lum_Teff_Rstar(xyzmh_ptmassi(ilum),Teff,rstar)
 xyzmh_ptmassi(iTeff) = Teff
 xyzmh_ptmassi(iReff) = rstar
 if (.not.has_wind(star)) return

 ! the wind
 call check_and_convert(star%mdot,'mdot','mdot',xyzmh_ptmassi(imloss),ierr)
 call check_and_convert(star%vwind,'wind velocity','velocity',xyzmh_ptmassi(ivwind),ierr)
 xyzmh_ptmassi(iTwind)  = star%Twind
 xyzmh_ptmassi(iwalpha) = star%alpha

 ! the wind is injected at the stellar radius unless an injection radius is
 ! given, and never inside the accretion radius
 call check_and_convert(star%Rinj,'wind injection radius','length',rinj,ierr)
 if (rinj <= 0.) rinj = rstar
 xyzmh_ptmassi(iReff) = max(rinj,hacc)

 ! rotation of the star
 call check_and_convert(star%veq,'equatorial velocity','velocity',veq,ierr)
 xyzmh_ptmassi(ispinx:ispinz) = rstar**2*veq*star%spin_axis/max(norm2(star%spin_axis),tiny(0.))

 ! pulsation and polar jets
 call check_and_convert(star%Ppuls,'pulsation period','time',xyzmh_ptmassi(iPpuls),ierr)
 call check_and_convert(star%vpuls,'piston velocity','velocity',xyzmh_ptmassi(ivpuls),ierr)
 xyzmh_ptmassi(ijetang) = star%jet_angle*deg_to_rad
 call check_and_convert(star%vjet,'jet edge velocity','velocity',xyzmh_ptmassi(ivjet),ierr)

 ! magnetic flux of the radial field B_r at the stellar radius
 xyzmh_ptmassi(iBwind) = real(star%B_r/unit_Bfield)*rstar**2

end subroutine set_sink_star_properties

!--------------------------------------------------------------------------
!+
!  derive the one of luminosity, effective temperature and stellar radius
!  (code units, K) that is zero from the other two, L = 4 pi sigma R^2 T^4.
!  If all three are given, Teff is recomputed from L and R
!+
!--------------------------------------------------------------------------
subroutine get_lum_Teff_Rstar(lum,Teff,rstar)
 use physcon, only:pi,steboltz
 use units,   only:unit_luminosity,udist
 use io,      only:warning
 real, intent(inout) :: lum,Teff,rstar
 real :: Teff_LR

 if (lum <= 0.) then
    lum = real(4.*pi*steboltz*(rstar*udist)**2*Teff**4/unit_luminosity)
 elseif (rstar <= 0.) then
    if (Teff > 0.) rstar = real(sqrt(lum*unit_luminosity/(4.*pi*steboltz*Teff**4))/udist)
 else
    Teff_LR = real((lum*unit_luminosity/(4.*pi*steboltz*(rstar*udist)**2))**0.25)
    if (Teff > 0. .and. abs(Teff_LR-Teff) > 1.e-3*Teff) call warning('set_star',&
       'L /= 4*pi*sigma*R^2*T^4: Teff recomputed from L and Rstar',var='Teff',val=Teff_LR)
    Teff = Teff_LR
 endif

end subroutine get_lum_Teff_Rstar

!-----------------------------------------------------------------------
!+
!  shift star to the desired position and velocity
!+
!-----------------------------------------------------------------------
subroutine shift_star(npart,npartoftype,xyz,vxyz,x0,v0,itype,corotate,iptype)
 use part,        only:get_particle_type,set_particle_type,igas
 use vectorutils, only:cross_product3D
 integer, intent(in)    :: npart
 integer, intent(inout) :: npartoftype(:)
 real,    intent(inout) :: xyz(:,:),vxyz(:,:)
 real,    intent(in)    :: x0(3),v0(3)
 integer, intent(in), optional :: itype
 logical, intent(in), optional :: corotate
 integer, intent(in), optional :: iptype  ! particle type of the star (default gas)
 logical :: add_spin
 integer :: i,mytype,mytype_new
 real    :: omega(3),L(3),lhat(3),rcyl(3),vspin(3)

 !
 !--put star in corotating frame
 !
 add_spin = .false.
 if (present(corotate)) add_spin = corotate
 mytype_new = igas
 if (present(iptype)) mytype_new = iptype
 if (add_spin) then
    call cross_product3D(x0,v0,L)
    lhat   = L/sqrt(dot_product(L,L))
    rcyl   = x0 - dot_product(x0,lhat)*lhat
    omega  = L/dot_product(rcyl,rcyl)
    print "(a,2(es10.3,','),es10.3,a)",' Adding spin to star: omega = (',omega(1:3),')'
 endif
 if (present(itype)) print "(a,i0,2(a,2(es10.3,','),es10.3),a)",&
   ' MOVING STAR ',itype,' to x = (',x0(1:3),') and v = (',v0(1:3),')'

 over_parts: do i=1,npart
    if (present(itype)) then
       ! get type of current particle
       call get_particle_type(i,mytype)
       ! skip particles that do not match the specified type
       if (mytype /= itype+istar_offset) cycle over_parts
       ! reset type back to that of the star
       call set_particle_type(i,mytype_new)
       npartoftype(mytype) = npartoftype(mytype) - 1
       npartoftype(mytype_new) = npartoftype(mytype_new) + 1
    endif
    xyz(1:3,i) = xyz(1:3,i) + x0(:)
    vxyz(1:3,i) = vxyz(1:3,i) + v0(:)
    if (add_spin) then
       ! rigid rotation about the centre of the star: v = v0 + omega x (r - x0)
       call cross_product3D(omega,xyz(1:3,i)-x0(:),vspin)
       vxyz(1:3,i) = vxyz(1:3,i) + vspin(1:3)
    endif
 enddo over_parts

end subroutine shift_star

!-----------------------------------------------------------------------
!+
!  Shifts all stars to desired positions and velocities
!  or convert into sink particles if iprofile = 0
!+
!-----------------------------------------------------------------------
subroutine shift_stars(nstar,star,x0,v0,&
                       xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass,&
                       npart,npartoftype,nptmass,corotate,ierr)
 use part, only:ihacc,ihsoft,igas,idem
 use io,   only:error
 integer,      intent(in)    :: nstar,npart
 type(star_t), intent(in)    :: star(nstar)
 real,         intent(in)    :: x0(:,:),v0(:,:)
 real,         intent(inout) :: xyzh(:,:),vxyzu(:,:)
 real,         intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 integer,      intent(inout) :: nptmass,npartoftype(:)
 logical,      intent(in), optional :: corotate
 integer,      intent(out), optional :: ierr  ! non-zero if the properties of the stars could not be set
 integer :: i,nerr,ncores,nptmass_in
 logical :: do_corotate
 real :: rstar,mstar,rcore,mcore,hsoft,lcore,hacc

 do_corotate = .false.
 if (present(corotate)) do_corotate = corotate

 nptmass_in = nptmass
 ncores = 0
 nerr = 0
 do i=1,nstar
    if (star(i)%iprofile > 0) then
       call shift_star(npart,npartoftype,xyzh,vxyzu,x0=x0(1:3,i),&
                       v0=v0(1:3,i),itype=i,corotate=do_corotate,iptype=merge(idem,igas,star(i)%dem))
       if (star(i)%isinkcore .and. ncores < nptmass_in) then
          ncores = ncores + 1
          print "(a,i0,a,i0)",' Shifting core of star ',i,' which is sink particle #',ncores
          xyzmh_ptmass(1:3,ncores) = x0(1:3,i)
          vxyz_ptmass(1:3,ncores) = vxyz_ptmass(1:3,ncores) + v0(1:3,i)
       endif
    else
       call get_star_properties_in_code_units(star(i),rstar,mstar,rcore,mcore,hsoft,lcore,hacc,nerr)

       nptmass = nptmass + 1
       ! start from an empty record, so no properties (e.g. winds) are kept
       ! from a sink previously stored in this slot (e.g. in moddump_sink2gas)
       xyzmh_ptmass(:,nptmass)      = 0.
       vxyz_ptmass(:,nptmass)       = 0.
       xyzmh_ptmass(1:3,nptmass)    = x0(1:3,i)
       xyzmh_ptmass(4,nptmass)      = mstar
       xyzmh_ptmass(ihsoft,nptmass) = hsoft
       xyzmh_ptmass(ihacc, nptmass) = hacc
       vxyz_ptmass(1:3,nptmass)     = v0(1:3,i)
       call set_sink_star_properties(star(i),hacc,xyzmh_ptmass(:,nptmass),nerr)
    endif
 enddo
 if (present(ierr)) ierr = nerr
 if (nerr /= 0) then
    call error('shift_stars','could not set the properties of the stars, see above')
    return
 endif

 if (first_wind(nstar,star) > 0) call set_winds_resolution(xyzmh_ptmass,nptmass)

end subroutine shift_stars

!-----------------------------------------------------------------------
!+
!  print a distance in both code units and physical units
!+
!-----------------------------------------------------------------------
subroutine write_dist(item_in,dist_in,udist)
 use physcon, only:solarr,km
 real,             intent(in) :: dist_in
 real(kind=8),     intent(in) :: udist
 character(len=*), intent(in) :: item_in

 if ( abs(1.0-km/udist) < 1.0d-4) then
    write(*,'(1x,2(a,es12.5),a)') item_in, dist_in*udist,' cm     = ',dist_in,' km'
 else
    write(*,'(1x,2(a,es12.5),a)') item_in, dist_in*udist,' cm     = ',dist_in*udist/solarr,' R_sun'
 endif

end subroutine write_dist
!-----------------------------------------------------------------------
!+
!  print a mass in both code units and physical units
!+
!-----------------------------------------------------------------------
subroutine write_mass(item_in,mass_in,umass)
 use physcon, only:solarm
 real,             intent(in) :: mass_in
 real(kind=8),     intent(in) :: umass
 character(len=*), intent(in) :: item_in

 write(*,'(1x,2(a,es12.5),a)') item_in, mass_in*umass,' g      = ',mass_in*umass/solarm,' M_sun'

end subroutine write_mass

!-----------------------------------------------------------------------
!+
!  Set default options associated with a particular choice of iprofile
!  This routine should not do ANY prompting
!+
!-----------------------------------------------------------------------
subroutine set_defaults_given_profile(iprofile,filename,mstar,polyk)
 integer,            intent(in)    :: iprofile
 character(len=120), intent(out)   :: filename
 real,               intent(inout) :: polyk
 character(len=*),   intent(inout) :: mstar

 select case(iprofile)
 case(ifromfile)
    ! Read the density profile from file (e.g. for neutron star)
    !  Original Author: Mark Bennett
    filename = 'ns-rdensity.tab'
 case(imesa)
    ! sets up a star from a 1D MESA code output
    !  Original Author: Roberto Iaconi
    filename = 'P12_Phantom_Profile.data'
 case(iaton)
    ! sets up a star from a 1D ATON code output
    filename = 'ATONStar.txt'
 case(ikepler)
    ! sets up a star from a 1D KEPLER code output
    !  Original Author: Nicole Rodrigues and Megha Sharma
    filename = 'kepler_MS.data'
 case(ibpwpoly)
    !  piecewise polytrope
    !  Original Author: Madeline Marshall & Bernard Field
    !  Supervisors: James Wurster & Paul Lasky
    Mstar = '1.35*msun'
    polyk = 144.
 end select

end subroutine set_defaults_given_profile

!-----------------------------------------------------------------------
!+
!  interactive prompting for setting up a star
!+
!-----------------------------------------------------------------------
subroutine set_star_interactive(star)
 use setshape,      only:set_shape_interactive
 use prompting,     only:prompt
 use setstar_utils, only:nprofile_opts,profile_opt,need_inputprofile,need_rstar,&
                         get_softened_profile_filename
 use units,         only:in_code_units
 type(star_t), intent(inout) :: star
 integer :: i
 logical :: have_hints

 ! Select sphere & set default values
 do i = 0, nprofile_opts
    write(*,"(i2,')',1x,a)") i, profile_opt(i)
 enddo

 call prompt('Enter which density profile to use',star%iprofile,0,nprofile_opts)
 !
 ! set default file output parameters
 !
 write(*,"('Setting up ',a)") trim(profile_opt(star%iprofile))
 call set_defaults_given_profile(star%iprofile,star%input_profile,star%m,star%polyk)

 ! resolution
 if (star%iprofile > 0) then
    star%np = 100000 ! default number of particles
    call prompt('Enter the approximate number of particles in the sphere ',star%np,0)
 endif

 ! star properties
 if (need_inputprofile(star%iprofile)) then
    call prompt('Enter file name containing input profile',star%input_profile)
 else
    if (star%iprofile == iuniform) then
       call set_shape_interactive(star%shape,star%r)
    elseif (need_rstar(star%iprofile)) then
       call prompt('Enter the radius of the body (e.g. 1*rsun)',star%r,noblank=.true.)
    endif
    call prompt('Enter the mass of the body (e.g. 1*msun)',star%m,noblank=.true.)
 endif

 select case (star%iprofile)
 case(imesa,ikepler,iaton)
    star%outputfilename = get_softened_profile_filename(star%input_profile)
    call set_core_defaults_from_profile(star,have_hints)
    print*,'Soften the core density profile and add a sink particle core?'
    print "(3(/,a))",'0: Do not soften profile', &
                     '1: Use cubic softened density profile', &
                     '2: Use constant entropy softened profile'
    call prompt('Select option above : ',star%isoftcore,0,2)

    select case(star%isoftcore)
    case(0)
       call prompt('Add a sink particle stellar core?',star%isinkcore)
       if (star%isinkcore) then
          call prompt('Enter mass of the created sink particle core (e.g. 0.1*Msun)',star%mcore)
          call prompt('Enter softening length of the sink particle core (e.g. 0.1*Rsun)',star%hsoft)
          call prompt('Enter sink particle luminosity (e.g. 1*Lsun)',star%lcore)
       else
          star%mcore = '0.0'  ! no core, so discard the suggested core mass
       endif
    case(1)
       star%isinkcore = .true. ! Create sink particle core automatically
       print*,'Options for core softening:'
       print "(5(/,a))",'1. Specify radius of density softening', &
                        '2. Specify mass of sink particle core (not recommended)', &
                        '3. Specify both radius of density softening length and mass', &
                        '   of sink particle core (if you do not know what you are', &
                        '   doing, you will obtain a poorly softened profile)'
       call prompt('Select option above : ',star%isofteningopt,1,3)

       select case(star%isofteningopt)
       case(1)
          call prompt('Enter core radius (e.g. 0.1*rsun)',star%rcore)
       case(2)
          call prompt('Enter mass of the created sink particle core (e.g. 0.1*msun)',star%mcore)
       case(3)
          call prompt('Enter mass of the created sink particle core (e.g. 0.1*msun)',star%mcore)
          call prompt('Enter core radius (e.g. 1*rsun)',star%rcore)
       end select
       call prompt('Enter sink particle luminosity [e.g. 1*Lsun]',star%lcore)

    case(2)
       star%isinkcore = .true. ! Create sink particle core automatically
       print*,'Specify core radius and initial guess for mass of sink particle core'
       if (have_hints) print*,'(defaults are suggested from the input profile, see hints above)'
       call prompt('Enter core radius (e.g. 0.1*rsun): ',star%rcore)
       call prompt('Enter guess for core mass (e.g. 0.1*Msun): ',star%mcore)
       call prompt('Enter sink particle luminosity (e.g. 1.*lsun',star%lcore)
       call prompt('Enter output file name of cored stellar profile:',star%outputfilename)
    end select
 case(ievrard)
    call prompt('Enter the specific internal energy (units of GM/R) ',star%ui_coef,0.)
 case(:0)
    call prompt('Enter the accretion radius (e.g. 1.0)',star%hacc)
 end select

end subroutine set_star_interactive

!-----------------------------------------------------------------------
!+
!  read the input MESA profile and use it to set sensible defaults
!  for the core softening radius, core mass and sink softening length,
!  printing hints on how to choose these. have_hints is returned as
!  false if no defaults could be suggested
!+
!-----------------------------------------------------------------------
subroutine set_core_defaults_from_profile(star,have_hints)
 use setstar_utils,  only:get_core_softening_hints,print_core_softening_hints
 use readwrite_mesa, only:read_mesa
 use eos,            only:X_in,Z_in
 use kernel,         only:radkern,hfact_default
 use units,          only:udist,umass
 use io,             only:formatreal,nprocs
 type(star_t), intent(inout) :: star
 logical,      intent(out)   :: have_hints
 real, allocatable :: r(:),den(:),pres(:),mtab(:),en(:),temp(:),Xfrac(:),Yfrac(:),mu(:)
 real    :: Mstar,r_core,m_core,rcore_min,rcore_rec
 integer :: ierr

 have_hints = .false.
 if (star%iprofile /= imesa) return
 ! interactive setup runs only on the master rank, but read_mesa finds the
 ! file with a collective (barrier) call, so skip the hints when running with MPI
 if (nprocs > 1) return
 call read_mesa(star%input_profile,den,r,pres,mtab,en,temp,X_in,Z_in,Xfrac,Yfrac,mu,Mstar,ierr,cgsunits=.true.)
 if (ierr /= 0) return

 call print_core_softening_hints(r,mtab,den,star%np,hfact_default,0.,0.)
 call get_core_softening_hints(r,mtab,den,star%np,hfact_default,r_core,m_core,rcore_min,rcore_rec)
 if (rcore_rec <= 0.) return  ! recommended core radius not attainable with np particles
 ! defaults given in code units
 star%rcore = formatreal(rcore_rec/udist,sigfigs=3)
 star%hsoft = formatreal(rcore_rec/udist/radkern,sigfigs=3)
 if (m_core > 0.) star%mcore = formatreal(m_core/umass,sigfigs=3)
 have_hints = .true.

end subroutine set_core_defaults_from_profile

!-----------------------------------------------------------------------
!+
!  as above but wrapper routine for multiple stars
!+
!-----------------------------------------------------------------------
subroutine set_stars_interactive(star,ieos,nstar)
 use prompting,    only:prompt
 use infile_utils, only:int_to_string
 type(star_t), intent(inout) :: star(:)
 integer,      intent(inout) :: ieos
 integer,      intent(out), optional :: nstar
 integer :: i,nstars

 ! optionally ask for number of stars, otherwise fix nstars to the input array size
 if (present(nstar) .and. size(star) > 1) then
    nstar = 1
    call prompt('how many bodies to set up (0-'//int_to_string(size(star))//')',nstar,0,size(star))
    nstars = nstar
 else
    nstars = size(star)
 endif

 do i=1,nstars
    print "(/,'------------- BODY ',i0,'-------------')",i
    call set_star_interactive(star(i))
 enddo

 ! prompt for equation of state and relaxation options if any stars made of gas
 if (nstars > 0) then
    if (any(star(1:nstars)%iprofile > 0)) then
       if (any(star(1:nstars)%iprofile==ibpwpoly)) ieos = 9 ! set default eos for piecewise polytropes
       call set_star_eos_interactive(ieos,star)

       relax = .false.
       call prompt('Relax bodies automatically during setup?',relax)
    endif
 endif

end subroutine set_stars_interactive

!-----------------------------------------------------------------------
!+
!  write setupfile options needed for a star
!+
!-----------------------------------------------------------------------
subroutine write_options_star(star,iunit,label)
 use setshape,      only:write_options_shape
 use infile_utils,  only:write_inopt,get_optstring
 use units,         only:check_and_convert
 use setstar_utils, only:nprofile_opts,profile_opt,need_inputprofile,need_rstar,need_polyk
 type(star_t),     intent(in) :: star
 integer,          intent(in) :: iunit
 character(len=*), intent(in), optional :: label
 character(len=120) :: string
 character(len=10) :: c
 real :: hacc,hsoft
 integer :: ierr

 ! append optional label e.g. '1', '2'
 c = ''
 if (present(label)) c = trim(adjustl(label))

 write(iunit,"(/,a)") '# options for body '//trim(c)
 call get_optstring(nprofile_opts+1,profile_opt,string,4,from_zero=.true.)
 call write_inopt(star%iprofile,'iprofile'//trim(c),trim(string(1:48)),iunit)

 if (star%isoftcore <= 0) then
    if (need_inputprofile(star%iprofile)) then
       call write_inopt(star%input_profile,'input_profile'//trim(c),&
            'Path to input profile',iunit)
    else
       if (star%iprofile == iuniform) then
          call write_options_shape(star%shape,star%r,c,iunit)
          call write_inopt(star%dem,'dem'//trim(c),'make body '//trim(c)//' from dem grains instead of SPH particles',iunit)
       elseif (need_rstar(star%iprofile)) then
          call write_inopt(star%r,'Rstar'//trim(c),'radius of body '//trim(c)//' (code units or e.g. 1 rsun)',iunit)
       endif

       ! add comment about being able to specify mean density instead of mass for uniform density sphere
       string = ' (code units or e.g. 1 msun'
       if (star%iprofile == iuniform) string = trim(string)//' or mean density 2 g/cm^3'

       ! stellar mass
       call write_inopt(star%m,'Mstar'//trim(c),'mass of body '//trim(c)//trim(string)//')',iunit)
    endif
 endif

 select case(star%iprofile)
 case(imesa,ikepler,iaton)
    call write_inopt(star%isoftcore,'isoftcore'//trim(c),&
                     '0=no core softening, 1=cubic, 2=const. entropy',iunit)

    if (star%isoftcore > 0) then
       call write_inopt(star%input_profile,'input_profile'//trim(c),&
                        'Path to input profile',iunit)
       call write_inopt(star%outputfilename,'outputfilename'//trim(c),&
                        'Output path for softened star profile',iunit)

       if (star%isoftcore == 1) then
          call write_inopt(star%isofteningopt,'isofteningopt'//trim(c),&
                           '1=supply rcore, 2=supply mcore, 3=supply both',iunit)
          if ((star%isofteningopt == 1) .or. (star%isofteningopt == 3)) then
             call write_inopt(star%rcore,'rcore'//trim(c),'Radius of core softening',iunit)
          endif
          if ((star%isofteningopt == 2) .or. (star%isofteningopt == 3)) then
             call write_inopt(star%mcore,'mcore'//trim(c),'Mass of point mass stellar core',iunit)
          endif
       elseif (star%isoftcore == 2) then
          call write_inopt(star%rcore,'rcore'//trim(c),'Radius of core softening',iunit)
          call write_inopt(star%mcore,'mcore'//trim(c),&
               'Initial guess for mass of sink particle stellar core',iunit)
       endif
       call write_inopt(star%lcore,'lcore'//trim(c),&
                        'Luminosity of point mass stellar core',iunit)
    else
       call write_inopt(star%isinkcore,'isinkcore'//trim(c),&
               'Add a sink particle stellar core',iunit)
       if (star%isinkcore) then
          call write_inopt(star%mcore,'mcore'//trim(c),&
               'Mass of sink particle stellar core',iunit)
          call write_inopt(star%hsoft,'hsoft'//trim(c),&
               'Softening length of sink particle stellar core',iunit)
       endif
       call write_inopt(star%lcore,'lcore'//trim(c),'Luminosity of sink core particle',iunit)
    endif
 case (ievrard)
    call write_inopt(star%ui_coef,'ui_coef'//trim(c),&
         'specific internal energy (units of GM/R)',iunit)
 case(0)
    call write_inopt(star%hacc,'hacc'//trim(c),'accretion radius for sink (=0.0 for softened potential)',iunit)
    ierr = 0
    call check_and_convert(star%hacc,'hacc','length',hacc,ierr)
    call check_and_convert(star%hsoft,'hsoft','length',hsoft,ierr)
    if (hacc < tiny(hacc) .or. hsoft > 0.) then
       call write_inopt(star%hsoft,'hsoft'//trim(c),'softening radius for sink'//trim(c),iunit)
    endif
    call write_options_wind(star,iunit,c)
 end select

 if (need_polyk(star%iprofile)) call write_inopt(star%polyk,'polyk'//trim(c),'polytropic constant (cs^2 if isothermal)',iunit)
 if (star%iprofile > 0) call write_inopt(star%spin_period,'spin_period'//trim(c),&
                            'signed spin period about z (0=off, e.g. -24 hr)',iunit)

 if (star%iprofile > 0 .and. (len_trim(c)==0 .or. c(1:1)=='1')) then
    call write_inopt(star%np,'np'//trim(c),'number of particles',iunit)
 endif

end subroutine write_options_star

!-----------------------------------------------------------------------
!+
!  read setupfile options needed for a star
!+
!-----------------------------------------------------------------------
subroutine read_options_star(star,db,nerr,label)
 use setshape,      only:read_options_shape
 use infile_utils,  only:inopts,read_inopt
 use units,         only:check_and_convert
 use setstar_utils, only:need_inputprofile,need_rstar,nprofile_opts,get_softened_profile_filename
 type(star_t),              intent(inout) :: star
 type(inopts),              intent(inout) :: db(:)
 integer,                   intent(inout) :: nerr
 character(len=*),          intent(in), optional :: label
 character(len=10) :: c
 integer :: ierr
 real    :: rstar,mstar,rcore,mcore,hsoft,lcore,hacc

 ! append optional label e.g. '1', '2'
 c = ''
 if (present(label)) c = trim(adjustl(label))
 star%label = trim(c)
 star%dens_profile = 'relax'//trim(c)//'.profile'
 star%compfile = 'relax'//trim(c)//'.comp'

 call read_inopt(star%iprofile,'iprofile'//trim(c),db,errcount=nerr,min=0,max=nprofile_opts)
 call set_defaults_given_profile(star%iprofile,star%input_profile,star%m,star%polyk)

 if (need_inputprofile(star%iprofile)) then
    call read_inopt(star%input_profile,'input_profile'//trim(c),db,errcount=nerr)
 endif
 if (any(db%tag=='spin_period'//trim(c))) &
    call read_inopt(star%spin_period,'spin_period'//trim(c),db,errcount=nerr)

 ! resolution
 if (star%iprofile > 0 .and. (len_trim(c)==0 .or. c(1:1)=='1')) then
    call read_inopt(star%np,'np'//trim(c),db,errcount=nerr,min=10)
    !call read_inopt(use_exactN,'use_exactN',db,errcount=nerr)
 endif

 select case(star%iprofile)
 case(imesa,ikepler,iaton)
    call read_inopt(star%isoftcore,'isoftcore'//trim(c),db,errcount=nerr,min=0)

    if (star%isoftcore <= 0) then ! sink particle core without softening
       call read_inopt(star%isinkcore,'isinkcore'//trim(c),db,errcount=nerr)
       if (star%isinkcore) then
          call read_inopt(star%mcore,'mcore'//trim(c),db,errcount=nerr,err=ierr)
          call read_inopt(star%hsoft,'hsoft'//trim(c),db,errcount=nerr,err=ierr)
       endif
    else
       star%isinkcore = .true.
       ! output filename is optional, by default profile.data -> profile-softened.data
       star%outputfilename = get_softened_profile_filename(star%input_profile)
       if (any(db%tag=='outputfilename'//trim(c))) &
          call read_inopt(star%outputfilename,'outputfilename'//trim(c),db,errcount=nerr)
       if (star%isoftcore==2) then
          star%isofteningopt=3
       elseif (star%isoftcore==1) then
          call read_inopt(star%isofteningopt,'isofteningopt'//trim(c),db,errcount=nerr,min=0)
       endif

       if ((star%isofteningopt==1) .or. (star%isofteningopt==3)) then
          call read_inopt(star%rcore,'rcore'//trim(c),db,errcount=nerr,err=ierr)
       endif
       if ((star%isofteningopt==2) .or. (star%isofteningopt==3) &
           .or. (star%isoftcore==2)) then
          call read_inopt(star%mcore,'mcore'//trim(c),db,errcount=nerr,err=ierr)
       endif
    endif

    if (star%isinkcore) then
       call read_inopt(star%lcore,'lcore'//trim(c),db,errcount=nerr,err=ierr)
    endif
 case(ievrard)
    call read_inopt(star%ui_coef,'ui_coef'//trim(c),db,errcount=nerr)
 case(:0)
    call read_inopt(star%hacc,'hacc'//trim(c),db,errcount=nerr)
    call check_and_convert(star%hacc,'hacc','length',hacc,nerr)
    if (hacc <= tiny(hacc)) then
       ! if hacc is 0 then hsoft is compulsory
       call read_inopt(star%hsoft,'hsoft'//trim(c),db,errcount=nerr)
    else
       ! otherwise hsoft is optional
       call read_inopt(star%hsoft,'hsoft'//trim(c),db,err=ierr,default='0.0')
    endif
    call read_options_wind(star,db,nerr,c)
 end select

 if (need_polyk(star%iprofile)) call read_inopt(star%polyk,'polyk'//trim(c),db,errcount=nerr)

 ! star properties
 if (star%isoftcore <= 0) then
    if (need_inputprofile(star%iprofile)) then
       call read_inopt(star%input_profile,'input_profile'//trim(c),db,errcount=nerr)
    else
       if (star%iprofile == iuniform) then
          call read_options_shape(star%shape,star%r,db,c,nerr)
          call read_inopt(star%dem,'dem'//trim(c),db,default=.false.,errcount=nerr)
       elseif (need_rstar(star%iprofile)) then
          call read_inopt(star%r,'Rstar'//trim(c),db,errcount=nerr,err=ierr)
       endif
       call read_inopt(star%m,'Mstar'//trim(c),db,errcount=nerr,err=ierr)
    endif
 endif

 ! perform a unit conversion, just to check that there are no errors parsing the .setup file
 if (nerr==0) call get_star_properties_in_code_units(star,rstar,mstar,rcore,mcore,hsoft,lcore,hacc,nerr)

end subroutine read_options_star

!-----------------------------------------------------------------------
!+
!  write the options for the wind of a point mass star, written only
!  for stars with a wind (mdot > 0), and its luminosity, effective
!  temperature and radius (for its wind, or if the sinks radiate).
!  Rotation, pulsation and jets have options only if switched on
!+
!-----------------------------------------------------------------------
subroutine write_options_wind(star,iunit,c)
 use infile_utils, only:write_inopt
 use dim,          only:mhd
 use units,        only:in_code_units
 type(star_t),     intent(in) :: star
 integer,          intent(in) :: iunit
 character(len=*), intent(in) :: c
 integer :: ierr

 if (needs_lum(star)) then
    call write_inopt(star%lum,'lum'//trim(c),'luminosity (e.g. 1e4 lsun, 0=from Teff and Rstar)',iunit)
    call write_inopt(star%Teff,'Teff'//trim(c),'effective temperature (K, 0=from lum and Rstar)',iunit)
    call write_inopt(star%r,'Rstar'//trim(c),'stellar radius (e.g. 1 au, 0=from lum and Teff)',iunit)
 endif
 if (.not.has_wind(star)) return

 call write_inopt(star%mdot,'mdot'//trim(c),'wind mass loss rate (e.g. 1e-7 msun/yr, 0=no wind)',iunit)
 call write_inopt(star%vwind,'vwind'//trim(c),'wind velocity (e.g. 10 km/s, 0=trans-sonic)',iunit)
 call write_inopt(star%Rinj,'Rinj'//trim(c),'wind injection radius (e.g. 2 au, 0=Rstar)',iunit)
 call write_inopt(star%Twind,'Twind'//trim(c),'wind temperature (K, 0=Teff)',iunit)
 call write_inopt(star%alpha,'alpha'//trim(c),'wind acceleration parameter (0=no accel,1=no gravity)',iunit)

 call write_inopt(star%veq,'veq'//trim(c),'equatorial rotation velocity (e.g. 10 km/s)',iunit)
 if (in_code_units(star%veq,ierr,default=0.) /= 0.) then
    call write_inopt(star%spin_axis(1),'spinx'//trim(c),'x-component of spin axis',iunit)
    call write_inopt(star%spin_axis(2),'spiny'//trim(c),'y-component of spin axis',iunit)
    call write_inopt(star%spin_axis(3),'spinz'//trim(c),'z-component of spin axis',iunit)
 endif

 call write_inopt(star%Ppuls,'pulsation_period'//trim(c),'pulsation period (e.g. 300 days, 0=none)',iunit)
 if (in_code_units(star%Ppuls,ierr,default=0.) > 0.) &
    call write_inopt(star%vpuls,'piston_velocity'//trim(c),'velocity amplitude of the pulsation (e.g. 3 km/s)',iunit)

 call write_inopt(star%jet_angle,'jet_opening_angle'//trim(c),'half opening angle of polar jets (deg, 0=none)',iunit)
 if (star%jet_angle > 0.) &
    call write_inopt(star%vjet,'jet_edge_velocity'//trim(c),'velocity at the edge of the jets (e.g. 100 km/s)',iunit)

 if (mhd) call write_inopt(star%B_r,'B_r'//trim(c),'radial magnetic field of the wind at Rstar (G)',iunit)

end subroutine write_options_wind

!-----------------------------------------------------------------------
!+
!  read the options for the wind of a point mass star, off unless the
!  mass loss rate is given, and its luminosity, effective temperature
!  and radius
!+
!-----------------------------------------------------------------------
subroutine read_options_wind(star,db,nerr,c)
 use infile_utils, only:inopts,read_inopt
 use dim,          only:mhd
 use units,        only:in_code_units,check_and_convert
 type(star_t),     intent(inout) :: star
 type(inopts),     intent(inout) :: db(:)
 integer,          intent(inout) :: nerr
 character(len=*), intent(in)    :: c
 integer :: ngiven,ierr
 real    :: mdot

 call read_inopt(star%mdot,'mdot'//trim(c),db,errcount=nerr,default='0')
 call check_and_convert(star%mdot,'mdot'//trim(c),'mdot',mdot,nerr)

 if (needs_lum(star)) then
    call read_inopt(star%lum,'lum'//trim(c),db,errcount=nerr,default='0')
    call read_inopt(star%Teff,'Teff'//trim(c),db,errcount=nerr,min=0.,default=0.)
    call read_inopt(star%r,'Rstar'//trim(c),db,errcount=nerr,default='0')
    ngiven = count((/in_code_units(star%lum,ierr,default=0.) > 0.,star%Teff > 0.,&
                     in_code_units(star%r,ierr,default=0.) > 0./))
    if (ngiven < 2) then
       print "(a)",' ERROR: two of lum'//trim(c)//', Teff'//trim(c)//' and Rstar'//trim(c)//' must be given'
       nerr = nerr + 1
    endif
 endif
 if (.not.has_wind(star)) return

 call read_inopt(star%vwind,'vwind'//trim(c),db,errcount=nerr)
 call read_inopt(star%Rinj,'Rinj'//trim(c),db,errcount=nerr,default='0')
 call read_inopt(star%Twind,'Twind'//trim(c),db,errcount=nerr,min=0.,default=0.)
 call read_inopt(star%alpha,'alpha'//trim(c),db,errcount=nerr,min=0.,default=0.)

 call read_inopt(star%veq,'veq'//trim(c),db,errcount=nerr,default='0 km/s')
 if (in_code_units(star%veq,ierr,default=0.) /= 0.) then
    call read_inopt(star%spin_axis(1),'spinx'//trim(c),db,errcount=nerr,min=-1.,max=1.)
    call read_inopt(star%spin_axis(2),'spiny'//trim(c),db,errcount=nerr,min=-1.,max=1.)
    call read_inopt(star%spin_axis(3),'spinz'//trim(c),db,errcount=nerr,min=-1.,max=1.)
 endif

 call read_inopt(star%Ppuls,'pulsation_period'//trim(c),db,errcount=nerr,default=star%Ppuls)
 if (in_code_units(star%Ppuls,ierr,default=0.) > 0.) &
    call read_inopt(star%vpuls,'piston_velocity'//trim(c),db,errcount=nerr,default=star%vpuls)

 call read_inopt(star%jet_angle,'jet_opening_angle'//trim(c),db,errcount=nerr,min=0.,max=90.,default=star%jet_angle)
 if (star%jet_angle > 0.) call read_inopt(star%vjet,'jet_edge_velocity'//trim(c),db,errcount=nerr,default=star%vjet)

 if (mhd) call read_inopt(star%B_r,'B_r'//trim(c),db,errcount=nerr,default=star%B_r)

end subroutine read_options_wind

!-----------------------------------------------------------------------
!+
!  write the options for the resolution of the winds, if any star has
!  a wind. The particle mass is set here only if no star is made of gas
!+
!-----------------------------------------------------------------------
subroutine write_options_winds_resolution(nstars,star,iunit)
 use infile_utils, only:write_inopt
 use wind,         only:wind_shell_spacing
 integer,      intent(in) :: nstars,iunit
 type(star_t), intent(in) :: star(:)

 if (first_wind(nstars,star) == 0) return

 write(iunit,"(/,a)") '# resolution of the winds'
 if (need_particle_mass(nstars,star)) then
    call write_inopt(iresolution,'iresolution',&
         'particle mass from 0=particle_mass,1=particles_per_shell,2=sonic point (first wind)',iunit)
    select case(iresolution)
    case(1)
       call write_inopt(particles_per_shell,'particles_per_shell','number of particles per shell',iunit)
    case(2)
       call write_inopt(nzones_sonic_point,'nzones_sonic_point','particle spacings from injection radius to sonic point',iunit)
    case default
       call write_inopt(particle_mass,'particle_mass','particle mass (e.g. 1e-10 msun)',iunit)
    end select
 endif

 call write_inopt(wind_shell_spacing,'wind_shell_spacing','desired ratio of shell spacing to particle spacing',iunit)
 call write_inopt(rfill_domain,'rfill_domain','outer radius of the background wind set at t=0 (e.g. 10 au, 0=none)',iunit)

end subroutine write_options_winds_resolution

!-----------------------------------------------------------------------
!+
!  read the options for the resolution of the winds
!+
!-----------------------------------------------------------------------
subroutine read_options_winds_resolution(nstars,star,db,nerr)
 use infile_utils, only:inopts,read_inopt
 use wind,         only:wind_shell_spacing
 use dim,          only:isothermal
 use units,        only:in_code_units,check_and_convert
 integer,      intent(in)    :: nstars
 type(star_t), intent(in)    :: star(:)
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr
 integer :: ierr
 real    :: rfill

 if (first_wind(nstars,star) == 0) return

 if (need_particle_mass(nstars,star)) then
    call read_inopt(iresolution,'iresolution',db,errcount=nerr,min=0,max=2)
    select case(iresolution)
    case(1)
       call read_inopt(particles_per_shell,'particles_per_shell',db,errcount=nerr,min=1)
    case(2)
       call read_inopt(nzones_sonic_point,'nzones_sonic_point',db,errcount=nerr,min=1)
       if (isothermal .or. in_code_units(star(first_wind(nstars,star))%vwind,ierr,default=1.) /= 0.) then
          print "(a)",' ERROR: iresolution = 2 (sonic point) needs a non-isothermal, trans-sonic wind (vwind = 0)'
          nerr = nerr + 1
       endif
    case default
       call read_inopt(particle_mass,'particle_mass',db,errcount=nerr)
    end select
 endif

 call read_inopt(wind_shell_spacing,'wind_shell_spacing',db,errcount=nerr,min=epsilon(0.))
 call read_inopt(rfill_domain,'rfill_domain',db,errcount=nerr)
 call check_and_convert(rfill_domain,'rfill_domain','length',rfill,nerr)

end subroutine read_options_winds_resolution

!-----------------------------------------------------------------------
!+
!  prompt for how to set the particle mass of the winds
!+
!-----------------------------------------------------------------------
subroutine set_particle_mass_interactive()
 use prompting, only:prompt
 use dim,       only:isothermal

 print "(/,a)",'Resolution of the winds'
 print "(a)",' 0: set particle mass',' 1: set number of particles per shell (first star with a wind)'
 if (.not.isothermal) print "(a)",' 2: set number of particle spacings between injection radius '//&
                                  'and sonic point (trans-sonic wind)'
 call prompt('select how to set the particle mass',iresolution,0,merge(1,2,isothermal))
 select case(iresolution)
 case(1)
    call prompt('enter number of particles per shell',particles_per_shell,1)
 case(2)
    call prompt('enter number of particle spacings to the sonic point',nzones_sonic_point,1)
 case default
    call prompt('enter particle mass (e.g. 1e-10 msun)',particle_mass)
 end select

end subroutine set_particle_mass_interactive

!-----------------------------------------------------------------------
!+
!  write_options routine that writes options for multiple stars
!+
!-----------------------------------------------------------------------
subroutine write_options_stars(star,ieos,iunit,nstar)
 use relaxstar,    only:write_options_relax
 use infile_utils, only:write_inopt,int_to_string
 type(star_t), intent(in) :: star(:)
 integer,      intent(in) :: ieos,iunit
 integer,      intent(in), optional :: nstar
 integer :: i,nstars
 character(len=3) :: label(size(star))

 ! optionally ask for number of stars, otherwise fix nstars to the input array size
 if (present(nstar)) then
    write(iunit,"(/,a)") '# how many bodies'
    call write_inopt(nstar,'nstars','number of bodies to add (0-'//trim(int_to_string(size(star)))//')',iunit)
    nstars = nstar
 else
    nstars = size(star)
 endif

 ! write options for each star
 do i=1,nstars
    label(i) = trim(int_to_string(i))
    call write_options_star(star(i),iunit,label=label(i))
 enddo

 ! resolution of the winds
 if (nstars > 0) call write_options_winds_resolution(nstars,star,iunit)

 ! write equation of state and relaxation options if any stars made of gas
 if (nstars > 0) then
    if (any(star(1:nstars)%iprofile > 0)) then
       call write_options_stars_eos(nstars,star(1:nstars),label(1:nstars),ieos,iunit)

       write(iunit,"(/,a)") '# relaxation options'
       call write_inopt(relax,'relax','relax bodies into equilibrium',iunit)
       call write_options_relax(iunit)
       call write_inopt(write_rho_to_file,'write_rho_to_file','write density profile(s) to file',iunit)
    endif
 endif

end subroutine write_options_stars

!-----------------------------------------------------------------------
!+
!  read_options routine that reads options for multiple stars
!+
!-----------------------------------------------------------------------
subroutine read_options_stars(star,ieos,db,nerr,nstar)
 use relaxstar,    only:read_options_relax
 use infile_utils, only:inopts,read_inopt,int_to_string
 type(star_t),              intent(inout) :: star(:) ! inout because can set default options manually in calling routine
 type(inopts),              intent(inout) :: db(:)
 integer,                   intent(inout) :: ieos
 integer,                   intent(inout) :: nerr
 integer,                   intent(out), optional :: nstar
 integer :: i,nstars
 character(len=3) :: label(size(star))

 ! optionally ask for number of stars
 if (present(nstar)) then
    call read_inopt(nstar,'nstars',db,errcount=nerr,min=0,max=size(star),default=2)
    nstars = nstar
 else
    nstars = size(star)
 endif

 ! read options for each star
 do i=1,nstars
    label(i) = trim(int_to_string(i))
    call read_options_star(star(i),db,nerr,label=label(i))
 enddo

 ! resolution of the winds
 if (nstars > 0) call read_options_winds_resolution(nstars,star,db,nerr)

 ! equation of state and relaxation options if any stars made of gas
 if (nstars > 0) then
    if (any(star(1:nstars)%iprofile > 0)) then
       if (any(star(1:nstars)%iprofile==ibpwpoly)) ieos = 9 ! set default eos for piecewise polytropes
       ! equation of state options
       call read_options_stars_eos(nstars,star(1:nstars),label(1:nstars),ieos,db,nerr)
       ! relaxation options
       call read_inopt(relax,'relax',db,errcount=nerr)
       call read_options_relax(db,nerr)
       ! option to write density profile to file
       call read_inopt(write_rho_to_file,'write_rho_to_file',db,errcount=nerr)
    endif
 endif

end subroutine read_options_stars

!-----------------------------------------------------------------------
!+
!  write equation of state options needed to setup stars
!+
!-----------------------------------------------------------------------
subroutine write_options_stars_eos(nstars,star,label,ieos,iunit)
 use eos,          only:use_var_comp,X_in,Z_in,irecomb,gmw,gamma
 use infile_utils, only:write_inopt
 integer,          intent(in) :: nstars,ieos,iunit
 type(star_t),     intent(in) :: star(nstars)
 character(len=*), intent(in) :: label(nstars)
 integer :: i

 write(iunit,"(/,a)") '# equation of state used to set the thermal energy profile'
 call write_inopt(ieos,'ieos','1=isothermal,2=idealgas,10=MESA,12=idealplusrad,23=Tillotson',iunit)

 if (any(has_var_comp(star(:)%iprofile))) then
    call write_inopt(use_var_comp,'use_var_comp','Use variable composition (X, Z, mu)',iunit)
 endif

 select case(ieos)
 case(9)
    write(iunit,"(/,a)") '# Piecewise Polytrope default options'
    call write_inopt(EOSopt,'EOSopt','EOS: 1=APR3,2=SLy,3=MS1,4=ENG (from Read et al 2009)',iunit)
 case(2,12)
    call write_inopt(gamma,'gamma','Adiabatic index',iunit)
    if (any(need_mu(star(:)%isoftcore)) .and. (.not. use_var_comp)) call write_inopt(gmw,'mu','mean molecular weight',iunit)
 case(10,20)
    if (ieos==20) call write_inopt(irecomb,'irecomb','Species to include in recombination (0:H2+H+He, 1:H+He, 2:He, 3:none)',iunit)
    if ( (.not. use_var_comp) .and. any(need_mu(star(:)%isoftcore))) then
       call write_inopt(X_in,'X','hydrogen mass fraction',iunit)
       call write_inopt(Z_in,'Z','metallicity',iunit)
    endif
 case(15)
    ! options for setting initial thermal energy (e.g. if degenerate matter eos)
    do i=1,nstars
       if (star(i)%iprofile > 0) then
          call write_inopt(star(i)%initialtemp,'initialtemp'//trim(label(i)),&
                          'initial temperature of star (e.g. if degenerate matter eos)',iunit)
       endif
    enddo
 end select

end subroutine write_options_stars_eos

!-----------------------------------------------------------------------
!+
!  read equation of state options needed to setup stars
!+
!-----------------------------------------------------------------------
subroutine read_options_stars_eos(nstars,star,label,ieos,db,nerr)
 use eos,          only:use_var_comp,X_in,Z_in,irecomb,gamma,gmw
 use infile_utils, only:inopts,read_inopt
 integer,                   intent(in)    :: nstars
 type(star_t),              intent(inout) :: star(nstars)
 character(len=*),          intent(in)    :: label(nstars)
 type(inopts),              intent(inout) :: db(:)
 integer,                   intent(inout) :: ieos
 integer,                   intent(inout) :: nerr
 integer :: i

 ! equation of state
 call read_inopt(ieos,'ieos',db,errcount=nerr)
 if (any(has_var_comp(star(:)%iprofile))) then
    call read_inopt(use_var_comp,'use_var_comp',db,errcount=nerr)
 endif

 select case(ieos)
 case(9)
    call read_inopt(EOSopt,'EOSopt',db,min=0,max=4,errcount=nerr)
 case(2,12)
    call read_inopt(gamma,'gamma',db,min=1.,max=7.,errcount=nerr)
    if ((.not. use_var_comp) .and. any(need_mu(star(:)%isoftcore))) then
       call read_inopt(gmw,'mu',db,min=0.,errcount=nerr)
    endif
 case(10,20)
    if (ieos==20) call read_inopt(irecomb,'irecomb',db,errcount=nerr)
    ! if softening stellar core, composition is automatically determined at R/2
    if ((.not. use_var_comp) .and. any(need_mu(star(:)%isoftcore))) then
       call read_inopt(X_in,'X',db,min=0.,max=1.,errcount=nerr)
       call read_inopt(Z_in,'Z',db,min=0.,max=1.,errcount=nerr)
    endif
 case(15)
    do i=1,nstars
       if (star(i)%iprofile > 0) then
          call read_inopt(star(i)%initialtemp,'initialtemp'//trim(label(i)),&
                          db,min=0.,max=1e12,errcount=nerr)
       endif
    enddo
 end select

end subroutine read_options_stars_eos

!------------------------------------------------------------------------
!+
!  interactive prompt for equation of state options needed to setup stars
!+
!------------------------------------------------------------------------
subroutine set_star_eos_interactive(ieos,star)
 use prompting, only:prompt
 use eos,       only:use_var_comp,X_in,Z_in,irecomb,gamma,gmw
 integer,      intent(inout) :: ieos
 type(star_t), intent(in)    :: star(:)

 ! equation of state
 call prompt('Enter the desired EoS (1=isothermal,2=idealgas,10=MESA,12=idealplusrad)',ieos)
 if (any(has_var_comp(star(:)%iprofile))) then
    call prompt('Use variable composition?',use_var_comp)
 endif

 select case(ieos)
 case(9)
    write(*,'(a)') 'EOS options: 1=APR3,2=SLy,3=MS1,4=ENG (from Read et al 2009)'
    call prompt('Enter equation of state type',EOSopt,1,4)
 case(2,12)
    call prompt('Enter gamma (adiabatic index)',gamma,1.,7.)
    if ( (.not. use_var_comp) .and. any(need_mu(star(:)%isoftcore))) then
       call prompt('Enter mean molecular weight',gmw,0.)
    endif
 case(10,20)
    if (ieos==20) call prompt('Enter irecomb (0:H2+H+He, 1:H+He, 2:He, 3:none)',irecomb,0)
    if ( (.not. use_var_comp) .and. any(need_mu(star(:)%isoftcore))) then
       call prompt('Enter hydrogen mass fraction (X)',X_in,0.,1.)
       call prompt('Enter metals mass fraction (Z)',Z_in,0.,1.)
    endif
 end select

end subroutine set_star_eos_interactive

end module setstar
