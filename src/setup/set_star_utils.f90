!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setstar_utils
!
! Utility routines for mapping 1D stars into 3D spheres
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: dim, eos, eos_piecewise, extern_densprofile, fileutils,
!   io, kernel, mpiutils, nuclear_burning, nuclear_network, part, physcon,
!   radiation_utils, readwrite_aton, readwrite_kepler, readwrite_mesa,
!   rho_profile, setsoftenedcore, sortutils, spherical, table_utils,
!   unifdis, units
!
 use extern_densprofile, only:nrhotab
 use readwrite_kepler,   only:write_kepler_comp
 use readwrite_aton,     only:read_aton,write_aton
 implicit none
 !
 ! Index of setup options
 !
 integer, parameter, public :: nprofile_opts =  8 ! maximum number of initial configurations
 integer, parameter, public :: ipointmass = 0
 integer, parameter, public :: iuniform   = 1
 integer, parameter, public :: ipoly      = 2
 integer, parameter, public :: ifromfile  = 3
 integer, parameter, public :: ikepler    = 4
 integer, parameter, public :: imesa      = 5
 integer, parameter, public :: ibpwpoly   = 6
 integer, parameter, public :: ievrard    = 7
 integer, parameter, public :: iaton      = 8

 character(len=*), parameter, public :: profile_opt(0:nprofile_opts) = &
    (/'Sink particle/point mass    ', &
      'Uniform density sphere      ', &
      'Polytrope                   ', &
      'Density vs r from ascii file', &
      'KEPLER star from file       ', &
      'MESA star from file         ', &
      'Piecewise polytrope         ', &
      'Evrard collapse             ', &
      'ATON star from file         '/)

 public :: read_star_profile
 public :: set_star_density
 public :: set_star_composition
 public :: set_star_species
 public :: set_star_thermalenergy
 public :: set_stellar_core
 public :: write_kepler_comp
 public :: need_inputprofile,need_polyk,need_rstar,need_mu,has_var_comp
 public :: get_mass_coord

 private

 integer, parameter :: ng_max = nrhotab

contains

!-------------------------------------------------------------------------------
!+
!  read stellar profile (density, pressure, temperature, composition) from file
!+
!-------------------------------------------------------------------------------
subroutine read_star_profile(iprofile,ieos,input_profile,gamma,polyk,ui_coef,&
                             r,den,pres,temp,en,mtab,X_in,Z_in,Xfrac,Yfrac,mu,&
                             npts,rmin,Rstar,Mstar,rhocentre,&
                             isoftcore,isofteningopt,rcore,mcore,hsoft,outputfilename,&
                             composition,comp_label,columns_compo,m_compo)
 use extern_densprofile, only:read_rhotab_wrapper
 use eos_piecewise,      only:get_dPdrho_piecewise
 use kernel,             only:radkern
 use part,               only:do_radiation
 use rho_profile,        only:rho_uniform,rho_polytrope,rho_piecewise_polytrope,rho_evrard,func
 use readwrite_mesa,     only:read_mesa,write_mesa
 use readwrite_kepler,   only:read_kepler_file
 use nuclear_burning,    only:species_label
 use setsoftenedcore,    only:set_softened_core
 use io,                 only:fatal
 use units,              only:udist,umass
 use physcon,            only:solarr,solarm
 integer,                        intent(in)    :: iprofile,ieos
 character(len=*),               intent(in)    :: input_profile,outputfilename
 real,                           intent(in)    :: ui_coef
 real,                           intent(inout) :: gamma,polyk,hsoft
 real,                           intent(in)    :: X_in,Z_in
 real, allocatable,              intent(out)   :: r(:),den(:),pres(:),temp(:),en(:),mtab(:)
 real, allocatable,              intent(out)   :: Xfrac(:),Yfrac(:),mu(:),composition(:,:)
 integer,                        intent(out)   :: npts
 real,                           intent(inout) :: rmin,Rstar,Mstar,rhocentre
 integer,                        intent(in)    :: isoftcore,isofteningopt
 real,                           intent(inout) :: rcore,mcore
 integer,                        intent(out)   :: columns_compo
 character(len=20), allocatable, intent(out)   :: comp_label(:)
 real, allocatable,              intent(out)   :: m_compo(:)  ! enclosed mass for the composition table
 integer :: ierr,eos_type
 logical :: calc_polyk,iexist,regrid_core
 procedure(func), pointer :: get_dPdrho
 !
 ! set up tabulated density profile
 !
 character(len=120) :: profile_filename
 calc_polyk = .true.
 allocate(r(ng_max),den(ng_max),pres(ng_max),temp(ng_max),en(ng_max),mtab(ng_max))
 temp = 0.  ! Initialize temperature array for non-file-based profiles
 print "(/,a,/)",' Using '//trim(profile_opt(iprofile))
 select case(iprofile)
 case(ipoly)
    polyk = 1.  ! overwrite initial value of polyk
    call rho_polytrope(gamma,polyk,Mstar,r,den,npts,rhocentre,calc_polyk,Rstar)
    rmin = r(1)
    pres(1:npts) = polyk*den(1:npts)**gamma
 case(ifromfile)
    call read_rhotab_wrapper(trim(input_profile),ng_max,r,den,npts,&
                             polyk,gamma,rhocentre,Mstar,iexist,ierr)
    if (.not.iexist) call fatal('setup','density file does not exist')
    if (ierr > 0)    call fatal('setup','error in reading density file')
    rmin = r(1)
    pres(1:npts) = polyk*den(1:npts)**gamma
 case(ibpwpoly)
    get_dPdrho => get_dPdrho_piecewise
    call rho_piecewise_polytrope(r,den,rhocentre,Mstar,get_dPdrho,npts,ierr)
    if (ierr == 1) call fatal('setup','ng_max is too small')
    if (ierr == 2) call fatal('setup','failed to converge to a self-consistent density profile')
    rmin  = r(1)
    Rstar = r(npts)
    pres(1:npts) = polyk*den(1:npts)**gamma
 case(imesa,ikepler,iaton)
    deallocate(r,den,pres,temp,en,mtab)
    if (isoftcore > 0) then
       if (iprofile == imesa) then
          call read_mesa(input_profile,den,r,pres,mtab,en,temp,X_in,Z_in,Xfrac,Yfrac,mu,Mstar,ierr,cgsunits=.true.,&
                         species_label=species_label,species=composition)
       elseif (iprofile == iaton) then
          call read_aton(input_profile,den,r,pres,mtab,en,temp,X_in,Z_in,Xfrac,Yfrac,mu,Mstar,ierr,cgsunits=.true.,&
                         species_label=species_label,species=composition)
       else
          call read_kepler_file(trim(input_profile),ng_max,npts,r,den,pres,mtab,temp,en,&
                           Mstar,composition,comp_label,Xfrac,Yfrac,columns_compo,ierr,cgsunits=.true.)
       endif
       if (ierr /= 0) call fatal('setup','error in reading stellar profile from '//trim(input_profile))
       ! the softened profile is on a different grid, so keep the mass coordinate of the composition
       m_compo = mtab/umass
       if (do_radiation) then
          eos_type = 12
       else
          eos_type = ieos
       endif
       regrid_core = .false.  ! hardwired to be false for now
       mcore = mcore * umass / solarm ! mcore and rcore needed in solar units for set softened star
       rcore = rcore * udist / solarr
       call set_softened_core(eos_type,isoftcore,isofteningopt,regrid_core,rcore,mcore,r,den,pres,mtab,Xfrac,Yfrac,ierr)
       mcore = mcore * solarm / umass
       rcore = rcore * solarr / udist
       hsoft = rcore/radkern

       call solve_uT_profiles(eos_type,r,den,pres,Xfrac,Yfrac,regrid_core,temp,en,mu)
       if (iprofile == iaton) then
          call write_aton(outputfilename,mtab,pres,temp,r,den,en,Xfrac,Yfrac,mu=mu)
          ! now read the softened profile instead
          call read_aton(outputfilename,den,r,pres,mtab,en,temp,X_in,Z_in,Xfrac,Yfrac,mu,Mstar,ierr)
       else
          call write_mesa(outputfilename,mtab,pres,temp,r,den,en,Xfrac,Yfrac,mu=mu)
          ! now read the softened profile instead
          call read_mesa(outputfilename,den,r,pres,mtab,en,temp,X_in,Z_in,Xfrac,Yfrac,mu,Mstar,ierr)
       endif
       profile_filename = outputfilename
    else
       if (iprofile == imesa) then
          call read_mesa(input_profile,den,r,pres,mtab,en,temp,X_in,Z_in,Xfrac,Yfrac,mu,Mstar,ierr,&
                         species_label=species_label,species=composition)
       elseif (iprofile == iaton) then
          call read_aton(input_profile,den,r,pres,mtab,en,temp,X_in,Z_in,Xfrac,Yfrac,mu,Mstar,ierr,&
                         species_label=species_label,species=composition)
       else
          call read_kepler_file(trim(input_profile),ng_max,npts,r,den,pres,mtab,temp,en,&
                Mstar,composition,comp_label,Xfrac,Yfrac,columns_compo,ierr)
       endif
       profile_filename = input_profile
       if (ierr == 0) m_compo = mtab
    endif
    ! composition from MESA and ATON files is the mass fraction of each species in the nuclear network
    if (iprofile /= ikepler .and. ierr == 0) comp_label = species_label
    ! Kepler files do not contain the mean molecular weight: assume fully ionised gas
    if (iprofile == ikepler .and. ierr == 0 .and. .not.allocated(mu)) then
       mu = 1./(2.*Xfrac + 0.75*Yfrac + 0.5*(1. - Xfrac - Yfrac))
    endif
    if (ierr==1) call fatal('set_star',trim(profile_filename)//' does not exist')
    if (ierr==2) call fatal('set_star','insufficient data points read from file')
    if (ierr==3) call fatal('set_star','too many data points; increase ng')
    if (ierr /= 0) call fatal('set_star','error in reading stellar profile from '//trim(profile_filename))
    npts = size(den)
    rmin  = r(1)
    Rstar = r(npts)
 case(ievrard)
    call rho_evrard(ng_max,Mstar,Rstar,r,den)
    npts = ng_max
    polyk = ui_coef*Mstar/Rstar
    rmin = r(1)
    pres = polyk*den**gamma
    print*,' Assuming polyk = ',polyk
 case default  ! set up uniform sphere by default
    call rho_uniform(ng_max,Mstar,Rstar,r,den) ! use this array for continuity of call to set_sphere
    npts = ng_max
    rmin = r(1)
    pres = polyk*den**gamma
    print*,' Assuming polyk = ',polyk
 end select

end subroutine read_star_profile

!-------------------------------------------------------------------------------
!+
!  query function for whether a particular profile needs to read an input file
!+
!-------------------------------------------------------------------------------
logical function need_inputprofile(iprofile)
 integer, intent(in) :: iprofile

 select case(iprofile)
 case(imesa,ikepler,iaton,ifromfile)
    need_inputprofile = .true.
 case default
    need_inputprofile = .false.
 end select

end function need_inputprofile

!-------------------------------------------------------------------------------
!+
!  query function for whether a particular profile needs to read the
!  polytropic constant
!+
!-------------------------------------------------------------------------------
logical elemental function need_polyk(iprofile)
 integer, intent(in) :: iprofile

 select case(iprofile)
 case(iuniform,ibpwpoly)
    need_polyk = .true.
 case default
    need_polyk = .false.
 end select

end function need_polyk

!-------------------------------------------------------------------------------
!+
!  query function for whether mean molecular weight is needed
!+
!-------------------------------------------------------------------------------
logical elemental function need_mu(isoftcore)
 integer, intent(in) :: isoftcore

 need_mu = (isoftcore <= 0)

end function need_mu

!-------------------------------------------------------------------------------
!+
!  query function for whether a profile can supply a variable composition
!+
!-------------------------------------------------------------------------------
logical elemental function has_var_comp(iprofile)
 integer, intent(in) :: iprofile

 has_var_comp = (iprofile == imesa .or. iprofile == iaton .or. iprofile == ikepler)

end function has_var_comp

!-------------------------------------------------------------------------------
!+
!  query function for whether a particular profile needs to read the
!  stellar radius
!+
!-------------------------------------------------------------------------------
logical function need_rstar(iprofile)
 integer, intent(in) :: iprofile

 select case(iprofile)
 case(ibpwpoly,:0) ! no Rstar for iprofile <= 0
    need_rstar = .false.
 case default
    need_rstar = .true.
 end select

end function need_rstar

!-------------------------------------------------------------------------------
!+
!  set up particles according to the desired density profile
!+
!-------------------------------------------------------------------------------
subroutine set_star_density(lattice,id,master,rmin,Rstar,Mstar,hfact,&
                            npts,den,r,npart,npartoftype,massoftype,xyzh,&
                            use_exactN,np,rhozero,npart_total,mask)
 use part,         only:set_particle_type,igas
 use spherical,    only:set_sphere
 use unifdis,      only:mask_prototype
 use physcon,      only:pi
 use mpiutils,     only:reduceall_mpi
 character(len=*), intent(in)    :: lattice
 integer,          intent(in)    :: id,master,npts,np
 integer(kind=8),  intent(out)   :: npart_total
 real,             intent(in)    :: rmin,Rstar,Mstar,hfact
 real,             intent(in)    :: den(npts),r(npts)
 real,             intent(out)   :: rhozero
 integer,          intent(inout) :: npart,npartoftype(:)
 real,             intent(inout) :: xyzh(:,:),massoftype(:)
 logical,          intent(in)    :: use_exactN
 procedure(mask_prototype) :: mask
 integer :: nx,i,ntot,npart_old,n
 integer(kind=8) :: npart_old_total
 real :: vol_sphere,psep
 logical :: mass_is_set

 !
 ! if this is the first call to set_star_density (npart_old=0),
 ! set the number of particles to the requested np and set
 ! the particle mass accordingly, otherwise assume particle mass
 ! is already set and use Mstar to determine np
 !
 npart_old = npart
 n = np
 mass_is_set = .false.
 if (massoftype(igas) > tiny(0.)) then
    n = nint(Mstar/massoftype(igas))
    mass_is_set = .true.
    print "(a,i0)",' WARNING: particle mass is already set, using np = ',n
 endif
 !
 ! place particles in sphere
 !
 vol_sphere  = 4./3.*pi*Rstar**3
 nx          = int(n**(1./3.))
 psep        = vol_sphere**(1./3.)/real(nx)
 ! set_sphere adds the new particles to the total number across all MPI threads
 npart_old_total = reduceall_mpi('+',int(npart_old,kind=8))
 npart_total     = npart_old_total
 call set_sphere(lattice,id,master,rmin,Rstar,psep,hfact,npart,xyzh, &
                 rhotab=den(1:npts),rtab=r(1:npts),nptot=npart_total, &
                 exactN=use_exactN,np_requested=n,mask=mask)
 !
 ! get total particle number across all MPI threads
 ! and use this to set the particle mass
 !
 ntot = int(npart_total - npart_old_total,kind=(kind(ntot)))  ! number of particles in this star
 if (.not.mass_is_set) then
    massoftype(igas) = Mstar/ntot
 endif
 !
 ! set particle type as gas particles
 !
 npartoftype(igas) = npartoftype(igas) + npart - npart_old   ! npart is number on this thread only
 do i=npart_old+1,npart
    call set_particle_type(i,igas)
 enddo
 !
 ! mean density
 !
 rhozero = Mstar/vol_sphere

end subroutine set_star_density

!-----------------------------------------------------------------------
!+
!  Add a sink particle as a stellar core
!+
!-----------------------------------------------------------------------
subroutine set_stellar_core(nptmass,xyzmh_ptmass,vxyz_ptmass,ihsoft,mcore,&
                            hsoft,ilum,lcore,iptmass_core,ierr)
 integer, intent(out) :: nptmass,ierr,iptmass_core
 real,    intent(out) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,    intent(in)  :: mcore,hsoft,lcore
 integer, intent(in)  :: ihsoft,ilum
 integer              :: n

 ierr = 0
 ! Check for sensible values
 if (mcore < tiny(mcore)) then
    ierr = 1
    return
 endif
 if (hsoft < tiny(hsoft)) then
    ierr = 2
    return
 endif
 if (lcore < 0.) then
    ierr = 3
    return
 endif

 nptmass                = 1
 n                      = nptmass
 xyzmh_ptmass(:,n)      = 0. ! zero all quantities by default
 xyzmh_ptmass(4,n)      = mcore
 xyzmh_ptmass(ihsoft,n) = hsoft
 xyzmh_ptmass(ilum,n)   = lcore
 vxyz_ptmass(:,n)       = 0.
 iptmass_core = n

end subroutine set_stellar_core

!----------------------------------------------------------------
!+
!  get the mass coordinate of a particle m(r)
!  this gives the mass enclosed EXCLUSIVE of self, i.e. m(<r)
!+
!----------------------------------------------------------------
subroutine get_mass_coord(i1,npart,xyzh,mass_enclosed_r,x0)
 use dim,       only:use_apr
 use part,      only:igas,apr_level,massoftype,aprmassoftype,sync_aprmassoftype
 use sortutils, only:sort_by_radius
 integer,           intent(in)  :: i1,npart
 real,              intent(in)  :: xyzh(:,:),x0(3)
 real, allocatable, intent(out) :: mass_enclosed_r(:)
 integer, allocatable :: iorder(:)
 real :: massri,mass_at_r,pmassi,r2,r2prev
 integer :: i,j,iprev

 ! allocate memory
 allocate(mass_enclosed_r(npart-i1),iorder(npart-i1))

 ! massoftype may have just been set by the calling routine
 call sync_aprmassoftype()

 ! sort particles by radius
 call sort_by_radius(npart-i1,xyzh(:,i1+1:npart),iorder,x0)

 ! calculate cumulative mass
 massri = 0.
 mass_at_r = 0.
 r2prev = huge(0.)
 iprev = i1+1
 do i=i1+1,npart
    j = i1 + iorder(i-i1)
    if (use_apr) then
       pmassi = aprmassoftype(igas,apr_level(j))
    else
       pmassi = massoftype(igas)
    endif
    r2 = dot_product(xyzh(1:3,j)-x0,xyzh(1:3,j)-x0)
    !
    ! key point here is to handle the situation where particles are at the same
    ! radius, in which case they should get the same mass coordinate so that
    ! they interpolate identical stellar properties from the table
    !
    if (abs(r2 - r2prev) > tiny(0.)) then
       massri = massri + mass_at_r
       mass_at_r = pmassi
       r2prev = r2
    else
       mass_at_r = mass_at_r + pmassi
    endif
    mass_enclosed_r(j-i1) = massri
 enddo

 ! clean up
 deallocate(iorder)

end subroutine get_mass_coord

!-----------------------------------------------------------------------
!+
!  Set the composition, if variable composition is used
!+
!-----------------------------------------------------------------------
subroutine set_star_composition(eos_outputs_mu,npart,xyzh,Xfrac,Yfrac,&
           mu,mtab,eos_vars,npin,x0)
 use part,        only:iX,iZ,imu
 use table_utils, only:yinterp
 logical, intent(in)  :: eos_outputs_mu
 integer, intent(in)  :: npart
 real,    intent(in)  :: xyzh(:,:)
 real,    intent(in)  :: Xfrac(:),Yfrac(:),mu(:),mtab(:)
 real,    intent(out) :: eos_vars(:,:)
 real,    intent(in), optional :: x0(3)
 integer, intent(in), optional :: npin
 real, allocatable :: mass_enclosed_r(:)
 real :: massri,xorigin(3)
 integer :: i,i1

 i1 = 0
 if (present(npin)) i1 = npin  ! starting position in particle array

 xorigin = 0.
 if (present(x0)) xorigin = x0

 ! this does NOT work with MPI
 call get_mass_coord(i1,npart,xyzh,mass_enclosed_r,xorigin)

 !$omp parallel do schedule(guided) default(none) &
 !$omp shared(i1,npart,mass_enclosed_r,eos_outputs_mu) &
 !$omp shared(Xfrac,Yfrac,mtab,mu,eos_vars) &
 !$omp private(i,massri)
 do i = i1+1,npart
    massri = mass_enclosed_r(i-i1)
    eos_vars(iX,i) = yinterp(Xfrac,mtab,massri)
    eos_vars(iZ,i) = 1. - eos_vars(iX,i) - yinterp(Yfrac,mtab,massri)
    if (.not. eos_outputs_mu) eos_vars(imu,i) = yinterp(mu,mtab,massri)
 enddo
 !$omp end parallel do

end subroutine set_star_composition

!-----------------------------------------------------------------------
!+
!  Set the mass fractions of the species in the nuclear network on
!  the particles, by interpolating in mass coordinate from the table
!  of composition read from the stellar profile (MESA, Kepler or ATON).
!  Columns are matched to species by their labels (h1, he4, c12...).
!  Mass in isotopes that are not in the network is added to the last
!  (heaviest) species. Does nothing (returning ierr = -1) if the profile
!  does not contain the mass fractions of h1, he4 and at least one metal:
!  species are then set from X and Z when nuclear burning is switched on.
!  The core mass is added to the mass coordinate of each particle, which
!  should be zero unless the core was cut out of the profile by softening
!+
!-----------------------------------------------------------------------
subroutine set_star_species(composition,comp_label,m_compo,mcore,eos_outputs_mu,npart,xyzh,eos_vars,ierr,npin,x0)
 use part,            only:iX,iZ,imu,xspecies,allocate_species
 use table_utils,     only:yinterp
 use fileutils,       only:lcase
 use nuclear_burning, only:nspecies,species_label,get_composition_from_species,get_z_for_eos
 use nuclear_network, only:ih1,ihe4
 real,              intent(in)  :: composition(:,:),m_compo(:)
 character(len=*),  intent(in)  :: comp_label(:)
 real,              intent(in)  :: mcore
 logical,           intent(in)  :: eos_outputs_mu
 integer,           intent(in)  :: npart
 real,              intent(in)  :: xyzh(:,:)
 real,              intent(inout) :: eos_vars(:,:)
 integer,           intent(out) :: ierr
 integer, intent(in), optional :: npin
 real,    intent(in), optional :: x0(3)
 real, allocatable :: mass_enclosed_r(:)
 real    :: massri,xorigin(3),xmass(nspecies),X,Z,mui
 integer :: i,j,k,i1,icol(nspecies)

 ierr = 0
 i1 = 0
 if (present(npin)) i1 = npin  ! starting position in particle array

 xorigin = 0.
 if (present(x0)) xorigin = x0
 !
 ! find the column for each species, do nothing if there are no metals
 !
 icol = 0
 if (size(composition,1) == size(m_compo)) then
    do k=1,nspecies
       do j=1,min(size(comp_label),size(composition,2))
          if (trim(lcase(adjustl(comp_label(j)))) == trim(species_label(k))) icol(k) = j
       enddo
    enddo
 endif
 if (all(icol(4:nspecies) == 0) .or. icol(ih1) == 0 .or. icol(ihe4) == 0) then
    ierr = -1
    return
 elseif (all(composition(:,pack(icol(4:nspecies),icol(4:nspecies) > 0)) <= 0.)) then
    ierr = -1
    return
 endif
 call allocate_species(nspecies)

 ! this does NOT work with MPI
 call get_mass_coord(i1,npart,xyzh,mass_enclosed_r,xorigin)

 !$omp parallel do schedule(static) default(none) &
 !$omp shared(i1,npart,mass_enclosed_r,eos_outputs_mu,mcore,icol) &
 !$omp shared(composition,m_compo,eos_vars,xspecies) &
 !$omp private(i,k,massri,xmass,X,Z,mui)
 do i = i1+1,npart
    massri = mass_enclosed_r(i-i1) + mcore
    xmass = 0.
    do k = 1,nspecies
       if (icol(k) > 0) xmass(k) = max(yinterp(composition(:,icol(k)),m_compo,massri),0.)
    enddo
    xmass(nspecies) = xmass(nspecies) + max(1. - sum(xmass),0.)
    xmass = xmass/sum(xmass)
    xspecies(:,i) = xmass
    call get_composition_from_species(xmass,X,Z,mui)
    eos_vars(iX,i) = X
    eos_vars(iZ,i) = get_z_for_eos(X,Z,mui,eos_outputs_mu)
    if (.not. eos_outputs_mu) eos_vars(imu,i) = mui
 enddo
 !$omp end parallel do

end subroutine set_star_species

!-----------------------------------------------------------------------
!+
!  Set the thermal energy profile
!+
!-----------------------------------------------------------------------
subroutine set_star_thermalenergy(ieos,den,pres,temp,r,npts,npart,xyzh,vxyzu,rad,eos_vars,&
                                  relaxed,use_var_comp,initialtemp,polyk_in,npin,x0)
 use part,            only:rho,itemp,igasP,iX,iZ,imu,iradxi,icv,radprop
 use eos,             only:equationofstate,calc_temp_and_ene,eos_outputs_mu,get_cv,gmw
 use radiation_utils, only:radxi_from_Trad
 use table_utils,     only:yinterp
 use units,           only:unit_density,unit_ergg,unit_pressure
 use dim,             only:do_radiation
 use physcon,         only:Rg,radconst
 use io,              only:fatal
 integer, intent(in)    :: ieos,npart,npts
 real,    intent(in)    :: den(:),pres(:),temp(:),r(:)  ! density, pressure, and temperature tables
 real,    intent(in)    :: xyzh(:,:)
 real,    intent(inout) :: vxyzu(:,:),eos_vars(:,:),rad(:,:)
 logical, intent(in)    :: relaxed,use_var_comp
 real,    intent(in)    :: initialtemp,polyk_in
 integer, intent(in), optional :: npin
 real,    intent(in), optional :: x0(3)
 integer :: eos_type,cv_type,i,ierr
 real    :: presi,densi,tempi,eni,ri,egasrad,eint,mu
 real    :: rho_cgs,p_cgs,u_gasrec,xorigin(3),dum
 logical :: do_radiation_local
 integer :: i1

 i1  = 0
 eni = 0. ! to prevent compiler warning
 tempi = 0.
 if (present(npin)) i1 = npin  ! starting position in particle array

 xorigin = 0.
 if (present(x0)) xorigin = x0

 !$omp parallel do schedule(guided) default(none) &
 !$omp shared(i1,npart,xyzh,vxyzu,rad,eos_vars,den,pres,temp,r,npts) &
 !$omp shared(relaxed,use_var_comp,ieos,initialtemp,polyk_in,rho) &
 !$omp shared(xorigin,unit_density,unit_ergg,unit_pressure) &
 !$omp shared(radprop,gmw) &
 !$omp private(i,densi,presi,ri,tempi,eni,rho_cgs,p_cgs) &
 !$omp private(egasrad,eint,mu,u_gasrec) &
 !$omp private(dum,eos_type,cv_type,ierr,do_radiation_local)
 do i = i1+1,npart
    ri = sqrt(dot_product(xyzh(1:3,i)-xorigin,xyzh(1:3,i)-xorigin))
    if (relaxed .and. rho(i) > tiny(rho)) then
       densi = rho(i)
       presi = eos_vars(igasP,i)  ! retrieve pressure from relax_star calculated with the fake (ieos=2) internal energy
    else
       ! interpolate density and pressure from table
       densi = yinterp(den(1:npts),r(1:npts),ri)
       presi = yinterp(pres(1:npts),r(1:npts),ri)
    endif

    rho_cgs = densi*unit_density
    p_cgs = presi*unit_pressure
    if (ieos==15 .and. temp(1) > 0.) then       ! should really be a check if we actually have the temperature table
       tempi = yinterp(temp(1:npts),r(1:npts),ri)  ! use MESA temperature as initial guess for Helmholtz
    elseif (rho_cgs > tiny(rho_cgs)) then
       tempi = min((3.*p_cgs/radconst)**0.25, p_cgs/(rho_cgs*Rg))  ! temperature guess
    else
       tempi = (3.*p_cgs/radconst)**0.25
    endif

    if (do_radiation) then
       select case(ieos)
       case(2)
          eos_type = 12  ! Calculate temperature from both gas and radiation pressure
          cv_type = 0
          if (use_var_comp) then
             mu = eos_vars(imu,i)
          else
             mu = gmw
          endif
          call calc_temp_and_ene(eos_type,rho_cgs,p_cgs,egasrad,tempi,ierr,mu_local=mu)
          dum = 0.
          radprop(icv,i) = get_cv(cv_type,densi,dum,mu)

       case(20)
          do_radiation_local = .false.  ! so that p_cgs is interpreted as total (gas + radiation)
          ! pressure and eint also contains gas, rad., and ionisation components
          if (use_var_comp) then
             call calc_temp_and_ene(ieos,rho_cgs,p_cgs,eint,tempi,ierr,mu_local=eos_vars(imu,i),&
                                    X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i),radhydro=do_radiation_local)
          else
             call calc_temp_and_ene(ieos,rho_cgs,p_cgs,eint,tempi,ierr,mu_local=eos_vars(imu,i),radhydro=do_radiation_local)
          endif
          u_gasrec = (eint-radconst*tempi**4/rho_cgs)/unit_ergg
          radprop(icv,i) = u_gasrec/tempi
       case default
          call fatal('setstar_utils','only ieos=2,20 are supported with radiation')
       end select

       rad(iradxi,i) = radxi_from_Trad(densi,tempi)
       eos_vars(itemp,i) = tempi
       vxyzu(4,i) = radprop(icv,i)*tempi
    else
       select case(ieos)
       case(23) ! Tillotson
          vxyzu(4,i) = 1.5*polyk_in
       case(16) ! Shen EoS
          vxyzu(4,i) = initialtemp
       case default ! Recalculate eint and temp for each particle according to EoS
          if (use_var_comp) then
             call calc_temp_and_ene(ieos,rho_cgs,p_cgs,eni,tempi,ierr,&
                                    mu_local=eos_vars(imu,i),X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
          elseif (eos_outputs_mu(ieos)) then
             call calc_temp_and_ene(ieos,rho_cgs,p_cgs,eni,tempi,ierr,mu_local=eos_vars(imu,i))
          else
             call calc_temp_and_ene(ieos,rho_cgs,p_cgs,eni,tempi,ierr)
          endif
          eos_vars(itemp,i) = tempi
          vxyzu(4,i) = eni / unit_ergg
       end select
    endif
 enddo
 !$omp end parallel do

end subroutine set_star_thermalenergy

!-----------------------------------------------------------------------
!+
!  Solve for u, T profiles given rho, P
!+
!-----------------------------------------------------------------------
subroutine solve_uT_profiles(eos_type,r,den,pres,Xfrac,Yfrac,regrid_core,temp,en,mu)
 use eos,     only:get_mean_molecular_weight,calc_temp_and_ene
 use physcon, only:radconst,Rg
 integer,           intent(in)    :: eos_type
 real,              intent(in)    :: r(:),den(:),pres(:),Xfrac(:),Yfrac(:)
 logical,           intent(in)    :: regrid_core
 real, allocatable, intent(inout) :: temp(:),en(:),mu(:)
 integer             :: i,ierr
 real                :: guessene,tempi,eni

 if (regrid_core) then  ! lengths of rho, P arrays have changed, so need to resize temp, en, and mu
    deallocate(temp,en,mu)
    allocate(temp(size(r)),en(size(r)),mu(size(r)))
 endif

 do i=1,size(r)
    mu(i) = get_mean_molecular_weight(Xfrac(i),1.-Xfrac(i)-Yfrac(i))  ! only used in u, T calculation if ieos==2,12
    if (i==1) then
       guessene = 1.5*pres(i)/den(i)  ! initial guess
       tempi = min((3.*pres(i)/radconst)**0.25, pres(i)*mu(i)/(den(i)*Rg)) ! guess for temperature
    else
       guessene = en(i-1)
       tempi = temp(i-1)
    endif
    call calc_temp_and_ene(eos_type,den(i),pres(i),eni,tempi,ierr,guesseint=guessene,mu_local=mu(i))  ! for ieos==20, mu is outputted here
    en(i) = eni
    temp(i) = tempi
 enddo

end subroutine solve_uT_profiles

end module setstar_utils
