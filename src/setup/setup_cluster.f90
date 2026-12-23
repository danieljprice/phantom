!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setup
!
! Setup for star cluster formation calculations following
!   Bate, Bonnell & Bromm (2003), with a turbulent velocity field generated on the fly.
!   Open boundary conditions: the cloud can be embedded in a cold uniform
!   ambient medium, which is needed with MHD to confine the field lines
!
! :References: None
!
! :Owner: Yann Bernard
!
! :Runtime parameters:
!   - M_cloud          : *mass of cloud in solar masses*
!   - R_cloud          : *radius of cloud in pc*
!   - Rsink_au         : *sink radius in au*
!   - Temperature      : *Temperature*
!   - alphavir         : *Turbulent virial parameter*
!   - bdy_layer        : *surround the ambient medium with frozen boundary particles*
!   - beta_rot         : *rotational energy ratio Erot/|Egrav| (solid body about z)*
!   - density_contrast : *cloud/ambient density contrast (<= 1: no ambient medium)*
!   - dist_fac         : *distance unit in pc*
!   - iH2R_in          : *HII feedback algorithm id*
!   - ieos_in          : *eq. of state (1: isothermal, 2: adiabatic, 8: barotropic, 21: HII region)*
!   - mass_fac         : *mass unit in Msun*
!   - masstoflux       : *mass-to-flux ratio in units of critical (uniform field along z)*
!   - mu               : *mean molecular weight*
!   - np               : *number of particles in sphere*
!   - r_ambient        : *outer radius of the ambient medium in units of R_cloud*
!   - vfield_from_cube : *Use precalculated cubes for initial turbulence*
!
! :Dependencies: HIIRegion, centreofmass, datafiles, dim, eos,
!   infile_utils, io, kernel, mpidomain, mpiutils, part, physcon,
!   prompting, ptmass, setup_params, setvfield, spherical, subgroup,
!   timestep, unifdis, units, velfield, velfield_turb
!
 use dim,     only:maxvxyzu,mhd
 use physcon, only:pi
 implicit none
 public :: setpart

 private
 integer           :: np,ieos_in,iH2R_in
 real              :: Rsink_au,Rcloud_pc,Mcloud_msun,Temperature,mu,alphavir,beta_rot
 real              :: density_contrast,r_ambient,masstoflux
 logical           :: bdy_layer,vfield_from_cube
 ! critical mass-to-flux ratio of a uniform sphere in code units (Mouschovias & Spitzer 1976)
 real, parameter   :: rmasstoflux_crit = 2./3.*0.53*sqrt(5./pi)
 real(kind=8)      :: mass_fac,dist_fac
 character(len=*), parameter, public :: cluster_preset(4) = &
    (/'Bate, Bonnell & Bromm (2003)     : 50 Msun,      R=0.1875 pc', &
      'Bate (2009, 2012)                : 500 Msun,     R=0.404 pc ', &
      'Embedded cluster (Yann Bernard)  : 10,000  Msun, R=10 pc    ', &
      'Young Massive Cluster (S. Jaffa) : 100,000 Msun, R=5 pc     '/)

contains

!----------------------------------------------------------------
!
!  Sets up a star cluster formation calculation
!
!----------------------------------------------------------------
subroutine setpart(id,npart,npartoftype,xyzh,massoftype,vxyzu,polyk,gamma,hfact,time,fileprefix)
 use physcon,      only:solarm,pc,kboltz,mass_proton_cgs,au,myr
 use velfield_turb, only:set_velfield_turb
 use velfield,     only:set_velfield_from_cubes
 use setup_params, only:rmax,rhozero,npart_total,ihavesetupB
 use spherical,    only:set_sphere
 use part,         only:igas,set_particle_type,init_rho_from_h,Bxyz
 use io,           only:fatal,master,warning,nprocs
 use units,        only:umass,udist,utime,set_units
 use setvfield,    only:normalise_vfield,add_rotation
 use timestep,     only:dtmax,tmax
 use centreofmass, only:reset_centreofmass
 use ptmass,       only:h_acc,r_crit,rho_crit_cgs,icreate_sinks,tmax_acc,h_soft_sinkgas, &
                        r_merge_uncond,use_regnbody,f_crit_override,tseeds
 use datafiles,    only:find_phantom_datafile
 use eos,          only:ieos,gmw
 use kernel,       only:hfact_default
 use mpidomain,    only:i_belong
 use HIIRegion,    only:iH2R
 use subgroup,     only:r_neigh
 use infile_utils, only:get_options,infile_exists
 integer,          intent(in)    :: id
 integer,          intent(out)   :: npart
 integer,          intent(out)   :: npartoftype(:)
 real,             intent(out)   :: xyzh(:,:)
 real,             intent(out)   :: polyk,gamma,hfact
 real,             intent(out)   :: vxyzu(:,:)
 real,             intent(out)   :: massoftype(:)
 real,             intent(inout) :: time
 character(len=*), intent(in)    :: fileprefix
 character(len=20), parameter :: filevx = 'cube_v1.dat'
 character(len=20), parameter :: filevy = 'cube_v2.dat'
 character(len=20), parameter :: filevz = 'cube_v3.dat'
 integer                      :: i,ierr,npart_cloud,nbdy
 real                         :: r2,totmass,epotgrav,t_ff,psep,cs2,omega,Bzero
 logical                      :: new_infile
 character(len=16)            :: lattice
 character(len=120) :: filex,filey,filez

 filex = ''
 filey = ''
 filez = ''

 !--Set default values
 np          = 3000000
 gamma       = 5./3.         ! irrelevant for ieos = 1,8
 Temperature = 10.0          ! Temperature in Kelvin (required for polyK only)
 Rsink_au    = 5.            ! Sink radius [au]
 mu          = 2.46          ! Mean molecular weight (required for polyK only)
 dist_fac    = 1.0
 mass_fac    = 1.0
 ieos_in     = 2
 alphavir    = 2.
 beta_rot    = 0.
 vfield_from_cube = .true.
 call get_defaults_ambient()
 if (maxvxyzu < 4) then
    gamma = 1.
    ieos_in = 1
 endif

 !--Read values from .setup
 call get_options(trim(fileprefix)//'.setup',id==master,ierr,&
                  read_setupfile,write_setupfile,get_input_from_prompts)
 if (ierr /= 0) stop 'rerun phantomsetup after editing .setup file'

 !--Set units
 call set_units(dist=dist_fac*pc,mass=mass_fac*solarm,G=1.d0)

 !--Define remaining variables using the inputs
 cs2           = kboltz*Temperature/(mu*mass_proton_cgs)*(utime/udist)**2
 polyk         = gamma*cs2
 if (ieos_in == 21 .or. ieos==21) polyk = cs2
 rmax          = Rcloud_pc*(pc/udist)
 r2            = rmax*rmax
 totmass       = Mcloud_msun*(solarm/umass)
 rhozero       = totmass/(4./3.*pi*rmax*r2)
 hfact         = hfact_default
 t_ff          = sqrt(3.*pi/(32.*rhozero))  ! free-fall time (the characteristic timescale)
 epotgrav      = 3./5.*totmass**2/rmax      ! Gravitational potential energy
 lattice       = 'closepacked'

 !--Set positions (with exactN, np_requested is the number of particles per MPI thread)
 npart       = 0
 npart_total = 0
 call set_sphere(trim(lattice),id,master,0.,rmax,psep,hfact,npart,xyzh,nptot=npart_total, &
                 exactN=.true.,np_requested=np/nprocs,mask=i_belong)
 npartoftype(:) = 0
 npartoftype(1) = npart
 massoftype(1)  = totmass/real(npart_total)  ! total over all MPI threads
 !--Set particle properties
 do i = 1,npart
    call set_particle_type(i,igas)
 enddo

 !--Set velocities (turbulent velocity field generated on the fly)
 write(*,"(1x,a)") 'Setting up velocity field on the particles...'
 vxyzu(:,:) = 0.
 if (vfield_from_cube) then
    filex = find_phantom_datafile(filevx,'velfield')
    filey = find_phantom_datafile(filevy,'velfield')
    filez = find_phantom_datafile(filevz,'velfield')
    call set_velfield_from_cubes(xyzh,vxyzu,npartoftype(igas),filex,filey,filez,1.,rmax,.false.,ierr)
 else
    call set_velfield_turb(npart,xyzh,vxyzu,rmax,ierr)
 endif
 if (ierr /= 0) call fatal('setup','error setting up velocity field')

 !--Setting the centre of mass of the cloud to be zero
 call reset_centreofmass(npart,xyzh,vxyzu)

 !--Normalise the energy
 call init_rho_from_h()
 call normalise_vfield(npart,vxyzu,ierr,ke=0.5*alphavir*epotgrav)
 if (ierr /= 0) call fatal('setup','error normalising velocity field')

 !--Add solid-body rotation about the z axis, on top of the turbulence
 omega = 0.
 if (beta_rot > 0.) call add_rotation(npart,xyzh,vxyzu,massoftype(igas),beta_rot*epotgrav,omega)

 !--Add a cold ambient medium at rest around the cloud, with the same particle mass
 npart_cloud = npart
 nbdy        = 0
 if (density_contrast > 1.) call set_ambient(id,npart,npartoftype,massoftype,xyzh,vxyzu,rmax,psep,hfact,nbdy)

 if (maxvxyzu >= 4) vxyzu(4,:) = cs2/(gamma-1.)

 !--Uniform magnetic field along z, set from the mass-to-flux ratio of the cloud
 Bzero = 0.
 if (mhd) then
    if (masstoflux > 0.) Bzero = totmass/(pi*r2*masstoflux*rmasstoflux_crit)
    Bxyz(:,1:npart) = 0.
    Bxyz(3,1:npart) = Bzero
    ihavesetupB     = .true.
    if (density_contrast <= 1. .and. id==master) call warning('setup', &
       'MHD without an ambient medium: the field is unconfined at the cloud edge')
 endif

 ! always set the accretion radius from the value in au given in the .setup file
 h_acc = Rsink_au*au/udist

 !--set options for input file, if .in file does not exist
 new_infile = .not. infile_exists(fileprefix)
 if (new_infile) then
    tmax          = 2.*t_ff
    dtmax         = 0.002*t_ff
    if (Mcloud_msun >= 1e4 .and. Rcloud_pc > 5.) then
       ! these are default values for Yann Bernard's cluster (icluster==3)
       ! but the user is also free to tweak the parameters
       icreate_sinks   = 2
       rho_crit_cgs    = 1.d-18
       h_soft_sinkgas  = h_acc
       r_crit          = h_acc
       tmax_acc        = 0.5*(myr/utime)
       tseeds          = 0.1*(myr/utime)
       r_merge_uncond  = h_acc
       use_regnbody    = .true.
       r_neigh         = 5e-2*h_acc
       f_crit_override = 3000.
    else
       r_crit        = 2.*h_acc
       icreate_sinks = 1
       rho_crit_cgs  = 1.d-10
    endif

    ieos          = ieos_in
    iH2R          = iH2R_in
    gmw           = mu       ! for consistency; gmw will never actually be used
 endif

 !--Print the parameters and the values achieved
 call print_cluster_summary(npart,npart_cloud,nbdy,xyzh,vxyzu,massoftype(igas),totmass,rmax,rhozero,epotgrav,cs2, &
                            omega,t_ff,hfact,Bzero,new_infile)

end subroutine setpart

!----------------------------------------------------------------
!+
!  print the parameters of the setup and the values actually
!  achieved: energies, magnetic field, ambient medium and resolution.
!  Particles 1 to npart_cloud are the cloud, the others the ambient medium.
!  The minimum resolvable mass is N_neigh particle masses
!  (Hubber, Goodwin & Whitworth 2006)
!+
!----------------------------------------------------------------
subroutine print_cluster_summary(npart,npart_cloud,nbdy,xyzh,vxyzu,pmass,totmass,rmax,rhozero,epotgrav,cs2, &
                                 omega,t_ff,hfact,Bzero,check_rhocrit)
 use mpiutils, only:reduceall_mpi
 use io,       only:id,master,warning
 use physcon,  only:solarm,km,myr
 use units,    only:umass,udist,utime,unit_Bfield
 use kernel,   only:radkern
 use ptmass,   only:rho_crit_cgs
 integer, intent(in) :: npart,npart_cloud,nbdy
 real,    intent(in) :: xyzh(:,:),vxyzu(:,:)
 real,    intent(in) :: pmass,totmass,rmax,rhozero,epotgrav,cs2,omega,t_ff,hfact,Bzero
 logical, intent(in) :: check_rhocrit
 real    :: ekin,eturb,erot,eth,vrot(3),vturb(3),vrms,cs,t_cross,nneigh,mres,mjeans,rho_res,unit_dens
 real    :: emag,valfven,namb,ncloud,nbound,rho_amb,r0,x,eta,t_infall
 integer :: i

 ekin  = 0.
 eturb = 0.
 erot  = 0.
 do i=1,npart_cloud
    vrot  = (/-omega*xyzh(2,i),omega*xyzh(1,i),0./)
    vturb = vxyzu(1:3,i) - vrot
    ekin  = ekin  + dot_product(vxyzu(1:3,i),vxyzu(1:3,i))
    eturb = eturb + dot_product(vturb,vturb)
    erot  = erot  + dot_product(vrot,vrot)
 enddo
 ekin   = 0.5*pmass*reduceall_mpi('+',ekin)
 eturb  = 0.5*pmass*reduceall_mpi('+',eturb)
 erot   = 0.5*pmass*reduceall_mpi('+',erot)
 namb   = reduceall_mpi('+',real(npart - npart_cloud - nbdy))
 ncloud = reduceall_mpi('+',real(npart_cloud))
 nbound = reduceall_mpi('+',real(nbdy))
 eth    = 1.5*totmass*cs2
 emag   = 0.5*Bzero**2*totmass/rhozero

 cs        = sqrt(cs2)
 vrms      = sqrt(2.*eturb/totmass)
 t_cross   = 2.*rmax/max(vrms,tiny(vrms))
 nneigh    = 4./3.*pi*(radkern*hfact)**3
 mres      = nneigh*pmass
 mjeans    = pi**2.5/6.*cs**3/sqrt(rhozero)
 rho_res   = (pi**2.5/6.*cs**3/mres)**2   ! density at which the Jeans mass equals mres
 unit_dens = umass/udist**3

 if (id /= master) return

 write(*,"(/,1x,a)") 'Cluster formation setup:'
 write(*,"(3x,a,es10.3,a)") 'Rcloud                 = ',Rcloud_pc,' pc'
 write(*,"(3x,a,es10.3,a)") 'Mcloud                 = ',Mcloud_msun,' Msun'
 write(*,"(3x,a,es10.3,a)") 'mean density           = ',rhozero*unit_dens,' g/cm^3'
 write(*,"(3x,a,es10.3,a)") 'particle mass          = ',pmass*(umass/solarm),' Msun'
 write(*,"(3x,a,es10.3,a,es10.3,a)") 'free-fall time t_ff    = ',t_ff*(utime/myr),' Myr (',t_ff,' in code units)'
 write(*,"(3x,a,es10.3,a)") 'isothermal sound speed = ',cs*(udist/utime)/km,' km/s'

 write(*,"(/,1x,a)") 'Energy checks (achieved values):'
 write(*,"(3x,a,f8.3,a,f8.3,a)") 'alpha_turb = 2 Eturb/|Egrav|      = ',2.*eturb/epotgrav,' (requested ',alphavir,')'
 write(*,"(3x,a,f8.3,a,f8.3,a)") 'beta_rot   = Erot/|Egrav|         = ',erot/epotgrav,' (requested ',beta_rot,')'
 write(*,"(3x,a,f8.3)")          'alpha_kin  = 2 Ekin/|Egrav|       = ',2.*ekin/epotgrav
 write(*,"(3x,a,f8.3)")          'alpha_tot  = 2 (Ekin+Eth)/|Egrav| = ',2.*(ekin+eth)/epotgrav
 write(*,"(3x,a,es10.3,a,f8.2)") 'rms turbulent velocity = ',vrms*(udist/utime)/km,' km/s, rms Mach number = ',vrms/cs
 write(*,"(3x,a,es10.3,a,f8.3,a)") 'crossing time 2R/v_rms = ',t_cross*(utime/myr),' Myr = ',t_cross/t_ff,' t_ff'

 if (mhd .and. Bzero > 0.) then
    valfven = Bzero/sqrt(rhozero)
    write(*,"(/,1x,a)") 'Magnetic field checks (uniform field along z):'
    write(*,"(3x,a,es10.3,a)") 'field strength                = ',Bzero*unit_Bfield*1.e6,' micro-G'
    write(*,"(3x,a,f8.3,a,f8.3,a)") 'mass-to-flux ratio / critical = ',totmass/(pi*rmax**2*Bzero)/rmasstoflux_crit, &
          ' (requested ',masstoflux,')'
    write(*,"(3x,a,es10.3)") 'plasma beta 2 rho cs^2/B^2    = ',2.*rhozero*cs2/Bzero**2
    write(*,"(3x,a,es10.3,a)") 'Alfven speed                  = ',valfven*(udist/utime)/km,' km/s'
    write(*,"(3x,a,f8.3)") 'rms Alfvenic Mach number      = ',vrms/valfven
    write(*,"(3x,a,f8.3)") 'Emag/|Egrav| (cloud volume)   = ',emag/epotgrav
 endif

 if (namb > 0.) then
    rho_amb = namb*pmass/(4./3.*pi*rmax**3*(r_ambient**3 - 1.))
    ! pressureless infall of the outer edge onto the cloud mass, from r0 to rmax:
    ! r = r0 cos^2(eta), t = sqrt(r0^3/(2 G M))*(eta + sin(eta) cos(eta))
    r0       = r_ambient*rmax
    x        = rmax/r0
    eta      = acos(sqrt(x))
    t_infall = sqrt(r0**3/(2.*totmass))*(eta + sqrt(x*(1. - x)))
    write(*,"(/,1x,a)") 'Ambient medium checks (same temperature as the cloud):'
    write(*,"(3x,a,i0,a,f6.3,a)") 'particles in ambient medium        = ',nint(namb),' (',namb/ncloud,' x cloud)'
    write(*,"(3x,a,es10.3,a)") 'ambient density                    = ',rho_amb*unit_dens,' g/cm^3'
    write(*,"(3x,a,f8.3,a,f8.3,a)") 'density contrast                   = ',rhozero/rho_amb,' (requested ',density_contrast,')'
    write(*,"(3x,a,f8.3,a)") 'outer radius                       = ',r_ambient,' R_cloud'
    if (bdy_layer) write(*,"(3x,a,i0,a)") 'frozen boundary layer outside it   = ', &
       nint(nbound),' particles'
    write(*,"(3x,a,f8.3,a)") 'free-fall time at ambient density  = ',sqrt(rhozero/rho_amb),' t_ff'
    write(*,"(3x,a,f8.3,a)") 'infall time of outer edge to Rcloud = ',t_infall/t_ff,' t_ff'
 endif

 write(*,"(/,1x,a)") 'Resolution checks (Hubber et al. 2006):'
 write(*,"(3x,a,es10.3,a)") 'minimum resolvable mass N_neigh m      = ',mres*(umass/solarm),' Msun'
 write(*,"(3x,a,es10.3,a,es10.3,a)") 'Jeans mass at mean density            = ',mjeans*(umass/solarm), &
       ' Msun (',mjeans/mres,' resolvable masses)'
 write(*,"(3x,a,es10.3,a)") 'Jeans mass resolved up to rho          = ',rho_res*unit_dens,' g/cm^3'
 if (check_rhocrit .and. rho_crit_cgs > rho_res*unit_dens) then
    call warning('setup','rho_crit_cgs is above the density up to which the Jeans mass is resolved', &
                 var='rho_crit_cgs',val=real(rho_crit_cgs))
 endif

end subroutine print_cluster_summary

!----------------------------------------------------------------
!+
!  add a uniform ambient medium at rest in a spherical shell
!  between rmax and r_ambient*rmax, with the same particle mass as
!  the cloud (lattice spacing scaled by density_contrast^1/3).
!  The medium has the temperature of the cloud, as required by
!  ieos=21, so it is not in pressure equilibrium with the cloud.
!  With bdy_layer, the lattice is extended by one kernel radius and
!  the particles beyond r_ambient*rmax are frozen boundary particles,
!  so the edge of the medium has full kernels and a balanced magnetic
!  stress. As a uniform shell, the layer exerts no gravity inside it.
!+
!----------------------------------------------------------------
subroutine set_ambient(id,npart,npartoftype,massoftype,xyzh,vxyzu,rmax,psep,hfact,nbdy)
 use unifdis,      only:set_unifdis
 use setup_params, only:npart_total
 use part,         only:igas,iboundary,set_particle_type
 use io,           only:fatal,master
 use mpidomain,    only:i_belong
 use kernel,       only:radkern
 integer, intent(in)    :: id
 integer, intent(inout) :: npart,npartoftype(:)
 real,    intent(inout) :: massoftype(:),xyzh(:,:),vxyzu(:,:)
 real,    intent(in)    :: rmax,psep,hfact
 integer, intent(out)   :: nbdy
 integer :: i,npart_cloud,np_estimate
 real    :: psep_amb,r_out,r_amb2

 npart_cloud = npart
 psep_amb    = psep*density_contrast**(1./3.)
 r_out       = r_ambient*rmax
 if (bdy_layer) r_out = r_out + radkern*hfact*psep_amb
 np_estimate = nint(npart_cloud*((r_out/rmax)**3 - 1.)/density_contrast)
 if (npart_cloud + np_estimate > size(xyzh(1,:))) &
    call fatal('setup','not enough memory for the ambient medium, increase --maxp',var='np needed', &
               ival=npart_cloud + np_estimate)

 call set_unifdis('closepacked',id,master,-r_out,r_out,-r_out,r_out,-r_out,r_out,psep_amb,hfact,npart,xyzh,.false., &
                  rmin=rmax,rmax=r_out,nptot=npart_total,centre=.true.,mask=i_belong)
 r_amb2 = (r_ambient*rmax)**2
 nbdy   = 0
 do i=npart_cloud+1,npart
    vxyzu(1:3,i) = 0.
    if (dot_product(xyzh(1:3,i),xyzh(1:3,i)) > r_amb2) then
       call set_particle_type(i,iboundary)
       nbdy = nbdy + 1
    else
       call set_particle_type(i,igas)
    endif
 enddo
 npartoftype(igas)      = npart - nbdy
 npartoftype(iboundary) = nbdy
 massoftype(iboundary)  = massoftype(igas)

end subroutine set_ambient

!----------------------------------------------------------------
!+
!  default options for the ambient medium and magnetic field:
!  no ambient medium in hydro; with MHD, the ambient medium
!  keeps the field lines from ending at the cloud edge
!+
!----------------------------------------------------------------
subroutine get_defaults_ambient()

 density_contrast = 0.
 r_ambient        = 2.
 masstoflux       = 5.
 bdy_layer        = .false.
 if (mhd) density_contrast = 30.

end subroutine get_defaults_ambient

!----------------------------------------------------------------
!
!  Give some pre-cooked options for the cluster setup
!
!----------------------------------------------------------------
subroutine get_defaults_cluster(icluster,default_cluster)
 integer,          intent(in)  :: icluster
 character(len=*), intent(out) :: default_cluster

 iH2R_in  = 0
 alphavir = 2.
 beta_rot = 0.
 vfield_from_cube = .false.
 call get_defaults_ambient()
 select case (icluster)
 case(4)
    ! Young Massive Cluster (S. Jaffa, University of Hertfordshire)
    default_cluster = "Young Massive Cluster"
    Rcloud_pc   = 5.0     ! Input radius [pc]
    Mcloud_msun = 1.0d5   ! Input mass [Msun]
    mass_fac    = 1.0d5   ! mass code unit: mass_fac * solarm
    dist_fac    = 1.0     ! distance code unit: dist_fac * pc
    ieos_in     = 1       ! Isothermal equation of state
    if (maxvxyzu >= 4) ieos_in = 2 ! Adiabatic equation of state
 case(3)
    ! Young Massive Cluster (Yann Bernard, IPAG)
    default_cluster = "Embedded cluster"
    Rcloud_pc   = 10.0    ! Input radius [pc]
    Mcloud_msun = 1.0d4   ! Input mass [Msun]
    ieos_in     = 21      ! two phase HII region eos (needs ISOTHERMAL=no)
    mass_fac    = 1.0d4   ! mass code unit: mass_fac * solarm
    dist_fac    = 1.0     ! distance code unit: dist_fac * pc
    Rsink_au    = 4000.   ! Sink radius [au]
    mu          = 2.35    ! mean molecular weight
    iH2R_in     = 1       ! switch HII regions
    Temperature = 10.
    vfield_from_cube = .true.
    if (maxvxyzu < 4) then
       ieos_in = 1        ! no HII regions without the thermal energy
       iH2R_in = 0
    endif
 case(2)
    ! Bate (2009, 2012)
    default_cluster = "Bate (2009, 2012)"
    Rcloud_pc   = 0.404  ! Input radius [pc]
    Mcloud_msun = 500.   ! Input mass [Msun]
    ieos_in     = 8       ! Barotropic equation of state
    if (maxvxyzu >= 4) ieos_in = 2 ! Adiabatic equation of state
    Rsink_au    = 0.5   ! Sink radius [au]
 case default
    ! from Bate, Bonnell & Bromm (2003)
    default_cluster = "Bate, Bonnell & Bromm (2003)"
    Rcloud_pc       = 0.1875  ! Input radius [pc]
    Mcloud_msun     = 50.     ! Input mass [Msun]
    ieos_in         = 8       ! Barotropic equation of state
    mass_fac        = 1.0     ! mass code unit: mass_fac * solarm
    dist_fac        = 0.1     ! distance code unit: dist_fac * pc
    if (maxvxyzu >= 4) ieos_in = 2 ! Adiabatic equation of state
    Rsink_au        = 5.   ! Sink radius [au]
 end select

end subroutine get_defaults_cluster

!----------------------------------------------------------------
!
!  Prompt user for inputs
!
!----------------------------------------------------------------
subroutine get_input_from_prompts()
 use prompting, only:prompt
 character(len=32) :: default_cluster
 integer :: icluster,i

 icluster = 3
 do i=1,size(cluster_preset)
    print "(1x,i0,')',1x,a)",i,trim(cluster_preset(i)) ! print the presets
 enddo
 print "(a)"
 call prompt('What kind of cluster do you want to setup/adapt?',icluster,1,size(cluster_preset))
 call get_defaults_cluster(icluster,default_cluster)
 write(*,'(2a)') 'Default settings taken from: ',trim(default_cluster)
 call prompt('Enter the number of particles in the sphere',np,0,np)
 call prompt('Enter the mass of the cloud (in Msun)',Mcloud_msun)
 call prompt('Enter the radius of the cloud (in pc)',Rcloud_pc)
 call prompt('Enter the radius of the sink particles (in au)',Rsink_au)
 call prompt('Enter the temperature of the cloud (used for initial sound speed)',Temperature)
 call prompt('Enter the mean molecular weight (used for initial sound speed)',mu)
 call prompt('Enter the turbulent virial ratio parameter (2 Ekin/Egrav) ',alphavir,0.)
 call prompt('Enter the rotational energy ratio beta_rot = Erot/|Egrav|',beta_rot,0.)
 call prompt('Turbulent velocity field from precalculated cubes? (yes: cubes; no: internal)',vfield_from_cube)
 call prompt('Enter the cloud/ambient density contrast (<= 1: no ambient medium)',density_contrast,0.)
 if (density_contrast > 1.) then
    call prompt('Enter the outer radius of the ambient medium (in R_cloud)',r_ambient,1.)
    call prompt('Surround the ambient medium with a layer of frozen boundary particles?',bdy_layer)
 endif
 if (mhd) call prompt('Enter the mass-to-flux ratio in units of critical (0: no field)',masstoflux,0.)
 if (maxvxyzu < 4) call prompt('Enter the EOS id (1: isothermal, 8: barotropic)',ieos_in)

end subroutine get_input_from_prompts
!----------------------------------------------------------------
!+
!  write parameters to setup file
!+
!----------------------------------------------------------------
subroutine write_setupfile(filename)
 use infile_utils,  only:write_inopt
 use velfield_turb, only:write_options_turb
 character(len=*), intent(in) :: filename
 integer, parameter           :: iunit = 20

 print "(a)",' writing setup options file '//trim(filename)
 open(unit=iunit,file=filename,status='replace',form='formatted')
 write(iunit,"(a)") '# input file for cluster setup routines'
 write(iunit,"(/,a)") '# resolution'
 call write_inopt(np,'np','number of particles in sphere',iunit)
 write(iunit,"(/,a)") '# units'
 call write_inopt(dist_fac,'dist_fac','distance unit in pc',iunit)
 call write_inopt(mass_fac,'mass_fac','mass unit in Msun',iunit)
 write(iunit,"(/,a)") '# options for sphere'
 call write_inopt(Mcloud_msun,'M_cloud','mass of cloud in solar masses',iunit)
 call write_inopt(Rcloud_pc,'R_cloud','radius of cloud in pc',iunit)
 write(iunit,"(/,a)") '# options for initial sound speed'
 call write_inopt(Temperature,'Temperature','Temperature',iunit)
 call write_inopt(mu,'mu','mean molecular weight',iunit)
 call write_inopt(ieos_in,'ieos_in','eq. of state (1: isothermal, 2: adiabatic, 8: barotropic, 21: HII region)'//&
                   ' [if .in file does not exist]',iunit)
 write(iunit,"(/,a)") '# options for sink particles'
 call write_inopt(Rsink_au,'Rsink_au','sink radius in au',iunit)
 write(iunit,"(/,a)") '# options for cloud dynamics'
 call write_inopt(alphavir,'alphavir', 'Turbulent virial parameter', iunit)
 call write_inopt(beta_rot,'beta_rot','rotational energy ratio Erot/|Egrav| (solid body about z)',iunit)
 call write_inopt(vfield_from_cube,'vfield_from_cube','Use precalculated cubes for initial turbulence',iunit)
 if (.not.(vfield_from_cube)) call write_options_turb(iunit)
 write(iunit,"(/,a)") '# options for ambient medium'
 call write_inopt(density_contrast,'density_contrast','cloud/ambient density contrast (<= 1: no ambient medium)',iunit)
 call write_inopt(r_ambient,'r_ambient','outer radius of the ambient medium in units of R_cloud',iunit)
 call write_inopt(bdy_layer,'bdy_layer','surround the ambient medium with frozen boundary particles',iunit)
 if (mhd) then
    write(iunit,"(/,a)") '# options for magnetic field'
    call write_inopt(masstoflux,'masstoflux','mass-to-flux ratio in units of critical (uniform field along z)',iunit)
 endif
 write(iunit,"(/,a)") '# options for HII feedback'
 call write_inopt(iH2R_in,'iH2R_in','HII feedback algorithm id', iunit)
 close(iunit)

end subroutine write_setupfile

!----------------------------------------------------------------
!+
!  Read parameters from setup file
!+
!----------------------------------------------------------------
subroutine read_setupfile(filename,ierr)
 use infile_utils, only:open_db_from_file,inopts,read_inopt,close_db
 use velfield_turb, only:read_options_turb
 use io,           only: error
 use units,        only: select_unit
 character(len=*), intent(in)  :: filename
 integer,          intent(out) :: ierr
 integer, parameter            :: iunit = 21
 integer                       :: nerr,ierr_np
 type(inopts), allocatable     :: db(:)

 nerr = 0
 print "(a)",' reading setup options from '//trim(filename)
 call open_db_from_file(db,filename,iunit,ierr)
 ! number of particles (older .setup files use the tag n_particles)
 call read_inopt(np,'np',db,err=ierr_np)
 if (ierr_np /= 0) call read_inopt(np,'n_particles',db,errcount=nerr)
 call read_inopt(dist_fac,'dist_fac',db,errcount=nerr)
 call read_inopt(mass_fac,'mass_fac',db,errcount=nerr)
 call read_inopt(Mcloud_msun,'M_cloud',db,errcount=nerr)
 call read_inopt(Rcloud_pc,'R_cloud',db,errcount=nerr)
 call read_inopt(Temperature,'Temperature',db,errcount=nerr)
 call read_inopt(mu,'mu',db,errcount=nerr)
 call read_inopt(iH2R_in,'iH2R_in',db,errcount=nerr)
 call read_inopt(ieos_in,'ieos_in',db,errcount=nerr)
 call read_inopt(Rsink_au,'Rsink_au',db,errcount=nerr)
 call read_inopt(vfield_from_cube,'vfield_from_cube',db,errcount=nerr,default=.true.) ! older .setup files used cubes
 if (.not.vfield_from_cube) call read_options_turb(db,nerr)
 call read_inopt(alphavir,'alphavir',db,min=0.,errcount=nerr)
 call read_inopt(beta_rot,'beta_rot',db,min=0.,errcount=nerr)
 call read_inopt(density_contrast,'density_contrast',db,min=0.,errcount=nerr)
 call read_inopt(r_ambient,'r_ambient',db,min=1.,errcount=nerr)
 call read_inopt(bdy_layer,'bdy_layer',db,errcount=nerr)
 if (mhd) call read_inopt(masstoflux,'masstoflux',db,min=0.,errcount=nerr)
 call close_db(db)

 if (ierr > 0 .or. nerr > 0) then
    print "(1x,a,i2,a)",'Setup_cluster: ',nerr,' error(s) during read of setup file.  Re-writing.'
 endif

end subroutine read_setupfile

end module setup
