!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module part
!
! This module contains main particle data for the code and
!  functions used to query particle properties not stored.
!
!  Basically this module defines any quantity that is
!  stored on the particles and defines how that storage
!  is implemented. Thus any routine which requires knowledge
!  of the specifics of this storage should be placed here.
!  (for example, any routine that copies all of the variables
!   stored on a given particle).
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: allocutils, dim, dtypekdtree, io, krome_user, mpiutils
!
 use dim, only:ndim,maxp,maxpsph,ndivcurlv,ndivcurlB,maxvxyzu,maxalpha,&
               maxptmass,maxdvdx,nsinkproperties,mhd,maxmhd,maxBevol,&
               maxp_h2,maxindan,nabundances,periodic,ind_timesteps,&
               maxgrav,ngradh,maxtypes,gravity,maxp_dustfrac,&
               use_dust,use_dustgrowth,track_lum,maxlum,nalpha,maxmhdni, &
               maxp_growth,maxdusttypes,maxdustsmall,maxdustlarge, &
               maxphase,maxgradh,maxan,maxdustan,maxmhdan,maxprad,maxp_nucleation,&
               maxTdust,store_dust_temperature,use_krome,maxp_krome, &
               do_radiation,gr,maxgr,maxgran,n_nden_phantom,do_nucleation,&
               inucleation,itau_alloc,itauL_alloc,inject_parts,use_apr,apr_maxlevel,&
               maxp_apr,maxptmassgr,use_sinktree,nvel_ptmass
 use dtypekdtree, only:kdnode
#ifdef KROME
 use krome_user, only:krome_nmols
#endif
 implicit none
!
!--basic storage needed for read/write of particle data
!

 real,         allocatable :: xyzh(:,:)
 real,         allocatable :: treecache(:,:)
 real,         allocatable :: vxyzu(:,:)
 real(kind=4), allocatable :: alphaind(:,:)
 real(kind=4), allocatable :: divcurlv(:,:)
 real(kind=4), allocatable :: divcurlB(:,:)
 real,         allocatable :: Bevol(:,:)
 real,         allocatable :: Bxyz(:,:)
 character(len=*), parameter :: xyzh_label(4) = (/'x','y','z','h'/)
 character(len=*), parameter :: vxyzu_label(4) = (/'vx','vy','vz','u '/)
 character(len=*), parameter :: Bxyz_label(3) = (/'Bx','By','Bz'/)
 character(len=*), parameter :: Bevol_label(4) = (/'Bx/rho','By/rho','Bz/rho','psi   '/)
 character(len=*), parameter :: alphaind_label(3) = (/'alpha   ','alphaloc','div_a   '/)

!
!--tracking particle IDs
!
 integer(kind=8)              :: norig
 integer(kind=8), allocatable :: iorig(:)
 integer(kind=8), allocatable :: iseed_sink(:)  ! sink that emitted each particle (winds or injection)
 logical :: use_winds = .false.  ! whether any sink particle emits a wind (mass loss rate > 0)
!
!--dem grain spin angular momentum, its prediction to the end of the step and
!  its rate of change (the torque), as for the spin of sink particles
!
 logical :: use_dem = .false.   ! true if there are dem particles
 ! spin angular momentum of dem grains, allocated by allocate_dem_spin
 real, allocatable :: spinxyz(:,:)
 real, allocatable :: spinpred(:,:)
 real, allocatable :: dspindt(:,:)
 character(len=*), parameter :: spin_label(3) = (/'spinx','spiny','spinz'/)
!
!--dem contact history for friction: partner IDs (iorig), spring
!  displacements (tangential 1:3, rolling 4:6, twisting 7:9) and their
!  rates of each contact, and the trial (_new) values built by the force
!  evaluation, with the rate each contact had at the start of the step
!  (dxcontact_old). Allocated only when friction is on.
!
 integer, parameter :: maxcontact = 16, ncontactvars = 9
 integer(kind=8), allocatable :: icontact(:,:),icontact_new(:,:)
 real,            allocatable :: xcontact(:,:,:),dxcontact(:,:,:)
 real,            allocatable :: xcontact_new(:,:,:),dxcontact_new(:,:,:),dxcontact_old(:,:,:)
!
!--storage of dust properties
!
 real :: grainsize(maxdusttypes)
 real :: graindens(maxdusttypes)
!
!--storage of dust growth properties
!
 real, allocatable :: dustprop(:,:)    !- mass and intrinsic density
 real, allocatable :: dustgasprop(:,:) !- gas related quantites interpolated on dust particles (see force.F90)
 real, allocatable :: VrelVf(:,:)
 real, allocatable :: Vrel_disp(:)     !- relative velocity due to dust particles with crossing trajectories (see force.F90)
 character(len=*), parameter :: dustprop_label(2) = (/'grainmass','graindens'/)
 character(len=*), parameter :: dustgasprop_label(4) = (/'csound','rhogas','St    ','dv    '/)
 character(len=*), parameter :: VrelVf_label(3) = (/'Vrel/Vfrag  ','Vmicro/Vfrag','Vdisp/Vfrag '/)

 !- porosity
 integer, allocatable :: dragreg(:)    !- drag regime
 real, allocatable    :: mprev(:)      !- previous mass
 real, allocatable    :: filfac(:)     !- filling factor
 real, allocatable    :: filfacprev(:) !- previous filling factor needed for minimum St condition
 real, allocatable    :: probastick(:) !-probabily of sticking, when bounce is on
 character(len=*), parameter :: filfac_label = 'filfac'
 !- options
 logical, public             :: this_is_a_test  = .false.
!
!--storage in divcurlv
!
 integer, parameter :: idivv = 1
 integer, parameter :: icurlvx = 2
 integer, parameter :: icurlvy = 3
 integer, parameter :: icurlvz = 4
 character(len=*), parameter :: divcurlv_label(4) = &
   (/'divv  ','curlvx','curlvy','curlvz'/)
!
!--storage in divcurlB
!
 integer, parameter :: idivB = 1
 integer, parameter :: icurlBx = 2
 integer, parameter :: icurlBy = 3
 integer, parameter :: icurlBz = 4
 character(len=*), parameter :: divcurlB_label(4) = &
   (/'divB  ','curlBx','curlBy','curlBz'/)
!
!--velocity gradients
!
 real(kind=4), allocatable :: dvdx(:,:)
 character(len=*), parameter :: dvdx_label(9) = &
   (/'dvxdx','dvxdy','dvxdz', &
     'dvydx','dvydy','dvydz', &
     'dvzdx','dvzdy','dvzdz'/)
!
!--H2 chemistry
!
 integer, parameter :: ih2ratio  = 1 ! ratio of H2 to H
 integer, parameter :: iHI       = 2 ! HI abundance
 integer, parameter :: iproton   = 3 ! proton abundance
 integer, parameter :: ielectron = 4 ! electron abundance
 integer, parameter :: iCO       = 5 ! CO abundance
 real, allocatable :: abundance(:,:)
!
!--KROME chemistry
!
#ifdef KROME
 character(len=16)  :: abundance_label(krome_nmols)
#else
 character(len=*), parameter :: abundance_label(nabundances) = &
   (/'h2ratio','  abHIq','  abhpq','   abeq','   abco'/)
#endif
 character(len=*), parameter :: abundance_meaning(nabundances) = &
      (/'ratio of molecular to atomic Hydrogen       ',&
        'nHI/nH:  fraction of neutral atomic Hydrogen',&
        'nHII/nH: fraction of ionised Hydrogen (HII) ',&
        'ne/nH:   fraction of electrons              ',&
        'nCO/nH:  fraction of Carbon Monoxide        '/)

!
!--make a public krome_nmols variable to avoid ifdefs elsewhere
!
#ifndef KROME
 integer, parameter :: krome_nmols = 0
#endif

!
!--eos_variables
!
 real, allocatable  :: eos_vars(:,:)
 integer, parameter :: igasP = 1, &
                       ics   = 2, &
                       itemp = 3, &
                       imu   = 4, &
                       iX    = 5, &
                       iZ    = 6, &
                       igamma = 7, &
                       maxeosvars = 7
 character(len=*), parameter :: eos_vars_label(maxeosvars) = &
    (/'pressure   ','sound speed','temperature','mu         ','H fraction ','metallicity','gamma      '/)

!
!--energy_variables
!
 integer, public :: ien_type
 integer, public, parameter :: ien_entropy = 1, &
                               ien_entropy_s = 2, &
                               ien_etotal  = 3   ! internal to cons2primsolver, not a runtime option
!
!--one-fluid dust (small grains)
!
 real, allocatable :: dustfrac(:,:)
 real, allocatable :: dustevol(:,:)
 real, allocatable :: deltav(:,:,:)
 character(len=*), parameter :: dustfrac_label(maxdusttypes) = 'dustfrac'
 character(len=*), parameter :: tstop_label(maxdusttypes) = 'tstop'
 character(len=*), parameter :: deltav_label(3) = &
   (/'deltavx','deltavy','deltavz'/)
!
!--General relativity
!
 real, allocatable :: pxyzu(:,:) !pxyzu(maxvxyzu,maxgr)
 character(len=*), parameter :: pxyzu_label(4) = (/'px     ','py     ','pz     ','entropy'/)
 real, allocatable :: dens(:) !dens(maxgr)
 real, allocatable :: metrics(:,:,:,:) !metrics(0:3,0:3,2,maxgr)
 real, allocatable :: metricderivs(:,:,:,:) !metricderivs(0:3,0:3,3,maxgr)
 real, allocatable :: tmunus(:,:,:) !tmunus(0:3,0:3,maxgr)
 real, allocatable :: sqrtgs(:) ! sqrtg(maxgr)
! cached GR metric-gradient force from kickdrift_gr (reused in get_force)
 real, allocatable :: fgr(:,:)       ! fgr(3,maxgr)
! coordinate acceleration dv/dt, used in the Cullen & Dehnen shock detector
 real, allocatable :: agr(:,:)       ! agr(3,maxgr)
!
!--sink particles in General relativity
!
 real, allocatable :: pxyzu_ptmass(:,:) !pxyz_ptmass(maxvxyzu,maxgr)
 real, allocatable :: metrics_ptmass(:,:,:,:) !metrics(0:3,0:3,2,maxgr)
 real, allocatable :: metricderivs_ptmass(:,:,:,:) !metricderivs(0:3,0:3,3,maxgr)
 real, allocatable :: fgr_ptmass(:,:)       ! fgr_ptmass(3,maxptmassgr)
!
!--sink particles
!
 integer, parameter :: ihacc    = 5  ! accretion radius
 integer, parameter :: ihsoft   = 6  ! softening radius
 integer, parameter :: imacc    = 7  ! accreted mass
 integer, parameter :: ispinx   = 8  ! spin angular momentum x
 integer, parameter :: ispiny   = 9  ! spin angular momentum y
 integer, parameter :: ispinz   = 10 ! spin angular momentum z
 integer, parameter :: i_tlast  = 11 ! time of last injection
 integer, parameter :: ilum     = 12 ! luminosity
 integer, parameter :: iTeff    = 13 ! effective temperature
 integer, parameter :: iReff    = 14 ! effective radius
 integer, parameter :: imloss   = 15 ! mass loss rate
 integer, parameter :: imdotav  = 16 ! accretion rate average
 integer, parameter :: i_mlast  = 17 ! accreted mass of last time
 integer, parameter :: imassenc = 18 ! mass enclosed in sink softening radius
 integer, parameter :: iJ2      = 19 ! 2nd gravity moment due to oblateness
 integer, parameter :: irstrom  = 20 ! Stromgren radius of the stars (icreate_sinks == 2)
 integer, parameter :: irateion = 21 ! Ionisation rate of the stars (log)(icreate_sinks == 2)
 integer, parameter :: itbirth  = 22 ! birth time of the new sink
 integer, parameter :: ivwind   = 23 ! wind velocity
 integer, parameter :: iTwind   = 24 ! wind temperature
 integer, parameter :: iwalpha  = 30 ! alpha wind parameter
 integer, parameter :: ieject   = 25 ! number of ejected particles per sphere
 integer, parameter :: isftype  = 26 ! type of the sink (1: sink,2: star, 3:dead)
 integer, parameter :: inseed   = 27 ! number of seeds into a sink (icreate_sinks == 2)
 integer, parameter :: irbondi  = 28 ! Bondi radius
 integer, parameter :: ipbondi  = 29 ! external pressure at the Bondi radius
 ! number of the next wind shell to emit; before the first emission, minus the number of
 ! background shells laid down when the wind starts (0 if none)
 integer, parameter :: iwshell  = 31
 integer, parameter :: iPpuls   = 32 ! wind pulsation period (0 if the wind does not pulsate)
 integer, parameter :: ivpuls   = 33 ! velocity amplitude of the pulsation (piston velocity)
 integer, parameter :: ijetang  = 34 ! half opening angle of polar jets in radians (0 if no jets)
 integer, parameter :: ivjet    = 35 ! velocity at the edge of the jets
 integer, parameter :: iBwind   = 36 ! magnetic flux of the wind, B_r r^2 (radial field, falling as 1/r^2)
 integer, parameter :: ndptmass = 13 ! number of properties to conserve after a accretion phase or merge

 real,    allocatable :: xyzmh_ptmass(:,:)
 real,    allocatable :: vxyz_ptmass(:,:)
 real,    allocatable :: fxyz_ptmass(:,:),fxyz_ptmass_sinksink(:,:),fsink_old(:,:),fxyz_ptmass_tree(:,:)
 real,    allocatable :: dsdt_ptmass(:,:),dsdt_ptmass_sinksink(:,:)
 real,    allocatable :: dptmass(:,:)
 integer(kind=1), allocatable :: shortsinktree(:,:)
 integer :: nptmass = 0   ! zero by default
 real    :: epot_sinksink
 character(len=*), parameter :: xyzmh_ptmass_label(nsinkproperties) = &
  (/'x        ','y        ','z        ','m        ','h        ',&
    'hsoft    ','maccreted','spinx    ','spiny    ','spinz    ',&
    'tlast    ','lum      ','Teff     ','Reff     ','mdotloss ',&
    'mdotav   ','mprev    ','massenc  ','J2       ','Rstrom   ',&
    'rate_ion ','tbirth   ','vwind    ','Twind    ','ieject   ',&
    'sftype   ','nseed    ','Rbondi   ','Pr_Bondi ','alpha    ',&
    'wshell   ','Ppuls    ','vpuls    ','jetangle ','vjet     ',&
    'Bwind    '/)
 character(len=*), parameter :: vxyz_ptmass_label(3) = (/'vx','vy','vz'/)
!
!--self-gravity
!
 real(kind=4), allocatable :: poten(:)
!
!--Non-ideal MHD
!
 real, allocatable :: nden_nimhd(:,:)
 real, allocatable :: eta_nimhd(:,:)
 integer, parameter :: iohm  = 1 ! eta_ohm
 integer, parameter :: ihall = 2 ! eta_hall
 integer, parameter :: iambi = 3 ! eta_ambi
 integer, parameter :: iion  = 4 ! ionisation fraction
 character(len=*), parameter :: eta_nimhd_label(4) = (/'eta_{OR}','eta_{HE}','eta_{AD}','ne/n    '/)
!
!-- Ray tracing : optical depth
!
 real, allocatable :: tau(:)
 real, allocatable :: tau_lucy(:)
!
!--Dust formation - theory of moments
!
 real, allocatable :: dust_temp(:)
 integer, parameter :: n_nucleation = 10
 real, allocatable :: nucleation(:,:)
 ! please note that in nucleation, we save the *normalized* moments, i.e. \hat{K}_i = K_i/n<H>
 character(len=*), parameter :: nucleation_label(n_nucleation) = &
       (/'Jstar','K0   ','K1   ','K2   ','K3   ',&
         'mu   ','gamma','S    ','kappa','alphw'/)
 integer, parameter :: idJstar = 1, &
                       idK0    = 2, &
                       idK1    = 3, &
                       idK2    = 4, &
                       idK3    = 5, &
                       idmu    = 6, &
                       idgamma = 7, &
                       idsat   = 8, & !for logging
                       idkappa = 9, & !for logging
                       idalpha = 10   !for logging
!
!--KROME variables
!
 real, allocatable :: T_gas_cool(:)
!
!--per-particle state of the Stamatellos cooling (icooling=9), allocated by init_coolra
!
 real, allocatable :: ttherm_store(:),ueqi_store(:),tau_store(:),du_store(:)
 real, allocatable :: gradP_cool(:) ! gradP_cool=gradP/rho
 real, allocatable :: duSPH(:)
!
!--mass fractions of the species in the nuclear network, allocated by allocate_species
!
 integer, parameter :: maxspecies = 8
 real, allocatable :: xspecies(:,:)
 integer :: nspecies_file = 0 ! number of species in the dump file, if any
 character(len=*), parameter :: xspecies_label(maxspecies) = &
    (/'h1  ','he3 ','he4 ','c12 ','n14 ','o16 ','ne20','mg24'/)
!
!--radiation hydro, evolved quantities (which have time derivatives)
!
 real, allocatable  :: rad(:,:)
 integer, parameter :: iradxi = 1, &
                       maxirad= 1
 character(len=*), parameter :: rad_label(maxirad) = (/'xi'/)
!
!--additional quantities required for radiation hydro (not evolved)
!
 real, allocatable  :: radprop(:,:)
 integer, parameter :: ifluxx = 1, &
                       ifluxy = 2, &
                       ifluxz = 3, &
                       ikappa = 4, &
                       ithick = 5, &
                       inumph = 6, &
                       ivorcl = 7, &
                       iradP  = 8, &
                       ilambda = 9, &
                       iedd   = 10, &
                       icv    = 11, &
                       itlastrad = 12, & ! time of the last implicit radiation update
                       maxradprop = 12
 character(len=*), parameter :: radprop_label(maxradprop) = &
    (/'radFx ','radFy ','radFz ','kappa ','thick ','numph ','vorcl ','radP  ','lambda','edd   ','cv    ','tlast '/)
!
!--lightcurves, store du/dt for each particle
!
 real(kind=4), allocatable :: luminosity(:)
!

!--APR - we need these arrays whether we use apr or not
!
 integer(kind=1), allocatable :: apr_level(:)
!

!-- Regularisation algorithm allocation
!
 integer(kind=1), allocatable :: nmatrix(:,:)    ! adjacency matrix used to construct each groups

 integer, allocatable :: group_info(:,:) ! array storing group id/idx of each group comp/boundary idx/bin comp id
 integer, parameter   :: igarg  = 1 ! idx of the particle member of a group
 integer, parameter   :: igcum  = 2 ! cumulative sum of the indices to find the starting and ending point of a group
 integer, parameter   :: igid   = 3 ! id of the group, correspond to the root of the group in the dfs/union find construction
 integer, parameter   :: icomp  = 4 ! id of the binary companion if it exists, otherwise equal to the id

 real, allocatable    :: bin_info(:,:) ! array storing important orbital parameters and quantities of each binary
 integer, parameter   :: isemi  = 1 ! semi major axis
 integer, parameter   :: iecc   = 2 ! eccentricity
 integer, parameter   :: iapo   = 3 ! apocenter
 integer, parameter   :: iorb   = 4 ! orbital period
 integer, parameter   :: ipert  = 5 ! outer perturbation tot
 integer, parameter   :: ipertg = 6 ! perturbation from gas (needed for sinktree method)
 integer, parameter   :: ikap   = 7 ! kappa slow down

 ! needed for group identification and sorting
 integer  :: n_group = 0
 integer  :: n_ingroup = 0
 integer  :: n_sing = 0
 ! Gradient of the time transformation function
 real, allocatable :: gtgrad(:,:)
 !
!-- Regularisation algorithm allocation
!
 integer, allocatable :: noverlap(:)
!
!--derivatives (only needed if derivs is called)
!
 real, allocatable         :: fxyzu(:,:)
 real, allocatable         :: fxyz_drag(:,:)
 real, allocatable         :: fxyz_dragold(:,:)
 real, allocatable         :: dBevol(:,:)
 real(kind=4), allocatable :: divBsymm(:)
 real, allocatable         :: fext(:,:)
 real, allocatable         :: fext_old(:,:)
 real, allocatable         :: ddustevol(:,:)
 real, allocatable         :: ddustprop(:,:) !--grainmass is the only prop that evolves for now
 real, allocatable         :: drad(:,:)
 character(len=*), parameter :: ddustprop_label(2) = (/' dm/dt ','drho/dt'/)
!
!--storage associated with/dependent on timestepping
!
 real, allocatable   :: vpred(:,:)
 real, allocatable   :: ppred(:,:)
 real, allocatable   :: dustpred(:,:)
 real, allocatable   :: Bpred(:,:)
 real, allocatable   :: dustproppred(:,:)
 real, allocatable   :: filfacpred(:)
 real, allocatable   :: radpred(:,:)
 integer(kind=1), allocatable :: ibin(:)
 integer(kind=1), allocatable :: ibin_old(:)
 integer(kind=1), allocatable :: ibin_wake(:)
 real(kind=4),    allocatable :: dt_in(:)
 real,            allocatable :: twas(:)

 integer(kind=1), allocatable    :: iphase(:)
 logical, public    :: all_active = .true.

 real(kind=4), allocatable :: gradh(:,:)
 real,         allocatable :: rho(:)
 real, allocatable         :: tstop(:,:)
!
!--storage associated with link list
!  (used for dead particle list also)
!
 integer, allocatable :: ll(:)
!
!--particle belong
!
 integer, allocatable :: ibelong(:)

!
!
!--size of the buffer required for transferring particle
!  information between MPI threads: an upper bound on the values packed by
!  fill_sendbuf, i.e. 142 for all optional fields that do not depend on the
!  number of dust species, plus the dust arrays and the chemical abundances
!
 integer, parameter :: ipartbufsize = 142 + 6*maxdustsmall + 2*maxdusttypes &
                                    + max(nabundances,krome_nmols) &
                                    + 3 + n_nden_phantom & ! Bxyz, nden_nimhd
                                    + 6 & ! Stamatellos cooling stores
                                    + 9 & ! dem spin, predicted spin and spin derivative
                                    + maxspecies ! nuclear species

 real            :: hfact,Bextx,Bexty,Bextz,tolh
 integer         :: npart
 integer(kind=8) :: ntot
 integer         :: ideadhead = 0

 integer         :: npartoftype(maxtypes)
 integer(kind=8) :: npartoftypetot(maxtypes)
 real            :: massoftype(maxtypes),aprmassoftype(maxtypes,apr_maxlevel)

 integer :: ndustsmall,ndustlarge,ndusttypes
!
!--labels for each type
!  NOTE: If new particle is added, and it is allowed to be accreted onto
!        a sink particle, add it to the list in 'is_accretable' below
!  NOTE: set_boundaries_to_active = .true., but will be set to .false. at the
!        end of densityiterate.  This will allow boundary particles to always be
!         initialised (even on restarts where not all arrays, e.g. gradh,
!         are not saved)
!
 integer, parameter :: igas        = 1
 integer, parameter :: idem        = 2
 integer, parameter :: iboundary   = 3
 integer, parameter :: istar       = 4
 integer, parameter :: idarkmatter = 5
 integer, parameter :: ibulge      = 6
 integer, parameter :: idust       = 7
 integer, parameter :: idustlast   = idust + maxdustlarge - 1
 integer, parameter :: idustbound  = idustlast + 1
 integer, parameter :: idustboundl = idustbound + maxdustlarge - 1
 integer, parameter :: iunknown    = 0
 integer, parameter :: isink       = 0 ! if sink is in tree...
 logical            :: set_boundaries_to_active = .true.
 integer :: i
 character(len=7), dimension(maxtypes), parameter :: &
   labeltype = (/'gas    ','dem    ','bound  ','star   ','darkm  ','bulge  ', &
                 ('dust   ', i=idust,idustlast),&
                 ('dustbnd',i=idustbound,idustboundl)/)
!
!--generic interfaces for routines
!
 interface hrho
  module procedure hrho4,hrho8,hrho4_pmass,hrho8_pmass,hrhomixed_pmass
 end interface hrho
 interface get_ntypes
  module procedure get_ntypes_i4, get_ntypes_i8
 end interface get_ntypes

 private :: hrho4,hrho8,hrho4_pmass,hrho8_pmass,hrhomixed_pmass
 private :: get_ntypes_i4,get_ntypes_i8

contains

subroutine allocate_part
 use allocutils, only:allocate_array

 call allocate_array('xyzh', xyzh, 4, maxp)
 call allocate_array('treecache', treecache, 5, maxp)
 call allocate_array('vxyzu', vxyzu, maxvxyzu, maxp)
 call allocate_array('alphaind', alphaind, nalpha, maxalpha)
 call allocate_array('divcurlv', divcurlv, ndivcurlv, maxp)
 call allocate_array('dvdx', dvdx, 9, maxp)
 call allocate_array('divcurlB', divcurlB, ndivcurlB, maxp)
 call allocate_array('Bevol', Bevol, maxBevol, maxmhd)
 call allocate_array('apr_level',apr_level,maxp_apr)
 call allocate_array('Bxyz', Bxyz, 3, maxmhd)
 call allocate_array('iorig', iorig, maxp)
 if (use_dem) call allocate_dem_spin
 call allocate_array('iseed_sink', iseed_sink, maxp*merge(1,0,inject_parts .or. use_winds))
 call allocate_array('dustprop', dustprop, 2, maxp_growth)
 call allocate_array('dustgasprop', dustgasprop, 4, maxp_growth)
 call allocate_array('Vrel_disp', Vrel_disp, maxp_growth)
 call allocate_array('VrelVf', VrelVf, 3, maxp_growth)
 call allocate_array('eosvars', eos_vars, maxeosvars, maxan)
 call allocate_array('dustfrac', dustfrac, maxdusttypes, maxp_dustfrac)
 call allocate_array('dustevol', dustevol, maxdustsmall, maxp_dustfrac)
 call allocate_array('ddustevol', ddustevol, maxdustsmall, maxdustan)
 call allocate_array('ddustprop', ddustprop, 2, maxp_growth)
 call allocate_array('dragreg', dragreg, maxp_growth)
 call allocate_array('filfac', filfac, maxp_growth)
 call allocate_array('mprev', mprev, maxp_growth)
 call allocate_array('probastick', probastick, maxp_growth)
 call allocate_array('filfacprev', filfacprev, maxp_growth)
 call allocate_array('deltav', deltav, 3, maxdustsmall, maxp_dustfrac)
 call allocate_array('pxyzu', pxyzu, maxvxyzu, maxgr)
 call allocate_array('dens', dens, maxgr)
 call allocate_array('metrics', metrics, 4, 4, 2, maxgr)
 call allocate_array('metricderivs', metricderivs, 4, 4, 3, maxgr)
 call allocate_array('tmunus', tmunus, 4, 4, maxgr)
 call allocate_array('sqrtgs', sqrtgs, maxgr)
 if (gr) then
    call allocate_array('fgr', fgr, 3, maxgr)
    call allocate_array('agr', agr, 3, maxgr)
    call allocate_array('fgr_ptmass', fgr_ptmass, 3, maxptmassgr)
 endif
 call allocate_array('pxyzu_ptmass', pxyzu_ptmass, maxvxyzu, maxptmassgr)
 call allocate_array('metrics_ptmass', metrics_ptmass, 4, 4, 2, maxptmassgr)
 call allocate_array('metricderivs_ptmass', metricderivs_ptmass, 4, 4, 3, maxptmassgr)
 call allocate_array('xyzmh_ptmass', xyzmh_ptmass, nsinkproperties, maxptmass)
 call allocate_array('vxyz_ptmass', vxyz_ptmass, 3, maxptmass)
 call allocate_array('fxyz_ptmass', fxyz_ptmass, 4, maxptmass)
 call allocate_array('fxyz_ptmass_tree', fxyz_ptmass_tree, 3, maxptmass)
 call allocate_array('fxyz_ptmass_sinksink', fxyz_ptmass_sinksink, 4, maxptmass)
 call allocate_array('fsink_old', fsink_old, 4, maxptmass)
 call allocate_array('dptmass', dptmass, ndptmass,maxptmass)
 call allocate_array('dsdt_ptmass', dsdt_ptmass, 3, maxptmass)
 call allocate_array('dsdt_ptmass_sinksink', dsdt_ptmass_sinksink, 3, maxptmass)
 call allocate_array('poten', poten, maxgrav)
 call allocate_array('nden_nimhd', nden_nimhd, n_nden_phantom, maxmhdni)
 call allocate_array('eta_nimhd', eta_nimhd, 4, maxmhdni)
 call allocate_array('luminosity', luminosity, maxlum)
 call allocate_array('fxyzu', fxyzu, maxvxyzu, maxan)
 call allocate_array('fxyz_drag', fxyz_drag, 3, maxdustan)
 call allocate_array('fxyz_dragold', fxyz_dragold, 3, maxdustan)
 call allocate_array('dBevol', dBevol, maxBevol, maxmhdan)
 call allocate_array('divBsymm', divBsymm, maxmhdan)
 call allocate_array('fext', fext, 3, maxan)
 call allocate_array('fext_old', fext_old, 3, maxan)
 call allocate_array('vpred', vpred, maxvxyzu, maxan)
 call allocate_array('ppred', ppred, maxvxyzu, maxgran)
 call allocate_array('dustpred', dustpred, maxdustsmall, maxdustan)
 call allocate_array('Bpred', Bpred, maxBevol, maxmhdan)
 call allocate_array('dustproppred', dustproppred, 2, maxp_growth)
 call allocate_array('filfacpred', filfacpred, maxp_growth)
 call allocate_array('dust_temp',dust_temp,maxTdust)
 call allocate_array('rad', rad, maxirad, maxprad)
 call allocate_array('radpred', radpred, maxirad, maxprad)
 call allocate_array('drad', drad, maxirad, maxprad)
 call allocate_array('radprop', radprop, maxradprop, maxprad)
 call allocate_array('ibin', ibin, maxindan)
 call allocate_array('ibin_old', ibin_old, maxindan)
 call allocate_array('ibin_wake', ibin_wake, maxindan)
 call allocate_array('dt_in', dt_in, maxindan)
 call allocate_array('twas', twas, maxindan)
 call allocate_array('iphase', iphase, maxphase)
 call allocate_array('gradh', gradh, ngradh, maxgradh)
 call allocate_array('rho', rho, maxp)
 call allocate_array('tstop', tstop, maxdusttypes, maxan)
 call allocate_array('ll', ll, maxan)
 call allocate_array('ibelong', ibelong, maxp)
 call allocate_array('nucleation', nucleation, n_nucleation, maxp_nucleation*inucleation)
 call allocate_array('tau', tau, maxp*itau_alloc)
 call allocate_array('tau_lucy', tau_lucy, maxp*itauL_alloc)
 if (use_krome) then
    call allocate_array('abundance', abundance, krome_nmols, maxp_krome)
 else
    call allocate_array('abundance', abundance, nabundances, maxp_h2)
 endif
 call allocate_array('T_gas_cool', T_gas_cool, maxp_krome)
 call allocate_array('group_info', group_info, 4, maxptmass)
 call allocate_array('bin_info', bin_info, 7, maxptmass)
 call allocate_array("nmatrix", nmatrix, maxptmass, maxptmass)
 call allocate_array("shortsinktree", shortsinktree, maxptmass, maxptmass)
 call allocate_array("gtgrad", gtgrad, 3, maxptmass)
 call allocate_array('noverlap', noverlap, maxp)

end subroutine allocate_part

!------------------------------------------------------------------
!+
!  allocate memory for the mass fractions of nuclear species
!  (only needed with nuclear burning). Mass fractions are set
!  negative to indicate that they have not yet been set.
!  Existing mass fractions are discarded if the number of species differs
!+
!------------------------------------------------------------------
subroutine allocate_species(nspecies)
 use allocutils, only:allocate_array
 integer, intent(in) :: nspecies

 ! if already allocated, e.g. read from a dump file, keep the existing values: the
 ! calling routine should check that the number of species is as expected
 if (allocated(xspecies)) return
 call allocate_array('xspecies',xspecies,nspecies,maxp)
 xspecies(:,:) = -1.

end subroutine allocate_species

subroutine deallocate_part

 if (allocated(xyzh))     deallocate(xyzh)
 if (allocated(treecache)) deallocate(treecache)
 if (allocated(vxyzu))    deallocate(vxyzu)
 if (allocated(alphaind)) deallocate(alphaind)
 if (allocated(divcurlv)) deallocate(divcurlv)
 if (allocated(dvdx))     deallocate(dvdx)
 if (allocated(divcurlB)) deallocate(divcurlB)
 if (allocated(Bevol))    deallocate(Bevol)
 if (allocated(Bxyz))     deallocate(Bxyz)
 if (allocated(iorig))    deallocate(iorig)
 if (allocated(spinxyz))        deallocate(spinxyz)
 if (allocated(spinpred))       deallocate(spinpred)
 if (allocated(dspindt))        deallocate(dspindt)
 if (allocated(icontact))       deallocate(icontact)
 if (allocated(icontact_new))   deallocate(icontact_new)
 if (allocated(xcontact))       deallocate(xcontact)
 if (allocated(dxcontact))      deallocate(dxcontact)
 if (allocated(xcontact_new))   deallocate(xcontact_new)
 if (allocated(dxcontact_new))  deallocate(dxcontact_new)
 if (allocated(dxcontact_old))  deallocate(dxcontact_old)
 if (allocated(iseed_sink))   deallocate(iseed_sink)
 if (allocated(dustprop))     deallocate(dustprop)
 if (allocated(dustgasprop))  deallocate(dustgasprop)
 if (allocated(Vrel_disp))    deallocate(Vrel_disp)
 if (allocated(VrelVf))       deallocate(VrelVf)
 if (allocated(abundance))    deallocate(abundance)
 if (allocated(xspecies))     deallocate(xspecies)
 if (allocated(eos_vars))     deallocate(eos_vars)
 if (allocated(dustfrac))     deallocate(dustfrac)
 if (allocated(dustevol))     deallocate(dustevol)
 if (allocated(ddustevol))    deallocate(ddustevol)
 if (allocated(ddustprop))    deallocate(ddustprop)
 if (allocated(dragreg))      deallocate(dragreg)
 if (allocated(filfac))       deallocate(filfac)
 if (allocated(mprev))        deallocate(mprev)
 if (allocated(filfacprev))   deallocate(filfacprev)
 if (allocated(probastick))   deallocate(probastick)
 if (allocated(deltav))       deallocate(deltav)
 if (allocated(pxyzu))        deallocate(pxyzu)
 if (allocated(dens))         deallocate(dens)
 if (allocated(metrics))      deallocate(metrics)
 if (allocated(metricderivs)) deallocate(metricderivs)
 if (allocated(tmunus))       deallocate(tmunus)
 if (allocated(sqrtgs))       deallocate(sqrtgs)
 if (allocated(fgr))          deallocate(fgr)
 if (allocated(agr))          deallocate(agr)
 if (allocated(fgr_ptmass))     deallocate(fgr_ptmass)
 if (allocated(pxyzu_ptmass)) deallocate(pxyzu_ptmass)
 if (allocated(metrics_ptmass))  deallocate(metrics_ptmass)
 if (allocated(metricderivs_ptmass))  deallocate(metricderivs_ptmass)
 if (allocated(xyzmh_ptmass)) deallocate(xyzmh_ptmass)
 if (allocated(vxyz_ptmass))  deallocate(vxyz_ptmass)
 if (allocated(fxyz_ptmass))  deallocate(fxyz_ptmass)
 if (allocated(fxyz_ptmass_tree))  deallocate(fxyz_ptmass_tree)
 if (allocated(fxyz_ptmass_sinksink)) deallocate(fxyz_ptmass_sinksink)
 if (allocated(fsink_old))    deallocate(fsink_old)
 if (allocated(dptmass))      deallocate(dptmass)
 if (allocated(dsdt_ptmass))  deallocate(dsdt_ptmass)
 if (allocated(dsdt_ptmass_sinksink)) deallocate(dsdt_ptmass_sinksink)
 if (allocated(poten))        deallocate(poten)
 if (allocated(nden_nimhd))   deallocate(nden_nimhd)
 if (allocated(eta_nimhd))    deallocate(eta_nimhd)
 if (allocated(luminosity))   deallocate(luminosity)
 if (allocated(fxyzu))        deallocate(fxyzu)
 if (allocated(fxyz_drag))    deallocate(fxyz_drag)
 if (allocated(fxyz_dragold)) deallocate(fxyz_dragold)
 if (allocated(dBevol))       deallocate(dBevol)
 if (allocated(divBsymm))     deallocate(divBsymm)
 if (allocated(fext))         deallocate(fext)
 if (allocated(fext_old))     deallocate(fext_old)
 if (allocated(vpred))        deallocate(vpred)
 if (allocated(ppred))        deallocate(ppred)
 if (allocated(dustpred))     deallocate(dustpred)
 if (allocated(Bpred))        deallocate(Bpred)
 if (allocated(dustproppred)) deallocate(dustproppred)
 if (allocated(filfacpred))   deallocate(filfacpred)
 if (allocated(ibin))         deallocate(ibin)
 if (allocated(ibin_old))     deallocate(ibin_old)
 if (allocated(ibin_wake))    deallocate(ibin_wake)
 if (allocated(dt_in))        deallocate(dt_in)
 if (allocated(twas))         deallocate(twas)
 if (allocated(nucleation))   deallocate(nucleation)
 if (allocated(tau))          deallocate(tau)
 if (allocated(tau_lucy))     deallocate(tau_lucy)
 if (allocated(T_gas_cool))   deallocate(T_gas_cool)
 if (allocated(dust_temp))    deallocate(dust_temp)
 if (allocated(rad))          deallocate(rad,radpred,drad,radprop)
 if (allocated(iphase))       deallocate(iphase)
 if (allocated(gradh))        deallocate(gradh)
 if (allocated(rho))          deallocate(rho)
 if (allocated(tstop))        deallocate(tstop)
 if (allocated(ll))           deallocate(ll)
 if (allocated(ibelong))      deallocate(ibelong)
 if (allocated(apr_level))    deallocate(apr_level)
 if (allocated(group_info))   deallocate(group_info)
 if (allocated(bin_info))     deallocate(bin_info)
 if (allocated(nmatrix))      deallocate(nmatrix)
 if (allocated(shortsinktree))deallocate(shortsinktree)
 if (allocated(gtgrad))       deallocate(gtgrad)
 if (allocated(noverlap))     deallocate(noverlap)

end subroutine deallocate_part

!----------------------------------------------------------------
!+
!  initialise all particle arrays to default values
!  i.e. reset the simulation
!+
!----------------------------------------------------------------
subroutine init_part
 use io, only:id,nprocs
 integer :: i

 npart = 0
 nptmass = 0
 npartoftype(:) = 0
 npartoftypetot(:) = 0
 massoftype(:)  = 0.
!--initialise point mass arrays to zero
 xyzmh_ptmass = 0.
 vxyz_ptmass  = 0.
 dsdt_ptmass  = 0.
 group_info   = 0.
 bin_info     = 0.
 nmatrix      = 0.

!--initialise sinktree array
 shortsinktree = 1
 fxyz_ptmass_tree = 0.
!--initialise external forces and GR metric derivatives, used before being recomputed
 fext = 0.
 metricderivs = 0.
 if (gr) agr = 0.
 ! initialise arrays not passed to setup routine to zero
 rho = 0. ! flags density as not yet computed, see init_rho_from_h
 if (mhd) then
    Bevol = 0.
    Bxyz  = 0.
    Bextx = 0.
    Bexty = 0.
    Bextz = 0.
 endif
 if (maxphase > 0) iphase = 0 ! phases not set
 if (maxalpha==maxp)  alphaind = 0.
 divcurlv = 0.
 if (maxdvdx==maxp) dvdx = 0.
 if (ndivcurlB > 0) divcurlB = 0.
 if (maxgrav > 0) poten = 0.
 if (use_dust) then
    dustfrac = 0.
    dustevol = 0.
 endif
 ndustsmall = 0
 ndustlarge = 0
 if (track_lum) luminosity = 0.
 if (use_apr) apr_level = 1 ! this is reset if the simulation is to derefine
 if (do_radiation) then
    rad(:,:) = 0.
    radprop(:,:) = 0.
    radprop(ikappa,:) = huge(0.) ! set opacity to infinity
    radprop(ithick,:) = 1.       ! optically thick, i.e. use diffusion approximation
 endif
 eos_vars(itemp,:) = -1.0 ! initial guess for temperature overridden in eos
!
!--initialise chemistry arrays if this has been compiled
!  (these may be altered by the specific setup routine)
!
 if (maxp_h2==maxp) then
    abundance(:,:)   = 0.
    abundance(iHI,:) = 1.  ! assume all atomic hydrogen initially
 endif
 if (store_dust_temperature) dust_temp = -1.
 !-- Initialise dust properties to zero
 if (use_dustgrowth) then
    dustprop(:,:)    = 0.
    dustgasprop(:,:) = 0.
    Vrel_disp(:)     = 0.
    VrelVf(:,:)      = 0.
 endif
 if (ind_timesteps) then
    ibin(:)       = 0
    ibin_old(:)   = 0
    ibin_wake(:)  = 0
    dt_in(:)      = 0.
    twas(:)       = 0.
 endif
 if (use_sinktree) iphase(maxpsph+1:maxp) = isink

 ideadhead = 0
!
!--Initialise particle id's, unique across MPI tasks
!
!$omp parallel do default(none) &
!$omp shared(iorig,maxp,id) &
!$omp private(i)
 do i = 1,maxp
    iorig(i) = i + int(id,kind=8)*maxp
 enddo
!$omp end parallel do
 norig = int(nprocs,kind=8)*maxp
 if (allocated(spinxyz)) then
    spinxyz  = 0.
    spinpred = 0.
    dspindt  = 0.
 endif

end subroutine init_part

!----------------------------------------------------------------
!+
!  a new particle ID. IDs above norig are given out in turn by the
!  MPI tasks (task id gives norig+1+id, then norig increases by nprocs),
!  so no two tasks give out the same ID while every task has the same norig
!+
!----------------------------------------------------------------
integer(kind=8) function new_iorig()
 use io, only:id,nprocs

 new_iorig = norig + 1 + id
 norig = norig + nprocs

end function new_iorig

!----------------------------------------------------------------
!+
!  allocate the spin of dem grains, its predicted value and its
!  time derivative, if not already allocated
!+
!----------------------------------------------------------------
subroutine allocate_dem_spin
 use allocutils, only:allocate_array

 if (allocated(spinxyz)) return
 call allocate_array('spinxyz',spinxyz,3,maxp)
 call allocate_array('spinpred',spinpred,3,maxp)
 call allocate_array('dspindt',dspindt,3,maxp)
 spinxyz  = 0.
 spinpred = 0.
 dspindt  = 0.

end subroutine allocate_dem_spin

!----------------------------------------------------------------
!+
!  allocate the dem contact history, once, when friction
!  is first used
!+
!----------------------------------------------------------------
subroutine allocate_dem_contacts
 use allocutils, only:allocate_array

 if (allocated(icontact)) return
 call allocate_array('icontact',icontact,maxcontact,maxp)
 call allocate_array('icontact_new',icontact_new,maxcontact,maxp)
 call allocate_array('xcontact',xcontact,ncontactvars,maxcontact,maxp)
 call allocate_array('dxcontact',dxcontact,ncontactvars,maxcontact,maxp)
 call allocate_array('xcontact_new',xcontact_new,ncontactvars,maxcontact,maxp)
 call allocate_array('dxcontact_new',dxcontact_new,ncontactvars,maxcontact,maxp)
 call allocate_array('dxcontact_old',dxcontact_old,ncontactvars,maxcontact,maxp)
 icontact      = 0
 icontact_new  = 0
 xcontact      = 0.
 dxcontact     = 0.
 xcontact_new  = 0.
 dxcontact_new = 0.
 dxcontact_old = 0.

end subroutine allocate_dem_contacts

!----------------------------------------------------------------
!+
!  copy the dem spin and contact history of a particle
!+
!----------------------------------------------------------------
subroutine copy_dem_particle(src,dst)
 integer, intent(in) :: src,dst

 if (.not.use_dem) return
 spinxyz(:,dst)  = spinxyz(:,src)
 spinpred(:,dst) = spinpred(:,src)
 dspindt(:,dst)  = dspindt(:,src)
 if (allocated(icontact)) then
    icontact(:,dst)        = icontact(:,src)
    icontact_new(:,dst)    = icontact_new(:,src)
    xcontact(:,:,dst)      = xcontact(:,:,src)
    dxcontact(:,:,dst)     = dxcontact(:,:,src)
    xcontact_new(:,:,dst)  = xcontact_new(:,:,src)
    dxcontact_new(:,:,dst) = dxcontact_new(:,:,src)
    dxcontact_old(:,:,dst) = dxcontact_old(:,:,src)
 endif

end subroutine copy_dem_particle

!----------------------------------------------------------------
!+
!  this function determines the mass of the particle,
!  including the refinement level under adaptive particle refinement
!  where use_gas == .not. (maxphase==maxp)
!+
!----------------------------------------------------------------
real function get_pmass(i,use_gas)
 integer, intent(in) :: i
 logical, intent(in) :: use_gas
 integer :: itype

 itype = igas
 if (.not.use_gas) then
    if (iphase(i) /= 0) itype = iamtype(iphase(i))
 endif
 if (use_apr) then
    get_pmass = aprmassoftype(itype,apr_level(i))
 else
    get_pmass = massoftype(itype)
 endif

end function get_pmass

!
!----------------------------------------------------------------
!+
!  this function gives rho as a function of h
!  (used by output routines to get rho given that we only
!   store h)
!+
!----------------------------------------------------------------
pure real function rhoh(hi,pmassi)
 real, intent(in) :: hi,pmassi

 rhoh = pmassi*(hfact/abs(hi))**3

end function rhoh

!----------------------------------------------------------------
!+
!  this function gives dh/drho as a function of h
!+
!----------------------------------------------------------------
pure real function dhdrho(hi,pmassi)
 real, intent(in) :: hi,pmassi
 real :: rhoi

 rhoi   = rhoh(hi,pmassi)
 dhdrho = -hi/(3.*rhoi)

end function dhdrho
!----------------------------------------------------------------
!+
!  this subroutine does both of the above
!  (routine is an optimisation - also returns divisions)
!+
!----------------------------------------------------------------
pure subroutine rhoanddhdrho(hi,hi1,rhoi,rho1i,dhdrhoi,pmassi)
 real,         intent(in)  :: hi, pmassi
 real(kind=8), intent(out) :: hi1
 real,         intent(out) :: rhoi
 real,         intent(out) :: rho1i,dhdrhoi
 real, parameter :: third = 1./3.

 hi1 = 1./abs(hi)
 rhoi = real(pmassi*(hfact*hi1)**3)
 rho1i = 1./rhoi
 dhdrhoi = -third*hi*rho1i

end subroutine rhoanddhdrho

!----------------------------------------------------------------
!+
!  this function gives h as a function of rho
!+
!----------------------------------------------------------------
real(kind=4) function hrho4(rhoi)
 real(kind=4), intent(in) :: rhoi

 hrho4 = real(hfact*(massoftype(1)/abs(rhoi))**(1./3.),kind=4)

end function hrho4

real(kind=8) function hrho8(rhoi)
 real(kind=8), intent(in) :: rhoi

 hrho8 = hfact*(massoftype(1)/abs(rhoi))**(1.d0/3.d0)

end function hrho8

real(kind=4) function hrho4_pmass(rhoi,pmassi)
 real(kind=4), intent(in) :: rhoi,pmassi

 hrho4_pmass = real(hfact*(pmassi/abs(rhoi))**(1./3.),kind=4)

end function hrho4_pmass

real(kind=8) function hrho8_pmass(rhoi,pmassi)
 real(kind=8), intent(in) :: rhoi,pmassi

 hrho8_pmass = hfact*(pmassi/abs(rhoi))**(1.d0/3.d0)

end function hrho8_pmass

real(kind=8) function hrhomixed_pmass(rhoi,pmassi)
 real(kind=8), intent(in) :: rhoi
 real(kind=4), intent(in) :: pmassi

 hrhomixed_pmass = hfact*(pmassi/abs(rhoi))**(1.d0/3.d0)

end function hrhomixed_pmass

!----------------------------------------------------------------
!+
!  number density from h: n = (hfact/h)^3
!+
!----------------------------------------------------------------
pure real function nh(hi)
 real, intent(in) :: hi

 nh = (hfact/abs(hi))**3

end function nh

!----------------------------------------------------------------
!+
!  h from number density: h = hfact * n^(-1/3)
!+
!----------------------------------------------------------------
pure real function hn(ni)
 real, intent(in) :: ni

 hn = hfact*ni**(-1./3.)

end function hn

!----------------------------------------------------------------
!+
!  dh/dn as a function of h
!+
!----------------------------------------------------------------
pure real function dhdn(hi)
 real, intent(in) :: hi

 dhdn = -hi/(3.*nh(hi))

end function dhdn

!----------------------------------------------------------------
!+
!  initialise kernel-summed rho from analytic rhoh (setup / old dumps)
!+
!----------------------------------------------------------------
subroutine init_rho_from_h(i1,i2)
 integer, intent(in), optional :: i1,i2
 integer :: i,iamtypei,ia,ib
 real    :: pmassi
 logical :: iactivei,iamgasi,iamdusti

 ia = 1
 ib = npart
 if (present(i1)) ia = i1
 if (present(i2)) ib = i2
 iamtypei = igas
 ! massoftype may have just been set by the calling routine
 call sync_aprmassoftype()

 do i=ia,ib
    if (.not. isdead_or_accreted(xyzh(4,i))) then
       if (maxphase==maxp) then
          call get_partinfo(iphase(i),iactivei,iamgasi,iamdusti,iamtypei)
          if (iamtypei <= 0) iamtypei = igas
       endif
       if (use_apr) then
          pmassi = aprmassoftype(iamtypei,apr_level(i))
       else
          pmassi = massoftype(iamtypei)
       endif
       rho(i) = rhoh(xyzh(4,i),pmassi)
    else
       rho(i) = 0.
    endif
 enddo

end subroutine init_rho_from_h

!------------------------------------------------------------------------
!+
!  Query function to see if any sink particles have a non-zero luminosity
!+
!------------------------------------------------------------------------
logical function sinks_have_luminosity(nptmass,xyzmh_ptmass)
 integer, intent(in) :: nptmass
 real,    intent(in) :: xyzmh_ptmass(:,:)

 sinks_have_luminosity = any(xyzmh_ptmass(iTeff,1:nptmass) > 0. .and. &
                              xyzmh_ptmass(ilum,1:nptmass) > 0.)

end function sinks_have_luminosity

!------------------------------------------------------------------------
!+
!  Query function to see if any sink particles emit a wind
!+
!------------------------------------------------------------------------
logical function sinks_have_winds(nptmass,xyzmh_ptmass)
 integer, intent(in) :: nptmass
 real,    intent(in) :: xyzmh_ptmass(:,:)

 sinks_have_winds = any(xyzmh_ptmass(imloss,1:nptmass) > 0.)

end function sinks_have_winds

!------------------------------------------------------------------------
!+
!  Query function to see if any sink particles have heating
!+
!------------------------------------------------------------------------
logical function sinks_have_heating(nptmass,xyzmh_ptmass)
 integer, intent(in) :: nptmass
 real,    intent(in) :: xyzmh_ptmass(:,:)

 sinks_have_heating = any(xyzmh_ptmass(iTeff,1:nptmass) <= 0. .and. &
                              xyzmh_ptmass(ilum,1:nptmass) > 0.)

end function sinks_have_heating

!------------------------------------------------------------------------
!+
!  Query function to see if any sink particles have heating
!+
!------------------------------------------------------------------------
logical function sink_has_heating(xyzmh_ptmassi)
 real, intent(in) :: xyzmh_ptmassi(:)

 sink_has_heating = xyzmh_ptmassi(iTeff) <= 0. .and. &
                              xyzmh_ptmassi(ilum) > 0.

end function sink_has_heating

!----------------------------------------------------------------
!+
!  query function returning whether or not a particle is dead
!  (currently indicated by having a negative smoothing length)
!+
!----------------------------------------------------------------
logical function isdead(i)
 integer, intent(in) :: i

 ! h = 0 indicates a dead particle
 if (abs(xyzh(4,i)) < tiny(xyzh)) then
    isdead = .true.
 else
    isdead = .false.
 endif

end function isdead

pure logical function isdeadh(hi)
 real, intent(in) :: hi

 ! h = 0 indicates a dead particle
 if (abs(hi) < tiny(hi)) then
    isdeadh = .true.
 else
    isdeadh = .false.
 endif

end function isdeadh

pure logical function isdead_or_accreted(hi)
 real, intent(in) :: hi

 ! h <= 0 indicates either dead or accreted
 if (hi < tiny(hi)) then
    isdead_or_accreted = .true.
 else
    isdead_or_accreted = .false.
 endif

end function isdead_or_accreted

!----------------------------------------------------------------
!+
! routine which kills a particle and adds it to the dead list
!+
!----------------------------------------------------------------
subroutine kill_particle(i,npoftype)
 integer, intent(in) :: i
 integer, intent(inout), optional :: npoftype(:)

 if (i < 1 .or. i > npart) return ! do nothing
 !
 ! WARNING : this routine is *NOT THREAD SAFE *
 !
 ! do not kill particles that are already dead
 ! because this causes endless loop in shuffle_part
 if (.not.isdeadh(xyzh(4,i))) then
    xyzh(4,i) = 0.
    if (present(npoftype)) call remove_particle_from_npartoftype(i,npoftype)
    ll(i) = ideadhead
    ideadhead = i
 endif

end subroutine kill_particle

!----------------------------------------------------------------
!+
!  decrement npartoftype when a particle is killed, according
!  to the type of the particle that was destroyed
!+
!----------------------------------------------------------------
subroutine remove_particle_from_npartoftype(i,npoftype)
 integer, intent(in)    :: i
 integer, intent(inout) :: npoftype(:)
 integer :: itype

 ! get the type so we know how to decrement npartoftype
 if (maxphase==maxp) then
    itype = iamtype(iphase(i))
    if (itype <= 0) itype = igas ! safety check
 else
    itype = igas
 endif
 npoftype(itype) = npoftype(itype) - 1

end subroutine remove_particle_from_npartoftype

!----------------------------------------------------------------
!+
!  recount particle types, useful after particles have moved
!  between MPI tasks
!+
!----------------------------------------------------------------
subroutine recount_npartoftype
 integer :: itype

 npartoftype(:) = 0
 do i=1,npart
    itype = iamtype(iphase(i))
    npartoftype(itype) = npartoftype(itype) + 1
 enddo

end subroutine recount_npartoftype

!----------------------------------------------------------------
!+
!  set the mass of each particle type at every refinement level
!  from massoftype (each level halves the mass of the previous one)
!+
!----------------------------------------------------------------
subroutine sync_aprmassoftype
 integer :: l,nlevels

 ! loop bound is a variable because apr_maxlevel=0 without APR and
 ! gfortran warns of a zero-trip loop for constant bounds, even inside an if
 nlevels = apr_maxlevel
 do l=1,nlevels
    aprmassoftype(:,l) = massoftype(:)/2.**(l-1)
 enddo

end subroutine sync_aprmassoftype

!----------------------------------------------
!+
!  functions to deconstruct iphase
!  abs(iphase) is the particle type
!  sign(iphase) gives whether it is active/inactive
!+
!----------------------------------------------
pure integer(kind=1) function isetphase(itype,iactive)
 integer, intent(in) :: itype
 logical, intent(in) :: iactive

 if ((set_boundaries_to_active .and.      iamboundary(itype))   .or. &
     (iactive                  .and. .not.iamboundary(itype)) ) then
    isetphase = int(itype,kind=1)
 else
    isetphase = -int(abs(itype),kind=1)
 endif

end function isetphase

pure subroutine get_partinfo(iphasei,isactive,isgas,isdust,itype)
 integer(kind=1), intent(in)  :: iphasei
 logical,         intent(out) :: isactive,isgas,isdust
 integer,         intent(out) :: itype

! isactive = iactive(iphasei)
! itype = iamtype(iphasei)
! isdust = itype==idust

!--inline versions of above (for speed)
 if (iphasei >= 0) then
    isactive = .true.
    itype    = iphasei
 else
    isactive = .false.
    itype    = -iphasei
 endif
 isgas = (itype==igas .or. itype==iboundary)
#ifdef DUST
 isdust = ((itype>=idust) .and. (itype<=idustlast))  .or. &
          ((itype>=idustbound) .and. (itype<=idustboundl))
#else
 isdust = .false.
#endif
 !
 ! boundary particles (always inactive unless set to active)
 !
 if (itype==iboundary) then
    if (set_boundaries_to_active) then
       isactive = .true.
       itype = igas
    else
       isactive = .false.
    endif
 elseif (itype>= idustbound .and. itype <= idustboundl) then
    if (set_boundaries_to_active) then
       isactive = .true.
       itype = idust + itype - idustbound
    else
       isactive = .false.
    endif
 endif

end subroutine get_partinfo

pure logical function iactive(iphasei)
 integer(kind=1), intent(in) :: iphasei

 iactive = (iphasei > 0)

end function iactive

pure elemental integer function iamtype(iphasei)
 integer(kind=1), intent(in) :: iphasei

 iamtype = abs(iphasei)

end function iamtype

pure elemental function iamtype_int1(iphasei)
 integer(kind=1), intent(in) :: iphasei
 integer(kind=1) :: iamtype_int1

 iamtype_int1 = abs(iphasei)

end function iamtype_int1

pure function iamtype_int11(iphasei)
 integer(kind=1), intent(in) :: iphasei
 integer(kind=1) :: iamtype_int11

 iamtype_int11 = abs(iphasei)

end function iamtype_int11

pure elemental logical function iamgas(iphasei)
 integer(kind=1), intent(in) :: iphasei
 integer :: itype

 itype = iamtype(iphasei)
 iamgas = int(itype)==igas

end function iamgas

pure elemental logical function iamboundary(itype)
 integer, intent(in) :: itype

 !itype = abs(itype) unnecessary as always called with type, not iphase
 iamboundary = itype==iboundary .or. (itype>=idustbound .and. itype<=idustboundl)

end function iamboundary

pure elemental integer function ibasetype(itype)
 integer, intent(in) :: itype
 !integer :: itype

 ! return underlying (base) type for particle
 !itype = abs(itype)
 if (itype==iboundary) then
    ibasetype = igas                       ! boundary particles are gas
 elseif (itype>=idustbound .and. itype<=idustboundl) then
    ibasetype = idust + (itype-idustbound) ! dust boundaries are dust
 else
    ibasetype = itype                      ! otherwise same as current type
 endif

end function ibasetype

pure elemental logical function iamdust(iphasei)
 integer(kind=1), intent(in) :: iphasei
 integer :: itype

 itype = iamtype(iphasei)
 iamdust = ((itype>=idust) .and. (itype<=idustlast))

end function iamdust

pure elemental integer function idusttype(iphasei)
 integer(kind=1), intent(in) :: iphasei

 if (iamdust(iphasei)) then
    idusttype = iamtype(iphasei) - idust + 1
 else
    idusttype = 1
 endif

end function idusttype

pure function get_ntypes_i4(noftype) result(get_ntypes)
 integer, intent(in) :: noftype(:)
 integer :: get_ntypes
 integer :: i

 get_ntypes = 0
 do i=1,size(noftype)
    if (noftype(i) > 0) get_ntypes = i
 enddo

end function get_ntypes_i4

pure function get_ntypes_i8(noftype) result(get_ntypes)
 integer(kind=8), intent(in) :: noftype(:)
 integer :: get_ntypes
 integer :: i

 get_ntypes = 0
 do i=1,size(noftype)
    if (noftype(i) > 0) get_ntypes = i
 enddo

end function get_ntypes_i8

!-----------------------------------------------------------------------
!+
!  Determine if particle is of a type that is accretable
!    Modify the if-statement to include all the types of particles
!    that can be accreted onto the sink
!+
!-----------------------------------------------------------------------
pure logical function is_accretable(itype)
 integer, intent(in) :: itype

 if (itype==igas .or. (itype>=idust .and. itype<=idustlast)) then
    is_accretable = .true.
 else
    is_accretable = .false.
 endif

end function is_accretable

!----------------------------------------------------------------
!+
!  utility function for setup routines to set initial value
!  of iphase (assumes particle is active)
!+
!----------------------------------------------------------------
subroutine set_particle_type(i,itype)
 use io, only:fatal
 integer, intent(in) :: i,itype

 if (maxphase==maxp) then
    iphase(i) = isetphase(itype,iactive=.true.)
 elseif (itype /= igas) then
    call fatal('set_particle_type','attempt to setup a particle of type > 1, but iphase not allocated')
 endif

end subroutine set_particle_type

!----------------------------------------------------------------
!+
!  utility function to retrieve particle type
!  This routine accesses iphase from the global arrays:
!  hence it is NOT safe to use in parallel loops
!+
!----------------------------------------------------------------
subroutine get_particle_type(i,itype)
 integer, intent(in)  :: i
 integer, intent(out) :: itype

 if (maxphase==maxp) then
    itype = iamtype(iphase(i))
 else
    itype = igas
 endif

end subroutine get_particle_type

!----------------------------------------------------------------
!+
!  utility function to get strain tensor from dvdx array
!+
!----------------------------------------------------------------
pure function strain_from_dvdx(dvdxi) result(strain)
 real, intent(in) :: dvdxi(9)
 real :: strain(6)

 strain(1) = 2.*dvdxi(1)
 strain(2) = dvdxi(2) + dvdxi(4)
 strain(3) = dvdxi(3) + dvdxi(7)
 strain(4) = 2.*dvdxi(5)
 strain(5) = dvdxi(6) + dvdxi(8)
 strain(6) = 2.*dvdxi(9)

end function strain_from_dvdx

!----------------------------------------------------------------
!+
! routine which copies a particle from one location to another
! (prior to a derivs evaluation - so no derivs required)
!+
!----------------------------------------------------------------
subroutine copy_particle(src,dst,new_part)
 integer, intent(in) :: src, dst
 logical, intent(in) :: new_part

 xyzh(:,dst)  = xyzh(:,src)
 vxyzu(:,dst) = vxyzu(:,src)
 fext(:,dst)  = fext(:,src)
 if (mhd) then
    Bevol(:,dst) = Bevol(:,src)
    Bxyz(:,dst)  = Bxyz(:,src)
 endif
 if (do_radiation) then
    rad(:,dst) = rad(:,src)
    radprop(:,dst) = radprop(:,src)
 endif
 if (gr) then
    pxyzu(:,dst) = pxyzu(:,src)
    if (allocated(fgr)) fgr(:,dst) = fgr(:,src)
    if (allocated(agr)) agr(:,dst) = agr(:,src)
 endif
 divcurlv(:,dst)  = divcurlv(:,src)
 if (maxalpha ==maxp) alphaind(:,dst) = alphaind(:,src)
 if (maxgradh ==maxp) gradh(:,dst)    = gradh(:,src)
 rho(dst) = rho(src)
 if (maxphase ==maxp) iphase(dst)   = iphase(src)
 if (maxgrav  ==maxp) poten(dst) = poten(src)
 if (ind_timesteps) then
    ibin(dst)       = ibin(src)
    ibin_old(dst)   = ibin_old(src)
    ibin_wake(dst)  = ibin_wake(src)
    dt_in(dst)      = dt_in(src)
    twas(dst)       = twas(src)
 endif
 if (use_dust) then
    dustfrac(:,dst) = dustfrac(:,src)
    dustevol(:,dst) = dustevol(:,src)
 endif
 if (use_apr) apr_level(dst) = apr_level(src)
 if (maxp_h2==maxp .or. maxp_krome==maxp) abundance(:,dst) = abundance(:,src)
 eos_vars(:,dst) = eos_vars(:,src)
 if (store_dust_temperature) dust_temp(dst) = dust_temp(src)
 if (do_nucleation) nucleation(:,dst) = nucleation(:,src)
 if (itau_alloc == 1) tau(dst) = tau(src)
 if (itauL_alloc == 1) tau_lucy(dst) = tau_lucy(src)
 call copy_stamatellos_stores(src,dst)

 if (new_part) then
    iorig(dst) = new_iorig() ! we are creating a new particle; give it a new ID
 else
    iorig(dst) = iorig(src) ! we are moving the particle within the list; maintain ID
 endif
 if (size(iseed_sink) > 0) iseed_sink(dst) = iseed_sink(src)
 call copy_dem_particle(src,dst)

end subroutine copy_particle

!----------------------------------------------------------------
!+
! routine which copies a particle from one location to another
! (copies everything which is stored on a particle)
!
! Note that link list information CANNOT be copied so link list
! must be rebuilt after a copy operation.
!+
!----------------------------------------------------------------
subroutine copy_particle_all(src,dst,new_part)
 integer, intent(in) :: src,dst
 logical, intent(in) :: new_part

 xyzh(:,dst)  = xyzh(:,src)
 treecache(:,dst)  = treecache(:,src)
 vxyzu(:,dst) = vxyzu(:,src)
 if (maxan==maxp) then
    vpred(:,dst) = vpred(:,src)
    fxyzu(:,dst) = fxyzu(:,src)
    fext(:,dst)  = fext(:,src)
 endif
 if (mhd) then
    Bevol(:,dst)  = Bevol(:,src)
    if (maxmhdan==maxp) then
       Bpred(:,dst)  = Bpred(:,src)
       dBevol(:,dst) = dBevol(:,src)
       divBsymm(dst) = divBsymm(src)
    endif
    Bxyz(:,dst)   = Bxyz(:,src)
    if (maxmhdni==maxp) then
       nden_nimhd(:,dst) = nden_nimhd(:,src)
       eta_nimhd(:,dst)  = eta_nimhd(:,src)
    endif
 endif
 if (do_radiation) then
    rad(:,dst) = rad(:,src)
    radpred(:,dst) = radpred(:,src)
    radprop(:,dst) = radprop(:,src)
    drad(:,dst) = drad(:,src)
 endif
 if (gr) then
    pxyzu(:,dst) = pxyzu(:,src)
    if (maxgran==maxp) then
       ppred(:,dst) = ppred(:,src)
    endif
    dens(dst) = dens(src)
    if (allocated(fgr)) fgr(:,dst) = fgr(:,src)
    if (allocated(agr)) agr(:,dst) = agr(:,src)
 endif

 divcurlv(:,dst) = divcurlv(:,src)
 if (ndivcurlB > 0) divcurlB(:,dst) = divcurlB(:,src)
 if (maxdvdx ==maxp)  dvdx(:,dst) = dvdx(:,src)
 if (maxalpha ==maxp) alphaind(:,dst) = alphaind(:,src)
 if (maxgradh ==maxp) gradh(:,dst) = gradh(:,src)
 rho(dst) = rho(src)
 if (maxphase ==maxp) iphase(dst) = iphase(src)
 ! iphase is phase-per-particle; tree-building no longer needs a separate SOA copy
 if (maxgrav  ==maxp) poten(dst) = poten(src)
 if (maxlum   ==maxp) luminosity(dst) = luminosity(src)
 if (maxindan==maxp) then
    ibin(dst)       = ibin(src)
    ibin_old(dst)   = ibin_old(src)
    ibin_wake(dst)  = ibin_wake(src)
    dt_in(dst)      = dt_in(src)
    twas(dst)       = twas(src)
 endif
 if (use_dust) then
    if (maxp_dustfrac==maxp) dustfrac(:,dst)  = dustfrac(:,src)
    dustevol(:,dst)  = dustevol(:,src)
    if (maxdustan==maxp) then
       dustpred(:,dst)  = dustpred(:,src)
       ddustevol(:,dst) = ddustevol(:,src)
       if (maxdusttypes > 0) tstop(:,dst) = tstop(:,src)
    endif
    deltav(:,:,dst)  = deltav(:,:,src)
    if (maxp_growth==maxp) then
       dustprop(:,dst) = dustprop(:,src)
       ddustprop(:,dst) = ddustprop(:,src)
       dustgasprop(:,dst) = dustgasprop(:,src)
       Vrel_disp(dst) = Vrel_disp(src)
       VrelVf(:,dst) = VrelVf(:,src)
       dustproppred(:,dst) = dustproppred(:,src)
       filfacpred(dst) = filfacpred(src)
    endif
    fxyz_drag(:,dst) = fxyz_drag(:,src)
    fxyz_dragold(:,dst) = fxyz_dragold(:,src)

 endif
 if (maxp_h2==maxp .or. maxp_krome==maxp) abundance(:,dst) = abundance(:,src)
 eos_vars(:,dst) = eos_vars(:,src)
 if (store_dust_temperature) dust_temp(dst) = dust_temp(src)
 if (do_nucleation) nucleation(:,dst) = nucleation(:,src)
 if (itau_alloc == 1) tau(dst) = tau(src)
 if (itauL_alloc == 1) tau_lucy(dst) = tau_lucy(src)

 if (use_krome) then
    T_gas_cool(dst)       = T_gas_cool(src)
 endif
 call copy_stamatellos_stores(src,dst)
 ibelong(dst) = ibelong(src)
 if (use_apr) then
    apr_level(dst)      = apr_level(src)
 endif

 if (new_part) then
    iorig(dst) = new_iorig() ! we are creating a new particle; give it a new ID
 else
    iorig(dst) = iorig(src) ! we are moving the particle within the list; maintain ID
 endif
 if (size(iseed_sink) > 0) iseed_sink(dst) = iseed_sink(src)
 call copy_dem_particle(src,dst)

end subroutine copy_particle_all

!----------------------------------------------------------------
!+
! routine which averages the properties of two particles together -
! first particle is reassigned to have the new average properties
! and second particle is killed; assumes shortest timestep for
! average particle
!+
!----------------------------------------------------------------
subroutine combine_two_particles(keep,discard)
 use io,       only:fatal
 integer, intent(in) :: keep,discard
 logical :: make_warning
 real(kind=4) :: factor

 make_warning = .false.
 factor = 0.5

 xyzh(:,keep)  = 0.5*(xyzh(:,keep) + xyzh(:,discard))
 treecache(:,keep)  = 0.5*(treecache(:,keep) + treecache(:,discard))
 vxyzu(:,keep) = 0.5*(vxyzu(:,keep) + vxyzu(:,discard))
 if (maxan==maxp) then
    vpred(:,keep) = 0.5*(vpred(:,keep) + vpred(:,discard))
    fxyzu(:,keep) = 0.5*(fxyzu(:,keep) + fxyzu(:,discard))
    fext(:,keep)  = 0.5*(fext(:,keep) + fext(:,discard))
 endif
 if (mhd) then
    Bevol(:,keep)  = 0.5*(Bevol(:,keep) + Bevol(:,discard))
    if (maxmhdan==maxp) then
       Bpred(:,keep)  = 0.5*(Bpred(:,keep) + Bpred(:,discard))
       dBevol(:,keep) = 0.5*(dBevol(:,keep) + dBevol(:,discard))
       divBsymm(keep) = factor*(divBsymm(keep) + divBsymm(discard))
    endif
    Bxyz(:,keep)   = 0.5*(Bxyz(:,keep) + Bxyz(:,discard))
    if (maxmhdni==maxp) then
       nden_nimhd(:,keep) = 0.5*(nden_nimhd(:,keep) + nden_nimhd(:,discard))
       eta_nimhd(:,keep)  = 0.5*(eta_nimhd(:,keep) + eta_nimhd(:,discard))
    endif
 endif
 if (do_radiation) then
    rad(:,keep) = 0.5*(rad(:,keep) + rad(:,discard))
    radpred(:,keep) = 0.5*(radpred(:,keep) + radpred(:,discard))
    radprop(:,keep) = 0.5*(radprop(:,keep) + radprop(:,discard))
    drad(:,keep) = 0.5*(drad(:,keep) + drad(:,discard))
 endif
 if (gr) then
    pxyzu(:,keep) = 0.5*(pxyzu(:,keep) + pxyzu(:,discard))
    if (maxgran==maxp) then
       ppred(:,keep) = 0.5*(ppred(:,keep) + ppred(:,discard))
    endif
    dens(keep) = 0.5*(dens(keep) + dens(discard))
 endif

 divcurlv(:,keep) = factor*(divcurlv(:,keep) + divcurlv(:,discard))
 if (ndivcurlB > 0) divcurlB(:,keep) = factor*(divcurlB(:,keep) + divcurlB(:,discard))
 if (maxdvdx ==maxp)  dvdx(:,keep) = factor*(dvdx(:,keep) + dvdx(:,discard))
 if (maxalpha ==maxp) alphaind(:,keep) = factor*(alphaind(:,keep) + alphaind(:,discard))
 if (maxgradh ==maxp) gradh(:,keep) = factor*(gradh(:,keep) + gradh(:,discard))
 rho(keep) = factor*(rho(keep) + rho(discard))
 if (maxphase ==maxp .and. (iphase(keep) /= iphase(discard))) make_warning = .true.
 if (maxgrav  ==maxp) poten(keep) = factor*(poten(keep) + poten(discard))
 if (maxlum   ==maxp) luminosity(keep) = factor*(luminosity(keep) + luminosity(discard))
 if (maxindan==maxp) then
    ibin(keep)       = min(ibin(keep), ibin(discard))
    ibin_old(keep)   = min(ibin_old(keep), ibin_old(discard))
    ibin_wake(keep)  = min(ibin_wake(keep), ibin_wake(discard))
    dt_in(keep)      = min(dt_in(keep), dt_in(discard))
    twas(keep)       = min(twas(keep), twas(discard))
 endif
 if (use_dust) then
    if (maxp_dustfrac==maxp) dustfrac(:,keep)  = 0.5*(dustfrac(:,keep) + dustfrac(:,discard))
    dustevol(:,keep)  = 0.5*(dustevol(:,keep) + dustevol(:,discard))
    if (maxdustan==maxp) then
       dustpred(:,keep)  = 0.5*(dustpred(:,keep) + dustpred(:,discard))
       ddustevol(:,keep) = 0.5*(ddustevol(:,keep) + ddustevol(:,discard))
       if (maxdusttypes > 0) tstop(:,keep) = 0.5*(tstop(:,keep) + tstop(:,discard))
    endif
    deltav(:,:,keep)  = 0.5*(deltav(:,:,keep) + deltav(:,:,discard))
    if (maxp_growth==maxp) then
       dustprop(:,keep) = 0.5*(dustprop(:,keep) + dustprop(:,discard))
       ddustprop(:,keep) = 0.5*(ddustprop(:,keep) + ddustprop(:,discard))
       dustgasprop(:,keep) = 0.5*(dustgasprop(:,keep) + dustgasprop(:,discard))
       Vrel_disp(keep) = 0.5*(Vrel_disp(keep) + Vrel_disp(discard))
       VrelVf(:,keep) = 0.5*(VrelVf(:,keep) + VrelVf(:,discard))
       dustproppred(:,keep) = 0.5*(dustproppred(:,keep) + dustproppred(:,discard))
       filfacpred(keep) = 0.5*(filfacpred(keep) + filfacpred(discard))
    endif
    fxyz_drag(:,keep) = 0.5*(fxyz_drag(:,keep) + fxyz_drag(:,discard))
    fxyz_dragold(:,keep) = 0.5*(fxyz_dragold(:,keep) + fxyz_dragold(:,discard))

 endif
 if (maxp_h2==maxp .or. maxp_krome==maxp) abundance(:,keep) = 0.5*(abundance(:,keep) + abundance(:,discard))
 eos_vars(:,keep) = 0.5*(eos_vars(:,keep) + eos_vars(:,discard))
 if (allocated(xspecies)) then
    ! negative mass fractions mean "not set", so only average if both particles are set
    if (any(xspecies(:,keep) < 0.)) then
       xspecies(:,keep) = xspecies(:,discard)
    elseif (all(xspecies(:,discard) >= 0.)) then
       xspecies(:,keep) = 0.5*(xspecies(:,keep) + xspecies(:,discard))
    endif
 endif
 if (store_dust_temperature) dust_temp(keep) = 0.5*(dust_temp(keep) + dust_temp(discard))
 if (do_nucleation) nucleation(:,keep) = 0.5*(nucleation(:,keep) + nucleation(:,discard))
 if (itau_alloc == 1) tau(keep) = 0.5*(tau(keep) + tau(discard))
 if (itauL_alloc == 1) tau_lucy(keep) = 0.5*(tau_lucy(keep) + tau_lucy(discard))

 if (use_krome) then
    T_gas_cool(keep)       = 0.5*(T_gas_cool(keep) + T_gas_cool(discard))
 endif
 ibelong(keep) = ibelong(keep)  ! not sure what to do here
 if (use_apr .and. (apr_level(keep) /= apr_level(discard))) make_warning = .true.

 if (make_warning) call fatal('combine_two_particles','particles incompatible for combining')

 ! kill the particle we've agreed to throw away
 call kill_particle(discard,npartoftype)

end subroutine combine_two_particles

!------------------------------------------------------------------
!+
!  copy per-particle state of Stamatellos cooling (allocated with icooling=9)
!+
!------------------------------------------------------------------
subroutine copy_stamatellos_stores(src,dst)
 integer, intent(in) :: src,dst

 if (allocated(ttherm_store)) then
    ttherm_store(dst) = ttherm_store(src)
    ueqi_store(dst)   = ueqi_store(src)
    tau_store(dst)    = tau_store(src)
    du_store(dst)     = du_store(src)
    gradP_cool(dst)   = gradP_cool(src)
    duSPH(dst)        = duSPH(src)
 endif
 if (allocated(xspecies)) xspecies(:,dst) = xspecies(:,src)

end subroutine copy_stamatellos_stores

!------------------------------------------------------------------
!+
! routine which reorders the particles according to an input list
!+
!------------------------------------------------------------------
subroutine reorder_particles(iorder,np)
 integer, intent(in) :: iorder(:)
 integer, intent(in) :: np

 integer :: isrc,nbuf
 real    :: xtemp(ipartbufsize)

 do i=1,np
    isrc = iorder(i)

    ! If particle has already been moved
    do while (isrc < i)
       isrc = iorder(isrc)
    enddo

    ! Swap particles around
    call fill_sendbuf(i,xtemp,nbuf)
    call copy_particle_all(isrc,i,.false.)
    call unfill_buffer(isrc,xtemp)

 enddo

end subroutine reorder_particles

!-----------------------------------------------------------------------
!+
!  routine to compactify the list of particles by removing dead
!  particles from the list
!  (could be openMP parallel if we sent in ndead)
!+
!-----------------------------------------------------------------------
subroutine shuffle_part(np)
 use io,  only:fatal
 use dim, only:mpi
 integer, intent(inout) :: np
 integer :: newpart

 do while (ideadhead /= 0)
    newpart = ideadhead
    if (newpart <= np) then
       if (.not.isdead(np)) then
          ! move particle to new position
          call copy_particle_all(np,newpart,.false.)
          ! move ibelong to new position
          if (mpi) ibelong(newpart) = ibelong(np)
          ! update deadhead
          ideadhead = ll(newpart)
       endif
       np = np - 1
    else
       ideadhead = ll(newpart)
    endif
    if (np < 0) call fatal('shuffle','npart < 0')
 enddo

end subroutine shuffle_part

integer function count_dead_particles()
 integer :: i

 i = ideadhead
 count_dead_particles = 0
 do while (i > 0)
    count_dead_particles = count_dead_particles + 1
    i = ll(i)
 enddo

end function count_dead_particles

!-----------------------------------------------------------------------
!+
!  routine to completely remove dead or accreted particles
!  uses the routines above for efficiency
!+
!-----------------------------------------------------------------------
subroutine delete_dead_or_accreted_particles(npart,npoftype)
 integer, intent(inout) :: npart,npoftype(:)
 integer :: i

 do i=1,npart
    if (isdead_or_accreted(xyzh(4,i))) call kill_particle(i,npoftype)
 enddo
 call shuffle_part(npart)

end subroutine delete_dead_or_accreted_particles

!----------------------------------------------------------------
!+
!   change the position and status of a dead particle
!
!+
!----------------------------------------------------------------
subroutine change_status_pos(npart,x,y,z,h,vx,vy,vz)
 integer, intent(in)  :: npart
 real,    intent (in) :: x,y,z,h
 real,    intent (in) :: vx,vy,vz
 integer  :: i,ix

 ix=0
 do i=1,npart
    if (isdead_or_accreted(xyzh(4,i))) then
       ix=i
       exit
    endif
 enddo

 xyzh(1,ix)=x
 xyzh(2,ix)=y
 xyzh(3,ix)=z
 xyzh(4,ix)=h
 vxyzu(1,ix)=vx
 vxyzu(2,ix)=vy
 vxyzu(3,ix)=vz

end subroutine change_status_pos

!----------------------------------------------------------------
!+
!  pack particle information into a contiguous buffer
!  to send to another processor
!+
!----------------------------------------------------------------
subroutine fill_sendbuf(i,xtemp,nbuf)
 use io,       only:fatal
 use mpiutils, only:fill_buffer
 integer, intent(in)  :: i
 real,    intent(out) :: xtemp(ipartbufsize)
 integer, intent(out) :: nbuf
!
!--package particle information into one simple wrapper
!
 nbuf = 0
!--NB: could use MPI_PACK here...
 if (i > 0) then
    call fill_buffer(xtemp,xyzh(:,i),nbuf)
    call fill_buffer(xtemp,vxyzu(:,i),nbuf)
    call fill_buffer(xtemp,vpred(:,i),nbuf)
    if (gr) then
       call fill_buffer(xtemp,pxyzu(:,i),nbuf)
       call fill_buffer(xtemp,ppred(:,i),nbuf)
       call fill_buffer(xtemp,dens(i),nbuf)
       call fill_buffer(xtemp,agr(:,i),nbuf)
       call fill_buffer(xtemp,fgr(:,i),nbuf)
    endif
    call fill_buffer(xtemp,fxyzu(:,i),nbuf)
    call fill_buffer(xtemp,fext(:,i),nbuf)
    !--derived quantities are also sent: with individual timesteps an
    !  inactive particle keeps them until it is next active
    call fill_buffer(xtemp,divcurlv(:,i),nbuf)
    if (ndivcurlB > 0) call fill_buffer(xtemp,divcurlB(:,i),nbuf)
    if (maxdvdx==maxp) call fill_buffer(xtemp,dvdx(:,i),nbuf)
    if (maxlum==maxp)  call fill_buffer(xtemp,luminosity(i),nbuf)
    if (maxalpha==maxp) then
       call fill_buffer(xtemp,alphaind(:,i),nbuf)
    endif
    if (maxgradh==maxp) then
       call fill_buffer(xtemp,gradh(:,i),nbuf)
    endif
    call fill_buffer(xtemp,rho(i),nbuf)
    if (mhd) then
       call fill_buffer(xtemp,Bevol(:,i),nbuf)
       call fill_buffer(xtemp,Bpred(:,i),nbuf)
       if (maxmhdan==maxp) call fill_buffer(xtemp,dBevol(:,i),nbuf)
       if (maxmhdni==maxp) call fill_buffer(xtemp,eta_nimhd(:,i),nbuf)
       call fill_buffer(xtemp,Bxyz(:,i),nbuf)
       if (maxmhdni==maxp) call fill_buffer(xtemp,nden_nimhd(:,i),nbuf)
    endif
    if (do_radiation) then
       call fill_buffer(xtemp,rad(:,i),nbuf)
       call fill_buffer(xtemp,radpred(:,i),nbuf)
       call fill_buffer(xtemp,drad(:,i),nbuf)
       call fill_buffer(xtemp,radprop(:,i),nbuf)
    endif
    if (maxphase==maxp) then
       call fill_buffer(xtemp,iphase(i),nbuf)
    endif
    if (use_dust) then
       call fill_buffer(xtemp, dustfrac(:,i),nbuf)
       call fill_buffer(xtemp, dustevol(:,i),nbuf)
       call fill_buffer(xtemp, dustpred(:,i),nbuf)
       if (maxdustan==maxp) then
          call fill_buffer(xtemp, ddustevol(:,i),nbuf)
          if (maxdusttypes > 0) call fill_buffer(xtemp, tstop(:,i),nbuf)
       endif
       call fill_buffer(xtemp, reshape(deltav(:,:,i),(/size(deltav(:,:,i))/)),nbuf)
       if (use_dustgrowth) then
          call fill_buffer(xtemp, dustprop(:,i),nbuf)
          call fill_buffer(xtemp, dustproppred(:,i),nbuf)
          call fill_buffer(xtemp, dustgasprop(:,i),nbuf)
          call fill_buffer(xtemp, Vrel_disp(i),nbuf)
          call fill_buffer(xtemp, ddustprop(:,i),nbuf)
          call fill_buffer(xtemp, VrelVf(:,i),nbuf)
          call fill_buffer(xtemp, filfacpred(i),nbuf)
       endif
       call fill_buffer(xtemp,fxyz_drag(:,i),nbuf)
       call fill_buffer(xtemp,fxyz_dragold(:,i),nbuf)
    endif
    if (maxp_h2==maxp .or. maxp_krome==maxp) then
       call fill_buffer(xtemp, abundance(:,i),nbuf)
    endif
    call fill_buffer(xtemp, eos_vars(:,i),nbuf)
    if (use_krome) call fill_buffer(xtemp, T_gas_cool(i),nbuf)
    if (allocated(ttherm_store)) then
       !--per-particle state of the Stamatellos cooling (icooling=9)
       call fill_buffer(xtemp, ttherm_store(i),nbuf)
       call fill_buffer(xtemp, ueqi_store(i),nbuf)
       call fill_buffer(xtemp, tau_store(i),nbuf)
       call fill_buffer(xtemp, du_store(i),nbuf)
       call fill_buffer(xtemp, gradP_cool(i),nbuf)
       call fill_buffer(xtemp, duSPH(i),nbuf)
    endif
    if (allocated(xspecies)) call fill_buffer(xtemp, xspecies(:,i),nbuf)
    if (store_dust_temperature) then
       call fill_buffer(xtemp, dust_temp(i),nbuf)
    endif
    if (do_nucleation) then
       call fill_buffer(xtemp, nucleation(:,i),nbuf)
    endif
    if (itau_alloc == 1)  call fill_buffer(xtemp, tau(i),nbuf)
    if (itauL_alloc == 1) call fill_buffer(xtemp, tau_lucy(i),nbuf)

    if (maxgrav==maxp) then
       call fill_buffer(xtemp, poten(i),nbuf)
    endif
    if (ind_timesteps) then
       call fill_buffer(xtemp,ibin(i),nbuf)
       call fill_buffer(xtemp,ibin_old(i),nbuf)
       call fill_buffer(xtemp,ibin_wake(i),nbuf)
       call fill_buffer(xtemp,dt_in(i),nbuf)
       call fill_buffer(xtemp,twas(i),nbuf)
    endif
    call fill_buffer(xtemp,iorig(i),nbuf)
    if (size(iseed_sink) > 0) call fill_buffer(xtemp,iseed_sink(i),nbuf)
    if (use_apr) call fill_buffer(xtemp,apr_level(i),nbuf)
    if (use_dem) then
       call fill_buffer(xtemp,spinxyz(:,i),nbuf)
       call fill_buffer(xtemp,spinpred(:,i),nbuf)
       call fill_buffer(xtemp,dspindt(:,i),nbuf)
    endif
 endif
 if (nbuf > ipartbufsize) call fatal('fill_sendbuf','error: send buffer size overflow',var='nbuf',ival=nbuf)

end subroutine fill_sendbuf

!----------------------------------------------------------------
!+
!  unpack particle information from the send buffer
!  after receiving from another processor
!+
!----------------------------------------------------------------
subroutine unfill_buffer(ipart,xbuf)
 use mpiutils, only:unfill_buf
 integer, intent(in) :: ipart
 real,    intent(in) :: xbuf(ipartbufsize)
 integer :: j

 j = 0
 xyzh(:,ipart)          = unfill_buf(xbuf,j,4)
 vxyzu(:,ipart)         = unfill_buf(xbuf,j,maxvxyzu)
 vpred(:,ipart)         = unfill_buf(xbuf,j,maxvxyzu)
 if (gr) then
    pxyzu(:,ipart)       = unfill_buf(xbuf,j,maxvxyzu)
    ppred(:,ipart)       = unfill_buf(xbuf,j,maxvxyzu)
    dens(ipart)          = unfill_buf(xbuf,j)
    agr(:,ipart)         = unfill_buf(xbuf,j,3)
    fgr(:,ipart)         = unfill_buf(xbuf,j,3)
 endif
 fxyzu(:,ipart)         = unfill_buf(xbuf,j,maxvxyzu)
 fext(:,ipart)          = unfill_buf(xbuf,j,3)
 divcurlv(:,ipart)      = real(unfill_buf(xbuf,j,size(divcurlv,1)),kind=kind(divcurlv))
 if (ndivcurlB > 0) divcurlB(:,ipart) = real(unfill_buf(xbuf,j,size(divcurlB,1)),kind=kind(divcurlB))
 if (maxdvdx==maxp) dvdx(:,ipart) = real(unfill_buf(xbuf,j,size(dvdx,1)),kind=kind(dvdx))
 if (maxlum==maxp)  luminosity(ipart) = real(unfill_buf(xbuf,j),kind=kind(luminosity))
 if (maxalpha==maxp) then
    alphaind(:,ipart)   = real(unfill_buf(xbuf,j,nalpha),kind(alphaind))
 endif
 if (maxgradh==maxp) then
    gradh(:,ipart)      = real(unfill_buf(xbuf,j,ngradh),kind(gradh))
 endif
 rho(ipart)             = unfill_buf(xbuf,j)
 if (mhd) then
    Bevol(:,ipart)      = real(unfill_buf(xbuf,j,maxBevol),kind=kind(Bevol))
    Bpred(:,ipart)      = real(unfill_buf(xbuf,j,maxBevol),kind=kind(Bevol))
    if (maxmhdan==maxp) dBevol(:,ipart) = real(unfill_buf(xbuf,j,size(dBevol,1)),kind=kind(dBevol))
    if (maxmhdni==maxp) eta_nimhd(:,ipart) = unfill_buf(xbuf,j,size(eta_nimhd,1))
    Bxyz(:,ipart) = real(unfill_buf(xbuf,j,3),kind=kind(Bxyz))
    if (maxmhdni==maxp) nden_nimhd(:,ipart) = unfill_buf(xbuf,j,size(nden_nimhd,1))
 endif
 if (do_radiation) then
    rad(:,ipart)     = real(unfill_buf(xbuf,j,maxirad))
    radpred(:,ipart) = real(unfill_buf(xbuf,j,maxirad))
    drad(:,ipart)    = real(unfill_buf(xbuf,j,maxirad))
    radprop(:,ipart) = real(unfill_buf(xbuf,j,maxradprop))
 endif
 if (maxphase==maxp) then
    iphase(ipart)       = nint(unfill_buf(xbuf,j),kind=1)
 endif
 if (use_dust) then
    dustfrac(:,ipart)   = unfill_buf(xbuf,j,maxdusttypes)
    dustevol(:,ipart)   = unfill_buf(xbuf,j,maxdustsmall)
    dustpred(:,ipart)   = unfill_buf(xbuf,j,maxdustsmall)
    if (maxdustan==maxp) then
       ddustevol(:,ipart) = unfill_buf(xbuf,j,size(ddustevol,1))
       if (maxdusttypes > 0) tstop(:,ipart) = unfill_buf(xbuf,j,size(tstop,1))
    endif
    deltav(:,:,ipart) = reshape(unfill_buf(xbuf,j,size(deltav(:,:,ipart))),shape(deltav(:,:,ipart)))
    if (use_dustgrowth) then
       dustprop(:,ipart)       = unfill_buf(xbuf,j,2)
       dustproppred(:,ipart)   = unfill_buf(xbuf,j,2)
       dustgasprop(:,ipart)    = unfill_buf(xbuf,j,4)
       Vrel_disp(ipart)        = unfill_buf(xbuf,j)
       ddustprop(:,ipart)      = unfill_buf(xbuf,j,size(ddustprop,1))
       VrelVf(:,ipart)         = unfill_buf(xbuf,j,size(VrelVf,1))
       filfacpred(ipart)       = unfill_buf(xbuf,j)
    endif
    fxyz_drag(:,ipart)   = unfill_buf(xbuf,j,3)
    fxyz_dragold(:,ipart)   = unfill_buf(xbuf,j,3)
 endif
 if (maxp_h2==maxp .or. maxp_krome==maxp) then
    abundance(:,ipart)  = unfill_buf(xbuf,j,size(abundance,1))
 endif
 eos_vars(:,ipart) = unfill_buf(xbuf,j,maxeosvars)
 if (use_krome) T_gas_cool(ipart) = unfill_buf(xbuf,j)
 if (allocated(ttherm_store)) then
    ttherm_store(ipart) = unfill_buf(xbuf,j)
    ueqi_store(ipart)   = unfill_buf(xbuf,j)
    tau_store(ipart)    = unfill_buf(xbuf,j)
    du_store(ipart)     = unfill_buf(xbuf,j)
    gradP_cool(ipart)   = unfill_buf(xbuf,j)
    duSPH(ipart)        = unfill_buf(xbuf,j)
 endif
 if (allocated(xspecies)) xspecies(:,ipart) = unfill_buf(xbuf,j,size(xspecies,1))
 if (store_dust_temperature) then
    dust_temp(ipart)    = unfill_buf(xbuf,j)
 endif
 if (do_nucleation) then
    nucleation(:,ipart) = unfill_buf(xbuf,j,n_nucleation)
 endif
 if (itau_alloc == 1)  tau(ipart) = unfill_buf(xbuf,j)
 if (itauL_alloc == 1) tau_lucy(ipart) = unfill_buf(xbuf,j)
 if (maxgrav==maxp) then
    poten(ipart)        = real(unfill_buf(xbuf,j),kind=kind(poten))
 endif
 if (ind_timesteps) then
    ibin(ipart)         = nint(unfill_buf(xbuf,j),kind=1)
    ibin_old(ipart)     = nint(unfill_buf(xbuf,j),kind=1)
    ibin_wake(ipart)    = nint(unfill_buf(xbuf,j),kind=1)
    dt_in(ipart)        = real(unfill_buf(xbuf,j),kind=kind(dt_in))
    twas(ipart)         = unfill_buf(xbuf,j)
 endif
 iorig(ipart)           = nint(unfill_buf(xbuf,j),kind=8)
 if (size(iseed_sink) > 0) iseed_sink(ipart) = nint(unfill_buf(xbuf,j),kind=8)
 if (use_apr) apr_level(ipart) = nint(unfill_buf(xbuf,j),kind=kind(apr_level))
 if (use_dem) then
    spinxyz(:,ipart)  = unfill_buf(xbuf,j,3)
    spinpred(:,ipart) = unfill_buf(xbuf,j,3)
    dspindt(:,ipart)  = unfill_buf(xbuf,j,3)
 endif

!--just to be on the safe side, set other things to zero
 if (mhd) then
    divBsymm(ipart) = 0.
 endif

end subroutine unfill_buffer

!----------------------------------------------------------------
!+
!  Delete particles outside of a defined box
!+
!----------------------------------------------------------------
subroutine delete_particles_outside_box(xmin, xmax, ymin, ymax, zmin, zmax)
 real, intent(in) :: xmin, xmax, ymin, ymax, zmin, zmax

 integer :: i
 real :: x, y, z, h

 do i=1,npart
    x = xyzh(1,i)
    y = xyzh(2,i)
    z = xyzh(3,i)
    h = xyzh(4,i)
    if (x  <  xmin .or. x  >  xmax .or. y  <  ymin .or. y  >  ymax .or. z  <  zmin .or. z  >  zmax) then
       xyzh(4,i) = -abs(h)
    endif
 enddo
end subroutine delete_particles_outside_box

!----------------------------------------------------------------
!+
!  Delete particles outside (or inside) of a defined sphere
!+
!----------------------------------------------------------------
subroutine delete_particles_outside_sphere(center,radius,np,revert,mytype)
 use io, only:fatal
 real,    intent(in)    :: center(3), radius
 integer, intent(inout) :: np
 logical, intent(in), optional :: revert
 integer, intent(in), optional :: mytype

 integer :: i
 real    :: r(3), radius_squared
 logical :: use_revert

 if (present(revert)) then
    use_revert = revert
 else
    use_revert = .false.
 endif

 radius_squared = radius**2

 if (present(mytype)) then
    do i=1,np
       r = xyzh(1:3,i) - center
       if (use_revert) then
          if (dot_product(r,r) < radius_squared .and. iamtype(iphase(i)) == mytype) call kill_particle(i,npartoftype)
       else
          if (dot_product(r,r) > radius_squared .and. iamtype(iphase(i)) == mytype) call kill_particle(i,npartoftype)
       endif
    enddo
 else
    do i=1,np
       r = xyzh(1:3,i) - center
       if (use_revert) then
          if (dot_product(r,r) < radius_squared) call kill_particle(i,npartoftype)
       else
          if (dot_product(r,r) > radius_squared) call kill_particle(i,npartoftype)
       endif
    enddo
 endif
 call shuffle_part(np)
 if (np /= sum(npartoftype)) call fatal('del_part_outside_sphere','particles not conserved')

end subroutine delete_particles_outside_sphere

!----------------------------------------------------------------
!+
!  Delete particles outside of a defined cylinder
!+
!----------------------------------------------------------------
subroutine delete_particles_outside_cylinder(center,radius,zmax,npoftype)
 use io, only:fatal
 real, intent(in) :: center(3),radius,zmax
 integer :: i,npoftype(:)
 real :: x,y,z,rcyl

 do i=1,npart
    x = xyzh(1,i)
    y = xyzh(2,i)
    z = xyzh(3,i)
    rcyl=sqrt((x-center(1))**2 + (y-center(2))**2)
    if (rcyl > radius .or. abs(z) > zmax) call kill_particle(i,npoftype)
 enddo
 call shuffle_part(npart)
 if (npart /= sum(npartoftype)) call fatal('del_part_outside_sphere','particles not conserved')

end subroutine delete_particles_outside_cylinder

!----------------------------------------------------------------
!+
!  Delete particles inside of a defined cylinder
!+
!----------------------------------------------------------------
subroutine delete_particles_inside_cylinder(center, radius, zmax)
 real, intent(in) :: center(3), radius, zmax
 integer :: i
 real :: x, y, z, rcyl

 do i=1,npart
    x = xyzh(1,i)
    y = xyzh(2,i)
    z = xyzh(3,i)
    rcyl=sqrt((x-center(1))**2 + (y-center(2))**2)
    if (rcyl < radius .and. abs(z) < zmax) call kill_particle(i,npartoftype)
 enddo
 call shuffle_part(npart)
end subroutine delete_particles_inside_cylinder

!----------------------------------------------------------------
!+
!  Delete particles within radius
!+
!----------------------------------------------------------------
subroutine delete_dead_particles_inside_radius(center,radius,np)
 use io, only:fatal
 real,    intent(in)    :: center(3), radius
 integer, intent(inout) :: np
 integer :: i
 real :: r(3), radius_squared

 radius_squared = radius**2
 do i=1,npart
    if (isdead_or_accreted(xyzh(4,i))) then
       r = xyzh(1:3,i) - center
       if (dot_product(r,r) > radius_squared) call kill_particle(i,npartoftype)
    endif
 enddo
 call shuffle_part(np)
 if (np /= sum(npartoftype)) call fatal('del_dead_part_inside_sphere','particles not conserved')

end subroutine delete_dead_particles_inside_radius

!----------------------------------------------------------------
!+
!  Delete particles within radius
!+
!----------------------------------------------------------------
subroutine delete_particles_inside_radius(center,radius,npart,npoftype)
 real,    intent(in)    :: center(3), radius
 integer, intent(inout) :: npart,npoftype(:)
 integer :: i
 real :: x,y,z,r

 do i=1,npart
    x = xyzh(1,i)
    y = xyzh(2,i)
    z = xyzh(3,i)
    r=sqrt((x-center(1))**2+(y-center(2))**2+(z-center(3))**2)
    if (r < radius) call kill_particle(i,npoftype)
 enddo
 call shuffle_part(npart)

end subroutine delete_particles_inside_radius

!----------------------------------------------------------------
!+
!  Delete particles with large ratio of h/r
!+
!----------------------------------------------------------------
subroutine delete_particles_with_large_h(center,npart,h_on_r_min,rho_max,rmax)
 real,    intent(in)    :: center(3),h_on_r_min,rho_max,rmax
 integer, intent(inout) :: npart
 integer :: i
 real :: r,pmass,rho_part,h_on_r

 do i=1,npart
    r = sqrt(dot_product(xyzh(1:3,i)-center,xyzh(1:3,i)-center))
    pmass = massoftype(iamtype(iphase(i)))
    rho_part = rhoh(xyzh(4,i),pmass)
    h_on_r = xyzh(4,i)/r
    if (r > rmax .and. rho_part < rho_max .and. h_on_r > h_on_r_min) then
       call kill_particle(i,npartoftype)
    endif
 enddo
 call shuffle_part(npart)

end subroutine delete_particles_with_large_h

!----------------------------------------------------------------
 !+
 ! Accrete particles outside a given radius
 !+
 !----------------------------------------------------------------
subroutine accrete_particles_outside_sphere(radius)
 real, intent(in) :: radius
 integer :: i
 real :: r2
 !
 ! accrete particles outside some outer radius
 !
 !$omp parallel default(none) &
 !$omp shared(npart,xyzh,radius) &
 !$omp private(i,r2)
 !$omp do
 do i=1,npart
    r2 = xyzh(1,i)**2 + xyzh(2,i)**2 + xyzh(3,i)**2
    if (r2 > radius**2) xyzh(4,i) = -abs(xyzh(4,i))
 enddo
 !$omp enddo
 !$omp end parallel

end subroutine accrete_particles_outside_sphere

subroutine update_npartoftypetot
 use mpiutils, only:reduceall_mpi

 npartoftypetot = reduceall_mpi('+',npartoftype)

end subroutine update_npartoftypetot

end module part
