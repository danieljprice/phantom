!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module ptmass_wind
!
! Winds from sink particles: any sink particle with a mass loss rate
! emits a wind, injected as shells of particles. The wind of each sink
! is set by the sink properties (mass loss rate, velocity, temperature,
! injection radius, pulsation, jets, magnetic field), so there are no
! runtime options.
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: allocutils, dim, dust_formation, eos, infile_utils,
!   injectutils, io, mpiutils, options, orbits, part, partinject, physcon,
!   ptmass_radiation, timestep, units, vectorutils, wind
!
 use dim, only:isothermal,mhd,maxptmass

 implicit none

 public :: init_ptmass_wind,inject_winds,set_wind_resolution,get_wind_type
 public :: stop_if_old_wind_options

 private

 ! number of shells of boundary particles emitted by each sink
 integer, parameter, public :: iboundary_spheres = 5
 ! fewest particles per shell for the wind to be resolved azimuthally (icosahedron)
 integer, parameter :: min_particles_per_shell = 12

 integer :: nfill_domain(maxptmass) = 0  ! number of background shells of each sink
 real    :: vinject(maxptmass) = 0.      ! injection velocity of each sink (code units)

 character(len=*), parameter :: label = 'ptmass_wind'

contains

!-----------------------------------------------------------------------
!+
!  wind type of a sink: trans-sonic (1) if no wind velocity is given,
!  in which case the velocity is found from the 1D wind solution
!+
!-----------------------------------------------------------------------
integer function get_wind_type(xyzmh_ptmassi) result(wind_type)
 use part, only:ivwind
 real, intent(in) :: xyzmh_ptmassi(:)

 wind_type = 0
 if (xyzmh_ptmassi(ivwind) <= 0.) wind_type = 1

end function get_wind_type

!-----------------------------------------------------------------------
!+
!  whether the wind of a sink pulsates
!+
!-----------------------------------------------------------------------
logical function is_pulsating(xyzmh_ptmassi)
 use part, only:iPpuls,ivpuls
 real, intent(in) :: xyzmh_ptmassi(:)

 is_pulsating = xyzmh_ptmassi(iPpuls) > 0. .and. xyzmh_ptmassi(ivpuls) > 0.

end function is_pulsating

!-----------------------------------------------------------------------
!+
!  temperature of an isothermal wind, set by polyk
!+
!-----------------------------------------------------------------------
real function get_isothermal_temperature() result(temperature)
 use physcon, only:mass_proton_cgs,kboltz
 use eos,     only:gmw,polyk
 use units,   only:unit_velocity

 temperature = real(polyk * mass_proton_cgs/kboltz * unit_velocity**2*gmw)

end function get_isothermal_temperature

!-----------------------------------------------------------------------
!+
!  Initialise the winds from all sinks with a mass loss rate,
!  computing the 1D wind profile of each sink
!+
!-----------------------------------------------------------------------
subroutine init_ptmass_wind(ierr)
 use options,     only:ieos
 use io,          only:fatal,warning
 use orbits,      only:get_eccentricity_vector,get_orbital_period
 use wind,        only:wind_params,get_params_from_sink,solve_wind
 use physcon,     only:km
 use units,       only:unit_velocity,get_nearest_unit
 use part,        only:xyzmh_ptmass,vxyz_ptmass,imloss,iTwind,nptmass,iwshell,&
                       massoftype,igas,iboundary,use_winds,sinks_have_winds,iseed_sink
 use dim,         only:maxp
 use allocutils,  only:allocate_array
 integer, intent(out) :: ierr
 integer :: isink
 real :: time_between_spheres,d_part
 real :: tcross,rsonic,tsonic,tfill,tboundary,mu,wind_temperature
 real :: dx(3),dv(3),ecc(3)
 type(wind_params) :: params

 ierr = 0
 use_winds = sinks_have_winds(nptmass,xyzmh_ptmass)
 if (.not.use_winds) return

 ! particles record the sink that emitted them (memory may have been
 ! allocated before the winds were set, e.g. in phantomsetup or the tests)
 if (size(iseed_sink) < maxp) then
    if (allocated(iseed_sink)) deallocate(iseed_sink)
    call allocate_array('iseed_sink',iseed_sink,maxp)
    iseed_sink = 0
 endif

 wind_temperature = 0.
 if (isothermal) wind_temperature = get_isothermal_temperature()

 ! the particle mass is set in the setup and is never changed here
 massoftype(iboundary) = massoftype(igas)
 nfill_domain = 0
 vinject = 0.

 write(*,'(/,70("-"))')
 do isink = 1, nptmass
    if (xyzmh_ptmass(imloss,isink) <= 0.) cycle
    if ((ieos == 6 .or. ieos == 13) .and. is_pulsating(xyzmh_ptmass(:,isink))) &
       call fatal(label,'cannot use a locally isothermal ieos (6 or 13) with pulsation')
    rsonic = 0.; tsonic = 0.; tboundary = 0.; tcross = 0.; tfill = 0.

    call get_params_from_sink(xyzmh_ptmass(:,isink),get_wind_type(xyzmh_ptmass(:,isink)),params)
    ! isothermal: the wind is at the input temperature set by polyk, not Teff
    if (isothermal) params%Twind = wind_temperature
    if (.not.is_pulsating(xyzmh_ptmass(:,isink))) &
       call solve_wind(xyzmh_ptmass(:,isink),get_wind_type(xyzmh_ptmass(:,isink)),params,rsonic,tsonic)

    ! the injection velocity of a trans-sonic wind is found from the 1D solution
    ! and is not stored on the sink, so that it is solved for again on a restart
    vinject(isink) = real(params%vwind/unit_velocity)
    if (xyzmh_ptmass(iTwind,isink) <= 0.) xyzmh_ptmass(iTwind,isink) = params%Twind

    call init_sink_resolution(isink,time_between_spheres,d_part)

    ! number of background shells laid down when the sink starts emitting
    ! (stored by the setup as minus the shell counter)
    nfill_domain(isink) = max(0,-nint(xyzmh_ptmass(iwshell,isink)))

    ! compute 1D wind profile to get tcross & save 1D profile
    if (.not.is_pulsating(xyzmh_ptmass(:,isink)) .or. nfill_domain(isink) > 0) then
       call set_1D_wind_profile(params,isink,time_between_spheres,tboundary,tcross,tfill)
    endif
    call logging(params,isink,time_between_spheres,d_part,rsonic,tsonic,tboundary,tcross,tfill)
 enddo
 if (count(nfill_domain(1:nptmass) > 0) > 1) call warning(label,&
    'background shells of several sinks may overlap: reduce rfill if so')
 call check_memory_for_winds(xyzmh_ptmass,nptmass)

 if (nptmass == 2) then
    ! period from the relative position and velocity, valid at any orbital phase
    dx  = xyzmh_ptmass(1:3,2)-xyzmh_ptmass(1:3,1)
    dv  = vxyz_ptmass(1:3,2)-vxyz_ptmass(1:3,1)
    mu  = xyzmh_ptmass(4,1)+xyzmh_ptmass(4,2)   ! G*(m1+m2) in code units
    ecc = get_eccentricity_vector(xyzmh_ptmass,vxyz_ptmass,1,2)
    print *,'eccentricity                 = ',sqrt(sum(ecc(1:3)**2))
    print *,'orbital period               = ',trim(get_nearest_unit(get_orbital_period(mu,dx,dv),'time'))
    print *,'orbital speed sink 1 (km/s)  = ',sqrt(dot_product(vxyz_ptmass(1:3,1),vxyz_ptmass(1:3,1)))*unit_velocity/km
    print *,'orbital speed sink 2 (km/s)  = ',sqrt(dot_product(vxyz_ptmass(1:3,2),vxyz_ptmass(1:3,2)))*unit_velocity/km
 endif

end subroutine init_ptmass_wind

!-----------------------------------------------------------------------
!+
!  stop if there is no memory for the particles emitted when the winds
!  start (boundary and background shells), since memory cannot be
!  increased once the particles are allocated
!+
!-----------------------------------------------------------------------
subroutine check_memory_for_winds(xyzmh_ptmass,nptmass)
 use io,   only:fatal,error,nprocs
 use dim,  only:maxp
 use part, only:npart,imloss,ieject,iwshell
 real,    intent(in) :: xyzmh_ptmass(:,:)
 integer, intent(in) :: nptmass
 integer :: isink,nshells
 integer(kind=8) :: nneeded

 nneeded = npart
 do isink=1,nptmass
    if (xyzmh_ptmass(imloss,isink) <= 0. .or. nint(xyzmh_ptmass(iwshell,isink)) > 0) cycle
    ! the shells are shared between the MPI tasks (see emit_shells)
    nshells = (iboundary_spheres + nfill_domain(isink) + nprocs - 1)/nprocs
    nneeded = nneeded + nshells*nint(xyzmh_ptmass(ieject,isink),kind=8)
 enddo
 if (nneeded >= maxp) then
    call error(label,'not enough memory for the wind particles',var='maxp',ival=maxp)
    call fatal(label,'rerun with --maxp=N where N is larger than the number of particles expected')
 endif

end subroutine check_memory_for_winds

!-----------------------------------------------------------------------
!+
!  number of particles per shell (not rounded) needed for the shell
!  spacing to be wind_shell_spacing times the particle spacing on the
!  shell, for a wind injected with velocity vwind
!+
!-----------------------------------------------------------------------
real function get_particles_per_shell(xyzmh_ptmassi,pmass,vwind) result(res)
 use physcon, only:pi
 use part,    only:iReff,imloss
 use wind,    only:wind_shell_spacing
 real, intent(in) :: xyzmh_ptmassi(:),pmass,vwind

 ! sqrt(4 pi) factor from the neighbour distance on Fibonacci spheres
 res = (sqrt(4.*pi)*wind_shell_spacing*xyzmh_ptmassi(iReff)*xyzmh_ptmassi(imloss)/&
       (vwind*pmass))**(2./3.)

end function get_particles_per_shell

!-----------------------------------------------------------------------
!+
!  set the number of particles per shell of each wind-emitting sink
!  from the particle mass (called from the setup), printing the
!  resolution so that the choice of particle mass can be checked.
!  If rfill > 0, the number of background shells that fill the domain
!  out to rfill when the sink starts emitting is also set
!+
!-----------------------------------------------------------------------
subroutine set_wind_resolution(xyzmh_ptmass,nptmass,pmass,gamma,rfill)
 use physcon, only:solarm
 use units,   only:umass,udist,unit_velocity
 use part,    only:imloss,ivwind,ieject,iwshell
 use wind,    only:wind_params,get_wind_solution,wind_shell_spacing
 real,    intent(inout) :: xyzmh_ptmass(:,:)
 real,    intent(in)    :: pmass,gamma,rfill
 integer, intent(in)    :: nptmass
 type(wind_params) :: params
 real :: xyzmh(size(xyzmh_ptmass,1)),rsonic,res,dshell
 integer :: isink,nshell

 print "(/,a,es10.3,a)",' particle mass = ',pmass*umass/solarm,' Msun'
 do isink=1,nptmass
    if (xyzmh_ptmass(imloss,isink) <= 0.) cycle
    call get_wind_solution(xyzmh_ptmass(:,isink),get_wind_type(xyzmh_ptmass(:,isink)),xyzmh,params,rsonic)
    res    = get_particles_per_shell(xyzmh,pmass,xyzmh(ivwind))
    nshell = max(1,nint(res))
    xyzmh_ptmass(ieject,isink) = nshell
    print "(a,i2,a,i8,a,f6.3)",' sink ',isink,': particles per shell = ',nshell,&
          ', shell spacing / particle spacing = ',wind_shell_spacing*(nshell/res)**1.5
    call check_particles_per_shell(nshell)
    call check_wind_unbound(isink,params,gamma)
    if (get_wind_type(xyzmh_ptmass(:,isink)) == 1) then
       ! distance between shells at injection is v*dt = v*m*N/Mdot
       dshell = real(params%vwind/unit_velocity)*pmass*nshell/xyzmh(imloss)
       print "(a,f8.2)",'         shells between injection radius and sonic point = ',&
             (rsonic-params%Rinject)/udist/dshell
    endif
    ! stored as minus the shell counter until the sink starts emitting
    xyzmh_ptmass(iwshell,isink) = -get_nfill(xyzmh_ptmass(:,isink),isink,rfill,pmass*nshell/xyzmh_ptmass(imloss,isink))
 enddo
 print "(a)"

end subroutine set_wind_resolution

!-----------------------------------------------------------------------
!+
!  warn if the particle mass is too large for the wind to be resolved
!  azimuthally, i.e. if there are too few particles per shell
!+
!-----------------------------------------------------------------------
subroutine check_particles_per_shell(nshell)
 use io, only:warning
 integer, intent(in) :: nshell

 if (nshell < min_particles_per_shell) call warning(label,'too few particles per shell to resolve the wind: '//&
    'decrease the particle mass',var='particles per shell',ival=nshell)

end subroutine check_particles_per_shell

!-----------------------------------------------------------------------
!+
!  warn if an adiabatic wind is bound, i.e. if the Bernoulli constant
!  v^2/2 + c_s^2/(gamma-1) - GM(1-alpha)/r is negative at injection.
!  Skipped when cooling, dust or Eddington-factor radiation pressure
!  can change the energy of the wind, since these can unbind it
!+
!-----------------------------------------------------------------------
subroutine check_wind_unbound(isink,params,gamma)
 use io,               only:warning
 use physcon,          only:gg,Rg,km
 use eos,              only:gmw
 use options,          only:icooling
 use dust_formation,   only:idust_opacity
 use ptmass_radiation, only:isink_radiation
 use wind,             only:wind_params
 integer,           intent(in) :: isink
 type(wind_params), intent(in) :: params
 real,              intent(in) :: gamma
 real :: alpha,vesc,bernoulli
 character(len=120) :: msg

 if (gamma <= 1.0001 .or. icooling > 0 .or. idust_opacity > 0 .or. isink_radiation > 1) return

 ! the 1D wind integration ignores the sink alpha unless isink_radiation = 1
 alpha = 0.
 if (isink_radiation == 1) alpha = params%alpha_rad
 vesc      = sqrt(2.*gg*params%Mstar*max(1.-alpha,0.)/params%Rinject)
 bernoulli = 0.5*params%vwind**2 + gamma*Rg*params%Twind/(gmw*(gamma-1.)) - 0.5*vesc**2
 if (bernoulli < 0.) then
    write(msg,"(a,i0,a,f0.1,a,f0.1,a)") 'wind from sink ',isink,' is bound (v_wind = ',params%vwind/km,&
         ' km/s, v_esc = ',vesc/km,' km/s): increase the wind velocity or alpha'
    call warning(label,trim(msg))
 endif

end subroutine check_wind_unbound

!-----------------------------------------------------------------------
!+
!  set the number of particles per shell for a wind-emitting sink,
!  unless already set (by the setup, or in the dump file).
!  The mass loss rate and particle mass are inputs and are not changed:
!  rounding to an integer number of particles per shell instead changes
!  the spacing between shells slightly
!+
!-----------------------------------------------------------------------
subroutine init_sink_resolution(isink,time_between_spheres,d_part)
 use io,          only:fatal
 use timestep,    only:tmax
 use part,        only:xyzmh_ptmass,massoftype,igas,imloss,ieject
 use injectutils, only:get_neighb_distance
 integer, intent(in)  :: isink
 real,    intent(out) :: time_between_spheres,d_part
 real :: res

 if (xyzmh_ptmass(ieject,isink) < 1.) then
    res = get_particles_per_shell(xyzmh_ptmass(:,isink),massoftype(igas),vinject(isink))
    xyzmh_ptmass(ieject,isink) = max(1,nint(res))
 endif
 d_part = get_neighb_distance(nint(xyzmh_ptmass(ieject,isink)))
 print"(/,' number of particles per sphere for sink',i2,' = ',i7)",isink,nint(xyzmh_ptmass(ieject,isink))
 call check_particles_per_shell(nint(xyzmh_ptmass(ieject,isink)))

 !spheres properties
 time_between_spheres = massoftype(igas)*xyzmh_ptmass(ieject,isink)/xyzmh_ptmass(imloss,isink)
 if (time_between_spheres > tmax)  then
    print *,'time_between_spheres = ',time_between_spheres,' < tmax = ',tmax
    call fatal(label,'no shell ejection : tmax < time_between_spheres')
 endif

end subroutine init_sink_resolution

!-----------------------------------------------------------------------
!+
!  write wind parameters to log
!+
!-----------------------------------------------------------------------
subroutine logging(params,isink,time_between_spheres,neighbour_distance,&
     rsonic,tsonic,tboundary,tcross,tfill)

 use physcon,           only:pi,gg,au,km
 use units,             only:udist,unit_velocity,utime
 use timestep,          only:dtmax
 use wind,              only:wind_params
 use part,              only:massoftype,igas,xyzmh_ptmass,iReff,iPpuls,&
                             ispinx,ispinz,ieject,iwalpha

 integer,           intent(in) :: isink
 type(wind_params), intent(in) :: params
 real,              intent(in) :: time_between_spheres,neighbour_distance
 real,              intent(in), optional :: rsonic,tsonic,tboundary,tcross,tfill
 logical :: lsonic
 real :: vesc,wind_rotation_speed,rotation_speed_crit,dshell,nshells_sonic,pulsation_period

 if (.not.present(rsonic)) then
    lsonic = .false.
 else
    lsonic = rsonic > params%rinject
 endif

 vesc = sqrt(2.*Gg*params%Mstar*(1.-xyzmh_ptmass(iwalpha,isink))/params%Rstar)
 ! distance between injected shells (code units)
 dshell = time_between_spheres*real(params%vwind/unit_velocity)
 write (*,'(/,2(3x,a,es11.4))')&
      'mass_of_particles       : ',massoftype(igas),&
      'time_between_spheres    : ',time_between_spheres,&
      'wind velocity (km/s)    : ',params%vwind/km
 write (*,'(1(3x,a,es11.4),3x,a,i7)') &
      'shell spacing actual    : ',dshell/(neighbour_distance*xyzmh_ptmass(iReff,isink)),&
      'particles per sphere    : ',nint(xyzmh_ptmass(ieject,isink))
 write (*,'(2(3x,a,es11.4))') &
      'dist between spheres    : ',dshell
 write (*,'(3(3x,a,es11.4))') &
      'wind_temperature        : ',params%Twind,&
      'injection_radius   (au) : ',params%rinject/au
 write (*,'(2(3x,a,es11.4))') &
      'stellar_radius     (au) : ',params%Rstar/au, &
      'rho_ini           (cgs) : ',params%Mdot/(4.*pi*params%rinject**2*params%vwind)
 if (present(tcross)) then
    write (*,'(3(3x,a,es11.4))') &
      'crossing time      (cu) : ',tcross,&
      'filling time       (cu) : ',tfill/utime,&
      'boundary time      (cu) : ',tboundary
 endif

 if (get_wind_type(xyzmh_ptmass(:,isink)) == 1 .and. present(rsonic)) then
    write (*,'(3(3x,a,es11.4),3x,a,i5)') &
         'distance to sonic point : ',(rsonic-params%rinject)/udist, &
         'sonic radius            : ',rsonic/udist, &
         'time_to_sonic_point     : ',tsonic/utime, &
         'number of shells to sonic : ',int((rsonic-params%rinject)/udist/dshell)
 endif
 wind_rotation_speed = sqrt(sum(xyzmh_ptmass(ispinx:ispinz,isink)**2))/xyzmh_ptmass(iReff,isink)**2
 rotation_speed_crit = sqrt(xyzmh_ptmass(4,isink)/xyzmh_ptmass(iReff,isink))
 if (wind_rotation_speed > 1e-20) then
    write (*,'(4(3x,a,es11.4))') &
         'rotation speed (km/s)      = ',wind_rotation_speed*unit_velocity/km,&
         'break-up velocity (km/s)   = ',rotation_speed_crit*unit_velocity/km,&
         'rotation_vel/critical_vel  = ',wind_rotation_speed/rotation_speed_crit,&
         'rotation_vel/vinject       = ',wind_rotation_speed/vinject(isink)
    if (wind_rotation_speed/rotation_speed_crit > 1.) then
       print*,'CAREFUL : rotation velocity exceeding equatorial break-up velocity'
    endif
 endif
 if (is_pulsating(xyzmh_ptmass(:,isink))) then
    pulsation_period = xyzmh_ptmass(iPpuls,isink)
    print*,'number of ejected shells per pulsation period (should at least be > 10) ',pulsation_period/time_between_spheres
    print*,'pulsation period in code units = ',pulsation_period
    !sanity checks
    ! 1 - ensure that a minimum number of shells are ejected during a pulsation period
    if (pulsation_period/time_between_spheres < 10. ) print *,'WARNING! only ',pulsation_period/time_between_spheres,&
         ' shells will be ejected during a pulsation period'
    ! 2 - make sure the size of the boundary layer is not too big (< 0.2 injection_radius)
 elseif (lsonic) then
    !save a few models before the particles reach the sonic point
    if (dtmax > tsonic/utime) print *,'WARNING! dtmax > time to sonic point'
    !if solution subsonic, minimum resolution required so a few shells can be inserted between the injection radius and the sonic point
    nshells_sonic = (rsonic-params%rinject)/udist/dshell
    if (nshells_sonic < iboundary_spheres) print "(a,f6.2,a,i3)",' WARNING! resolution too low to pass sonic point: ',&
       nshells_sonic,' shells between injection radius and sonic point < iboundary_spheres = ',iboundary_spheres
 endif

end subroutine logging

!-----------------------------------------------------------------------
!+
!  Main routine handling wind injection.
!
!  Each wind-emitting sink emits shells of particles, numbered by the
!  time of their emission (shell s is emitted at time s*dt_shell). The
!  number of the next shell to emit is stored on the sink (iwshell), so
!  that no shell is emitted twice, including after a restart.
!
!  The innermost iboundary_spheres shells of each sink are boundary
!  particles, set from the 1D wind profile of the sink. Boundary
!  particles do not need to be stored in any particular order: their
!  shell (and hence their age) is found from their distance to the sink,
!  so this works with MPI and when particles are deleted or reordered.
!
!  Dead particles are deleted here, so npart_old is reset: winds must be
!  injected before any other particles are injected in the same step
!+
!-----------------------------------------------------------------------
subroutine inject_winds(time,dtlast,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass,&
                        npart,npart_old,npartoftype,dtinject)
 use io,       only:iverbose,id,master
 use part,     only:massoftype,igas,iboundary,nptmass,imloss,ieject,iwshell,iPpuls
 use mpiutils, only:reduceall_mpi
 real,    intent(in)    :: time, dtlast
 real,    intent(inout) :: xyzh(:,:), vxyzu(:,:)
 real,    intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 integer, intent(inout) :: npart, npart_old
 integer, intent(inout) :: npartoftype(:)
 real,    intent(out)   :: dtinject
 integer :: isink,ishell_first,ishell_last,nboundary
 real    :: dt_shell

 dtinject = huge(dtinject)
 !
 ! delete dead particles (accreted, or outside rkill)
 !
 if (dtlast > 0.) call delete_dead_wind_particles(time,xyzmh_ptmass,nptmass,npart,npart_old)
 nboundary = int(reduceall_mpi('+',npartoftype(iboundary)))

 do isink = 1,nptmass
    if (.not.is_wind_sink(xyzmh_ptmass(:,isink))) cycle

    dt_shell = massoftype(igas)*xyzmh_ptmass(ieject,isink)/xyzmh_ptmass(imloss,isink)
    ishell_last = floor(time/dt_shell)
    ishell_first = get_first_new_shell(isink,nint(xyzmh_ptmass(iwshell,isink)),ishell_last,&
                                       nboundary,time,dtlast)
    !
    ! update boundary shells, then emit the new shells
    !
    call update_boundary_shells(isink,time,dt_shell,xyzmh_ptmass,vxyz_ptmass,npart,npartoftype,xyzh,vxyzu)
    call emit_shells(isink,ishell_first,ishell_last,time,dt_shell,xyzmh_ptmass,vxyz_ptmass,&
                     npart,npartoftype,xyzh,vxyzu)
    if (iverbose > 0 .and. id==master .and. ishell_last >= ishell_first) &
       print "(a,i0,a,i0,a,i0)",' sink ',isink,': emitted shells ',ishell_first,' to ',ishell_last
    xyzmh_ptmass(iwshell,isink) = ishell_last + 1
    !
    ! timestep constraint to ensure that the time between shell
    ! emissions (and the pulsation, if any) is adequately resolved
    !
    dtinject = min(0.2*dt_shell,dtinject)
    if (is_pulsating(xyzmh_ptmass(:,isink))) then
       xyzmh_ptmass(5,isink) = get_inner_radius(xyzmh_ptmass(:,isink),time)
       dtinject = min(xyzmh_ptmass(iPpuls,isink)/50.,dtinject)
    endif
 enddo
 if (time <= 0.) dtinject = 0.01*dtinject

end subroutine inject_winds

!-----------------------------------------------------------------------
!+
!  whether a sink emits a wind
!+
!-----------------------------------------------------------------------
logical function is_wind_sink(xyzmh_ptmassi)
 use part, only:imloss,ieject
 real, intent(in) :: xyzmh_ptmassi(:)

 is_wind_sink = xyzmh_ptmassi(imloss) > 0. .and. xyzmh_ptmassi(ieject) >= 1.

end function is_wind_sink

!-----------------------------------------------------------------------
!+
!  number of the first shell to emit, given the number of the next
!  shell stored on the sink (<= 0 if this sink has not emitted any shell)
!  and the number of the last shell due at the current time:
!
!  - on a new calculation (at t=0, with no boundary particles), the
!    boundary shells and the background shells (filling the domain)
!    are all emitted at once
!  - on a restart from a dump written before shells were counted,
!    the existing particles are kept and only new shells emitted
!+
!-----------------------------------------------------------------------
integer function get_first_new_shell(isink,ishell_next,ishell_last,nboundary,time,dtlast) result(ishell_first)
 use io, only:fatal,warning
 integer, intent(in) :: isink,ishell_next,ishell_last,nboundary
 real,    intent(in) :: time,dtlast
 integer :: nnew

 if (ishell_next <= 0) then
    if (nboundary > 0 .or. time > 0.) then
       ishell_first = ishell_last + 1
       call warning(label,'number of wind shells not in dump: keeping the existing particles',ival=isink)
    else
       ishell_first = ishell_last - (iboundary_spheres + nfill_domain(isink)) + 1
    endif
 else
    ishell_first = ishell_next
    nnew = ishell_last - ishell_first + 1
    if (nnew < 0 .or. (dtlast <= 0. .and. nnew > 1)) then
       ! starting at a different time, or the shell spacing has changed (e.g. a new
       ! mass loss rate or particle mass): continue from the shell due now
       call warning(label,'wind shell number not consistent with time: restarting the count',ival=isink)
       ishell_first = ishell_last + 1
    elseif (nnew > max(iboundary_spheres,1)) then
       call fatal(label,'emission of more than one shell per step, timestep likely too large!',ival=nnew)
    endif
 endif

end function get_first_new_shell

!-----------------------------------------------------------------------
!+
!  emit shells ishell_first to ishell_last from sink isink at the
!  current time. Shells older than the boundary shells (background
!  shells, on a new calculation) are emitted directly as gas.
!  Each shell is created by one MPI task, but the mass of every shell
!  is taken from the sink on all tasks
!+
!-----------------------------------------------------------------------
subroutine emit_shells(isink,ishell_first,ishell_last,time,dt_shell,xyzmh_ptmass,vxyz_ptmass,&
                       npart,npartoftype,xyzh,vxyzu)
 use io,          only:id,nprocs
 use part,        only:massoftype,igas,iboundary,ieject,ijetang
 use injectutils, only:get_shell_rotation,get_shell_direction
 integer, intent(in)    :: isink,ishell_first,ishell_last
 real,    intent(in)    :: time,dt_shell
 real,    intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 integer, intent(inout) :: npart,npartoftype(:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 integer :: ishell,itype,j,nps
 real    :: age,rotmat(3,3),dir(3)
 logical :: jets_on

 nps = nint(xyzmh_ptmass(ieject,isink))
 jets_on = (xyzmh_ptmass(ijetang,isink) > 0.)
 do ishell=ishell_first,ishell_last
    age = time - ishell*dt_shell
    itype = iboundary
    if (age >= iboundary_spheres*dt_shell) itype = igas
    if (modulo(ishell+isink,nprocs) == id) then
       call get_shell_rotation(ishell,jets_on,rotmat)
       do j=0,nps-1
          call get_shell_direction(j,nps,rotmat,jets_on,dir)
          call set_wind_particle(npart+1,itype,isink,dir,age,xyzmh_ptmass(:,isink),vxyz_ptmass(:,isink),&
                                 npart,npartoftype,xyzh,vxyzu)
       enddo
    endif
    xyzmh_ptmass(4,isink) = xyzmh_ptmass(4,isink) - nps*massoftype(igas)
 enddo

end subroutine emit_shells

!-----------------------------------------------------------------------
!+
!  update the boundary particles of sink isink from the 1D wind profile,
!  releasing them as gas once they are older than the boundary shells.
!  The age of a boundary particle is found from its distance to the sink
!  (boundary particles move with constant velocity), rounded to the age
!  of the nearest shell so that all particles of a shell stay together
!+
!-----------------------------------------------------------------------
subroutine update_boundary_shells(isink,time,dt_shell,xyzmh_ptmass,vxyz_ptmass,npart,npartoftype,xyzh,vxyzu)
 use part,       only:iphase,iamtype,iboundary,igas,iunknown,iseed_sink,isdead_or_accreted
 use partinject, only:updated_particle
 use wind,       only:wind_age_at_r
 integer, intent(in)    :: isink
 real,    intent(in)    :: time,dt_shell
 real,    intent(in)    :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 integer, intent(inout) :: npart,npartoftype(:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 integer :: i,ishell
 real    :: dx(3),dir(3),r,age

 do i=1,npart
    if (iseed_sink(i) /= isink) cycle
    if (iamtype(iphase(i)) /= iboundary .or. isdead_or_accreted(xyzh(4,i))) cycle
    dx = xyzh(1:3,i) - xyzmh_ptmass(1:3,isink)
    r  = sqrt(dot_product(dx,dx))
    dir = dx/r
    ishell = nint((time - wind_age_at_r(isink,r))/dt_shell)
    age = time - ishell*dt_shell
    if (age < iboundary_spheres*dt_shell) then
       call set_wind_particle(i,iboundary,isink,dir,age,xyzmh_ptmass(:,isink),vxyz_ptmass(:,isink),&
                              npart,npartoftype,xyzh,vxyzu)
    else
       ! release as gas: timestep set in update_injected_particles
       call set_wind_particle(i,igas,isink,dir,age,xyzmh_ptmass(:,isink),vxyz_ptmass(:,isink),&
                              npart,npartoftype,xyzh,vxyzu)
       iphase(i) = int(iunknown,kind=1)
       updated_particle = .true.
    endif
 enddo

end subroutine update_boundary_shells

!-----------------------------------------------------------------------
!+
!  set particle i (or create it if i = npart+1) as a wind particle of
!  sink isink with a given age, in direction dir (unit vector) from the
!  sink, using the 1D wind profile of the sink
!+
!-----------------------------------------------------------------------
subroutine set_wind_particle(i,itype,isink,dir,age,xyzmh_ptmassi,vxyz_ptmassi,npart,npartoftype,xyzh,vxyzu)
 use part,             only:massoftype,igas,hn,n_nucleation,iReff,ispinx,ispinz,iTeff,&
                            ijetang,ivjet,ivwind,dust_temp,Bevol,Bxyz,rho
 use partinject,       only:add_or_update_particle
 use injectutils,      only:get_wind_velocity
 use wind,             only:interp_wind_profile
 use dust_formation,   only:idust_opacity
 use ptmass_radiation, only:isink_radiation
 integer, intent(in)    :: i,itype,isink
 real,    intent(in)    :: dir(3),age,xyzmh_ptmassi(:),vxyz_ptmassi(:)
 integer, intent(inout) :: npart,npartoftype(:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 real :: r,v,u,rhoi,h,dx(3),dv(3),xyz(3),vxyz(3),JKmuS(n_nucleation),vterminal

 call interp_wind_profile(isink,age,r,v,u,rhoi,JKmuS)

 ! terminal speed of the wind (used on the axis of jets): the speed given on
 ! the sink, which can differ from the injection speed (isink_radiation = 4),
 ! or the injection speed of a trans-sonic wind
 vterminal = xyzmh_ptmassi(ivwind)
 if (vterminal <= 0.) vterminal = vinject(isink)

 ! position and velocity relative to the sink
 call get_wind_velocity(dir,r,v,xyzmh_ptmassi(iReff),xyzmh_ptmassi(4),xyzmh_ptmassi(ispinx:ispinz),&
                        vterminal,xyzmh_ptmassi(ijetang),xyzmh_ptmassi(ivjet),dx,dv)
 ! h from the density of the wind, so that boundary particles follow the expansion
 h = hn(rhoi/massoftype(igas))
 xyz  = dx + xyzmh_ptmassi(1:3)
 vxyz = dv + vxyz_ptmassi(1:3)
 if (idust_opacity == 2) then
    call add_or_update_particle(itype,xyz,vxyz,h,u,i,npart,npartoftype,xyzh,vxyzu,JKmuS,isink)
 else
    call add_or_update_particle(itype,xyz,vxyz,h,u,i,npart,npartoftype,xyzh,vxyzu,isink=isink)
 endif
 ! add_or_update_particle does not reset h or rho of boundary particles
 ! (with APR the stored rho, not h, is the starting guess for the density)
 xyzh(4,i) = h
 rho(i)    = rhoi
 if (isink_radiation > 0) dust_temp(i) = xyzmh_ptmassi(iTeff)
 if (mhd) call set_injected_Bfield(xyzmh_ptmassi,dx,dv,rhoi,Bevol(:,i),Bxyz(:,i))

end subroutine set_wind_particle

!-----------------------------------------------------------------------
!+
!  delete dead particles (accreted, or killed outside rkill) outside the
!  inner radius of each wind
!+
!-----------------------------------------------------------------------
subroutine delete_dead_wind_particles(time,xyzmh_ptmass,nptmass,npart,npart_old)
 use io,   only:iverbose
 use part, only:delete_dead_particles_inside_radius
 real,    intent(in)    :: time,xyzmh_ptmass(:,:)
 integer, intent(in)    :: nptmass
 integer, intent(inout) :: npart,npart_old
 integer :: isink

 do isink=1,nptmass
    if (.not.is_wind_sink(xyzmh_ptmass(:,isink))) cycle
    call delete_dead_particles_inside_radius(xyzmh_ptmass(1:3,isink),&
         get_inner_radius(xyzmh_ptmass(:,isink),time),npart)
 enddo
 if (npart_old /= npart .and. iverbose > 0) print *,'deleted ',npart_old-npart,'particles, remaining',npart
 npart_old = npart

end subroutine delete_dead_wind_particles

!-----------------------------------------------------------------------
!+
!  inner radius of the wind of a sink, oscillating if the wind pulsates
!  with amplitude deltaR = P v_piston/(2 pi)
!+
!-----------------------------------------------------------------------
real function get_inner_radius(xyzmh_ptmassi,time) result(rin)
 use part,    only:iReff,iPpuls,ivpuls
 use physcon, only:pi
 real, intent(in) :: xyzmh_ptmassi(:),time
 real :: period

 rin = xyzmh_ptmassi(iReff)
 if (is_pulsating(xyzmh_ptmassi)) then
    period = xyzmh_ptmassi(iPpuls)
    rin = rin + period*xyzmh_ptmassi(ivpuls)/(2.*pi)*sin(2.*pi*time/period)
 endif

end function get_inner_radius

!-----------------------------------------------------------------------
!+
!  set the magnetic field of a wind particle at position dx and with
!  velocity dv relative to its sink: a split monopole (Parker 1958;
!  Weber & Davis 1967), the field of the open field lines of a rotating
!  star dragged out by its wind. The radial field B_r = +/- Phi/r^2
!  changes sign across the equator of the star (Phi = B_r Rstar^2 is the
!  magnetic flux stored on the sink), so the net flux is zero, and the
!  field is wound up by the rotation of the star into a Parker spiral
!  with B_phi/B_r = (v_phi - Omega r sin(theta))/v_r, where Omega is the
!  angular velocity at the injection radius. The field depends only on
!  r and theta, so it is divergence-free
!+
!-----------------------------------------------------------------------
subroutine set_injected_Bfield(xyzmh_ptmassi,dx,dv,rhoi,Bevoli,Bxyzi)
 use part,        only:iBwind,iReff,ispinx,ispinz
 use vectorutils, only:cross_product3D
 real, intent(in)  :: xyzmh_ptmassi(:),dx(3),dv(3),rhoi
 real, intent(out) :: Bevoli(:),Bxyzi(:)
 real :: r,r_hat(3),axis(3),phi_hat(3),spin,omega,sintheta,Br,Bphi,vr,vphi

 r = sqrt(dot_product(dx,dx))
 r_hat = dx/r

 ! the magnetic axis is the rotation axis of the star, or the z-axis if it does not rotate
 spin = sqrt(dot_product(xyzmh_ptmassi(ispinx:ispinz),xyzmh_ptmassi(ispinx:ispinz)))
 axis = (/0.,0.,1./)
 if (spin > 0.) axis = xyzmh_ptmassi(ispinx:ispinz)/spin
 omega = spin/xyzmh_ptmassi(iReff)**3

 ! radial field, changing sign across the equator
 Br = sign(1.,dot_product(r_hat,axis))*xyzmh_ptmassi(iBwind)/r**2
 Bxyzi(1:3) = Br*r_hat

 ! azimuthal field from the rotation of the star
 call cross_product3D(axis,r_hat,phi_hat)
 sintheta = sqrt(dot_product(phi_hat,phi_hat))
 vr = dot_product(dv,r_hat)
 if (omega > 0. .and. sintheta > 0. .and. vr > 0.) then
    phi_hat = phi_hat/sintheta
    vphi = dot_product(dv,phi_hat)
    Bphi = Br*(vphi - omega*r*sintheta)/vr
    Bxyzi(1:3) = Bxyzi(1:3) + Bphi*phi_hat
 endif

 Bevoli(1:3) = Bxyzi(1:3)/rhoi

end subroutine set_injected_Bfield

!-----------------------------------------------------------------------
!+
!  compute the 1D wind profile of a sink, out to the age of the
!  oldest background shell (if any), and save it to file
!+
!-----------------------------------------------------------------------
subroutine set_1D_wind_profile(params,isink,time_between_spheres,tboundary,tcross,tfill)
 use units,     only:utime
 use io,        only:fileprefix,warning
 use timestep,  only:tmax
 use wind,      only:save_windprofile,wind_params
 integer,           intent(in)  :: isink
 type(wind_params), intent(in)  :: params
 real,              intent(in)  :: time_between_spheres
 real,              intent(out) :: tboundary,tcross,tfill
 real :: tend
 character(len=len(fileprefix)+16) :: wfile ! prefix + NN(NN)_profile.dat

 tboundary = iboundary_spheres*time_between_spheres
 if (tboundary > tmax) call warning(label,'simulation time < time to reach the last boundary shell')
 tboundary = (iboundary_spheres+nfill_domain(isink))*time_between_spheres
 tend      = max(tmax,tboundary)*utime
 write(wfile,'(a,i0.2,"_profile.dat")') trim(fileprefix),isink
 call save_windprofile(params,0.,0.,tend,tcross,tfill,wfile,isink)

end subroutine set_1D_wind_profile

!-----------------------------------------------------------------------
!+
!  number of background shells needed for the wind of a sink to fill
!  the domain out to radius rfill (code units) when the sink starts
!  emitting, found by integrating the 1D wind profile out to rfill
!+
!-----------------------------------------------------------------------
integer function get_nfill(xyzmh_ptmassi,isink,rfill,time_between_spheres) result(nfill)
 use units,   only:udist,utime
 use io,      only:fatal,id,master
 use options, only:write_files
 use wind,    only:save_windprofile,wind_params,get_params_from_sink,solve_wind
 real,              intent(in) :: xyzmh_ptmassi(:)
 integer,           intent(in) :: isink
 real,              intent(in) :: rfill,time_between_spheres
 type(wind_params) :: params
 real    :: tcross,tfill,rsonic,tsonic
 logical :: write_files_in

 nfill = 0
 if (rfill <= 0.) return
 ! wind parameters as in init_ptmass_wind (solving the wind also initialises the wind equations)
 call get_params_from_sink(xyzmh_ptmassi,get_wind_type(xyzmh_ptmassi),params)
 if (isothermal) params%Twind = get_isothermal_temperature()
 call solve_wind(xyzmh_ptmassi,get_wind_type(xyzmh_ptmassi),params,rsonic,tsonic)
 ! the profile is only integrated here, not written to file
 write_files_in = write_files
 write_files = .false.
 call save_windprofile(params,real(rfill*udist),real(rfill*udist),huge(0.),tcross,tfill,'none',isink)
 write_files = write_files_in
 if (tfill < 0.) call fatal(label,'wind does not reach rfill: reduce rfill',ival=isink)
 ! the oldest of the boundary and background shells is (iboundary_spheres+nfill-1)
 ! shell intervals old, which must be at least the age of the wind at rfill
 nfill = ceiling(tfill/(utime*time_between_spheres))-iboundary_spheres+1
 if (nfill < 0) call fatal(label,'number of background shells < 0: increase rfill',ival=isink)
 if (id==master) print "(a,i0,a,i0)",' sink ',isink,': number of background shells = ',nfill

end function get_nfill

!-----------------------------------------------------------------------
!+
!  stop if an input file has wind options from before the wind became
!  a property of the stars (sink particles), which are no longer read,
!  pointing to the guide for converting them
!+
!-----------------------------------------------------------------------
subroutine stop_if_old_wind_options(db,filename)
 use infile_utils, only:inopts
 use io,           only:fatal
 type(inopts),     intent(in) :: db(:)
 character(len=*), intent(in) :: filename
 character(len=*), parameter :: old_keys(14) = &
    (/'wind_type         ','wind_mass_rate    ','iwind_resolution  ','sonic_type        ',&
      'wind_velocity     ','wind_inject_radius','iboundary_spheres ','outer_boundary    ',&
      'nfill_domain      ','pulsation_period  ','jet_opening_angle ','primary_mass      ',&
      'icompanion_star   ','mass_of_particles '/)
 integer :: i

 do i=1,size(old_keys)
    if (any(db(:)%tag == trim(old_keys(i)))) then
       print "(/,a)",' '//trim(filename)//' contains '//trim(old_keys(i))//' and other wind options from an '//&
                     'older version of phantom, which are no longer read. To convert them, see'
       print "(a,/)",' https://phantomsph.readthedocs.io/en/latest/examples/wind.html#migrating-old-input-files'
       call fatal(label,'old wind options in '//trim(filename))
    endif
 enddo

end subroutine stop_if_old_wind_options

end module ptmass_wind
