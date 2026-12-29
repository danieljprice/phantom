!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module deriv
!
! this module is a wrapper for the main derivative evaluation
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: HIIRegion, cons2prim, dem, densityforce, derivutils, dim,
!   externalforces, forces, forcing, growth, io, metric_tools, neighkdtree,
!   options, part, porosity, ptmass, ptmass_radiation, radiation_implicit,
!   timestep, timestep_ind, timing, utils_gr
!
 implicit none

 public :: derivs, get_derivs_global, get_density_global
 real, private :: stressmax

 private

contains

!-------------------------------------------------------------
!+
!  In GR, store the coordinate acceleration a = dv/dt in agr,
!  computed from dp/dt = fxyzu + fext, for use in the
!  Cullen & Dehnen shock detector
!+
!-------------------------------------------------------------
subroutine get_coord_accel_all(npart,xyzh,vxyzu,fxyzu,fext,dens,eos_vars,metrics)
 use part,     only:agr,metricderivs,igasP,isdead_or_accreted
 use utils_gr, only:get_coord_accel
 integer, intent(in) :: npart
 real,    intent(in) :: xyzh(:,:),vxyzu(:,:),fxyzu(:,:),fext(:,:)
 real,    intent(in) :: dens(:),eos_vars(:,:),metrics(:,:,:,:)
 integer :: i
 real    :: enth,dpdt(3)

 !$omp parallel do default(none) &
 !$omp shared(npart,xyzh,vxyzu,fxyzu,fext,dens,eos_vars,metrics,metricderivs,agr) &
 !$omp private(i,enth,dpdt)
 do i=1,npart
    if (.not.isdead_or_accreted(xyzh(4,i)) .and. dens(i) > 0.) then
       enth = 1. + vxyzu(4,i) + eos_vars(igasP,i)/dens(i)
       dpdt = fxyzu(1:3,i) + fext(1:3,i)
       call get_coord_accel(metrics(:,:,:,i),metricderivs(:,:,:,i),vxyzu(1:3,i),enth,dpdt,agr(:,i))
    else
       agr(:,i) = 0.
    endif
 enddo
 !$omp end parallel do

end subroutine get_coord_accel_all

!-------------------------------------------------------------
!+
!  calculates derivatives of all particle quantities
!  (wrapper for call to density and rates, calls neighbours etc first)
!+
!-------------------------------------------------------------
subroutine derivs(icall,npart,nactive,xyzh,vxyzu,fxyzu,fext,divcurlv,divcurlB,&
                  Bevol,dBevol,rad,drad,radprop,dustprop,ddustprop,&
                  dustevol,ddustevol,filfac,dustfrac,eos_vars,time,dt,dtnew,pxyzu,&
                  dens,metrics,apr_level)
 use dim,            only:mhd,fast_divcurlB,gr,periodic,do_radiation,driving,&
                          sink_radiation,use_dustgrowth,ind_timesteps,isothermal,nalpha,mpi
 use io,             only:iprint,fatal,error,nprocs
 use neighkdtree,    only:build_tree
 use densityforce,   only:densityiterate
 use ptmass,         only:ipart_rhomax,ptmass_calc_enclosed_mass,ptmass_boundary_crossing,get_pressure_on_sinks
 use externalforces, only:externalforce
 use part,           only:dustgasprop,Vrel_disp,dvdx,Bxyz,set_boundaries_to_active,&
                          nptmass,xyzmh_ptmass,vxyz_ptmass,sinks_have_heating,dust_temp,VrelVf,fxyz_drag,rho
 use timestep_ind,   only:nbinmax
 use timestep,       only:dtmax,dtcourant,dtforce,dtrad
 use forcing,        only:forceit
 use growth,           only:get_growth_rate
 use porosity,         only:get_disruption,get_probastick
 use ptmass_radiation, only:get_dust_temperature
 use timing,         only:get_timings
 use forces,         only:force
 use part,           only:mhd,gradh,alphaind,iradxi,ifluxx,ifluxy,ifluxz,ithick,metricderivs,&
                          use_dem,icontact,allocate_dem_contacts,idem,npartoftypetot
 use dem,            only:dem_friction_on
 use derivutils,     only:do_timing
 use cons2prim,      only:cons2primall,cons2prim_everything
 use metric_tools,   only:init_metric,metric_is_time_dependent
 use radiation_implicit, only:do_radiation_implicit,ierr_failed_to_converge
 use options,        only:implicit_radiation,implicit_radiation_store_drad,use_porosity,need_pressure_on_sinks
 use HIIRegion,      only:HIIupdateflag,iH2R,HII_feedback
 integer,         intent(in)    :: icall
 integer,         intent(inout) :: npart
 integer,         intent(in)    :: nactive
 real,            intent(inout) :: xyzh(:,:)
 real,            intent(inout) :: vxyzu(:,:)
 real,            intent(inout) :: fxyzu(:,:)
 real,            intent(in)    :: fext(:,:)
 real(kind=4),    intent(out)   :: divcurlv(:,:)
 real(kind=4),    intent(out)   :: divcurlB(:,:)
 real,            intent(in)    :: Bevol(:,:)
 real,            intent(out)   :: dBevol(:,:)
 real,            intent(inout) :: rad(:,:)
 real,            intent(out)   :: eos_vars(:,:)
 real,            intent(out)   :: drad(:,:)
 real,            intent(inout) :: radprop(:,:)
 real,            intent(in)    :: dustevol(:,:)
 real,            intent(inout) :: dustprop(:,:)
 real,            intent(out)   :: dustfrac(:,:)
 real,            intent(out)   :: ddustevol(:,:),ddustprop(:,:)
 real,            intent(inout) :: filfac(:)
 real,            intent(in)    :: time,dt
 real,            intent(out)   :: dtnew
 real,            intent(inout) :: pxyzu(:,:), dens(:)
 real,            intent(inout) :: metrics(:,:,:,:)
 integer(kind=1), intent(in)    :: apr_level(:)
 integer                     :: ierr,i
 logical                     :: dem_only
 real(kind=4)                :: t1,tcpu1,tlast,tcpulast

 t1    = 0.
 tcpu1 = 0.
 call get_timings(t1,tcpu1)
 tlast    = t1
 tcpulast = tcpu1
!
!--check for errors in input options
!
 if (icall < 0 .or. icall > 2) call fatal('deriv','invalid icall on input')
!
! icall is a flag to say whether or not positions have changed
! since the last call to derivs.
!
! icall = 1 is the "standard" call to derivs: calculates all derivatives
! icall = 2 does not remake the tree build and does not recalculate density
!           (ie. only re-evaluates the SPH force term using updated values
!            of the input variables)
!
! build tree to prepare neighbour finding
!
 if (icall==1 .or. icall==0) then
    call build_tree(npart,nactive,xyzh,vxyzu)

    if (gr) then
       ! update time-dependent metric (e.g. binary BH) and repack at particle positions
       if ((mpi .and. nprocs > 1) .or. metric_is_time_dependent()) then
          ! also the derivatives, if the metric changes with time or
          ! particles may have moved between ranks (derivatives are not sent)
          call init_metric(npart,xyzh,metrics,metricderivs,time=time)
       else
          call init_metric(npart,xyzh,metrics,time=time)
       endif
    endif

    if (nptmass > 0 .and. periodic) call ptmass_boundary_crossing(nptmass,xyzmh_ptmass)
 endif

 call do_timing('tree',tlast,tcpulast,start=.true.)

 !
 ! compute disruption of dust particles
 !
 if (use_dustgrowth .and. use_porosity) call get_disruption(npart,xyzh,filfac,dustprop,dustgasprop,rho)
!
! calculate density by direct summation
!

 ! dem grains need no density, so skip this if there are only dem grains
 dem_only = use_dem .and. (npartoftypetot(idem) == sum(npartoftypetot))
 if (icall==1 .and. .not.dem_only) then
    ! coordinate acceleration for the Cullen & Dehnen shock detector in GR
    if (gr .and. nalpha >= 2) call get_coord_accel_all(npart,xyzh,vxyzu,fxyzu,fext,dens,eos_vars,metrics)
    call densityiterate(1,npart,nactive,xyzh,vxyzu,divcurlv,divcurlB,Bevol,&
                        stressmax,fxyzu,fext,alphaind,gradh,rad,radprop,dvdx,apr_level)
    if (.not. fast_divcurlB) then
       ! Repeat the call to calculate all the non-density-related quantities in densityiterate.
       ! This needs to be separate for an accurate calculation of divcurlB which requires an up-to-date rho.
       ! if fast_divcurlB = .false., then all additional quantities are calculated during the previous call
       call densityiterate(3,npart,nactive,xyzh,vxyzu,divcurlv,divcurlB,Bevol,&
                           stressmax,fxyzu,fext,alphaind,gradh,rad,radprop,dvdx,apr_level)
       ! put a similar flag for pressure calculation from dens: call cons2primall/everyhting and densityiterate(3. Import pressure from eos_vars in dens and use it to calculate delta_v
    endif
    set_boundaries_to_active = .false.     ! boundary particles are no longer treated as active
    call do_timing('dens',tlast,tcpulast)
 endif
!
!-- update ionising state of the particle if HII regions are used in cluster formation simulations
!
 if (iH2R >0) then
    if (HIIupdateflag) then
       call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)
       HIIupdateflag = .false.
    endif
    call do_timing('HII_region',tlast,tcpulast)
 endif

 if (.not.dem_only) then
    if (gr) then
       call cons2primall(npart,xyzh,metrics,pxyzu,vxyzu,dens,eos_vars,dvdx,alphaind)
    else
       call cons2prim_everything(npart,xyzh,vxyzu,dvdx,rad,eos_vars,radprop,Bevol,Bxyz,dustevol,dustfrac,alphaind)
    endif
 endif
 call do_timing('cons2prim',tlast,tcpulast)

 !
 ! implicit radiation update
 !
 if (do_radiation .and. implicit_radiation .and. dt > 0.) then
    call do_radiation_implicit(dt,time,npart,rad,xyzh,vxyzu,radprop,drad,ierr)
    if (ierr /= 0 .and. ierr /= ierr_failed_to_converge) call fatal('radiation','Failed in radiation')
    call do_timing('radiation',tlast,tcpulast)
 endif

 !
 ! compute forces
 !
 if (driving) then
    ! forced turbulence -- call driving routine
    call forceit(time,npart,xyzh,vxyzu,fxyzu)
    call do_timing('driving',tlast,tcpulast)
 endif

 !
 ! compute SPH forces
 !
 stressmax = 0.
 if (sinks_have_heating(nptmass,xyzmh_ptmass)) call ptmass_calc_enclosed_mass(nptmass,npart,xyzh)
 !
 ! allocate the dem contact history when friction is first used
 !
 if (use_dem .and. dem_friction_on() .and. .not.allocated(icontact)) then
    if (mpi) call fatal('derivs','DEM friction (mu_s > 0) is not supported with MPI')
    call allocate_dem_contacts
 endif
 call force(icall,npart,xyzh,vxyzu,fxyzu,divcurlv,divcurlB,Bevol,dBevol,&
            rad,drad,radprop,dustprop,dustgasprop,Vrel_disp,dustfrac,ddustevol,fext,fxyz_drag,&
            ipart_rhomax,dt,stressmax,eos_vars,dens,metrics,apr_level)
 call do_timing('force',tlast,tcpulast)

 !
 ! compute growth rate of dust particles
 !
 if (use_dustgrowth) then
    call get_growth_rate(npart,xyzh,vxyzu,rho,dustgasprop,VrelVf,dustprop,filfac,ddustprop(1,:),Vrel_disp)!--we only get dm/dt (i.e 1st dimension of ddustprop)
    ! compute growth rate and probability of sticking/bouncing of porous dust
    if (use_porosity) call get_probastick(npart,xyzh,ddustprop(1,:),dustprop,dustgasprop,filfac)
 endif
!
! compute density and pressure at location of sink particles
!
 if (need_pressure_on_sinks) call get_pressure_on_sinks(nptmass,xyzmh_ptmass)
!
! compute dust temperature
!
 if (sink_radiation .and. .not.isothermal) then
    call get_dust_temperature(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp)
 endif

 if (do_radiation .and. implicit_radiation .and. .not.implicit_radiation_store_drad) then
    !$omp parallel do default(none) shared(drad,fxyzu,npart) private(i)
    do i=1,npart
       drad(:,i) = 0.
       fxyzu(4,i) = 0.
    enddo
    !$omp end parallel do
 endif
!
! set new timestep from Courant/forces condition
!
 if (ind_timesteps) then
    dtnew = dtmax/2.**nbinmax  ! minimum timestep over all particles
 else
    dtnew = min(dtforce,dtcourant,dtrad,dtmax)
 endif

 call do_timing('total',t1,tcpu1,lunit=iprint)

end subroutine derivs

!--------------------------------------
!+
!  wrapper for the call to derivs
!  so only one line needs changing
!  if interface changes
!
!  this should NOT be called during timestepping, it is useful
!  for when one requires just a single call to evaluate derivatives
!  and store them in the global shared arrays
!+
!--------------------------------------
subroutine get_derivs_global(tused,dt_new,dt,icall)
 use part,         only:npart,xyzh,vxyzu,fxyzu,fext,divcurlv,divcurlB,&
                        Bevol,dBevol,rad,drad,radprop,dustprop,ddustprop,filfac,&
                        dustfrac,ddustevol,eos_vars,pxyzu,dens,metrics,dustevol,gr,&
                        apr_level,sync_aprmassoftype,itlastrad,spinxyz,spinpred,use_dem
 use timing,       only:printused,getused
 use io,           only:id,master
 use dim,          only:do_radiation
 use cons2prim,    only:prim2consall
 use metric_tools, only:init_metric
 use dem,          only:dem_commit_contacts
 real(kind=4), intent(out), optional :: tused
 real,         intent(out), optional :: dt_new
 real,         intent(in),  optional :: dt  ! optional argument needed to test implicit radiation routine
 integer,      intent(in),  optional :: icall
 real(kind=4) :: t1,t2
 real    :: dtnew,dti,time
 integer :: icalli

 time = 0.
 dti = 0.
 icalli = 1
 if (present(dt)) dti = dt
 if (present(icall)) icalli = icall
 call getused(t1)
 ! update conserved quantities in the GR code
 if (gr) then
    ! kernel-summed rho required for prim2consall (all MPI ranks must call this)
    call get_density_global(2,zero_fxyzu=.true.)
    call init_metric(npart,xyzh,metrics,time=time)
    call prim2consall(npart,xyzh,metrics,vxyzu,pxyzu,dens=dens)
 endif

 ! masses at each refinement level, in case massoftype has been changed
 call sync_aprmassoftype()

 ! implicit radiation integrates each particle from its last update: make that one dt ago
 if (do_radiation .and. dti > 0.) radprop(itlastrad,1:npart) = time - dti

 ! the force uses the predicted dem spin
 if (use_dem) spinpred(:,1:npart) = spinxyz(:,1:npart)

 ! evaluate derivatives
 call derivs(icalli,npart,npart,xyzh,vxyzu,fxyzu,fext,divcurlv,divcurlB,Bevol,dBevol,&
             rad,drad,radprop,dustprop,ddustprop,dustevol,ddustevol,filfac,dustfrac,&
             eos_vars,time,dti,dtnew,pxyzu,dens,metrics,apr_level)

 ! store the dem contacts and their spring rates found by this evaluation
 if (use_dem) call dem_commit_contacts(npart,0.)

 call getused(t2)
 if (id==master .and. present(tused)) call printused(t1)
 if (present(tused)) tused = t2 - t1
 if (present(dt_new)) dt_new = dtnew

end subroutine get_derivs_global

!--------------------------------------
!+
!  wrapper for the call to densityiterate
!  so only one line needs changing
!  if interface changes
!
!  this should be used when one requires just a density calculation
!  and store results in the global shared arrays
!+
!--------------------------------------
subroutine get_density_global(icall,nactive,zero_fxyzu,make_tree)
 use part,         only:npart,xyzh,vxyzu,fxyzu,fext,divcurlv,divcurlB,&
                        Bevol,alphaind,gradh,rad,radprop,dvdx,apr_level,sync_aprmassoftype
 use densityforce, only:densityiterate
 use neighkdtree,  only:build_tree
 integer, intent(in) :: icall
 integer, intent(in), optional :: nactive
 logical, intent(in), optional :: zero_fxyzu
 logical, intent(in), optional :: make_tree
 integer :: nactivei
 logical :: do_tree
 real    :: stressmax

 nactivei = npart
 if (present(nactive)) nactivei = nactive

 do_tree = .true.
 if (present(make_tree)) do_tree = make_tree

 ! masses at each refinement level, in case massoftype has been changed
 call sync_aprmassoftype()

 ! build tree to prepare neighbour finding (if requested)
 if (do_tree) call build_tree(npart,nactivei,xyzh,vxyzu)

 ! optionally zero fxyzu (useful for initialization)
 if (present(zero_fxyzu)) then
    if (zero_fxyzu) fxyzu = 0.
 endif

 ! evaluate density
 stressmax = 0.
 call densityiterate(icall,npart,nactivei,xyzh,vxyzu,divcurlv,divcurlB,Bevol,stressmax,&
                     fxyzu,fext,alphaind,gradh,rad,radprop,dvdx,apr_level)

end subroutine get_density_global

end module deriv
