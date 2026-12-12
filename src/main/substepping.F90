!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module substepping
!
! Computes sub-steps in the RESPA algorithm
!
!   Multiple option of sub stepping can be choosed depending on
!   the physics and the precision needed
!
!   Only Hydro : substep_sph
!   Hydro + GR : substep_sph_gr substep_gr
!   2nd order with all fast physics implemented  : substep (use_fourthorder = false)
!   4th order without vdep forces and oblateness : substep (not yet implemented)
!
! :References:
!     Verlet (1967), Phys. Rev. 159, 98-103
!     Tuckerman, Berne & Martyna (1992), J. Chem. Phys. 97, 1990-2001
!     Rantala + (2020) (2023),Chin (2007a)
!
! :Owner: Alison Young
!
! :Runtime parameters: None
!
! :Dependencies: chem, cons2primsolver, cooling, cooling_ism, damping, dim,
!   dust_formation, extern_gr, externalforces, io, io_summary, kernel,
!   krome_interface, metric, metric_tools, mpiutils, neighkdtree, options,
!   part, ptmass, ptmass_radiation, ptmass_tree, subgroup, timestep, timing
!
 implicit none

 public :: substep_gr
 public :: substep_sph
 public :: substep_sph_gr
 public :: substep
 public :: get_force

 private

contains

subroutine substep_sph_gr(dt,npart,xyzh,vxyzu,dens,pxyzu,metrics)
 use part,            only:isdead_or_accreted,rho,eos_vars,igasP,&
                              ien_type,eos_vars,igamma,itemp
 use cons2primsolver, only:conservative2primitive
 use io,              only:warning
 use metric_tools,    only:pack_metric
 use timestep,        only:xtol
 real,    intent(in)    :: dt
 integer, intent(in)    :: npart
 real,    intent(inout) :: xyzh(:,:),dens(:),metrics(:,:,:,:)
 real,    intent(in)    :: pxyzu(:,:)
 real,    intent(out)   :: vxyzu(:,:)
 integer, parameter :: nitermax = 50
 integer :: i,niter,ierr
 real    :: xpred(1:3),vold(1:3),diff
 logical :: converged
 real    :: rhoi,pri,tempi,gammai

 !$omp parallel do default(none) &
 !$omp shared(npart,xyzh,vxyzu,dens,dt,xtol,rho) &
 !$omp shared(pxyzu,metrics,ien_type,eos_vars) &
 !$omp private(i,niter,diff,xpred,vold,converged,ierr) &
 !$omp private(pri,rhoi,tempi,gammai)
 do i=1,npart
    if (.not.isdead_or_accreted(xyzh(4,i))) then

       !-- unpack and compute values for initial guess in cons2prim
       pri    = eos_vars(igasP,i)
       tempi  = eos_vars(itemp,i)
       gammai = eos_vars(igamma,i)
       rhoi   = rho(i)

       call conservative2primitive(xyzh(1:3,i),metrics(:,:,:,i),vxyzu(1:3,i),dens(i),vxyzu(4,i),&
                                      pri,tempi,gammai,rhoi,pxyzu(1:3,i),pxyzu(4,i),ierr,ien_type)
       if (ierr > 0) call warning('cons2primsolver [in substep_sph_gr (a)]','enthalpy did not converge',i=i)
       !
       ! main position update
       !
       xpred = xyzh(1:3,i) + dt*vxyzu(1:3,i)
       vold  = vxyzu(1:3,i)
       converged = .false.
       niter = 0
       do while (.not. converged .and. niter<=nitermax)
          niter = niter + 1
          call conservative2primitive(xyzh(1:3,i),metrics(:,:,:,i),vxyzu(1:3,i),dens(i),vxyzu(4,i),&
                                         pri,tempi,gammai,rhoi,pxyzu(1:3,i),pxyzu(4,i),ierr,ien_type)
          if (ierr > 0) call warning('cons2primsolver [in substep_sph_gr (b)]','enthalpy did not converge',i=i)
          xyzh(1:3,i) = xpred + 0.5*dt*(vxyzu(1:3,i)-vold)
          diff = maxval(abs(xyzh(1:3,i)-xpred)/xpred)
          if (diff < xtol) converged = .true.
          ! UPDATE METRIC HERE
          call pack_metric(xyzh(1:3,i),metrics(:,:,:,i))
       enddo
       if (niter > nitermax) call warning('substep_sph_gr','Reached max number of x iterations. x_err ',val=diff)

       ! repack values
       eos_vars(igasP,i)  = pri
       eos_vars(itemp,i)  = tempi
       eos_vars(igamma,i) = gammai
    endif
 enddo
 !$omp end parallel do

end subroutine substep_sph_gr

subroutine substep_gr(npart,ntypes,nptmass,dtsph,dtextforce,time,xyzh,vxyzu,pxyzu,dens,metrics,metricderivs,fext, &
                      xyzmh_ptmass,vxyz_ptmass,pxyzu_ptmass,metrics_ptmass,metricderivs_ptmass,fxyz_ptmass,&
                      fxyz_ptmass_tree,dsdt_ptmass,dptmass,fsink_old,nbinmax,ibin_wake,gtgrad,group_info, &
                      bin_info,nmatrix,n_group,n_ingroup,n_sing)
 use io,             only:iverbose,id,master,iprint,fatal
 use part,           only:fxyz_ptmass_sinksink,ndptmass
 use io_summary,     only:summary_variable,iosumextr,iosumextt
 use ptmass,         only:dk,ptmass_check_stars,icreate_sinks
 use timing,         only:get_timings,increment_timer,itimer_kick,itimer_drift,itimer_kickdrift
 integer,         intent(in)    :: npart,ntypes
 integer,         intent(inout) :: n_group,n_ingroup,n_sing,nptmass
 integer,         intent(inout) :: group_info(:,:)
 real,            intent(in)    :: dtsph,time
 real,            intent(inout) :: dtextforce
 real,            intent(inout) :: xyzh(:,:),vxyzu(:,:),fext(:,:),pxyzu(:,:),dens(:)
 real,            intent(inout) :: metrics(:,:,:,:),metricderivs(:,:,:,:)
 real,            intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:),fxyz_ptmass(:,:),dsdt_ptmass(:,:)
 real,            intent(inout) :: pxyzu_ptmass(:,:),metrics_ptmass(:,:,:,:),metricderivs_ptmass(:,:,:,:)
 real,            intent(inout) :: dptmass(ndptmass,nptmass),fsink_old(:,:),gtgrad(:,:),bin_info(:,:)
 real,            intent(inout) :: fxyz_ptmass_tree(:,:)
 integer(kind=1), intent(in)    :: nbinmax
 integer(kind=1), intent(inout) :: ibin_wake(:),nmatrix(nptmass,nptmass)
 logical :: extf_vdep_flag,done,last_step,accreted
 integer :: force_count,nsubsteps
 real    :: timei,time_par,dt,t_end_step
 real    :: dtextforce_min
 real(kind=4) :: t1,t2,tcpu1,tcpu2
!
! determine whether or not to use substepping
!
 if (dtextforce < dtsph) then
    dt = dtextforce
    last_step = .false.
 else
    dt = dtsph
    last_step = .true.
 endif

 timei = time
 time_par = time
 t_end_step     = timei + dtsph
 nsubsteps      = 0
 dtextforce_min = huge(dt)
 done           = .false.
 accreted       = .false.

 substeps: do while (timei <= t_end_step .and. .not.done)
    force_count = 0
    if (abs(dt) < tiny(0.)) call fatal('substepping_gr','dt <= 0 in sink-gas substepping',var='dt',val=dt)
    nsubsteps     = nsubsteps + 1

    if (.not.last_step .and. iverbose > 1 .and. id==master) then
       write(iprint,"(a,f14.6)") '> external/ptmass forces only (GR) : t=',timei
    endif

    call get_timings(t1,tcpu1)
    call kickdrift_gr(dt,npart,nptmass,nsubsteps,xyzh,vxyzu,pxyzu,dens,metrics,metricderivs,fext,timei,&
                      xyzmh_ptmass,vxyz_ptmass,pxyzu_ptmass,fxyz_ptmass,metrics_ptmass,metricderivs_ptmass,dsdt_ptmass)
    call get_timings(t2,tcpu2)
    call increment_timer(itimer_kickdrift,t2-t1,tcpu2-tcpu1)

    ! we call get_force but with ext_vdep_flag = .false. because in GR we compute the
    ! velocity-dependent force in the predictor step according to equations 70-72
    ! in Liptai & Price (2019)
    extf_vdep_flag = .false.
    call get_force(nptmass,npart,nsubsteps,ntypes,timei,dtextforce,xyzh,vxyzu,fext,xyzmh_ptmass, &
                   vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,dt,dk(2),force_count,&
                   extf_vdep_flag,bin_info,group_info,nmatrix, &
                   metrics=metrics,metricderivs=metricderivs,&
                   metrics_ptmass=metrics_ptmass,metricderivs_ptmass=metricderivs_ptmass,dens=dens,&
                   pxyzu_ptmass=pxyzu_ptmass,skip_metric_update=.true.)

    ! here we use the same kick routine as Newtonian, but pass in pxyzu instead of vxyzu
    ! this ensures that accretion is done in a conservative way
    call kick(dk(2),dt,npart,nptmass,ntypes,xyzh,pxyzu,xyzmh_ptmass,pxyzu_ptmass,fext, &
              fxyz_ptmass,dsdt_ptmass)

    timei = timei + dt

    ! test accretion after sync of all parts
    call accretion(npart,nptmass,ntypes,xyzh,pxyzu,xyzmh_ptmass,pxyzu_ptmass,fext, &
                   fxyz_ptmass,dsdt_ptmass,dptmass,ibin_wake,nbinmax,timei, &
                   fxyz_ptmass_sinksink,accreted)

    if (accreted) then
       ! cons2prim call needed here
       call get_force(nptmass,npart,nsubsteps,ntypes,time_par,dtextforce,xyzh,vxyzu,fext,xyzmh_ptmass, &
                      vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,dt,dk(2),force_count,&
                      extf_vdep_flag,bin_info,group_info,nmatrix,&
                      metrics=metrics,metricderivs=metricderivs,&
                      metrics_ptmass=metrics_ptmass,metricderivs_ptmass=metricderivs_ptmass,dens=dens,&
                      skip_metric_update=.true.,recompute_gr_force=.true.)
    endif

    dtextforce_min = min(dtextforce_min,dtextforce)

    if (last_step) then
       done = .true.
    else
       dt = dtextforce
       if (timei + dt > t_end_step) then
          dt = t_end_step - timei
          last_step = .true.
       endif
    endif
 enddo substeps

 if (icreate_sinks == 2) then
    call get_timings(t1,tcpu1)
    call ptmass_check_stars(xyzmh_ptmass,nptmass,timei)
    call get_timings(t2,tcpu2)
    ! Note: ptmass_check_stars timing could be added to a new timer if needed
 endif

 if (nsubsteps > 1) then
    if (iverbose >=1 .and. id==master) then
       write(iprint,"(a,i6,3(a,es10.3))") ' using ',nsubsteps,' substeps '//&
             '(dthydro/dtextf =',dtsph/dtextforce_min,'), dt =',dtextforce_min,' dtsph =',dtsph
    endif
    call summary_variable('ext',iosumextr ,nsubsteps,dtsph/dtextforce_min)
    call summary_variable('ext',iosumextt ,nsubsteps,dtextforce_min,1.0/dtextforce_min)
 endif

end subroutine substep_gr

!----------------------------------------------------------------
!+
!  This is the equivalent of the routine below when no external
!  forces, sink particles or cooling are used
!+
!----------------------------------------------------------------
subroutine substep_sph(dt,npart,xyzh,vxyzu)
 real,    intent(in)    :: dt
 integer, intent(in)    :: npart
 real,    intent(inout) :: xyzh(:,:)
 real,    intent(in)    :: vxyzu(:,:)
 integer :: i
 real    :: tiny_h

 tiny_h = tiny(tiny_h)
 !$omp parallel do default(none) &
 !$omp shared(npart,xyzh,vxyzu,dt,tiny_h) &
 !$omp private(i)
 do i=1,npart
    if (xyzh(4,i) >= tiny_h) then
       !
       ! main position update
       !
       xyzh(1,i) = xyzh(1,i) + dt*vxyzu(1,i)
       xyzh(2,i) = xyzh(2,i) + dt*vxyzu(2,i)
       xyzh(3,i) = xyzh(3,i) + dt*vxyzu(3,i)
    endif
 enddo
 !$omp end parallel do

end subroutine substep_sph

!----------------------------------------------------------------
!+
!  Substepping of external and sink particle forces.
!  Also updates position of all particles even if no external
!  forces applied. This is the internal loop of the RESPA
!  algorithm over the "fast" forces.
!  (Here it can be FSI or Leapfrog)
!+
!----------------------------------------------------------------
subroutine substep(npart,ntypes,nptmass,dtsph,dtextforce,time,xyzh,vxyzu,fext, &
                   xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,&
                   dptmass,fsink_old,nbinmax,ibin_wake,gtgrad,group_info, &
                   bin_info,nmatrix,n_group,n_ingroup,n_sing)
 use io,             only:iverbose,id,master,iprint,fatal
 use options,        only:iexternalforce
 use part,           only:fxyz_ptmass_sinksink,ndptmass
 use io_summary,     only:summary_variable,iosumextr,iosumextt
 use externalforces, only:is_velocity_dependent
 use ptmass,         only:use_fourthorder,use_regnbody,ck,dk,ptmass_check_stars,icreate_sinks
 use subgroup,     only:subgroup_search
 use timing,       only:get_timings,increment_timer,itimer_kick,itimer_kickdrift,itimer_sg_id
 integer,         intent(in)    :: npart,ntypes
 integer,         intent(inout) :: n_group,n_ingroup,n_sing,nptmass
 integer,         intent(inout) :: group_info(:,:)
 real,            intent(in)    :: dtsph,time
 real,            intent(inout) :: dtextforce
 real,            intent(inout) :: xyzh(:,:),vxyzu(:,:),fext(:,:)
 real,            intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:),fxyz_ptmass(:,:),dsdt_ptmass(:,:)
 real,            intent(inout) :: dptmass(ndptmass,nptmass),fsink_old(:,:),gtgrad(:,:),bin_info(:,:)
 real,            intent(inout) :: fxyz_ptmass_tree(:,:)
 integer(kind=1), intent(in)    :: nbinmax
 integer(kind=1), intent(inout) :: ibin_wake(:),nmatrix(nptmass,nptmass)
 logical :: extf_vdep_flag,done,last_step,accreted
 integer :: force_count,nsubsteps,ikicklast
 real    :: timei,time_par,dt,t_end_step
 real    :: dtextforce_min
 real(kind=4) :: t1,t2,tcpu1,tcpu2
!
! determine whether or not to use substepping
!
 if (dtextforce < dtsph) then
    dt = dtextforce
    last_step = .false.
 else
    dt = dtsph
    last_step = .true.
 endif

 timei = time
 time_par = time
 extf_vdep_flag = is_velocity_dependent(iexternalforce)
 t_end_step     = timei + dtsph
 nsubsteps      = 0
 dtextforce_min = huge(dt)
 done           = .false.
 accreted       = .false.

 substeps: do while (timei <= t_end_step .and. .not.done)
    force_count = 0
    timei = timei + dt
    if (abs(dt) < tiny(0.)) call fatal('substepping','dt <= 0 in sink-gas substepping',var='dt',val=dt)
    nsubsteps     = nsubsteps + 1

    if (.not.last_step .and. iverbose > 1 .and. id==master) then
       write(iprint,"(a,f14.6)") '> external/ptmass forces only : t=',timei
    endif
!
! Main integration scheme
!
    call get_timings(t1,tcpu1)
    call kickdrift(dk(1),ck(1),dt,time_par,npart,nptmass,ntypes,xyzh,vxyzu,fext, &
                   xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,dsdt_ptmass,gtgrad, &
                   n_group,n_ingroup,group_info,bin_info)
    call get_timings(t2,tcpu2)
    call increment_timer(itimer_kickdrift,t2-t1,tcpu2-tcpu1)

    call get_force(nptmass,npart,nsubsteps,ntypes,time_par,dtextforce,xyzh,vxyzu,fext,xyzmh_ptmass, &
                   vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,dt,dk(2),force_count,&
                   extf_vdep_flag,bin_info,group_info,nmatrix)

    if (use_fourthorder) then !! FSI 4th order scheme

       ! FSI extrapolation method (Omelyan 2006)
       call get_force(nptmass,npart,nsubsteps,ntypes,time_par,dtextforce,xyzh,vxyzu,fext,xyzmh_ptmass, &
                      vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,dt,dk(2),force_count,&
                      extf_vdep_flag,bin_info,group_info,nmatrix,fsink_old)

       call get_timings(t1,tcpu1)
       call kickdrift(dk(2),ck(2),dt,time_par,npart,nptmass,ntypes,xyzh,vxyzu,fext, &
                      xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,dsdt_ptmass,gtgrad, &
                      n_group,n_ingroup,group_info,bin_info)
       call get_timings(t2,tcpu2)
       call increment_timer(itimer_kickdrift,t2-t1,tcpu2-tcpu1)

       call get_force(nptmass,npart,nsubsteps,ntypes,time_par,dtextforce,xyzh,vxyzu,fext,xyzmh_ptmass, &
                      vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,dt,dk(3),force_count,&
                      extf_vdep_flag,bin_info,group_info,nmatrix)

       call get_timings(t1,tcpu1)
       call kick(dk(3),dt,npart,nptmass,ntypes,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass,&
                 fext,fxyz_ptmass,dsdt_ptmass)
       call get_timings(t2,tcpu2)
       call increment_timer(itimer_kick,t2-t1,tcpu2-tcpu1)
       ikicklast = 3
    else  !! standard leapfrog scheme
       call get_timings(t1,tcpu1)
       call kick(dk(2),dt,npart,nptmass,ntypes,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass,&
                 fext,fxyz_ptmass,dsdt_ptmass)
       call get_timings(t2,tcpu2)
       call increment_timer(itimer_kick,t2-t1,tcpu2-tcpu1)
       ikicklast = 2
    endif

    ! test accretion after sync of all parts
    call accretion(npart,nptmass,ntypes,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass,fext, &
                      fxyz_ptmass,dsdt_ptmass,dptmass,ibin_wake,nbinmax,timei, &
                      fxyz_ptmass_sinksink,accreted)

    if (use_regnbody) then ! identify groups after all changes in position
       call get_timings(t1,tcpu1)
       call subgroup_search(nptmass,n_group,n_ingroup,n_sing,xyzmh_ptmass,&
                            vxyz_ptmass,group_info,bin_info,nmatrix,&
                            dtext=dt)
       call get_timings(t2,tcpu2)
       call increment_timer(itimer_sg_id,t2-t1,tcpu2-tcpu1)
       accreted = .true.
    endif

    if (accreted) then ! if parts accreted then need to recompute force to conserve angular momentum
       call get_force(nptmass,npart,nsubsteps,ntypes,time_par,dtextforce,xyzh,vxyzu,fext,xyzmh_ptmass, &
                      vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,dt,dk(ikicklast),force_count,&
                      extf_vdep_flag,bin_info,group_info,nmatrix)
    endif

    dtextforce_min = min(dtextforce_min,dtextforce)

    if (last_step) then
       done = .true.
    else
       dt = dtextforce
       if (timei + dt > t_end_step) then
          dt = t_end_step - timei
          last_step = .true.
       endif
    endif
 enddo substeps

 if (icreate_sinks == 2) call ptmass_check_stars(xyzmh_ptmass,nptmass,timei)

 if (nsubsteps > 1) then
    if (iverbose >=1 .and. id==master) then
       write(iprint,"(a,i6,3(a,es10.3))") ' using ',nsubsteps,' substeps '//&
             '(dthydro/dtextf =',dtsph/dtextforce_min,'), dt =',dtextforce_min,' dtsph =',dtsph
    endif
    call summary_variable('ext',iosumextr ,nsubsteps,dtsph/dtextforce_min)
    call summary_variable('ext',iosumextt ,nsubsteps,dtextforce_min,1.0/dtextforce_min)
 endif

end subroutine substep

 !----------------------------------------------------------------
 !+
 !  drift routine for the whole system (part and ptmass)
 !+
 !----------------------------------------------------------------

subroutine drift(cki,dt,time_par,npart,nptmass,ntypes,xyzh,xyzmh_ptmass,vxyzu, &
                 vxyz_ptmass,fxyz_ptmass,gtgrad,n_group,n_ingroup,group_info, &
                 bin_info)
 use part, only:isdead_or_accreted,ispinx,ispiny,ispinz,igarg
 use ptmass,   only:ptmass_drift,use_regnbody
 use subgroup, only:subgroup_evolve
 use io  ,     only:id,master
 use mpiutils, only:bcast_mpi
 use timing,   only:get_timings,increment_timer,itimer_sg_evol
 real,    intent(in)    :: dt,cki
 integer, intent(in)    :: npart,nptmass,ntypes
 real,    intent(inout) :: time_par
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 real,    intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,    intent(inout) :: fxyz_ptmass(:,:),gtgrad(:,:),bin_info(:,:)
 integer, intent(in)    :: n_ingroup,n_group
 integer, intent(inout) :: group_info(:,:)
 integer :: i
 real    :: ckdt,tiny_h
 real(kind=4) :: t1,t2,tcpu1,tcpu2

 ckdt = cki*dt
 tiny_h = tiny(tiny_h)

 ! Drift gas particles

 if (npart > 0) then
    !$omp parallel do default(none) &
    !$omp shared(npart,xyzh,vxyzu,ckdt,tiny_h) &
    !$omp private(i)
    do i=1,npart
       if (xyzh(4,i) >= tiny_h) then
          xyzh(1,i) = xyzh(1,i) + ckdt*vxyzu(1,i)
          xyzh(2,i) = xyzh(2,i) + ckdt*vxyzu(2,i)
          xyzh(3,i) = xyzh(3,i) + ckdt*vxyzu(3,i)
       endif
    enddo
    !$omp end parallel do
 endif

 ! Drift sink particles
 if (nptmass>0) then
    if (id==master) then
       if (use_regnbody) then
          call ptmass_drift(nptmass,ckdt,xyzmh_ptmass,vxyz_ptmass,group_info,n_ingroup)
          call get_timings(t1,tcpu1)
          call subgroup_evolve(n_group,time_par,time_par+cki*dt,group_info,bin_info, &
                               xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,gtgrad)
          call get_timings(t2,tcpu2)
          call increment_timer(itimer_sg_evol,t2-t1,tcpu2-tcpu1)
       else
          call ptmass_drift(nptmass,ckdt,xyzmh_ptmass,vxyz_ptmass)
       endif
    endif
    if (use_regnbody) call bcast_mpi(vxyz_ptmass(:,1:nptmass))
    call bcast_mpi(xyzmh_ptmass(:,1:nptmass))
 endif
 time_par = time_par + ckdt !! update time for external potential in force routine

end subroutine drift

 !----------------------------------------------------------------
 !+
 !  kick routine for the whole system (part and ptmass)
 !+
 !----------------------------------------------------------------

subroutine kick(dki,dt,npart,nptmass,ntypes,xyzh,pxyzu,xyzmh_ptmass,pxyz_ptmass, &
                fext,fxyz_ptmass,dsdt_ptmass)
 use part,           only:isdead_or_accreted,iamtype,iamboundary,iphase,ispinx,ispiny,ispinz,igas,ndptmass
 use ptmass,         only:ptmass_kick
 use io,             only:id,master
 use mpiutils,       only:bcast_mpi,reduce_in_place_mpi,reduceall_mpi
 use dim,            only:maxp,maxphase,use_apr
 real,    intent(in)    :: dt,dki
 integer, intent(in)    :: npart,nptmass,ntypes
 real,    intent(inout) :: xyzh(:,:)
 real,    intent(inout) :: pxyzu(:,:),fext(:,:)
 real,    intent(inout) :: xyzmh_ptmass(:,:),pxyz_ptmass(:,:),fxyz_ptmass(:,:),dsdt_ptmass(:,:)
 integer         :: i,itype
 real            :: dkdt,tiny_h

 itype = igas
 dkdt = dki*dt
 tiny_h = tiny(tiny_h)
 !
 ! Kick sink particles
 !
 if (nptmass > 0) then
    if (id==master) then
       call ptmass_kick(nptmass,dkdt,pxyz_ptmass,fxyz_ptmass,xyzmh_ptmass,dsdt_ptmass)
    endif
    call bcast_mpi(pxyz_ptmass(:,1:nptmass))
    call bcast_mpi(xyzmh_ptmass(ispinx,1:nptmass))
    call bcast_mpi(xyzmh_ptmass(ispiny,1:nptmass))
    call bcast_mpi(xyzmh_ptmass(ispinz,1:nptmass))
 endif
 !
 ! Kick gas particles
 !
 if (npart > 0) then
    if (ntypes > 1 .and. maxphase==maxp) then
       !$omp parallel do default(none) &
       !$omp shared(iphase,npart,fext,xyzh,pxyzu,dkdt,tiny_h) &
       !$omp private(i,itype)
       do i=1,npart
          if (xyzh(4,i) >= tiny_h) then
             itype = abs(int(iphase(i)))
             if (itype /= igas) then
                if (iamboundary(itype)) cycle
             endif
             pxyzu(1,i) = pxyzu(1,i) + dkdt*fext(1,i)
             pxyzu(2,i) = pxyzu(2,i) + dkdt*fext(2,i)
             pxyzu(3,i) = pxyzu(3,i) + dkdt*fext(3,i)
          endif
       enddo
       !$omp end parallel do
    else
       !$omp parallel do default(none) &
       !$omp shared(npart,fext,xyzh,pxyzu,dkdt,tiny_h) &
       !$omp private(i)
       do i=1,npart
          if (xyzh(4,i) >= tiny_h) then
             pxyzu(1,i) = pxyzu(1,i) + dkdt*fext(1,i)
             pxyzu(2,i) = pxyzu(2,i) + dkdt*fext(2,i)
             pxyzu(3,i) = pxyzu(3,i) + dkdt*fext(3,i)
          endif
       enddo
       !$omp end parallel do
    endif
 endif

end subroutine kick

!----------------------------------------------------------------
!+
!  kick followed by drift for the whole system (part and ptmass),
!  doing both in a single pass over the gas particles
!+
!----------------------------------------------------------------
subroutine kickdrift(dki,cki,dt,time_par,npart,nptmass,ntypes,xyzh,vxyzu,fext, &
                     xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,dsdt_ptmass,gtgrad, &
                     n_group,n_ingroup,group_info,bin_info)
 use part,     only:isdead_or_accreted,iamtype,iamboundary,iphase,igas
 use dim,      only:maxp,maxphase
 real,    intent(in)    :: dki,cki,dt
 integer, intent(in)    :: npart,nptmass,ntypes
 real,    intent(inout) :: time_par
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:),fext(:,:)
 real,    intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:),fxyz_ptmass(:,:),dsdt_ptmass(:,:)
 real,    intent(inout) :: gtgrad(:,:),bin_info(:,:)
 integer, intent(in)    :: n_ingroup,n_group
 integer, intent(inout) :: group_info(:,:)
 integer :: i,itype
 real    :: dkdt,ckdt,tiny_h
 !
 ! Kick then drift sink particles only
 !
 call kick(dki,dt,0,nptmass,ntypes,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass, &
           fext,fxyz_ptmass,dsdt_ptmass)
 call drift(cki,dt,time_par,0,nptmass,ntypes,xyzh,xyzmh_ptmass,&
            vxyzu,vxyz_ptmass,fxyz_ptmass,gtgrad,n_group,n_ingroup,&
            group_info,bin_info)
 !
 ! Kick then drift gas particles
 !
 dkdt   = dki*dt
 ckdt   = cki*dt
 tiny_h = tiny(tiny_h)
 if (npart > 0) then
    if (ntypes > 1 .and. maxphase==maxp) then
       !$omp parallel do default(none) &
       !$omp shared(iphase,npart,fext,xyzh,vxyzu,dkdt,ckdt,tiny_h) &
       !$omp private(i,itype)
       do i=1,npart
          if (xyzh(4,i) >= tiny_h) then
             itype = abs(int(iphase(i)))
             if (itype == igas .or. .not.iamboundary(itype)) then
                vxyzu(1,i) = vxyzu(1,i) + dkdt*fext(1,i)
                vxyzu(2,i) = vxyzu(2,i) + dkdt*fext(2,i)
                vxyzu(3,i) = vxyzu(3,i) + dkdt*fext(3,i)
             endif
             xyzh(1,i) = xyzh(1,i) + ckdt*vxyzu(1,i)
             xyzh(2,i) = xyzh(2,i) + ckdt*vxyzu(2,i)
             xyzh(3,i) = xyzh(3,i) + ckdt*vxyzu(3,i)
          endif
       enddo
       !$omp end parallel do
    else
       !$omp parallel do default(none) &
       !$omp shared(npart,fext,xyzh,vxyzu,dkdt,ckdt,tiny_h) &
       !$omp private(i)
       do i=1,npart
          if (xyzh(4,i) >= tiny_h) then
             vxyzu(1,i) = vxyzu(1,i) + dkdt*fext(1,i)
             vxyzu(2,i) = vxyzu(2,i) + dkdt*fext(2,i)
             vxyzu(3,i) = vxyzu(3,i) + dkdt*fext(3,i)
             xyzh(1,i) = xyzh(1,i) + ckdt*vxyzu(1,i)
             xyzh(2,i) = xyzh(2,i) + ckdt*vxyzu(2,i)
             xyzh(3,i) = xyzh(3,i) + ckdt*vxyzu(3,i)
          endif
       enddo
       !$omp end parallel do
    endif
 endif

end subroutine kickdrift

 !----------------------------------------------------------------
 !+
 !  Accretion routine interface, checks and accounts accreted particles
 !+
 !----------------------------------------------------------------
subroutine accretion(npart,nptmass,ntypes,xyzh,pxyzu,xyzmh_ptmass,pxyz_ptmass,&
                     fext,fxyz_ptmass,dsdt_ptmass,dptmass,ibin_wake,&
                     nbinmax,timei,fxyz_ptmass_sinksink,accreted)
 use part,           only:isdead_or_accreted,massoftype,iamtype,iamboundary,iphase,ispinx,ispiny,ispinz,igas,ndptmass
 use part,           only:apr_level,aprmassoftype,ihacc,itbirth,is_accretable
 use ptmass,         only:f_acc,ptmass_accrete,pt_write_sinkev,update_ptmass,ptmass_kick,icreate_sinks,h_acc,tmax_acc
 use externalforces, only:accrete_particles
 use options,        only:iexternalforce
 use io  ,           only:id,master,fatal,iprint,iverbose
 use io_summary,     only:summary_accrete,summary_accrete_fail
 use mpiutils,       only:bcast_mpi,reduce_in_place_mpi,reduceall_mpi
 use dim,            only:ind_timesteps,maxp,maxphase,use_apr
 use kernel,         only:radkern,radkern2
 use neighkdtree,    only:listneigh
 use timing,         only:get_timings,increment_timer,itimer_acc
 use ptmass_tree,    only:ptmasskdtree,build_ptmass_tree,get_ptmass_neigh,nfastacc
 integer,         intent(in)    :: npart,nptmass,ntypes
 real,            intent(inout) :: xyzh(:,:)
 real,            intent(inout) :: pxyzu(:,:),fext(:,:)
 real,            intent(inout) :: xyzmh_ptmass(:,:),pxyz_ptmass(:,:),fxyz_ptmass(:,:),dsdt_ptmass(:,:)
 real,            intent(inout) :: dptmass(ndptmass,nptmass)
 real,            intent(inout), optional :: fxyz_ptmass_sinksink(:,:)
 real,            intent(in),    optional :: timei
 integer(kind=1), intent(inout), optional :: ibin_wake(:)
 integer(kind=1), intent(in),    optional :: nbinmax
 logical,         intent(inout), optional :: accreted
 real(kind=4)    :: t1,t2,tcpu1,tcpu2
 integer(kind=1) :: ibin_wakei
 logical         :: was_accreted,fast_acc,near_sink,do_wake,accretable_i
 integer         :: i,k,itype,nfaili,ncheck
 integer         :: naccreted,nfail,nlive,nboundary,nneigh
 real            :: pmassi,xi,yi,zi,hi,fxi,fyi,fzi,accretedmass,tiny_h
 real            :: rsearch,rsearch_sink,dx,dy,dz,r2,r2wake,facc_scale
 real            :: xsink_acc(3,nptmass),hacc2(nptmass)

 call get_timings(t1,tcpu1)

 fast_acc = nptmass > nfastacc

 if (fast_acc) then
    if (icreate_sinks == 2) then
       !--stars (hacc < h_acc) do not accrete, see ptmass_check_acc
       call build_ptmass_tree(xyzmh_ptmass,nptmass,ptmasskdtree,hacc_min=h_acc)
    else
       call build_ptmass_tree(xyzmh_ptmass,nptmass,ptmasskdtree)
    endif
 endif

 ncheck = 0
 rsearch_sink = 0.
 if (nptmass > 0) then
    if (fast_acc) then
       rsearch_sink = maxval(xyzmh_ptmass(ihacc,1:nptmass))
    else
       facc_scale = max(1.,f_acc)
       do k = 1,nptmass
          if (xyzmh_ptmass(4,k) < 0.) cycle
          if (icreate_sinks == 2) then
             if (xyzmh_ptmass(ihacc,k) < h_acc) cycle
             if (xyzmh_ptmass(itbirth,k) + tmax_acc < timei) cycle
          endif
          ncheck = ncheck + 1
          xsink_acc(1,ncheck) = xyzmh_ptmass(1,k)
          xsink_acc(2,ncheck) = xyzmh_ptmass(2,k)
          xsink_acc(3,ncheck) = xyzmh_ptmass(3,k)
          hacc2(ncheck) = (facc_scale*xyzmh_ptmass(ihacc,k))**2
       enddo
    endif
 endif

 itype = igas
 pmassi = massoftype(igas)
 tiny_h = tiny(tiny_h)
 accretedmass = 0.
 nfail        = 0
 naccreted    = 0
 nlive        = 0
 nboundary    = 0
 ibin_wakei   = 0
 dptmass(:,1:nptmass) = 0.
 !$omp parallel do default(none) &
 !$omp shared(maxp,maxphase) &
 !$omp shared(npart,xyzh,pxyzu,fext,iphase,ntypes,massoftype,timei,nptmass) &
 !$omp shared(xyzmh_ptmass,pxyz_ptmass,fxyz_ptmass,f_acc,apr_level,aprmassoftype) &
 !$omp shared(iexternalforce,ptmasskdtree) &
 !$omp shared(nbinmax,ibin_wake,fast_acc,ncheck,xsink_acc,hacc2,tiny_h) &
 !$omp shared(rsearch_sink) &
 !$omp private(i,k,was_accreted,near_sink,do_wake,accretable_i,nfaili) &
 !$omp private(xi,yi,zi,hi,fxi,fyi,fzi,nneigh,rsearch,dx,dy,dz,r2,r2wake) &
 !$omp firstprivate(itype,pmassi,ibin_wakei) &
 !$omp reduction(+:accretedmass) &
 !$omp reduction(+:nfail) &
 !$omp reduction(+:naccreted) &
 !$omp reduction(+:nlive) &
 !$omp reduction(+:nboundary) &
 !$omp reduction(+:dptmass)
 accreteloop: do i=1,npart
    hi = xyzh(4,i)
    if (hi >= tiny_h) then
       accretable_i = .true.
       if (ntypes > 1 .and. maxphase==maxp) then
          itype = abs(int(iphase(i)))
          if (itype /= igas) then
             if (iamboundary(itype)) then
                nboundary = nboundary+1
                cycle accreteloop
             endif
             accretable_i = is_accretable(itype)
          endif
          if (use_apr) then
             pmassi = aprmassoftype(itype,apr_level(i))
          else
             pmassi = massoftype(itype)
          endif
       elseif (use_apr) then
          pmassi = aprmassoftype(igas,apr_level(i))
       endif

       was_accreted = .false.
       if (iexternalforce > 0) then
          call accrete_particles(iexternalforce,xyzh(1,i),xyzh(2,i), &
                                    xyzh(3,i),xyzh(4,i),pmassi,timei,was_accreted)
          if (was_accreted) then
             accretedmass = accretedmass + pmassi
             naccreted = naccreted + 1
             cycle accreteloop
          endif
       endif
       !
       ! accretion onto sink particles
       ! need position, velocities and accelerations of both gas and sinks to be synchronised,
       ! otherwise will not conserve momentum
       !
       if (nptmass > 0) then
          xi = xyzh(1,i)
          yi = xyzh(2,i)
          zi = xyzh(3,i)

          if (.not. fast_acc) then
             if (.not. accretable_i) then
                nfail = nfail + 1
                nlive = nlive + 1
                cycle accreteloop
             endif
             if (ncheck == 0) then
                nlive = nlive + 1
                cycle accreteloop
             endif
             near_sink = .false.
             do_wake   = .false.
             r2wake    = radkern2*hi*hi
             do k = 1,ncheck
                dx = xi - xsink_acc(1,k)
                dy = yi - xsink_acc(2,k)
                dz = zi - xsink_acc(3,k)
                r2 = dx*dx + dy*dy + dz*dz
                if (r2 < hacc2(k)) then
                   near_sink = .true.
                   exit
                elseif (ind_timesteps .and. r2 < r2wake) then
                   do_wake = .true.
                endif
             enddo
             if (.not. near_sink) then
                if (ind_timesteps .and. do_wake) then
                   if (ibin_wake(i) /= nbinmax) ibin_wake(i) = nbinmax
                endif
                nlive = nlive + 1
                cycle accreteloop
             endif
          endif

          fxi = fext(1,i)
          fyi = fext(2,i)
          fzi = fext(3,i)
          if (ind_timesteps) ibin_wakei = ibin_wake(i)
          if (fast_acc) then
             !--sinks within hacc can accrete i, sinks within the kernel radius of i wake it
             rsearch = max(rsearch_sink,radkern*hi)
             call get_ptmass_neigh(ptmasskdtree,(/xi,yi,zi/),rsearch,listneigh,nneigh)

             call ptmass_accrete(1,nptmass,xi,yi,zi,xyzh(4,i),pxyzu(1,i),pxyzu(2,i),pxyzu(3,i),&
                                 fxi,fyi,fzi,itype,pmassi,xyzmh_ptmass,pxyz_ptmass,was_accreted,&
                                 dptmass,timei,f_acc,nbinmax,ibin_wakei,nfaili,listneigh,nneigh)
          else
             call ptmass_accrete(1,nptmass,xi,yi,zi,xyzh(4,i),pxyzu(1,i),pxyzu(2,i),pxyzu(3,i),&
                                 fxi,fyi,fzi,itype,pmassi,xyzmh_ptmass,pxyz_ptmass,was_accreted,&
                                 dptmass,timei,f_acc,nbinmax,ibin_wakei,nfaili)
          endif
          if (was_accreted) then
             naccreted = naccreted + 1
             cycle accreteloop
          else
             if (ind_timesteps) then
                if (ibin_wake(i) /= ibin_wakei) ibin_wake(i) = ibin_wakei
             endif
          endif
          if (nfaili > 1) nfail = nfail + 1
       endif
       nlive = nlive + 1
    endif
 enddo accreteloop
 !$omp end parallel do

 call get_timings(t2,tcpu2)
 call increment_timer(itimer_acc,t2-t1,tcpu2-tcpu1)

 if (npart > 2 .and. nlive < 2 .and. npart /= nboundary) then
    call fatal('step','all particles accreted',var='nlive',ival=nlive)
 endif

!
! reduction of sink particle changes across MPI
!
 if (present(accreted)) accreted = .false.
 if (nptmass > 0) then
    naccreted = int(reduceall_mpi('+',naccreted))
    nfail = int(reduceall_mpi('+',nfail))
    if (naccreted > 0) then
       if (present(accreted)) accreted = .true.
       call reduce_in_place_mpi('+',dptmass(:,1:nptmass))
       if (id==master) call update_ptmass(dptmass,xyzmh_ptmass,pxyz_ptmass,fxyz_ptmass,nptmass)
    endif
    call bcast_mpi(xyzmh_ptmass(:,1:nptmass))
    call bcast_mpi(pxyz_ptmass(:,1:nptmass))
    call bcast_mpi(fxyz_ptmass(:,1:nptmass))
 endif

 if (iverbose >= 2 .and. id==master .and. naccreted /= 0) write(iprint,"(a,es10.3,a,i4,a,i4,a)") &
    'Step: at time ',timei,', ',naccreted,' particles were accreted amongst ',nptmass,' sink(s).'

 if (nptmass > 0) then
    call summary_accrete_fail(nfail)
    call summary_accrete(nptmass)
    ! only write to .ev during substeps if no gas particles present
    if (npart==0) call pt_write_sinkev(nptmass,timei,xyzmh_ptmass,pxyz_ptmass, &
                                          fxyz_ptmass,fxyz_ptmass_sinksink)
 endif

end subroutine accretion

!----------------------------------------------------------------
!+
!  force routine for the whole subsystem. First is computed the
!  sink/sink interaction and extf on sink, then comes forces
!  on gas. sink/gas, extf and damping. Finally there is an
!  update of abundances and temp depending on cooling method
!  during the last force calculation of the substep.
!+
!----------------------------------------------------------------
subroutine get_force(nptmass,npart,nsubsteps,ntypes,timei,dtextforce,xyzh,vxyzu, &
                     fext,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,&
                     dsdt_ptmass,dt,dki,force_count,extf_vdep_flag,bin_info,&
                     group_info,nmatrix,fsink_old,&
                     metrics,metricderivs,metrics_ptmass,metricderivs_ptmass,dens,pxyzu_ptmass,&
                     skip_metric_update,recompute_gr_force)
 use io,              only:iverbose,master,id,iprint,warning,fatal
 use dim,             only:maxp,maxvxyzu,itau_alloc,gr,use_apr,maxptmass,use_sinktree,&
                           h2chemistry,use_krome,do_nucleation,update_muGamma
 use ptmass,          only:get_accel_sink_gas,get_accel_sink_gas_all,get_accel_sink_sink,merge_sinks, &
                           ptmass_vdependent_correction,n_force_order,use_regnbody,&
                           icreate_sinks
 use options,         only:iexternalforce,icooling
 use cooling,         only:cooling_in_step
 use part,            only:maxphase,abundance,nabundances,epot_sinksink,eos_vars,&
                           isdead_or_accreted,iamboundary,igas,iphase,iamtype,massoftype,divcurlv, &
                           fxyz_ptmass_sinksink,dsdt_ptmass_sinksink,dust_temp,tau,&
                           nucleation,idK2,idmu,idkappa,idgamma,imu,igamma,n_group,n_ingroup,n_sing,&
                           apr_level,aprmassoftype,ipert,fgr,igasP,rho
 use cooling_ism,     only:dphot0,abundsi,abundo,abunde,abundc,nabn
 use timestep,        only:bignumber,C_force,dtf_gr_min
 use mpiutils,        only:bcast_mpi,reduce_in_place_mpi,reduceall_mpi
 use damping,         only:apply_damp,idamp,calc_damp
 use externalforces,  only:update_externalforce
 use extern_gr,       only:get_grforce
 use ptmass_radiation,only:get_rad_accel_from_ptmass,isink_radiation
 use subgroup,        only:subgroup_search
 use timing,          only:get_timings,increment_timer,itimer_gasf,itimer_sinksink
 integer,         intent(in)    :: npart,nsubsteps,ntypes
 integer,         intent(inout) :: force_count,nptmass
 real,            intent(inout) :: xyzh(:,:),vxyzu(:,:),fext(:,:)
 real,            intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,            intent(inout) :: fxyz_ptmass(4,maxptmass),dsdt_ptmass(3,maxptmass)
 real,            intent(inout) :: fxyz_ptmass_tree(3,maxptmass)
 real,            intent(inout) :: dtextforce
 real,            intent(in)    :: timei,dki,dt
 logical,         intent(in)    :: extf_vdep_flag
 real,            intent(inout) :: bin_info(7,nptmass)
 integer,         intent(inout) :: group_info(:,:)
 integer(kind=1), intent(inout) :: nmatrix(:,:)
 real,            intent(inout), optional :: fsink_old(4,maxptmass)
 real,            intent(inout), optional :: metrics(:,:,:,:),metricderivs(:,:,:,:)
 real,            intent(inout), optional :: pxyzu_ptmass(:,:),metrics_ptmass(:,:,:,:),metricderivs_ptmass(:,:,:,:)
 real,            intent(in),    optional :: dens(:)
 logical,         intent(in),    optional :: skip_metric_update,recompute_gr_force
 integer              :: merge_ij(nptmass)
 real                 :: ponsubg(nptmass),fxyz_pt(4,nptmass),dsdt_pt(3,nptmass)
 real(kind=4)         :: t1,t2,tcpu1,tcpu2
 integer              :: merge_n
 integer              :: i,itype
 real, save           :: dmdt = 0.
 real                 :: dtf,dtextforcenew,dtsinkgas,dtphi2,fonrmax,tiny_h
 real                 :: fextx,fexty,fextz,xi,yi,zi,pmassi,damp_fac
 real                 :: fonrmaxi,phii,dtphi2i
 real                 :: dkdt,extrapfac
 real                 :: densi,uui,pri,vxyz(3),fext_gr(3),xyz(3)
 logical              :: extrap,last,do_recompute_gr,do_skip_metric_update,do_cooling,done_fast

 if (present(fsink_old)) then
    fsink_old(1:3,1:nptmass) = fxyz_ptmass(1:3,1:nptmass)
    extrap  = .true.
 else
    extrap  = .false.
 endif

 force_count   = force_count + 1
 extrapfac     = (1./24.)*dt**2
 dkdt          = dki*dt
 itype         = igas
 pmassi        = massoftype(igas)
 tiny_h        = tiny(tiny_h)
 dtextforcenew = bignumber
 dtsinkgas     = bignumber
 dtphi2        = bignumber
 fonrmax       = 0
 ponsubg       = 0.
 last          = (force_count == n_force_order)
 do_cooling    = (maxvxyzu >= 4 .and. last .and. &
                  (h2chemistry .or. use_krome .or. do_nucleation .or. update_muGamma .or. &
                  (icooling > 0 .and. cooling_in_step .and. icooling /= 9)))
 do_recompute_gr = .false.
 if (present(recompute_gr_force)) do_recompute_gr = recompute_gr_force
 do_skip_metric_update = .false.
 if (present(skip_metric_update)) do_skip_metric_update = skip_metric_update

 !
 ! cached min GR timestep from kickdrift_gr (global scalar, not per-particle)
 !
 if (gr .and. present(metrics) .and. present(metricderivs) .and. .not. do_recompute_gr) then
    dtextforcenew = min(dtextforcenew,C_force*dtf_gr_min)
 endif

 !
 ! update time-dependent external forces
 !
 call calc_damp(timei, damp_fac)
 if (.not.do_skip_metric_update) then
    call update_externalforce(iexternalforce,timei,dmdt)
 endif
 !
 ! Sink-sink interactions (loop over ptmass in get_accel_sink_sink)
 !
 if (nptmass > 0) then
    call get_timings(t1,tcpu1)
    if (id==master) then
       if (extrap) then
          call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,epot_sinksink,&
                                   dtf,iexternalforce,timei,merge_ij,merge_n,dsdt_ptmass, &
                                   group_info,bin_info,extrapfac,fsink_old)
          if (merge_n > 0) then
             call merge_sinks(timei,nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,&
                              fxyz_ptmass_tree,merge_ij)
             if (use_regnbody) call subgroup_search(nptmass,n_group,n_ingroup,n_sing,xyzmh_ptmass,&
                                                    vxyz_ptmass,group_info,bin_info,nmatrix,dtext=dt)
             call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,epot_sinksink,&
                                      dtf,iexternalforce,timei,merge_ij,merge_n,dsdt_ptmass, &
                                      group_info,bin_info,extrapfac,fsink_old)
          endif
       else
          if (present(metrics_ptmass) .and. present(metricderivs_ptmass)) then
             call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,epot_sinksink,&
                                      dtf,iexternalforce,timei,merge_ij,merge_n,dsdt_ptmass, &
                                      group_info,bin_info,metrics_ptmass=metrics_ptmass,&
                                      metricderivs_ptmass=metricderivs_ptmass,vxyz_ptmass=vxyz_ptmass)
             if (merge_n > 0) then
                ! for GR we have to pass in pxyzu_ptmass instead of vxyz_ptmass to merge_sinks
                call merge_sinks(timei,nptmass,xyzmh_ptmass,pxyzu_ptmass,fxyz_ptmass,&
                                 fxyz_ptmass_tree,merge_ij,metrics_ptmass=metrics_ptmass)
                if (use_regnbody) call subgroup_search(nptmass,n_group,n_ingroup,n_sing,xyzmh_ptmass,&
                                                       vxyz_ptmass,group_info,bin_info,nmatrix,dtext=dt)
                call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,epot_sinksink,&
                                         dtf,iexternalforce,timei,merge_ij,merge_n,dsdt_ptmass, &
                                         group_info,bin_info,metrics_ptmass=metrics_ptmass,&
                                         metricderivs_ptmass=metricderivs_ptmass,vxyz_ptmass=vxyz_ptmass,&
                                         recompute_gr_force=.true.)
             endif
          else
             call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,epot_sinksink,&
                                      dtf,iexternalforce,timei,merge_ij,merge_n,dsdt_ptmass, &
                                      group_info,bin_info)
             if (merge_n > 0) then
                call merge_sinks(timei,nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,&
                                 fxyz_ptmass_tree,merge_ij)
                if (use_regnbody) call subgroup_search(nptmass,n_group,n_ingroup,n_sing,xyzmh_ptmass,&
                                                       vxyz_ptmass,group_info,bin_info,nmatrix,dtext=dt)
                call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,epot_sinksink,&
                                         dtf,iexternalforce,timei,merge_ij,merge_n,dsdt_ptmass, &
                                         group_info,bin_info)
             endif
          endif
       endif
       if (iverbose >= 2) write(iprint,*) 'dt(sink-sink) = ',C_force*dtf
       if (last) then
          fxyz_ptmass_sinksink(:,1:nptmass) = fxyz_ptmass(:,1:nptmass)
          dsdt_ptmass_sinksink(:,1:nptmass) = dsdt_ptmass(:,1:nptmass)
       endif
    else
       fxyz_ptmass(:,1:nptmass) = 0.
       dsdt_ptmass(:,1:nptmass) = 0.
    endif
    call bcast_mpi(epot_sinksink)
    call bcast_mpi(dtf)
    if (icreate_sinks==2) then
       call bcast_mpi(nptmass)
    endif
    dtextforcenew = min(dtextforcenew,C_force*dtf)
    call get_timings(t2,tcpu2)
    call increment_timer(itimer_sinksink,t2-t1,tcpu2-tcpu1)
 endif

 !
 !-- Forces on gas particles (Sink/gas,extf,damp,cooling,rad pressure)
 !
 call get_timings(t1,tcpu1)

 done_fast = .false.
 if (nptmass > 0 .and. .not. use_sinktree .and. .not. gr .and. iexternalforce == 0 .and. &
     idamp == 0 .and. isink_radiation == 0 .and. .not. do_cooling) then
    if (extrap) then
       call get_accel_sink_gas_all(nptmass,npart,ntypes,xyzh,fext,iphase,apr_level, &
                                   xyzmh_ptmass,fxyz_ptmass,fonrmax,dtphi2, &
                                   last,extrapfac,done_fast,fsink_old)
    else
       call get_accel_sink_gas_all(nptmass,npart,ntypes,xyzh,fext,iphase,apr_level, &
                                   xyzmh_ptmass,fxyz_ptmass,fonrmax,dtphi2, &
                                   last,extrapfac,done_fast)
    endif
 endif

 if (.not. done_fast) then
    fxyz_pt = 0.
    dsdt_pt = 0.
    !$omp parallel default(none) &
    !$omp shared(maxp,maxphase,use_sinktree) &
    !$omp shared(npart,nptmass,xyzh,vxyzu,xyzmh_ptmass,fext) &
    !$omp shared(eos_vars,dust_temp,idamp,damp_fac,abundance,iphase,ntypes,massoftype,dens,rho) &
    !$omp shared(dkdt,dt,timei,iexternalforce,extf_vdep_flag,do_cooling,aprmassoftype,apr_level) &
    !$omp shared(divcurlv,dphot0,nucleation,extrap,tiny_h) &
    !$omp shared(abundc,abundo,abundsi,abunde,extrapfac,fsink_old) &
    !$omp shared(isink_radiation,itau_alloc,tau,bin_info) &
    !$omp shared(metrics,metricderivs,metrics_ptmass,metricderivs_ptmass,C_force) &
    !$omp shared(fgr,do_recompute_gr) &
    !$omp private(fextx,fexty,fextz,xi,yi,zi) &
    !$omp private(i,fonrmaxi,dtphi2i,phii,dtf) &
    !$omp private(densi,uui,pri,xyz,vxyz,fext_gr) &
    !$omp firstprivate(pmassi,itype) &
    !$omp reduction(min:dtextforcenew,dtphi2) &
    !$omp reduction(max:fonrmax) &
    !$omp reduction(+:fxyz_pt,dsdt_pt,ponsubg)
    !$omp do
    do i=1,npart
       if (xyzh(4,i) >= tiny_h) then
          if (ntypes > 1 .and. maxphase==maxp) then
             itype  = abs(int(iphase(i)))
             if (use_apr) then
                pmassi = aprmassoftype(itype,apr_level(i))
             else
                pmassi = massoftype(itype)
             endif
          elseif (use_apr) then
             pmassi = aprmassoftype(igas,apr_level(i))
          endif
          fextx = 0.
          fexty = 0.
          fextz = 0.
          if (extrap) then
             xi = xyzh(1,i) + extrapfac*fext(1,i)
             yi = xyzh(2,i) + extrapfac*fext(2,i)
             zi = xyzh(3,i) + extrapfac*fext(3,i)
          else
             xi = xyzh(1,i)
             yi = xyzh(2,i)
             zi = xyzh(3,i)
          endif
          if (nptmass > 0 .and. .not. use_sinktree) then
             if (extrap) then
                call get_accel_sink_gas(nptmass,xi,yi,zi,xyzh(4,i),xyzmh_ptmass,&
                                        fextx,fexty,fextz,phii,pmassi,fxyz_pt, &
                                        dsdt_pt,fonrmaxi,dtphi2i,bin_info,ponsubg,&
                                        extrapfac,fsink_old)
             else
                call get_accel_sink_gas(nptmass,xi,yi,zi,xyzh(4,i),xyzmh_ptmass,&
                                        fextx,fexty,fextz,phii,pmassi,fxyz_pt,&
                                        dsdt_pt,fonrmaxi,dtphi2i,bin_info,ponsubg)
             endif
             fonrmax = max(fonrmax,fonrmaxi)
             dtphi2  = min(dtphi2,dtphi2i)
          endif

          !
          ! compute and add external forces
          !
          if (gr .and. present(metrics) .and. present(metricderivs)) then
             ! in GR the force is sqrt(-g)*Tmunu/rho*dg_munu/dx^i
             vxyz  = vxyzu(1:3,i)
             uui   = vxyzu(4,i)
             densi = dens(i)
             pri   = eos_vars(igasP,i)
             if (do_recompute_gr) then
                call get_grforce(xyzh(:,i),metrics(:,:,:,i),metricderivs(:,:,:,i),vxyz,densi,uui,pri,fext_gr,dtf)
                fgr(1:3,i) = fext_gr
                dtextforcenew = min(dtextforcenew,C_force*dtf)
             else
                fext_gr = fgr(1:3,i)
             endif
             fextx = fextx + fext_gr(1)
             fexty = fexty + fext_gr(2)
             fextz = fextz + fext_gr(3)
          elseif (.not. gr .and. iexternalforce > 0) then
             call get_external_force_gas(xi,yi,zi,xyzh(4,i),vxyzu(1,i), &
                                         vxyzu(2,i),vxyzu(3,i),timei,i, &
                                         dtextforcenew,dtf,dkdt,fextx,fexty, &
                                         fextz,extf_vdep_flag,iexternalforce,rho(i))
          endif
          !
          ! damping
          !
          if (idamp > 0) then
             xyz = (/xi,yi,zi/)
             call apply_damp(fextx, fexty, fextz, vxyzu(1:3,i), xyz, damp_fac)
          endif
          !
          ! Radiation pressure force with isink_radiation
          !
          if (nptmass > 0 .and. isink_radiation > 0) then
             if (extrap) then
                if (itau_alloc == 1) then
                   call get_rad_accel_from_ptmass(nptmass,npart,i,xi,yi,zi,xyzmh_ptmass,fextx,fexty,fextz, &
                                                  tau=tau,fsink_old=fsink_old,extrapfac=extrapfac)
                else
                   call get_rad_accel_from_ptmass(nptmass,npart,i,xi,yi,zi,xyzmh_ptmass,fextx,fexty,fextz, &
                                                  fsink_old=fsink_old,extrapfac=extrapfac)
                endif
             else
                if (itau_alloc == 1) then
                   call get_rad_accel_from_ptmass(nptmass,npart,i,xi,yi,zi,xyzmh_ptmass,fextx,fexty,fextz,tau)
                else
                   call get_rad_accel_from_ptmass(nptmass,npart,i,xi,yi,zi,xyzmh_ptmass,fextx,fexty,fextz)
                endif
             endif
          endif

          fext(1,i) = fextx
          fext(2,i) = fexty
          fext(3,i) = fextz
          !
          ! temperature and abundances update (only done during the last force calculation of the substep)
          !
          if (do_cooling .and. itype==igas) then
             call cooling_abundances_update(i,pmassi,xyzh,vxyzu,eos_vars,abundance,nucleation,dust_temp, &
                                            divcurlv,abundc,abunde,abundo,abundsi,dt,dphot0)
          endif
       endif
    enddo
    !$omp enddo
    !$omp end parallel
    if (nptmass > 0 .and. .not. use_sinktree) then
       fxyz_ptmass(1:3,1:nptmass) = fxyz_ptmass(1:3,1:nptmass) + fxyz_pt(1:3,1:nptmass)
       dsdt_ptmass(1:3,1:nptmass) = dsdt_ptmass(1:3,1:nptmass) + dsdt_pt(1:3,1:nptmass)
    endif
 endif
 call get_timings(t2,tcpu2)
 call increment_timer(itimer_gasf,t2-t1,tcpu2-tcpu1)

 if (use_regnbody) bin_info(ipert,1:nptmass) = bin_info(ipert,1:nptmass) + ponsubg(1:nptmass)

 if (nptmass > 0) then
    call reduce_in_place_mpi('+',fxyz_ptmass(:,1:nptmass))
    call reduce_in_place_mpi('+',dsdt_ptmass(:,1:nptmass))
    if (id==master .and. extf_vdep_flag) then
       call ptmass_vdependent_correction(nptmass,dkdt,vxyz_ptmass,fxyz_ptmass,xyzmh_ptmass,iexternalforce)
    endif
 endif

 if (last) then
    if (nptmass > 0) then
       if (fonrmax > 0.) then
          dtsinkgas = min(dtsinkgas,C_force*1./sqrt(fonrmax),C_force*sqrt(dtphi2))
       endif
       if (iverbose >= 2) write(iprint,*) nsubsteps,'dt(ext/sink-sink) = ',dtextforcenew,', dt(sink-gas) = ',dtsinkgas
       dtextforcenew = min(dtextforcenew,dtsinkgas)
    endif

    dtextforcenew = reduceall_mpi('min',dtextforcenew)
    dtextforce = dtextforcenew
 endif

end subroutine get_force

!-----------------------------------------------------------------------------------
!+
! Update of abundances and internal energy using cooling method (see cooling module)
! NOTE: The chemistry and cooling here is implicitly calculated.  That is,
!       dt is *passed in* to the chemistry & cooling routines so that the
!       output will be at the correct time of time + dt.  Since this is
!       implicit, there is no cooling timestep.  Explicit cooling is
!       calculated in force and requires a cooling timestep.
!+
!------------------------------------------------------------------------------------
subroutine cooling_abundances_update(i,pmassi,xyzh,vxyzu,eos_vars,abundance,nucleation,dust_temp, &
                                     divcurlv,abundc,abunde,abundo,abundsi,dt,dphot0)
 use dim,             only:h2chemistry,use_krome
 use part,            only:idK2,idmu,idkappa,idgamma,imu,igamma,nabundances,imu,itemp,rho,iX,iZ
 use cooling_ism,     only:nabn,dphotflag
 use options,         only:icooling
 use chem,            only:update_abundances,get_dphot
 use dust_formation,  only:evolve_dust,calc_muGamma
 use cooling,         only:energ_cooling,cooling_in_step
#ifdef KROME
 use part,            only: T_gas_cool
 use krome_interface, only:update_krome
 real                        :: ui
#else
 use dim,             only:do_nucleation,update_muGamma,store_dust_temperature
 real                        :: pH,pH_tot
#endif
 real,         intent(inout) :: vxyzu(:,:),xyzh(:,:)
 real,         intent(inout) :: eos_vars(:,:),abundance(:,:)
 real,         intent(inout) :: nucleation(:,:),dust_temp(:)
 real(kind=4), intent(in)    :: divcurlv(:,:)
 real,         intent(inout) :: abundc,abunde,abundo,abundsi
 real(kind=8), intent(in)    :: dphot0
 real,         intent(in)    :: dt,pmassi
 integer,      intent(in)    :: i

 real :: dudtcool,rhoi,dphot
 real :: abundi(nabn)

 dudtcool = 0.
 rhoi = rho(i)
 !
 ! CHEMISTRY
 !
 if (h2chemistry) then
    !
    ! Get updated abundances of all species, updates 'chemarrays',
    !
    dphot = get_dphot(dphotflag,dphot0,xyzh(1,i),xyzh(2,i),xyzh(3,i))
    call update_abundances(vxyzu(4,i),rhoi,abundance(:,i),nabundances,&
               dphot,dt,abundi,nabn,eos_vars(imu,i),abundc,abunde,abundo,abundsi)
 endif
#ifdef KROME
 ! evolve chemical composition and determine new internal energy
 ! Krome also computes cooling function but only associated with chemical processes
 ui = vxyzu(4,i)
 call update_krome(dt,xyzh(:,i),ui,rhoi,abundance(:,i),eos_vars(igamma,i),eos_vars(imu,i),T_gas_cool(i))
 dudtcool = (ui-vxyzu(4,i))/dt
#else
 !evolve dust chemistry and compute dust cooling
 if (do_nucleation) then
    call evolve_dust(dt, xyzh(:,i), vxyzu(4,i), nucleation(:,i), dust_temp(i), rhoi)
    eos_vars(imu,i)    = nucleation(idmu,i)
    eos_vars(igamma,i) = nucleation(idgamma,i)
 elseif (update_muGamma) then
    call calc_muGamma(rhoi,eos_vars(itemp,i),eos_vars(imu,i),eos_vars(igamma,i),pH,pH_tot)
 endif
 !
 ! COOLING
 !
 if (icooling > 0 .and. cooling_in_step .and. icooling/=9) then
    if (h2chemistry) then
       !
       ! Call cooling routine, requiring total density, some distance measure and
       ! abundances in the 'abund' format
       !
       call energ_cooling(xyzh(1,i),xyzh(2,i),xyzh(3,i),vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,&
                 dust_temp(i),eos_vars(imu,i), eos_vars(igamma,i),abund_in=abundi,&
                 X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
    elseif (store_dust_temperature) then
       ! cooling with stored dust temperature
       if (do_nucleation) then
          call energ_cooling(xyzh(1,i),xyzh(2,i),xyzh(3,i),vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,&
                    dust_temp(i),nucleation(idmu,i),nucleation(idgamma,i),nucleation(idK2,i),nucleation(idkappa,i),&
                    X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
       elseif (update_muGamma) then
          call energ_cooling(xyzh(1,i),xyzh(2,i),xyzh(3,i),vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,&
                    dust_temp(i),eos_vars(imu,i), eos_vars(igamma,i),&
                    X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
       else
          call energ_cooling(xyzh(1,i),xyzh(2,i),xyzh(3,i),vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,dust_temp(i),&
               X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
       endif
    else
       ! cooling without stored dust temperature
       call energ_cooling(xyzh(1,i),xyzh(2,i),xyzh(3,i),vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,&
                          mu_in=eos_vars(imu,i),ipart=i,X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
    endif
 endif
#endif
 ! update internal energy
 if (icooling == 9) dudtcool = 0.
 if (cooling_in_step .or. use_krome) vxyzu(4,i) = vxyzu(4,i) + dt * dudtcool

end subroutine cooling_abundances_update

 !----------------------------------------------------------------
 !+
 !  routine for external force applied on gas particle
 !+
 !----------------------------------------------------------------
subroutine get_external_force_gas(xi,yi,zi,hi,vxi,vyi,vzi,timei,i,dtextforcenew,dtf,dkdt, &
                                 fextx,fexty,fextz,extf_is_velocity_dependent,iexternalforce,rhoi)
 use timestep,       only:C_force
 use externalforces, only:externalforce,update_vdependent_extforce
 real,    intent(in)    :: xi,yi,zi,hi,vxi,vyi,vzi,timei,dkdt,rhoi
 real,    intent(inout) :: dtextforcenew,dtf,fextx,fexty,fextz
 integer, intent(in)    :: iexternalforce,i
 logical, intent(in)    :: extf_is_velocity_dependent
 real :: fextxi,fextyi,fextzi,poti
 real :: fextv(3)

 call externalforce(iexternalforce,xi,yi,zi,hi, &
                    timei,fextxi,fextyi,fextzi,poti,dtf,ii=i,rhoi=rhoi)

 dtextforcenew = min(dtextforcenew,C_force*dtf)

 fextx = fextx + fextxi
 fexty = fexty + fextyi
 fextz = fextz + fextzi
!
!  Velocity-dependent external forces require special handling
!  in leapfrog (corrector is implicit)
!
 if (extf_is_velocity_dependent) then
    fextxi = fextx
    fextyi = fexty
    fextzi = fextz
    call update_vdependent_extforce(iexternalforce,vxi,vyi,vzi,&
                                    fextxi,fextyi,fextzi,fextv,dkdt,xi,yi,zi)
    fextx = fextx + fextv(1)
    fexty = fexty + fextv(2)
    fextz = fextz + fextv(3)
 endif

end subroutine get_external_force_gas

!----------------------------------------------------------------
! +
! routine for calculating prediction step on gas in GR code
! +
!----------------------------------------------------------------
subroutine kickdrift_gr(dt,npart,nptmass,nsubsteps,xyzh,vxyzu,pxyzu,dens,metrics,metricderivs,fext,timei,&
                        xyzmh_ptmass,vxyz_ptmass,pxyzu_ptmass,fxyz_ptmass,metrics_ptmass,metricderivs_ptmass,dsdt_ptmass)
 use part,           only:isdead_or_accreted,rho,&
                          eos_vars,igamma,itemp,igasP,ien_type,fgr
 use extern_gr,      only:get_grforce
 use io,             only:warning,id,master,iverbose,iprint
 use cons2primsolver,only:conservative2primitive
 use timestep,       only:ptol,xtol,bignumber,dtf_gr_min
 use metric_tools,   only:pack_metric,pack_metricderivs
 use metric,         only:update_metric
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:),fext(:,:),pxyzu(:,:),dens(:)
 real,    intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:),fxyz_ptmass(:,:),pxyzu_ptmass(:,:)
 real,    intent(inout) :: metrics_ptmass(:,:,:,:),metrics(:,:,:,:)
 real,    intent(inout) :: metricderivs_ptmass(:,:,:,:),metricderivs(:,:,:,:),dsdt_ptmass(:,:)
 real,    intent(in)    :: timei,dt
 integer, intent(in)    :: npart,nsubsteps
 integer, intent(inout) :: nptmass

 integer :: i,its,ierr,pitsmax,xitsmax
 integer, parameter :: itsmax = 50
 logical :: converged
 real    :: hi,eni,uui
 real    :: hdt
 real    :: densi,pri,gammai,tempi,rhoi
 real    :: pmom_err,x_err,perrmax,xerrmax
 real    :: pprev(3),xyz_prev(3),fstar(3),vxyz_star(3),xyz(3),pxyz(3),vxyz(3),fexti(3),fprev(3),dtf

 dtf_gr_min = bignumber

 pitsmax = 0
 xitsmax = 0
 perrmax = 0.
 xerrmax = 0.
 hdt = 0.5*dt
 call update_metric(timei)
 !
 ! predictor step for gas particles
 !
 !$omp parallel do default(none) &
 !$omp shared(xyzh,npart,pxyzu,vxyzu,rho) &
 !$omp shared(hdt,dens,eos_vars,ien_type,metrics,metrics_ptmass) &
 !$omp shared(metricderivs,fext,ptol,dt,xtol,fgr,nsubsteps) &
 !$omp private(eni,uui,densi,pri,gammai,tempi,rhoi) &
 !$omp private(i,hi,its,converged,ierr,pmom_err,x_err) &
 !$omp private(pprev,xyz_prev,fstar,vxyz_star,xyz,pxyz,vxyz,fexti,fprev,dtf) &
 !$omp reduction(min:dtf_gr_min) &
 !$omp reduction(max:pitsmax,perrmax) &
 !$omp reduction(max:xitsmax,xerrmax)
 predictor: do i=1,npart
    xyz(1) = xyzh(1,i)
    xyz(2) = xyzh(2,i)
    xyz(3) = xyzh(3,i)
    hi     = xyzh(4,i)
    if (.not.isdead_or_accreted(hi)) then

       its       = 0
       converged = .false.
       !
       ! local copies of arrays
       !
       pxyz(1:3) = pxyzu(1:3,i)
       eni       = pxyzu(4,i)
       vxyz(1:3) = vxyzu(1:3,i)
       uui       = vxyzu(4,i)
       fexti     = fext(1:3,i)

       pxyz = pxyz + hdt*fexti  ! pmom_star

       !-- unpack thermo variables for the first guess in cons2prim
       densi     = dens(i)
       pri       = eos_vars(igasP,i)
       gammai    = eos_vars(igamma,i)
       tempi     = eos_vars(itemp,i)
       rhoi      = rho(i)
       ! since fext includes both the sink-gas interaction and the external force,
       ! we need to work out the "previous" force from the metric derivatives in order
       ! to perform the pmom_iterations
       if (nsubsteps > 1) then
          fprev = fgr(1:3,i)
       else
          call get_grforce(xyzh(:,i),metrics(:,:,:,i),metricderivs(:,:,:,i),vxyz,densi,uui,pri,fstar)
          fprev = fstar
       endif
       fexti = fexti - fprev

       ! Note: grforce needs derivatives of the metric,
       ! which do not change between pmom iterations
       pmom_iterations: do while (its <= itsmax .and. .not. converged)
          its = its + 1
          pprev = pxyz
          call conservative2primitive(xyz,metrics(:,:,:,i),vxyz,densi,uui,pri,&
                                      tempi,gammai,rhoi,pxyz,eni,ierr,ien_type)
          if (ierr > 0) call warning('cons2primsolver [in substep_gr gas (a)]','enthalpy did not converge',i=i)
          ! calculate the force on gas particles using new vxyz
          call get_grforce(xyzh(:,i),metrics(:,:,:,i),metricderivs(:,:,:,i),vxyz,densi,uui,pri,fstar)

          pxyz = pprev + hdt*(fstar - fprev)
          pmom_err = maxval(abs(pxyz - pprev))
          if (pmom_err < ptol) converged = .true.
          fprev = fstar
       enddo pmom_iterations
       fexti = fexti + fstar

       if (its > itsmax) call warning('kickdrift_gr gas',&
                              'max # of pmom iterations',var='pmom_err',val=pmom_err)

       pitsmax = max(its,pitsmax)
       perrmax = max(pmom_err,perrmax)

       ! recalculate velocity for the new pxyz
       call conservative2primitive(xyz,metrics(:,:,:,i),vxyz,densi,uui,pri,tempi,&
                                   gammai,rhoi,pxyz,eni,ierr,ien_type)
       if (ierr > 0) call warning('cons2primsolver [in kickdrift_gr gas (b)]','enthalpy did not converge',i=i)
       xyz = xyz + dt*vxyz
       call pack_metric(xyz,metrics(:,:,:,i))

       ! reset for xyz_iterations
       its       = 0
       converged = .false.
       vxyz_star = vxyz
       ! Note: since particle positions change between iterations
       ! the metric and its derivatives need to be updated.
       ! cons2prim does not require derivatives of the metric,
       ! so those can updated once the iterations are complete
       ! in order to reduce the number of computations.
       xyz_iterations: do while (its <= itsmax .and. .not. converged)
          its      = its + 1
          xyz_prev = xyz
          call conservative2primitive(xyz,metrics(:,:,:,i),vxyz_star,densi,uui,&
                                      pri,tempi,gammai,rhoi,pxyz,eni,ierr,ien_type)
          if (ierr > 0) call warning('cons2primsolver [in kickdrift_gr gas (c)]','enthalpy did not converge',i=i)
          xyz  = xyz_prev + hdt*(vxyz_star - vxyz)
          x_err = maxval(abs(xyz-xyz_prev))
          if (x_err < xtol) converged = .true.
          vxyz = vxyz_star
          ! UPDATE METRIC HERE
          call pack_metric(xyz,metrics(:,:,:,i))
       enddo xyz_iterations

       call pack_metricderivs(xyz,metricderivs(:,:,:,i))
       if (its > itsmax ) call warning('kickdrift_gr gas','Reached max number of x iterations. x_err ',val=x_err)
       xitsmax = max(its,xitsmax)
       xerrmax = max(x_err,xerrmax)

       ! cache GR force at final predictor state for get_force
       xyzh(1:3,i) = xyz(1:3)
       call get_grforce(xyzh(:,i),metrics(:,:,:,i),metricderivs(:,:,:,i),vxyz,densi,uui,pri,&
                        fgr(1:3,i),dtf)
       dtf_gr_min = min(dtf_gr_min,dtf)

       ! re-pack arrays back where they belong
       pxyzu(1:3,i) = pxyz(1:3)
       vxyzu(1:3,i) = vxyz(1:3)
       vxyzu(4,i) = uui
       fext(:,i)  = fexti ! update fext with new force (this isn't actually used as next step calls get_force)
       dens(i) = densi
       eos_vars(igasP,i)  = pri
       eos_vars(itemp,i)  = tempi
       eos_vars(igamma,i) = gammai

    endif
 enddo predictor
 !$omp end parallel do

 if (iverbose >= 2 .and. id==master) then
    write(iprint,*)                '------ Iterations summary: -------------------------------'
    write(iprint,"(a,i2,a,f14.6)") 'Most pmom iterations = ',pitsmax,' | max error = ',perrmax
    write(iprint,"(a,i2,a,f14.6)") 'Most xyz  iterations = ',xitsmax,' | max error = ',xerrmax
    write(iprint,*)
 endif

 ! perform predictor step for the sink particles
 call kickdrift_grsink(dt,nptmass,nsubsteps,xyzmh_ptmass,vxyz_ptmass,pxyzu_ptmass,&
                       fxyz_ptmass,metrics_ptmass,metricderivs_ptmass,dsdt_ptmass)

end subroutine kickdrift_gr

 !----------------------------------------------------------
 !+
 ! routine for calculating prediction step for sink
 !+
 !----------------------------------------------------------
subroutine kickdrift_grsink(dt,nptmass,nsubsteps,xyzmh_ptmass,vxyz_ptmass,pxyzu_ptmass,&
                            fxyz_ptmass,metrics_ptmass,metricderivs_ptmass,dsdt_ptmass)

 use io,             only:warning,id,master,iverbose,iprint
 use cons2primsolver,only:conservative2primitive
 use timestep,       only:ptol,xtol,bignumber,dtf_gr_ptmass_min
 use extern_gr,      only:get_grforce
 use metric_tools,   only:pack_metric,pack_metricderivs
 use part,           only:ispinx,ispiny,ispinz,iJ2,fgr_ptmass

 real,    intent(in)    :: dt
 integer, intent(in)    :: nptmass,nsubsteps
 real,    intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:),fxyz_ptmass(:,:),pxyzu_ptmass(:,:)
 real,    intent(inout) :: metrics_ptmass(:,:,:,:),metricderivs_ptmass(:,:,:,:),dsdt_ptmass(:,:)

 real       :: hi,pmassi,uui,eni
 real       :: densi,pri,gammai,tempi,rhoi
 real       :: pmom_err,x_err,hdt
 real       :: perrmax,xerrmax
 integer    :: i,its,ierr
 integer    :: pitsmax,xitsmax
 integer, parameter :: itsmax = 50
 logical    :: converged
 real       :: pprev(3),xyz_prev(3),fstar(3),vxyz_star(3),xyzhi(4),pxyz(3),vxyz(3),fexti(3),fprev(3),dtf

 dtf_gr_ptmass_min = bignumber
 pitsmax = 0
 xitsmax = 0
 perrmax = 0.
 xerrmax = 0.
 hdt = 0.5*dt
 !---------------------------
 ! predictor during substeps
 !---------------------------
 !$omp parallel do default(none) &
 !$omp shared(xyzmh_ptmass,nptmass) &
 !$omp shared(pxyzu_ptmass,vxyz_ptmass,hdt) &
 !$omp shared(metrics_ptmass,metricderivs_ptmass,dsdt_ptmass) &
 !$omp shared(fxyz_ptmass,ptol,dt,xtol,fgr_ptmass,nsubsteps) &
 !$omp private(hi,i,pmassi,its,converged) &
 !$omp private(uui,eni,gammai,densi,tempi,rhoi,pri) &
 !$omp private(ierr,pmom_err,x_err) &
 !$omp private(pprev,xyz_prev,fstar,vxyz_star,xyzhi,pxyz,vxyz,fexti,fprev,dtf) &
 !$omp reduction(min:dtf_gr_ptmass_min) &
 !$omp reduction(max:pitsmax,perrmax) &
 !$omp reduction(max:xitsmax,xerrmax)
 predictor_sink: do i=1,nptmass
    ! get_grforce function requires the array with positions and smoothing length
    ! hence, we create a separate array to store that information.
    xyzhi(1) = xyzmh_ptmass(1,i)
    xyzhi(2) = xyzmh_ptmass(2,i)
    xyzhi(3) = xyzmh_ptmass(3,i)
    pmassi   = xyzmh_ptmass(4,i)
    hi       = xyzmh_ptmass(5,i)
    xyzhi(4) = hi

    if (pmassi > 0.) then
       its = 0
       converged = .false.
       !
       ! make local copies of array quantities
       !
       pxyz(1:3) = pxyzu_ptmass(1:3,i)
       eni = 0. ! set energy of the sink as 0.
       vxyz(1:3) = vxyz_ptmass(1:3,i)
       uui = 0.
       fexti = fxyz_ptmass(1:3,i) ! includes both the sink-gas interaction and the external force

       pxyz  = pxyz + hdt*fexti

       if (xyzmh_ptmass(iJ2,i) > 0.) then
          xyzmh_ptmass(ispinx,i) = xyzmh_ptmass(ispinx,i) + hdt*dsdt_ptmass(1,i)
          xyzmh_ptmass(ispiny,i) = xyzmh_ptmass(ispiny,i) + hdt*dsdt_ptmass(2,i)
          xyzmh_ptmass(ispinz,i) = xyzmh_ptmass(ispinz,i) + hdt*dsdt_ptmass(3,i)
       endif

       !-- define thermodynamic variables for the first guess in cons2prim.
       densi  = 1.
       pri    = 0.
       gammai = 0.
       tempi  = 0.
       rhoi   = 1.
       ! since fext includes both the sink-gas interaction and the external force,
       ! we need to work out the "previous" force from the metric derivatives in order
       ! to perform the pmom_iterations
       if (nsubsteps > 1) then
          fprev = fgr_ptmass(1:3,i)
       else
          call get_grforce(xyzhi,metrics_ptmass(:,:,:,i),metricderivs_ptmass(:,:,:,i),vxyz,densi,uui,pri,fstar)
          fprev = fstar
       endif
       fexti = fexti - fprev
       ! Note: grforce needs derivatives of the metric,
       ! which do not change between pmom iterations
       pmom_iterations: do while (its <= itsmax .and. .not. converged)
          its   = its + 1
          pprev = pxyz
          ! calculate the velocity for new pxyz value
          call conservative2primitive(xyzhi(1:3),metrics_ptmass(:,:,:,i),vxyz,densi,uui,pri,&
                                      tempi,gammai,rhoi,pxyz,eni,ierr,1)
          if (ierr > 0) call warning('cons2primsolver [in substep_gr sink(a)]','enthalpy did not converge',i=i)
          call get_grforce(xyzhi,metrics_ptmass(:,:,:,i),metricderivs_ptmass(:,:,:,i),vxyz,densi,uui,pri,fstar)

          ! updated pxyz
          pxyz = pprev + hdt*(fstar - fprev)
          pmom_err = maxval(abs(pxyz - pprev))
          if (pmom_err < ptol) converged = .true.
          fprev = fstar
       enddo pmom_iterations
       fexti = fexti + fstar

       if (its > itsmax) call warning('substep_gr sink',&
                              'max # of pmom iterations',var='pmom_err',val=pmom_err)
       ! save the max pitsmax and pmom_err values
       pitsmax = max(its,pitsmax)
       perrmax = max(pmom_err,perrmax)

       ! recalculate velocity for new momentum array
       call conservative2primitive(xyzhi(1:3),metrics_ptmass(:,:,:,i),vxyz,densi,uui,pri,tempi,&
                                   gammai,rhoi,pxyz,eni,ierr,1)
       if (ierr > 0) call warning('cons2primsolver [in substep_gr sink(b)]','enthalpy did not converge',i=i)

       xyzhi(1:3) = xyzhi(1:3) + dt*vxyz
       call pack_metric(xyzhi(1:3),metrics_ptmass(:,:,:,i))

       its       = 0
       converged = .false.
       vxyz_star = vxyz
       ! Note: since particle positions change between iterations
       ! the metric and its derivatives need to be updated.
       ! cons2prim does not require derivatives of the metric,
       ! so those can updated once the iterations are complete
       ! in order to reduce the number of computations.
       xyz_iterations: do while(its <= itsmax .and. .not. converged)
          its      = its + 1
          xyz_prev = xyzhi(1:3)

          call conservative2primitive(xyzhi(1:3),metrics_ptmass(:,:,:,i),vxyz_star,densi,uui,&
                                      pri,tempi,gammai,rhoi,pxyz,eni,ierr,1)
          if (ierr > 0) call warning('cons2primsolver [in substep_gr sink(c)]','enthalpy did not converge',i=i)

          xyzhi(1:3) = xyz_prev + hdt*(vxyz_star - vxyz)
          x_err = maxval(abs(xyzhi(1:3)-xyz_prev))
          if (x_err < xtol) converged = .true.
          vxyz = vxyz_star
          ! UPDATE METRIC HERE
          call pack_metric(xyzhi(1:3),metrics_ptmass(:,:,:,i))
       enddo xyz_iterations
       call pack_metricderivs(xyzhi(1:3),metricderivs_ptmass(:,:,:,i))
       if (its > itsmax ) call warning('substep_gr sink',&
                               'Reached max number of x iterations. x_err ',val=x_err)
       xitsmax = max(its,xitsmax)
       xerrmax = max(x_err,xerrmax)

       ! cache GR force at final predictor state for get_accel_sink_sink
       call get_grforce(xyzhi,metrics_ptmass(:,:,:,i),metricderivs_ptmass(:,:,:,i),vxyz,densi,uui,pri,&
                        fgr_ptmass(1:3,i),dtf)
       dtf_gr_ptmass_min = min(dtf_gr_ptmass_min,dtf)

       ! re-pack arrays back where they belong
       xyzmh_ptmass(1:3,i) = xyzhi(1:3)
       pxyzu_ptmass(1:3,i) = pxyz(1:3)
       vxyz_ptmass(1:3,i)  = vxyz(1:3)
       fxyz_ptmass(1:3,i)  = fexti

    endif
 enddo predictor_sink
 !$omp end parallel do

 if (iverbose >= 2 .and. id==master) then
    write(iprint,*)                '------ Iterations summary (sinks): ------------------------'
    write(iprint,"(a,i2,a,f14.6)") 'Most pmom iterations = ',pitsmax,' | max error = ',perrmax
    write(iprint,"(a,i2,a,f14.6)") 'Most xyz  iterations = ',xitsmax,' | max error = ',xerrmax
    write(iprint,*)
 endif

end subroutine kickdrift_grsink

end module substepping
