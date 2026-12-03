!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module step_lf_global
!
! Computes one (hydro) timestep
!
!   Change this subroutine to change the timestepping algorithm
!
!   This version uses a Velocity Verlet (leapfrog) integrator with
!   substepping (operator splitting) of external/sink particle forces,
!   following the Reversible RESPA algorithm of Tuckerman et al. 1992
!
! :References:
!     Verlet (1967), Phys. Rev. 159, 98-103
!     Tuckerman, Berne & Martyna (1992), J. Chem. Phys. 97, 1990-2001
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: HIIRegion, boundary_dyn, cons2prim, cons2primsolver,
!   cooling, cooling_radapprox, damping, deriv, dim, dynamic_dtmax, eos,
!   extern_gr, growth, io, io_summary, metric_tools, mpiutils, options,
!   part, porosity, ptmass, shock_capturing, substepping, timestep,
!   timestep_ind, timing, utils_gr
!
 use dim,  only:maxp,maxvxyzu,do_radiation,ind_timesteps
 use part, only:vpred,Bpred,dustpred,ppred
 use part, only:radpred
 use timestep_ind, only:maxbins,itdt,ithdt,itdt1,ittwas
 implicit none
 real :: ibin_dts(4,0:maxbins)

contains

!------------------------------------------------------------
!+
!  initialisation routine necessary for individual timesteps
!+
!------------------------------------------------------------
subroutine init_step(npart,time,dtmax)
 use timestep_ind, only:get_dt,nbinmax
 use part,         only:ibin,twas,iphase,iamboundary,iamtype
 integer, intent(in) :: npart
 real,    intent(in) :: time,dtmax
 integer             :: i
 !
 ! first time through, move all particles on shortest timestep
 ! then allow them to gradually adjust levels.
 ! Keep boundary particles on level 0 since forces are never calculated
 ! and to prevent boundaries from limiting the timestep
 !
 if (ind_timesteps) then
    if (time < tiny(time)) then
       !$omp parallel do schedule(static) default(none) &
       !$omp shared(npart,ibin,nbinmax,iphase) private(i)
       do i=1,npart
          ibin(i) = nbinmax
          if (iamboundary(iamtype(iphase(i)))) ibin(i) = 0
       enddo
    endif
    !
    ! twas is set so that at start of step we predict
    ! forwards to half of current timestep
    !
    !$omp parallel do schedule(static) default(none) &
    !$omp shared(npart,twas,time,dtmax,ibin) private(i)
    do i=1,npart
       twas(i) = time + 0.5*get_dt(dtmax,ibin(i))
    enddo
    !
    ! For each ibin option, calculate dt, dt/2, 1/dt and twas
    !
    do i=0,maxbins
       ibin_dts(itdt,  i) = get_dt(dtmax,int(i,kind=1))
       ibin_dts(ithdt, i) = 0.5*ibin_dts(itdt,i)
       ibin_dts(itdt1, i) = 1.0/ibin_dts(itdt,i)
       ibin_dts(ittwas,i) = time + 0.5*get_dt(dtmax,int(i,kind=1))
    enddo
 endif

end subroutine init_step

!------------------------------------------------------------
!+
!  main timestepping routine
!+
!------------------------------------------------------------
subroutine step(npart,nactive,t,dtsph,dtextforce,dtnew)
 use dim,            only:maxp,maxvxyzu,maxptmass,maxalpha,nalpha,h2chemistry,&
                          use_dustgrowth,use_krome,gr,do_radiation,use_apr,use_sinktree
 use io,             only:iprint,fatal,iverbose,id,master,warning
 use options,        only:iexternalforce,use_dustfrac,implicit_radiation,&
                          use_porosity,icooling
 use shock_capturing,only:avdecayconst,alpha,alphamax
 use part,           only:xyzh,vxyzu,fxyzu,fext,divcurlv,divcurlB,Bevol,dBevol, &
                          rad,drad,radprop,isdead_or_accreted,rho,&
                          iphase,iamtype,maxphase,igas,idust,mhd,&
                          iamboundary,get_ntypes,npartoftypetot,apr_level,&
                          idem,massoftype,&
                          dustfrac,dustevol,ddustevol,eos_vars,alphaind,nptmass,&
                          dustprop,ddustprop,dustproppred,pxyzu,dens,metrics,ics,imu,&
                          filfac,filfacpred,mprev,filfacprev,&
                          fxyz_ptmass_tree
 use part,           only:nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass, &
                          dsdt_ptmass,fsink_old,ibin_wake,dptmass, &
                          pxyzu_ptmass,metrics_ptmass
 use part,           only:n_group,n_ingroup,n_sing,gtgrad,group_info,bin_info,nmatrix
 use part,           only:ibin,ibin_old,twas,iactive,ibin_wake
 use part,           only:spinxyz,spinpred,dspindt,use_dem
 use dem,            only:dem_predict_contacts,dem_commit_contacts,dem_radius,dem_inertia
 use part,           only:metricderivs,metricderivs_ptmass
 use deriv,          only:derivs
 use timestep,       only:dterr,bignumber,tolv
 use mpiutils,       only:reduceall_mpi,bcast_mpi
 use io_summary,     only:summary_printout,summary_variable,iosumtvi,iowake, &
                          iosumflrp,iosumflrps,iosumflrc
 use boundary_dyn,   only:dynamic_bdy,update_xyzminmax
 use timestep,       only:dtmax
 use dynamic_dtmax,  only:dtmax_ifactor
 use timestep_ind,   only:get_dt,nbinmax,decrease_dtmax,dt_too_small
 use metric_tools,   only:imet_minkowski,imetric
 use cons2prim,      only:cons2primall,cons2primall_sink
 use extern_gr,      only:get_grforce_all
 use cooling,        only:ufloor,cooling_in_step,Tfloor
 use cooling_radapprox,only:radcool_evolve_ui
 use HIIRegion,      only:iH2R,relax_u_HIIR
 use timing,         only:increment_timer,get_timings,itimer_substep,itimer_predict,itimer_correct
 use growth,         only:check_dustprop
 use porosity,       only:get_filfac
 use damping,        only:idamp
 use cons2primsolver, only:conservative2primitive,primitive2conservative
 use utils_gr,        only:get_u0
 use eos,             only:equationofstate
 use substepping,     only:substep,substep_gr,substep_sph_gr,substep_sph
 use ptmass,         only:ptmass_kick
 integer, intent(inout) :: npart
 integer, intent(in)    :: nactive
 real,    intent(in)    :: t,dtsph
 real,    intent(inout) :: dtextforce
 real,    intent(out)   :: dtnew
 integer            :: i,its,np,ntypes,itype,nwake,nvfloorp,nvfloorps,nvfloorc,ialphaloc
 real               :: timei,erri,errmax,v2i,errmaxmean,omega,errmax_prev
 real               :: wi(3)
 real               :: vxi,vyi,vzi,eni,hdtsph
 real               :: alphaloci,source,tdecay1,hi,rhoi,ddenom,spsoundi,u0i
 integer            :: ierru0
 real               :: v2mean,hdti
 real(kind=4)       :: t1,t2,tcpu1,tcpu2
 real               :: pxi,pyi,pzi,p2i,p2mean
 real               :: dti,time_now
 logical, parameter :: allow_waking = .true.
 integer, parameter :: maxits = 30
 real,    parameter :: omegamin = 0.1  ! minimum damping factor in the velocity iterations
 logical            :: converged,store_itype

!
! set initial quantities
!
 timei  = t
 hdtsph = 0.5*dtsph
 dterr  = bignumber
! determine twas for each ibin
 if (ind_timesteps) then
    time_now = timei + dtsph
    do i=0,maxbins
       ibin_dts(ittwas,i) = (int(time_now*ibin_dts(itdt1,i),kind=8) + 0.5)*ibin_dts(itdt,i)
    enddo
 endif
!--------------------------------------
! velocity predictor step, using dtsph
!--------------------------------------
 itype   = igas
 ntypes  = get_ntypes(npartoftypetot)
 store_itype = (maxphase==maxp .and. ntypes > 1)
 ialphaloc = 2
 nvfloorp  = 0
 call get_timings(t1,tcpu1)
 !$omp parallel do default(none) &
 !$omp shared(npart,xyzh,vxyzu,fxyzu,iphase,hdtsph,store_itype) &
 !$omp shared(spinxyz,dspindt,use_dem) &
 !$omp shared(rad,drad,iH2R,pxyzu,dtsph) &
 !$omp shared(Bevol,dBevol,dustevol,ddustevol,use_dustfrac) &
 !$omp shared(dustprop,ddustprop,dustproppred,ufloor,icooling,Tfloor,rho) &
 !$omp shared(eos_vars) &
 !$omp shared(mprev,filfacprev,filfac,use_porosity) &
 !$omp shared(ibin,ibin_old,twas,timei) &
 !$omp firstprivate(itype) &
 !$omp private(i,hdti) &
 !$omp reduction(+:nvfloorp)
 predictor: do i=1,npart
    ! print *, "predictor, i=", i
    if (.not.isdead_or_accreted(xyzh(4,i))) then
       if (ind_timesteps) then
          if (iactive(iphase(i))) ibin_old(i) = ibin(i) ! only required for ibin_neigh in force.F90
          !
          !--synchronise all particles to their half timesteps
          !
          hdti = twas(i) - timei
       else
          hdti = hdtsph
       endif
       if (store_itype) itype = iamtype(iphase(i))
       if (iamboundary(itype)) cycle predictor
       !
       ! predict v and u to the half step with "slow" forces
       !
       if (gr) then
          pxyzu(:,i) = pxyzu(:,i) + hdti*fxyzu(:,i)
       else
          if (icooling == 9) then
             vxyzu(1:3,i) = vxyzu(1:3,i) + hdti*fxyzu(1:3,i)
             call radcool_evolve_ui(vxyzu(4,i),hdti,i,Tfloor,rho(i))
          else
             vxyzu(:,i) = vxyzu(:,i) + hdti*fxyzu(:,i)
          endif
          !--HII regions, global timesteps: relaxation over the whole step
          if (iH2R > 0 .and. itype == igas .and. .not.ind_timesteps) then
             vxyzu(4,i) = relax_u_HIIR(vxyzu(4,i),xyzh(4,i),eos_vars(imu,i),dtsph)
          endif
       endif
       if (use_dem) spinxyz(:,i) = spinxyz(:,i) + hdti*dspindt(:,i)

       !--floor the thermal energy if requested and required
       if (ufloor > 0. .and. icooling /= 9) then
          if (vxyzu(4,i) < ufloor) then
             vxyzu(4,i) = ufloor
             nvfloorp   = nvfloorp + 1
          endif
       endif
       if (use_porosity) then
          mprev(i) = dustprop(1,i)
          filfacprev(i) = filfac(i)
       endif
       if (itype==idust .and. use_dustgrowth) then
          dustprop(:,i) = dustprop(:,i) + hdti*ddustprop(:,i)
       endif
       if (itype==igas) then
          if (mhd)          Bevol(:,i) = Bevol(:,i) + hdti*dBevol(:,i)
          if (do_radiation) rad(:,i)   = rad(:,i) + hdti*drad(:,i)
          if (use_dustfrac) then
             dustevol(:,i) = abs(dustevol(:,i) + hdti*ddustevol(:,i))
             if (use_dustgrowth) dustprop(:,i) = dustprop(:,i) + hdti*ddustprop(:,i)
          endif
       endif
    endif
 enddo predictor
 !$omp end parallel do
 call get_timings(t2,tcpu2)
 call increment_timer(itimer_predict,t2-t1,tcpu2-tcpu1)

 !
 ! 1st ptmass kick (sink-gas)
 !
 if (use_sinktree .and. nptmass>0) then
    if (id==master) then
       call ptmass_kick(nptmass,hdtsph,vxyz_ptmass,fxyz_ptmass_tree,xyzmh_ptmass,dsdt_ptmass,.true.)
    endif
    call bcast_mpi(vxyz_ptmass(:,1:nptmass))
 endif

 if (use_dustgrowth) then
    if (use_porosity) then
       call get_filfac(npart,xyzh,mprev,filfac,dustprop,hdti,rho)
    endif
    call check_dustprop(npart,dustprop,filfac,mprev,filfacprev)
 endif

!----------------------------------------------------------------------
! substepping with external and sink particle forces, using dtextforce
! accretion onto sinks/potentials also happens during substepping
!----------------------------------------------------------------------
 call get_timings(t1,tcpu1)
 if (gr) then
    call cons2primall(npart,xyzh,metrics,pxyzu,vxyzu,dens,eos_vars)
    !call cons2primall_sink(nptmass,xyzmh_ptmass,metrics_ptmass,pxyzu_ptmass,vxyz_ptmass)

    if ((iexternalforce > 0 .and. imetric /= imet_minkowski) .or. idamp > 0 .or. nptmass > 0) then
       call substep_gr(npart,ntypes,nptmass,dtsph,dtextforce,t,xyzh,vxyzu,pxyzu,dens,metrics,metricderivs, &
                       fext,xyzmh_ptmass,vxyz_ptmass,pxyzu_ptmass,metrics_ptmass,metricderivs_ptmass,&
                       fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass, &
                       dptmass,fsink_old,nbinmax,ibin_wake,gtgrad, &
                       group_info,bin_info,nmatrix,n_group,n_ingroup,n_sing)
    else
       call substep_sph_gr(dtsph,npart,xyzh,vxyzu,dens,pxyzu,metrics)
    endif
 else
    if (nptmass > 0 .or. iexternalforce > 0 .or. h2chemistry .or. cooling_in_step .or. idamp > 0) then
       call substep(npart,ntypes,nptmass,dtsph,dtextforce,t,xyzh,vxyzu,&
                    fext,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,&
                    dptmass,fsink_old,nbinmax,ibin_wake,gtgrad, &
                    group_info,bin_info,nmatrix,n_group,n_ingroup,n_sing)
    else
       call substep_sph(dtsph,npart,xyzh,vxyzu)
    endif
 endif
 call get_timings(t2,tcpu2)
 call increment_timer(itimer_substep,t2-t1,tcpu2-tcpu1)

 timei = timei + dtsph
 nvfloorps  = 0
!
! predict the dem contact springs to the end of the step
!
 if (use_dem) call dem_predict_contacts(npart,dtsph)

!----------------------------------------------------
! interpolation of SPH quantities needed in the SPH
! force evaluations, using dtsph
!----------------------------------------------------
 call get_timings(t1,tcpu1)
!$omp parallel do default(none) schedule(static) &
!$omp shared(maxp,maxphase,maxalpha) &
!$omp shared(xyzh,vxyzu,vpred,fxyzu,divcurlv,npart,store_itype,rho) &
!$omp shared(pxyzu,ppred,iH2R) &
!$omp shared(Bevol,dBevol,Bpred,dtsph,iphase) &
!$omp shared(dustevol,ddustprop,dustprop,dustproppred,dustfrac,ddustevol,dustpred,use_dustfrac) &
!$omp shared(filfac,filfacpred,use_porosity) &
!$omp shared(alphaind,alphamax,ialphaloc,metrics) &
!$omp shared(eos_vars,ufloor,icooling,Tfloor) &
!$omp shared(twas,timei) &
!$omp shared(spinxyz,spinpred,dspindt,use_dem) &
!$omp shared(rad,drad,radpred)&
!$omp private(hi,rhoi,tdecay1,source,ddenom,hdti) &
!$omp private(i,spsoundi,alphaloci,u0i,ierru0) &
!$omp firstprivate(itype,alpha) &
!$omp reduction(+:nvfloorps)
 predict_sph: do i=1,npart
    if (.not.isdead_or_accreted(xyzh(4,i))) then
       if (store_itype) then
          itype = iamtype(iphase(i))
          if (iamboundary(itype)) then
             if (gr) then
                ppred(:,i) = pxyzu(:,i)
             else
                vpred(:,i) = vxyzu(:,i)
             endif
             if (mhd)          Bpred(:,i)  = Bevol (:,i)
             if (use_dustgrowth) dustproppred(:,i) = dustprop(:,i)
             if (use_dustfrac)   dustpred(:,i) = dustevol(:,i)
             if (do_radiation)   radpred(:,i) = rad(:,i)
             cycle predict_sph
          endif
       endif
       !
       ! make prediction for h
       !
       ! dem grains have fixed h
       if (itype /= idem) xyzh(4,i) = xyzh(4,i) - dtsph*(-xyzh(4,i)/3.)*divcurlv(1,i)
       !
       ! make a prediction for v and u to the full step for use in the
       ! force evaluation. These have already been updated to the
       ! half step, so only need a half step (0.5*dtsph) here
       !
       if (ind_timesteps) then
          hdti = timei - twas(i)   ! interpolate to end time
       else
          hdti = 0.5*dtsph
       endif

       if (gr) then
          ppred(:,i) = pxyzu(:,i) + hdti*fxyzu(:,i)
       else
          if (icooling == 9) then
             vpred(1:3,i) = vxyzu(1:3,i) + hdti*fxyzu(1:3,i)
             call radcool_evolve_ui(vxyzu(4,i),hdti,i,Tfloor,rho(i),vpred(4,i))
          else
             vpred(:,i) = vxyzu(:,i) + hdti*fxyzu(:,i)
          endif
          !--HII regions, individual timesteps: the forces see u relaxed
          if (iH2R > 0 .and. itype == igas .and. ind_timesteps) then
             vpred(4,i) = relax_u_HIIR(vpred(4,i),xyzh(4,i),eos_vars(imu,i),hdti)
          endif
       endif
       if (use_dem) spinpred(:,i) = spinxyz(:,i) + hdti*dspindt(:,i)

       !--floor the thermal energy if requested and required
       if (ufloor > 0.) then
          if (vpred(4,i) < ufloor) then
             vpred(4,i) = ufloor
             nvfloorps  = nvfloorps + 1
          endif
       endif
       if (use_porosity) filfacpred(i) = filfac(i)
       if (use_dustgrowth .and. itype==idust) then
          dustproppred(:,i) = dustprop(:,i) + hdti*ddustprop(:,i)
       endif
       if (itype==igas) then
          if (mhd) Bpred(:,i) = Bevol (:,i) + hdti*dBevol(:,i)
          if (use_dustfrac) then
             rhoi          = rho(i)
             dustpred(:,i) = dustevol(:,i) + hdti*ddustevol(:,i)
             if (use_dustgrowth) dustproppred(:,i) = dustprop(:,i) + hdti*ddustprop(:,i)
          endif
          if (do_radiation) radpred(:,i) = rad(:,i) + hdti*drad(:,i)
       endif
       !
       ! viscosity switch ONLY (conductivity and resistivity do not use MM97-style switches)
       !
       if (maxalpha==maxp) then
          hi   = xyzh(4,i)
          rhoi = rho(i)
          spsoundi = eos_vars(ics,i)
          tdecay1  = avdecayconst*spsoundi/hi
          if (gr) then
             ! decay over the proper time of the fluid, dtau = dt/U^0
             call get_u0(metrics(:,:,1,i),vxyzu(1:3,i),u0i,ierru0)
             tdecay1 = tdecay1/u0i
          endif
          ddenom   = 1./(1. + dtsph*tdecay1) ! implicit integration for decay term
          if (nalpha >= 2) then
             ! Cullen and Dehnen (2010) switch
             alphaloci = alphaind(ialphaloc,i)
             if (alphaind(1,i) < alphaloci) then
                alphaind(1,i) = real(alphaloci,kind=kind(alphaind))
             else
                alphaind(1,i) = real((alphaind(1,i) + dtsph*alphaloci*tdecay1)*ddenom,kind=kind(alphaind))
             endif
          else
             ! MM97
             source = max(0.0_4,-divcurlv(1,i))
             alphaind(1,i) = real(min((alphaind(1,i) + dtsph*(source + alpha*tdecay1))*ddenom,alphamax),kind=kind(alphaind))
          endif
       endif
    endif
 enddo predict_sph
 !$omp end parallel do
 call get_timings(t2,tcpu2)
 call increment_timer(itimer_predict,t2-t1,tcpu2-tcpu1)
 if (use_dustgrowth) then
    if (use_porosity) then
       call get_filfac(npart,xyzh,dustprop(1,:),filfacpred,dustproppred,hdti,rho)
    endif
    call check_dustprop(npart,dustproppred(:,:),filfacpred,dustprop(1,:),filfac)
 endif

!
! recalculate all SPH forces, and new timestep
!
 if ((iexternalforce /= 0 .or. nptmass > 0) .and. id==master .and. iverbose >= 2) &
   write(iprint,"(a,f14.6,/)") '> full step            : t=',timei

 if (npart > 0) then
    if (gr) vpred = vxyzu ! Need primitive utherm as a guess in cons2prim
    dt_too_small = .false.
    call derivs(1,npart,nactive,xyzh,vpred,fxyzu,fext,divcurlv,&
                divcurlB,Bpred,dBevol,radpred,drad,radprop,dustproppred,ddustprop,&
                dustpred,ddustevol,filfacpred,dustfrac,eos_vars,timei,dtsph,dtnew,&
                ppred,dens,metrics,apr_level)
    if (do_radiation .and. implicit_radiation) then
       rad = radpred
       vxyzu(4,1:npart) = vpred(4,1:npart)
    endif

    if (gr) vxyzu = vpred ! May need primitive variables elsewhere?
    if (dt_too_small) then
       ! dt < dtmax/2**nbinmax and exit
       ! Perform this here rather than in get_newbin so that we can get some diagnostic info
       ! This is only used for individual timesteps
       call summary_printout(iprint,nptmass)
       call fatal('step','step too small: bin would exceed maximum')
    endif
 endif

!
! determine what dt will be used on the next loop
!
 if (ind_timesteps .and. dtmax_ifactor /= 0) call decrease_dtmax(npart,maxbins,timei-dtsph,&
                                                  dtmax_ifactor,dtmax,ibin,ibin_wake,ibin_dts)

!-------------------------------------------------------------------------
!  leapfrog corrector step: most of the time we should not need to take
!  any extra iterations, but to be reversible for velocity-dependent
!  forces we must iterate until velocities agree.
!-------------------------------------------------------------------------

 its        = 0
 converged  = .false.
 errmaxmean = 0.0
 omega       = 1.
 errmax_prev = huge(errmax_prev)
 nwake      = 0
 nvfloorc   = 0
 iterations: do while (its < maxits .and. .not.converged .and. npart > 0)
    its     = its + 1
    errmax  = 0.
    v2mean  = 0.
    p2mean  = 0.
    np      = 0
    itype   = igas
    ntypes  = get_ntypes(npartoftypetot)
    store_itype = (maxphase==maxp .and. ntypes > 1)
    call get_timings(t1,tcpu1)
!$omp parallel default(none) &
!$omp shared(xyzh,vxyzu,vpred,fxyzu,npart,hdtsph,store_itype) &
!$omp shared(spinxyz,spinpred,dspindt,use_dem,massoftype) &
!$omp shared(pxyzu,ppred,iH2R) &
!$omp shared(Bevol,dBevol,iphase,its,eos_vars) &
!$omp shared(dustevol,ddustevol,use_dustfrac) &
!$omp shared(dustprop,ddustprop,dustproppred) &
!$omp shared(xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,nptmass) &
!$omp shared(dtsph,ufloor,icooling,Tfloor,rho) &
!$omp shared(ibin,ibin_old,twas,timei,ibin_wake) &
!$omp shared(ibin_dts,nbinmax) &
!$omp private(dti,hdti) &
!$omp shared(rad,radpred,drad)&
!$omp private(i,vxi,vyi,vzi) &
!$omp private(pxi,pyi,pzi,p2i) &
!$omp private(erri,v2i,eni,wi) &
!$omp reduction(max:errmax) &
!$omp reduction(+:np,v2mean,p2mean,nwake,nvfloorc) &
!$omp firstprivate(itype)
!$omp do
    corrector: do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          if (store_itype) itype = iamtype(iphase(i))
          if (iamboundary(itype)) cycle corrector
          if (ind_timesteps) then
             !
             !--update active particles
             !
             if (iactive(iphase(i))) then
                ibin_wake(i) = 0       ! cannot wake active particles
                hdti = timei - twas(i) ! = 0.5*get_dt(dtmax,ibin_old(i)) if dtmax has not changed & particle was not just woken up
                dti = hdti + ibin_dts(ithdt,ibin(i))

                if (gr) then
                   pxyzu(:,i) = pxyzu(:,i) + dti*fxyzu(:,i)
                else
                   if (icooling == 9) then
                      vxyzu(1:3,i) = vxyzu(1:3,i) + dti*fxyzu(1:3,i)
                      call radcool_evolve_ui(vxyzu(4,i),dti,i,Tfloor,rho(i))
                   else
                      vxyzu(:,i) = vxyzu(:,i) + dti*fxyzu(:,i)
                   endif
                   !--HII regions: relaxation over the kick of the active particle
                   if (iH2R > 0 .and. itype == igas) then
                      vxyzu(4,i) = relax_u_HIIR(vxyzu(4,i),xyzh(4,i),eos_vars(imu,i),dti)
                   endif
                endif
                if (use_dem) spinxyz(:,i) = spinxyz(:,i) + dti*dspindt(:,i)

                if (use_dustgrowth .and. itype==idust) dustprop(:,i) = dustprop(:,i) + dti*ddustprop(:,i)
                if (itype==igas) then
                   if (mhd)          Bevol(:,i) = Bevol(:,i) + dti*dBevol(:,i)
                   if (do_radiation) rad(:,i)   = rad(:,i)   + dti*drad(:,i)
                   if (use_dustfrac) then
                      dustevol(:,i) = dustevol(:,i) + dti*ddustevol(:,i)
                      if (use_dustgrowth) dustprop(:,i) = dustprop(:,i) + dti*ddustprop(:,i)
                   endif
                endif
                twas(i) = twas(i) + dti
             endif
             !
             !--synchronise all particles
             !
             hdti = timei - twas(i)

             if (gr) then
                pxyzu(:,i) = pxyzu(:,i) + hdti*fxyzu(:,i)
             else
                if (icooling == 9) then
                   vxyzu(1:3,i) = vxyzu(1:3,i) + hdti*fxyzu(1:3,i)
                   call radcool_evolve_ui(vxyzu(4,i),hdti,i,Tfloor,rho(i))
                else
                   vxyzu(:,i) = vxyzu(:,i) + hdti*fxyzu(:,i)
                endif
             endif
             if (use_dem) spinxyz(:,i) = spinxyz(:,i) + hdti*dspindt(:,i)

             !--floor the thermal energy if requested and required
             if (ufloor > 0.) then
                if (vxyzu(4,i) < ufloor .and. icooling /= 9) then
                   vxyzu(4,i) = ufloor
                   nvfloorc   = nvfloorc + 1
                endif
             endif

             if (itype==idust .and. use_dustgrowth) dustprop(:,i) = dustprop(:,i) + hdti*ddustprop(:,i)
             if (itype==igas) then
                if (mhd)          Bevol(:,i) = Bevol(:,i) + hdti*dBevol(:,i)
                if (do_radiation) rad(:,i)   = rad(:,i)   + hdti*drad(:,i)
                if (use_dustfrac) then
                   dustevol(:,i) = dustevol(:,i) + hdti*ddustevol(:,i)
                   if (use_dustgrowth) dustprop(:,i) = dustprop(:,i) + hdti*ddustprop(:,i)
                endif
             endif
             !
             !--Wake inactive particles for next step, if required
             !
             if (ibin_wake(i) > ibin(i) .and. allow_waking) then
                ibin_wake(i) = min(int(nbinmax,kind=1),ibin_wake(i))
                nwake        = nwake + 1
                twas(i)      = ibin_dts(ittwas,ibin_wake(i))
                ibin(i)      = ibin_wake(i)
                ibin_wake(i) = 0 ! reset flag
             endif
          else  ! not individual timesteps == global timestepping
             !
             ! For velocity-dependent forces compare the new v
             ! with the predicted v used in the force evaluation.
             ! Determine whether or not we need to iterate.
             !

             if (gr) then
                pxi = pxyzu(1,i) + hdtsph*fxyzu(1,i)
                pyi = pxyzu(2,i) + hdtsph*fxyzu(2,i)
                pzi = pxyzu(3,i) + hdtsph*fxyzu(3,i)
                eni = pxyzu(4,i) + hdtsph*fxyzu(4,i)

                erri = (pxi - ppred(1,i))**2 + (pyi - ppred(2,i))**2 + (pzi - ppred(3,i))**2
                errmax = max(errmax,erri)

                p2i = pxi*pxi + pyi*pyi + pzi*pzi
                p2mean = p2mean + p2i
                np = np + 1

                pxyzu(1,i) = pxi
                pxyzu(2,i) = pyi
                pxyzu(3,i) = pzi
                pxyzu(4,i) = eni
                if (use_dem) spinxyz(:,i) = spinxyz(:,i) + hdtsph*dspindt(:,i)
             else
                vxi = vxyzu(1,i) + hdtsph*fxyzu(1,i)
                vyi = vxyzu(2,i) + hdtsph*fxyzu(2,i)
                vzi = vxyzu(3,i) + hdtsph*fxyzu(3,i)
                if (maxvxyzu >= 4) then
                   if (icooling == 9) then
                      call radcool_evolve_ui(vxyzu(4,i),hdtsph,i,Tfloor,rho(i),eni)
                   else
                      eni = vxyzu(4,i) + hdtsph*fxyzu(4,i)
                   endif
                endif
                erri = (vxi - vpred(1,i))**2 + (vyi - vpred(2,i))**2 + (vzi - vpred(3,i))**2
                if (itype == idem) then
                   ! error in the dem grain surface speed R*J/I
                   wi = spinxyz(:,i) + hdtsph*dspindt(:,i)
                   erri = erri + dot_product(wi - spinpred(:,i),wi - spinpred(:,i)) &
                          *(dem_radius(xyzh(4,i))/dem_inertia(massoftype(idem),dem_radius(xyzh(4,i))))**2
                   spinxyz(:,i) = wi
                endif
                errmax = max(errmax,erri)

                v2i    = vxi*vxi + vyi*vyi + vzi*vzi
                v2mean = v2mean + v2i
                np     = np + 1

                vxyzu(1,i) = vxi
                vxyzu(2,i) = vyi
                vxyzu(3,i) = vzi
                !--this is the energy equation if non-isothermal
                if (maxvxyzu >= 4) vxyzu(4,i) = eni
             endif

             if (itype==idust .and. use_dustgrowth) dustprop(:,i) = dustprop(:,i) + hdtsph*ddustprop(:,i)
             if (itype==igas) then
                !
                ! corrector step for magnetic field and dust
                !
                if (mhd)          Bevol(:,i) = Bevol(:,i)  + hdtsph*dBevol(:,i)
                if (do_radiation) rad(:,i)   = rad(:,i) + hdtsph*drad(:,i)
                if (use_dustfrac) then
                   dustevol(:,i) = dustevol(:,i) + hdtsph*ddustevol(:,i)
                   if (use_dustgrowth) dustprop(:,i) = dustprop(:,i) + hdtsph*ddustprop(:,i)
                endif
             endif
          endif
       endif
    enddo corrector
!$omp enddo
!$omp end parallel
    call get_timings(t2,tcpu2)
    call increment_timer(itimer_correct,t2-t1,tcpu2-tcpu1)
    if (use_dustgrowth) then
       if (use_porosity) then
          call get_filfac(npart,xyzh,mprev,filfac,dustprop,dtsph,rho)
       endif
       call check_dustprop(npart,dustprop,filfac,mprev,filfacprev)
    endif

    if (gr) then
       call check_velocity_error(errmax,p2mean,np,its,tolv,dtsph,timei,idamp,dterr,errmaxmean,converged)
    else
       call check_velocity_error(errmax,v2mean,np,its,tolv,dtsph,timei,idamp,dterr,errmaxmean,converged)
    endif
    ! damp the fixed point iteration for velocity-dependent forces if the error is decreasing
    ! slowly, i.e. by less than a factor of 2, as when the iterations oscillate
    if (.not.converged .and. its > 1 .and. errmax > 0.5*errmax_prev) omega = max(0.5*omega,omegamin)
    errmax_prev = errmax

    if (.not.converged .and. npart > 0) then
       call get_timings(t1,tcpu1)
!$omp parallel do default(none)&
!$omp private(i) &
!$omp shared(npart,hdtsph,omega)&
!$omp shared(store_itype,vxyzu,fxyzu,vpred,iphase) &
!$omp shared(spinxyz,spinpred,dspindt,use_dem) &
!$omp shared(Bevol,dBevol,Bpred,pxyzu,ppred) &
!$omp shared(dustprop,ddustprop,dustproppred,use_dustfrac,dustevol,dustpred,ddustevol) &
!$omp shared(filfac,filfacpred,use_porosity) &
!$omp shared(rad,drad,radpred,icooling,Tfloor,xyzh,rho) &
!$omp firstprivate(itype) &
!$omp schedule(static)
       until_converged: do i=1,npart
          if (store_itype) itype = iamtype(iphase(i))
          if (iamboundary(itype)) cycle until_converged

          if (ind_timesteps) then
             if (iactive(iphase(i))) then
                if (gr) then
                   call update_prediction(ppred(:,i),pxyzu(:,i),omega)
                else
                   call update_prediction(vpred(:,i),vxyzu(:,i),omega)
                endif
                if (use_dem) spinpred(:,i) = spinxyz(:,i)
                if (use_dustgrowth) dustproppred(:,i) = dustprop(:,i)
                if (use_porosity) filfacpred(i) = filfac(i)
                if (mhd)          Bpred(:,i)  = Bevol(:,i)
                if (use_dustfrac) dustpred(:,i) = dustevol(:,i)
                if (do_radiation) radpred(:,i) = rad(:,i)
             endif
          else
             if (gr) then
                call update_prediction(ppred(:,i),pxyzu(:,i),omega)
             else
                call update_prediction(vpred(:,i),vxyzu(:,i),omega)
             endif
             if (use_dem) spinpred(:,i) = spinxyz(:,i)
             if (use_dustgrowth) dustproppred(:,i) = dustprop(:,i)
             if (use_porosity) filfacpred(i) = filfac(i)
             if (mhd)          Bpred(:,i)  = Bevol(:,i)
             if (use_dustfrac) dustpred(:,i) = dustevol(:,i)
             if (do_radiation) radpred(:,i) = rad(:,i)
             !
             ! shift v (and dem spin) back to the half step
             !
             if (use_dem) spinxyz(:,i) = spinxyz(:,i) - hdtsph*dspindt(:,i)
             if (gr) then
                pxyzu(:,i) = pxyzu(:,i) - hdtsph*fxyzu(:,i)
             else
                if (icooling == 9) then
                   call radcool_evolve_ui(vxyzu(4,i),-hdtsph,i,Tfloor,rho(i))
                   vxyzu(1:3,i) = vxyzu(1:3,i) - hdtsph*fxyzu(1:3,i)
                else
                   vxyzu(:,i) = vxyzu(:,i) - hdtsph*fxyzu(:,i)
                endif
             endif
             if (itype==idust .and. use_dustgrowth) dustprop(:,i) = dustprop(:,i) - hdtsph*ddustprop(:,i)
             if (itype==igas) then
                if (mhd)          Bevol(:,i)  = Bevol(:,i)  - hdtsph*dBevol(:,i)
                if (use_dustfrac) then
                   dustevol(:,i) = dustevol(:,i) - hdtsph*ddustevol(:,i)
                   if (use_dustgrowth) dustprop(:,i) = dustprop(:,i) - hdtsph*ddustprop(:,i)
                endif
                if (do_radiation) rad(:,i) = rad(:,i) - hdtsph*drad(:,i)
             endif
          endif
       enddo until_converged
!$omp end parallel do
       call get_timings(t2,tcpu2)
       call increment_timer(itimer_correct,t2-t1,tcpu2-tcpu1)

       if (use_dustgrowth) then
          if (use_porosity) then
             call get_filfac(npart,xyzh,mprev,filfac,dustprop,dtsph,rho)
          endif
          call check_dustprop(npart,dustprop,filfac,mprev,filfacprev)
       endif
!
!   get new force using updated velocity: no need to recalculate density etc.
!
       if (gr) vpred = vxyzu ! Need primitive utherm as a guess in cons2prim
       call derivs(2,npart,nactive,xyzh,vpred,fxyzu,fext,divcurlv,divcurlB, &
                     Bpred,dBevol,radpred,drad,radprop,dustproppred,ddustprop,dustpred,ddustevol,filfacpred,&
                     dustfrac,eos_vars,timei,dtsph,dtnew,ppred,dens,metrics,apr_level)
       if (gr) vxyzu = vpred ! May need primitive variables elsewhere?
       if (do_radiation .and. implicit_radiation) then
          rad = radpred
          vxyzu(4,1:npart) = vpred(4,1:npart)
       endif
    endif
    if (icooling == 9 .and. iverbose >=2) then
       print *, "end of iteration", maxval(vpred(4,:)), minval(vpred(4,:))
       print *, "end of iteration", maxval(vxyzu(4,:)), minval(vxyzu(4,:))
    endif
 enddo iterations

 !
 ! correct the dem contact springs with the rates from the last force evaluation
 !
 if (use_dem) then
    if (ind_timesteps) then
       call dem_commit_contacts(npart,dtsph,ibin_dts)
    else
       call dem_commit_contacts(npart,dtsph)
    endif
 endif

 !
 ! 2nd ptmass kick (no need to predict vel ptmass as they are not coupled to any vel dep force)
 !
 if (use_sinktree .and. nptmass>0) then
    if (id==master) then
       call ptmass_kick(nptmass,hdtsph,vxyz_ptmass,fxyz_ptmass_tree,xyzmh_ptmass,dsdt_ptmass,.true.)
    endif
    call bcast_mpi(vxyz_ptmass(:,1:nptmass))
 endif

 ! MPI reduce summary variables
 nwake     = int(reduceall_mpi('+', nwake))
 nvfloorp  = int(reduceall_mpi('+', nvfloorp))
 nvfloorps = int(reduceall_mpi('+', nvfloorps))
 nvfloorc  = int(reduceall_mpi('+', nvfloorc))

 if (dynamic_bdy) call update_xyzminmax(dtsph)

 ! Summary statements & crash if velocity is not converged
 if (nwake    > 0) call summary_variable('wake', iowake,    0,real(nwake)    )
 if (nvfloorp > 0) call summary_variable('floor',iosumflrp, 0,real(nvfloorp) )
 if (nvfloorps> 0) call summary_variable('floor',iosumflrps,0,real(nvfloorps))
 if (nvfloorc > 0) call summary_variable('floor',iosumflrc, 0,real(nvfloorc) )
 if (its      > 1) call summary_variable('tolv', iosumtvi,  0,real(its)      )
 if (maxits   > 1 .and. its >= maxits) then
    call summary_printout(iprint,nptmass)
    call fatal('step','VELOCITY ITERATIONS NOT CONVERGED!!')
 endif

 if (gr) call cons2primall(npart,xyzh,metrics,pxyzu,vxyzu,dens,eos_vars)

end subroutine step

!----------------------------------------------------------------
!+
!  update the prediction used in the fixed point iterations for
!  velocity-dependent forces, damped by omega (< 1) if the
!  iterations are not converging
!+
!----------------------------------------------------------------
pure subroutine update_prediction(xpred,xnew,omega)
 real, intent(inout) :: xpred(:)
 real, intent(in)    :: xnew(:),omega

 if (omega < 1.) then
    xpred = xpred + omega*(xnew - xpred)
 else
    xpred = xnew
 endif

end subroutine update_prediction

!-----------------------------------------------------
!+
!  Check error in v^1 compared to the predicted v^*
!  in the leapfrog corrector step. If this is not
!  within some tolerance we iterate the corrector step
!+
!-----------------------------------------------------
subroutine check_velocity_error(errmax,v2mean,np,its,tolv,dt,timei,idamp,dterr,errmaxmean,converged)
 use io,         only:id,master,iprint,iverbose,warning
 use timestep,   only:dtcourant,dtforce,bignumber
 use mpiutils,   only:reduceall_mpi
 use io_summary, only:summary_variable,iosumtve,iosumtvv
 real,    intent(inout) :: errmax,v2mean,errmaxmean
 integer, intent(in)    :: np,its,idamp
 real,    intent(in)    :: tolv,dt,timei
 real,    intent(out)   :: dterr
 logical, intent(out)   :: converged
 real            :: errtol,vmean
 real            :: dtf
 integer(kind=8) :: nptot
!
!  Check v^1 against the predicted velocity
!  this will only be different because of velocity-dependent forces
!  (i.e., viscosity). If these are not a small fraction of the total force
!  we need to take iterations in order to get this right in leapfrog.
!  Also, if this occurs, we take the timestep down to try to avoid the need
!  for iterations.
!
 nptot = reduceall_mpi('+',np)
 v2mean = reduceall_mpi('+',v2mean)
 errmax = reduceall_mpi('max',errmax)
 if (idamp > 0) call warning('step','damping is ON')

 if (nptot > 0) then
    v2mean = v2mean/real(nptot)
 else
    v2mean = 0.
 endif
 if (v2mean > tiny(v2mean)) then
    errmax = errmax/sqrt(v2mean)
 else
    errmax = 0.
 endif
 errmaxmean = errmaxmean + errmax
 errtol = tolv
 dterr = huge(dterr)
 if (tolv < 1.e2 .and. idamp == 0) then
    if (.not.ind_timesteps) then
       dtf = min(dtcourant,dtforce)
       !--if errors are controlling the timestep
       if (dtf > dt .and. dtf < bignumber) then
          errtol = errtol*(dt/dtf)**2
       endif
       if (its==1) then
          if (errtol > tiny(errtol) .and. errmax > epsilon(errmax)) then ! avoid divide-by-zero
             dterr = dt*sqrt(errtol/errmax)
          endif
       endif
    endif
 endif
!
! if the error in the predicted velocity exceeds the tolerance, take iterations
!
! if (maxits > 1 .and. tolv < 1.e2) then
 if (tolv < 1.e2 .and. idamp == 0) then
    converged = (errmax < tolv)
    if (id==master .and. .not.converged) then
       vmean = sqrt(v2mean)
       call summary_variable('tolv',iosumtve,0,errmax)
       call summary_variable('tolv',iosumtvv,0,vmean)
    endif
    if (id==master .and.((iverbose >= 1.and.(.not.converged.or.its > 1)) .or. iverbose >= 2)) &
       write(iprint,"(a,i2,a,es10.3,a,es10.3,a)") &
            ' velocity-dependent force (tolv) iteration ',its,' errmax = ',errmax,' (vmean = ',sqrt(v2mean),')'
 else
    converged = .true.
 endif
 if (id==master .and. tolv > 1.e2 .and. errmax > 1.0d-2) &
   write(iprint,"(a,es10.3,a,es10.3,a,es10.3)") &
        ' velocity-dependent force (tolv) at time = ',timei,' with errmax = ',errmax,' and vmean = ',sqrt(v2mean)

end subroutine check_velocity_error

end module step_lf_global
