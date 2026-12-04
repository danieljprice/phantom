!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module partinject
!
! This module contains routines to inject/move particles in the simulation.
!
!  These routines were previously in the part module, but it had to be
!  separated because of a circular dependency with the timestep_ind module.
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: cons2prim, cooling_ism, dim, eos, extern_gr, io,
!   metric_tools, mpiutils, options, part, timestep_ind
!
 implicit none

 public :: add_or_update_particle, add_or_update_sink
 public :: update_injected_particles

 !
 ! Use this flag if particles are updated rather than injected (e.g. inject_sne)
 ! see inject_sne for use; currently only valid for gas particles
 !
 logical, public :: updated_particle = .false.

 private

contains

!-----------------------------------------------------------------------
!+
!  Inject or update a particle into the simulation.
!+
!-----------------------------------------------------------------------
subroutine add_or_update_particle(itype,position,velocity,h,u,particle_number,npart,npartoftype,xyzh,vxyzu,JKmuS,isink)
 use part, only:maxp,iamtype,iphase,maxvxyzu,iboundary,nucleation,eos_vars,abundance
 use part, only:maxalpha,alphaind,maxgradh,gradh,fxyzu,fext,set_particle_type
 use part, only:mhd,Bevol,dBevol,Bxyz,divBsymm,gr,pxyzu,apr_level
 use part, only:divcurlv,divcurlB,ndivcurlB,ntot,ibin,imu,igamma
 use part, only:iorig,new_iorig,iseed_sink,rho,rhoh,massoftype,aprmassoftype,idgamma,xspecies
 use io,   only:fatal
 use eos,  only:gamma,gmw
 use dim,  only:ind_timesteps,update_muGamma,h2chemistry,use_apr
 use timestep_ind, only:nbinmax
 use cooling_ism,  only:abund_default
 integer, intent(in)    :: itype
 real,    intent(in)    :: position(3), velocity(3), h, u
 integer, intent(in)    :: particle_number
 integer, intent(inout) :: npart, npartoftype(:)
 real,    intent(inout) :: xyzh(:,:), vxyzu(:,:)
 integer, intent(in), optional :: isink
 real,    intent(in), optional :: JKmuS(:)
 logical :: new_particle
 integer :: itype_old

 new_particle = .false.
 if (particle_number == npart+1) then
! This particle doesn't already exist. Create it.
    new_particle = .true.
    npart = npart + 1
    ntot = npart ! reduce_mpi('+',npart)
    if (npart  >  maxp) then
       call fatal('Add particle','npart > maxp: rerun with --maxp=N where N is larger than the current value')
    endif
    npartoftype(itype) = npartoftype(itype) + 1
    ! add particle ID
    iorig(particle_number) = new_iorig()
    if (present(isink) .and. size(iseed_sink) >= particle_number) iseed_sink(particle_number) = isink
 elseif (particle_number  >  npart + 1) then
    call fatal('Add particle', 'Incorrect particle number (> npart + 1).')
 elseif (particle_number <= npart) then
    ! This particle already exists. Update it.
    itype_old = iamtype(iphase(particle_number))
    npartoftype(itype_old) = npartoftype(itype_old) - 1
    npartoftype(itype) = npartoftype(itype)+1
 endif

 call set_particle_type(particle_number,itype)

 ! Update particle type, position, size, velocity and energy
 xyzh(1,particle_number) = position(1)
 xyzh(2,particle_number) = position(2)
 xyzh(3,particle_number) = position(3)
 if (itype /= iboundary .or. new_particle) xyzh(4,particle_number) = h

 vxyzu(1,particle_number) = velocity(1)
 vxyzu(2,particle_number) = velocity(2)
 vxyzu(3,particle_number) = velocity(3)
 if (maxvxyzu>=4) vxyzu(4,particle_number) = u

 fxyzu(:,particle_number) = 0.
 fext(:,particle_number)  = 0.

 if (mhd) then
    Bevol(:,particle_number)  = 0.
    dBevol(:,particle_number) = 0.
    Bxyz(:,particle_number)   = 0.
    divBsymm(particle_number) = 0.
 endif

 if (gr) pxyzu(:,particle_number) = 0.

 divcurlv(:,particle_number) = 0.
 if (ndivcurlB > 0) divcurlB(:,particle_number) = 0.
 if (maxalpha==maxp) alphaind(:,particle_number) = 0.
 if (maxgradh==maxp) gradh(:,particle_number) = 0.
 if (itype /= iboundary .or. new_particle) then
    if (use_apr) then
       rho(particle_number) = rhoh(h,aprmassoftype(itype,apr_level(particle_number)))
    else
       rho(particle_number) = rhoh(h,massoftype(itype))
    endif
 endif
 !if (store_dust_temperature) dust_temp(:,particle_number) = 0.

 if (ind_timesteps) ibin(particle_number) = nbinmax
 if (present(jKmuS)) nucleation(:,particle_number) = JKmuS(:)
 if (update_muGamma) then
    eos_vars(imu,particle_number) = gmw
    ! adiabatic index from the nucleation variables of the wind if given
    if (present(JKmuS)) then
       eos_vars(igamma,particle_number) = JKmuS(idgamma)
    else
       eos_vars(igamma,particle_number) = gamma
    endif
 endif
 if (h2chemistry) abundance(:,particle_number) = abund_default
 ! flag the species of a new particle as not set, as the slot may hold those of a dead particle
 if (new_particle .and. allocated(xspecies)) xspecies(:,particle_number) = -1.

 if (use_apr) apr_level(particle_number) = 1 ! since it has the largest mass

end subroutine add_or_update_particle

!-----------------------------------------------------------------------
!+
!  Inject or update a sink particle into the simulation.
!+
!-----------------------------------------------------------------------
subroutine add_or_update_sink(position,velocity,radius,mass,sink_number)
 use io,   only:fatal
 use part, only:nptmass,maxptmass,xyzmh_ptmass,vxyz_ptmass
 real,    intent(in) :: position(3), velocity(3), radius, mass
 integer, intent(in) :: sink_number

 if (sink_number == nptmass+1) then
    ! This sink particle doesn't already exists. Create it.
    nptmass = nptmass + 1
    if (nptmass  >  maxptmass) then
       call fatal('Add sink','nptmass > maxptmass')
    endif
 elseif (sink_number  >  nptmass+1) then
    call fatal('Add sink', 'Incorrect sink number (> maxptmass + 1).')
 endif

 ! Update sink position, size, velocity and mass
 xyzmh_ptmass(1,sink_number) = position(1)
 xyzmh_ptmass(2,sink_number) = position(2)
 xyzmh_ptmass(3,sink_number) = position(3)
 xyzmh_ptmass(4,sink_number) = mass
 xyzmh_ptmass(5,sink_number) = radius
 vxyz_ptmass(1,sink_number) = velocity(1)
 vxyz_ptmass(2,sink_number) = velocity(2)
 vxyz_ptmass(3,sink_number) = velocity(3)

end subroutine add_or_update_sink

!-----------------------------------------------------------------------
!+
!  Update additional quantities needed on injected particles
!  In GR code this is a prim2cons solve
!  otherwise we set the twas variable correctly for individual timesteps
!+
!-----------------------------------------------------------------------
subroutine update_injected_particles(npartold,npart,istepfrac,nbinmax,time,dtmax,dt,dtinject)
 use dim,          only:ind_timesteps,gr
 use timestep_ind, only:get_newbin,change_nbinmax,get_dt
 use part,         only:twas,ibin,ibin_old,iphase,igas,iunknown,ntot,&
                        xyzh,vxyzu,pxyzu,dens,metrics,metricderivs,fext
 use cons2prim,    only:prim2consall
 use metric_tools, only:init_metric,imet_minkowski,imetric
 use extern_gr,    only:get_grforce_all
 use options,      only:iexternalforce
 use mpiutils,     only:reduceall_mpi
 integer,         intent(in)    :: npartold,npart
 integer,         intent(inout) :: istepfrac
 integer(kind=1), intent(inout) :: nbinmax
 real,            intent(inout) :: dt
 real,            intent(in)    :: time,dtmax,dtinject
 integer                        :: i,nchanged
 integer(kind=1)                :: nbinmaxprev
 real                           :: dtext_dum
 !
 !--Exit if particles not added or updated on any MPI task, so that all tasks
 !  take the same branch (and agree on the timestep and number of bins).
 !  The total is updated first, since particles may have been deleted
 !  since npartold was set (e.g. dead wind particles)
 !
 ntot = reduceall_mpi('+',npart)
 nchanged = 0
 if (npartold /= npart .or. updated_particle) nchanged = 1
 if (reduceall_mpi('max',nchanged) == 0) return

 if (gr) then
    !
    ! after injecting particles, reinitialise metrics on all particles
    !
    call init_metric(npart,xyzh,metrics,metricderivs,time=time)
    call prim2consall(npart,xyzh,metrics,vxyzu,pxyzu,dens=dens)
    if (iexternalforce > 0 .and. imetric /= imet_minkowski) then
       call get_grforce_all(npart,xyzh,metrics,metricderivs,vxyzu,fext,dtext_dum,dens=dens) ! Not 100% sure if this is needed here
    endif
 endif

 if (ind_timesteps) then
    ! find timestep bin associated with dtinject
    nbinmaxprev = nbinmax
    call get_newbin(dtinject,dtmax,nbinmax,allow_decrease=.false.)
    if (nbinmax > nbinmaxprev) then ! update number of bins if needed
       call change_nbinmax(nbinmax,nbinmaxprev,istepfrac,dtmax,dt)
    endif
    ! put all injected particles on shortest bin
    do i=npartold+1,npart
       ibin(i)     = nbinmax
       ibin_old(i) = nbinmax ! for particle waking to ensure that neighbouring particles are promptly woken
       twas(i)     = time + 0.5*get_dt(dtmax,ibin(i))
    enddo
 else
    ! For global timestepping, reset the timestep, since this is otherwise
    ! not updated until after the call to step.
    dt = min(dt,dtinject)
 endif

 ! if a particle was updated rather than added, reset iphase & set timestep (if individual timestepping)
 if (updated_particle) then
    do i=1,npart
       if (iphase(i) == iunknown) then
          iphase(i) = igas
          if (ind_timesteps) then
             ibin(i)     = nbinmax
             ibin_old(i) = nbinmax
             twas(i)     = time + 0.5*get_dt(dtmax,ibin(i))
          endif
       endif
    enddo
    updated_particle = .false.
 endif

end subroutine update_injected_particles

end module partinject
