!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module forces
!
! This module is the "guts" of the code
!   Calculates force and rates of change for all particles
!
! :References:
!
!  Code paper:
!      Price et al. (2018), PASA 35, e031
!  Hydro:
!      Price (2012), J. Comp. Phys. 231, 759-794
!      Lodato & Price (2010), MNRAS 405, 1212-1226
!      Price & Federrath (2010), MNRAS 406, 1659-1674
!  MHD:
!      Tricco & Price (2012), J. Comp. Phys. 231, 7214-7236
!      Tricco, Price & Bate (2016), MNRAS 322, 326-344
!      Wurster, Price & Ayliffe (2014), MNRAS 444, 1104-1112
!      Wurster, Price & Bate (2016), MNRAS 457, 1037-1061
!  Dust:
!      Laibe & Price (2012a), MNRAS 420, 2345-2364
!      Laibe & Price (2012b), MNRAS 420, 2365-2376
!      Price & Laibe (2015), MNRAS 451, 5332-5345
!      Hutchison, Price & Laibe (2018), MNRAS 476, 2186-2198
!      Ballabio et al. (2018), MNRAS 477, 2766-2771
!      Mentiplay, Price, Pinte & Laibe (2020), MNRAS 499, 3806-3818
!      Price & Laibe (2020), MNRAS 495, 3929-3934
!  Radiation:
!      Whitehouse & Bate (2004), MNRAS 353, 1078-1094
!  GR:
!      Liptai & Price (2019), MNRAS 485, 819-842
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: HIIRegion, boundary, cooling, derivutils, dim, dust, eos,
!   eos_shen, eos_stamatellos, growth, io, io_summary, kdtree, kernel,
!   metric_tools, mpiderivs, mpiforce, mpikdtree, mpimemory, mpiutils,
!   neighkdtree, nicil, nuclear_burning, options, part, physcon, ptmass,
!   ptmass_heating, radiation_utils, shock_capturing, timestep,
!   timestep_ind, timing, units, utils_gr, viscosity
!
 use dim, only:maxfsum,maxxpartveciforce,maxp,ndivcurlB,&
               maxdusttypes,maxdustsmall,do_radiation,maxpsph
 use mpiforce,    only:cellforce,stackforce,maxcellleaves,ifonrmaxi
 use neighkdtree, only:leaf_is_active
 use kdtree,      only:inodeparts,inoderange,ih1,im
 use part,        only:iradxi,ifluxx,ifluxy,ifluxz,ikappa,ien_type,ien_entropy,ien_entropy_s

 implicit none

 integer, parameter :: maxcellcache = 1000
 integer, parameter :: nforcecache = 5  ! position, 1/h and mass of the trial neighbours

 public :: force, reconstruct_dv, get_drag_terms ! latter to avoid compiler warning

 !--indexing for xpartveci array
 integer, parameter :: &
       ixi             = 1,  &
       iyi             = 2,  &
       izi             = 3,  &
       ihi             = 4,  &
       ivxi            = 5,  &
       ivyi            = 6,  &
       ivzi            = 7,  &
       ieni            = 8,  &
       iBevolxi        = 9,  &
       iBevolyi        = 10, &
       iBevolzi        = 11, &
       ipsi            = 12, &
       igradhi1        = 13, &
       igradhi2        = 14, &
       ialphai         = 15, &
       izetai          = 16, &
       ivwavei         = 17, &
       irhoi           = 18, &
       irhogasi        = 19, &
       ispsoundi       = 20, &
       itempi          = 21, &
       isxxi           = 22, &
       isxyi           = 23, &
       isxzi           = 24, &
       isyyi           = 25, &
       isyzi           = 26, &
       iszzi           = 27, &
       ivisctermisoi   = 28, &
       ivisctermanisoi = 29, &
       ipri            = 30, &
       ipro2i          = 31, &
       ietaohmi        = 32, &
       ietahalli       = 33, &
       ietaambii       = 34, &
       ijcbcbxi        = 35, &
       ijcbcbyi        = 36, &
       ijcbcbzi        = 37, &
       ijcbxi          = 38, &
       ijcbyi          = 39, &
       ijcbzi          = 40, &
       idivBi          = 41, &
       icurlBxi        = 42, &
       icurlByi        = 43, &
       icurlBzi        = 44, &
       igrainmassi     = 45, &
       igraindensi     = 46, &
       ifilfaci        = 47, &
       ifxi_drag       = 48, &
       ifyi_drag       = 49, &
       ifzi_drag       = 50, &
       idti            = 51, &
       imsinki         = 52, &
       idvxdxi         = 53, &
       idvzdzi         = 61, &
 !--dust arrays initial index
       idustfraci      = 62, &
 !--dust arrays final index
       idustfraciend   = 62 + (maxdusttypes - 1), &
       itstop          = 63 + (maxdusttypes - 1), &
       itstopend       = 63 + 2*(maxdusttypes - 1), &
 !--final dust index
       lastxpvdust     = 63 + 2*(maxdusttypes - 1), &
       iradxii         = lastxpvdust + 1, &
       iradfxi         = lastxpvdust + 2, &
       iradfyi         = lastxpvdust + 3, &
       iradfzi         = lastxpvdust + 4, &
       iradkappai      = lastxpvdust + 5, &
       iradlambdai     = lastxpvdust + 6, &
       iradrbigi       = lastxpvdust + 7, &
 !--final radiation index
       lastxpvrad      = lastxpvdust + 7, &
 !--gr primitive density
       idensGRi        = lastxpvrad + 1, &
 !--gr metrics
       imetricstart    = idensGRi + 1, &
       imetricend      = imetricstart + 31

 !--indexing for fsum array
 integer, parameter :: &
       ifxi           = 1,  &
       ifyi           = 2,  &
       ifzi           = 3,  &
       ipot           = 4,  &
       idrhodti       = 5,  &
       idudtdissi     = 6,  &
       idendtdissi    = 7,  &
       idivBsymi      = 8,  &
       idBevolxi      = 9,  &
       idBevolyi      = 10, &
       idBevolzi      = 11, &
       idivBdiffi     = 12, &
       ifskxi         = 13, &
       ifskyi         = 14, &
       ifskzi         = 15, &
!      16 is ifonrmaxi, in mpiforce: a maximum over MPI tasks (combine_cellforce)
       ipertouti      = 17, &
 !--dust array indexing
       ifdragxi       = 18, &
       ifdragyi       = 19, &
       ifdragzi       = 20, &
       ivreldispxi    = 21, &
       ivreldispyi    = 22, &
       ivreldispzi    = 23, &
       iddustevoli    = 24, &
       iddustevoliend = 24 +   (maxdustsmall-1), &
       idudtdusti     = 25 +   (maxdustsmall-1), &
       idudtdustiend  = 25 + 2*(maxdustsmall-1), &
       ideltavxi      = 26 + 2*(maxdustsmall-1), &
       ideltavxiend   = 26 + 3*(maxdustsmall-1), &
       ideltavyi      = 27 + 3*(maxdustsmall-1), &
       ideltavyiend   = 27 + 4*(maxdustsmall-1), &
       ideltavzi      = 28 + 4*(maxdustsmall-1), &
       ideltavziend   = 28 + 5*(maxdustsmall-1), &
       idvix          = 29 + 5*(maxdustsmall-1), &
       idviy          = 30 + 5*(maxdustsmall-1), &
       idviz          = 31 + 5*(maxdustsmall-1), &
       idensgasi      = 32 + 5*(maxdustsmall-1), &
       icsi           = 33 + 5*(maxdustsmall-1), &
       idradi         = 34 + 5*(maxdustsmall-1), &
 !--pressure gradient for the radiative cooling approximation (icooling=9)
       igradpxi       = 35 + 5*(maxdustsmall-1), &
       igradpyi       = 36 + 5*(maxdustsmall-1), &
       igradpzi       = 37 + 5*(maxdustsmall-1), &
 !--HII regions: number of ionised neighbours
       ifronti        = 38 + 5*(maxdustsmall-1)

 private

contains

!----------------------------------------------------------------
!+
!  compute all forces and rates of change on the particles
!+
!----------------------------------------------------------------
subroutine force(icall,npart,xyzh,vxyzu,fxyzu,divcurlv,divcurlB,Bevol,dBevol,&
                 rad,drad,radprop,dustprop,dustgasprop,Vrel_disp,&
                 dustfrac,ddustevol,fext,fxyz_drag,&
                 ipart_rhomax,dt,stressmax,eos_vars,dens,metrics,apr_level)

 use dim,          only:maxvxyzu,mhd,mhd_nonideal,mpi,use_dust,use_apr,use_sinktree,gravity,minpart
 use io,           only:iprint,fatal,iverbose,id,master,real4,warning,error,nprocs
 use neighkdtree,  only:get_neighbour_list,get_hmaxcell,get_cell_location,listneigh,&
                        active_leaves,nactive_leaves,ncellchunk,get_leaf_neighbours,&
                        reset_dual_cache
 use mpikdtree,    only:extend_local_tree
 use part,         only:alphaind,iactive,gradh,&
                        iphase,igas,maxgradh,dvdx,eta_nimhd,deltav,poten,iamtype,&
                        dragreg,filfac,fxyz_dragold,nptmass,shortsinktree,&
                        fxyz_ptmass_tree,bin_info,ipertg
 use timestep,     only:dtcourant,dtforce,dtrad,bignumber,dtdiff
 use io_summary,   only:summary_variable, &
                        iosumdtf,iosumdtd,iosumdtv,iosumdtc,iosumdto,iosumdth,iosumdta, &
                        iosumdgs,iosumdge,iosumdgr,iosumdtfng,iosumdtdd,iosumdte,iosumdtB,iosumdense
 use physcon,      only:pi
 use viscosity,    only:irealvisc,shearfunc,dt_viscosity
#ifdef IND_TIMESTEPS
 use timestep_ind, only:nbinmax,ibinnow,get_newbin
 use timestep,     only:nsteps,time
#else
 use timestep,     only:C_cour,C_force
#endif
 use part,         only:divBsymm,isdead_or_accreted,ngradh,gravity,ibin_wake
 use mpiutils,     only:reduce_mpi,reduceall_mpi,reduceloc_mpi,bcast_mpi
#ifdef GRAVITY
 use kernel,       only:kernel_softening
 use part,         only:xyzmh_ptmass,nptmass,massoftype,maxphase,is_accretable,ihacc,aprmassoftype,rho
 use ptmass,       only:icreate_sinks,rho_crit,r_crit2,h_acc
 use units,        only:unit_density
#endif
#ifdef DUST
 use kernel,       only:wkern_drag,cnormk_drag
#endif
 use dust,         only:drag_implicit
 use nicil,        only:nimhd_get_jcbcb
 use mpiderivs,    only:send_cell,recv_cells,init_cell_exchange,record_send_wait,&
                        finish_cell_exchange,recv_while_wait,reset_cell_counters,cell_counters
 use mpimemory,    only:reserve_stack,reset_stacks,get_cell,write_cell
 use mpimemory,    only:stack_remote  => force_stack_1
 use mpimemory,    only:force_pool,get_packed_cell,clear_pool
 use mpimemory,    only:stack_waiting => force_stack_2
 use io_summary,   only:iosumdtr
 use timing,       only:increment_timer,get_timings,itimer_force_local,itimer_force_remote,itimer_force_let,&
                        itimer_force_lcomp,itimer_force_rcomp,&
                        itimer_force_lsend,itimer_force_rsend
 use eos,          only:iresistive_heating

 integer,         intent(in)    :: icall,npart
 integer(kind=1), intent(in)    :: apr_level(:)
 real,            intent(in)    :: xyzh(:,:)
 real,            intent(inout) :: vxyzu(:,:)
 real,            intent(in)    :: dustfrac(:,:)
 real,            intent(in)    :: dustprop(:,:)
 real,            intent(inout) :: dustgasprop(:,:)
 real,            intent(out)   :: Vrel_disp(:)
 real,            intent(in)    :: fext(:,:)
 real,            intent(inout) :: fxyz_drag(:,:)
 real,            intent(in)    :: eos_vars(:,:)
 real,            intent(out)   :: fxyzu(:,:),ddustevol(:,:)
 real,            intent(in)    :: Bevol(:,:)
 real,            intent(out)   :: dBevol(:,:)
 real(kind=4),    intent(inout) :: divcurlv(:,:)
 real(kind=4),    intent(inout) :: divcurlB(:,:)
 real,            intent(in)    :: dt,stressmax
 integer,         intent(out)   :: ipart_rhomax ! test this particle for point mass creation
 real,            intent(in)    :: rad(:,:)
 real,            intent(out)   :: drad(:,:)
 real,            intent(inout) :: radprop(:,:)
 real,            intent(in)    :: dens(:), metrics(:,:,:,:)
 real, save :: xyzcache(nforcecache,maxcellcache)
!$omp threadprivate(xyzcache)
 integer :: i,icell,ia,nneigh
 integer :: nstokes,nsuper,ndrag,ndustres,ndense
 real    :: dtmini,dtohm,dthall,dtambi,dtvisc
 real    :: dustresfacmean,dustresfacmax
#ifdef GRAVITY
 real    :: rhomax,rhomax_thread
 logical :: use_part
 integer :: ipart_rhomax_thread,j,id_rhomax
 real    :: hi,pmassi,rhoi
 integer :: iamtypei
#endif
#ifdef DUST
 real                   :: frac_stokes,frac_super
#endif
 logical :: realviscosity,useresistiveheat
#ifndef IND_TIMESTEPS
 real    :: dtmaxi,minglobdt,dtred(9)
#else
 integer :: nbinmaxnew,ncheckbin
 integer(kind=8) :: ndtsum(8)
 integer :: ndtforce,ndtforceng,ndtcool,ndtdrag,ndtdragd
 integer :: ndtvisc,ndtohm,ndthall,ndtambi,ndtdust,ndtrad,ndtclean
 real    :: dtitmp,dtrat,dtmaxi
 real    :: dtfrcfacmean ,dtfrcngfacmean,dtdragfacmean,dtdragdfacmean,dtcoolfacmean,dtcleanfacmean
 real    :: dtfrcfacmax  ,dtfrcngfacmax ,dtdragfacmax ,dtdragdfacmax ,dtcoolfacmax ,dtcleanfacmax
 real    :: dtviscfacmean,dtohmfacmean  ,dthallfacmean,dtambifacmean,dtdustfacmean ,dtradfacmean
 real    :: dtviscfacmax ,dtohmfacmax   ,dthallfacmax ,dtambifacmax, dtdustfacmax  ,dtradfacmax
#endif
 integer(kind=1)           :: ibinnow_m1

 type(cellforce)           :: cell
 integer                   :: leaves(maxcellleaves),nleaves ! leaves of this task sent with a remote cell
 logical                   :: remote_export(nprocs),do_export
 logical                   :: ptargets(minpart,nprocs) ! tasks each particle of a cell is sent to
 logical                   :: exchange ! whether cells are exchanged with other MPI tasks

 real(kind=4)              :: t1,t2,tcpu1,tcpu2
 real(kind=4)              :: tc1,tcpuc1,tc2,tcpuc2 ! start and end of the compute loops

#ifdef IND_TIMESTEPS
 nbinmaxnew      = 0
 ndtforce        = 0
 ndtforceng      = 0
 ndtcool         = 0
 ndtdrag         = 0
 ndtdragd        = 0
 ndtdust         = 0
 ncheckbin       = 0
 ndtvisc         = 0
 ndtohm          = 0
 ndthall         = 0
 ndtambi         = 0
 ndtrad          = 0
 ndtclean        = 0
 dtfrcfacmean    = 0.0
 dtfrcngfacmean  = 0.0
 dtdragfacmean   = 0.0
 dtdragdfacmean  = 0.0
 dtcoolfacmean   = 0.0
 dtviscfacmean   = 0.0
 dtohmfacmean    = 0.0
 dthallfacmean   = 0.0
 dtambifacmean   = 0.0
 dtdustfacmean   = 0.0
 dtfrcfacmax     = 0.0
 dtfrcngfacmax   = 0.0
 dtdragfacmax    = 0.0
 dtdragdfacmax   = 0.0
 dtcoolfacmax    = 0.0
 dtviscfacmax    = 0.0
 dtohmfacmax     = 0.0
 dthallfacmax    = 0.0
 dtambifacmax    = 0.0
 dtdustfacmax    = 0.0
 dtradfacmean    = 0.0
 dtradfacmax     = 0.0
 dtcleanfacmean  = 0.0
 dtcleanfacmax   = 0.0
 ibinnow_m1      = ibinnow - 1_1
#else
 ibinnow_m1      = 0
#endif
 dustresfacmean  = 0.0
 dustresfacmax   = 0.0
 dtmaxi          = 0.
 dtcourant       = bignumber
 dtforce         = bignumber
 dtvisc          = bignumber
 dtmini          = bignumber
 dtohm           = bignumber
 dthall          = bignumber
 dtambi          = bignumber
 dtrad           = bignumber

 if (iverbose >= 3 .and. id==master) write(iprint,*) 'forces: cell cache =',maxcellcache

 realviscosity    = (irealvisc > 0)
 useresistiveheat = (iresistive_heating > 0)

 !--dust/gas stuff
 ndrag         = 0
 nstokes       = 0
 nsuper        = 0
 ndustres      = 0
 !store the force vector needed for implicit drag
 if (use_dust .and. drag_implicit) then
    !$omp parallel do default(none) shared(fext,npart,fxyz_drag,fxyz_dragold) private(i)
    do i=1,npart
       fxyz_dragold(1,i) = fxyz_drag(1,i)
       fxyz_dragold(2,i) = fxyz_drag(2,i)
       fxyz_dragold(3,i) = fxyz_drag(3,i)
    enddo
    !$omp end parallel do
 endif

 if (use_sinktree) then
    !$omp parallel do default(none)&
    !$omp shared(shortsinktree,fxyz_ptmass_tree,nptmass,bin_info)&
    !$omp private(i)
    do i=1,nptmass
       shortsinktree(1:nptmass,i) = 0
       bin_info(ipertg,i)    = 0.
       fxyz_ptmass_tree(:,i) = 0.
    enddo
    !$omp end parallel do

    ! the potential of a sink is set only by the task whose tree holds it, and
    ! summed over all tasks: clear any value left from when another task held it
    poten(maxpsph+1:maxpsph+nptmass) = 0.
 endif

 ! sink particle creation
 ndense        = 0
 ipart_rhomax  = 0
#ifdef GRAVITY
 rhomax        = 0.
#endif

 !--the cell exchange is only needed with more than one MPI task
 exchange = mpi .and. nprocs > 1
 if (exchange) then
    call reset_stacks
    call reset_cell_counters(cell_counters)
 endif

 !--import the nodes of other tasks that the dual tree walk could open(the
 !  locally essential tree), and check that the walk never meets a truncated node
 if (exchange .and. gravity) then
    call get_timings(t1,tcpu1)
    call extend_local_tree(1)
    call reset_dual_cache()
    call get_timings(t2,tcpu2)
    call increment_timer(itimer_force_let,t2-t1,tcpu2-tcpu1)
 endif

!
!-- verification for non-ideal MHD
!
 if (mhd_nonideal .and. ndivcurlB < 4) call fatal('force','non-ideal MHD needs curl B stored, but ndivcurlB < 4')
!
!--check that compiled options are compatible with this routine
!
 if (maxgradh /= maxp) call fatal('force','need storage of gradh (maxgradh=maxp)')

!$omp parallel default(none) &
!$omp shared(maxp) &
!$omp shared(leaf_is_active,active_leaves,nactive_leaves) &
!$omp shared(xyzh) &
!$omp shared(dustprop) &
!$omp shared(dragreg) &
!$omp shared(filfac) &
!$omp shared(dustgasprop) &
!$omp shared(Vrel_disp) &
!$omp shared(fxyz_drag) &
!$omp shared(fxyz_dragold) &
!$omp shared(fext) &
!$omp shared(vxyzu) &
!$omp shared(fxyzu) &
!$omp shared(divcurlv) &
!$omp shared(iphase) &
!$omp shared(dvdx) &
!$omp shared(gradh) &
!$omp shared(divcurlb) &
!$omp shared(bevol) &
!$omp shared(rad,radprop,drad) &
!$omp shared(eta_nimhd) &
!$omp shared(alphaind) &
!$omp shared(stressmax) &
!$omp shared(divBsymm) &
!$omp shared(dBevol) &
!$omp shared(eos_vars) &
!$omp shared(dt) &
!$omp shared(nprocs,icall) &
!$omp shared(poten) &
!$omp private(icell,i,ia) &
!$omp private(cell,leaves,nleaves) &
!$omp private(remote_export,ptargets) &
!$omp private(nneigh) &
!$omp shared(dens) &
!$omp shared(metrics) &
!$omp shared(apr_level) &
#ifdef GRAVITY
!$omp shared(rho) &
!$omp shared(massoftype,npart,maxphase,aprmassoftype) &
!$omp private(hi,pmassi,rhoi) &
!$omp private(iamtypei) &
!$omp shared(xyzmh_ptmass,nptmass) &
!$omp shared(rhomax,ipart_rhomax,icreate_sinks,rho_crit,r_crit2,h_acc) &
!$omp private(rhomax_thread,ipart_rhomax_thread,use_part,j) &
#endif
!$omp shared(id) &
!$omp private(do_export) &
!$omp shared(cell_counters,exchange) &
!$omp shared(stack_remote,force_pool) &
!$omp shared(stack_waiting) &
#ifdef IND_TIMESTEPS
!$omp shared(nbinmax) &
!$omp private(dtitmp,dtrat) &
!$omp reduction(+:ndtforce,ndtforceng,ndtcool,ndtdrag,ndtdragd,ncheckbin,ndtvisc,ndtrad,ndtclean) &
!$omp reduction(+:ndtohm,ndthall,ndtambi,ndtdust,dtohmfacmean,dthallfacmean,dtambifacmean,dtdustfacmean) &
!$omp reduction(+:dtfrcfacmean,dtfrcngfacmean,dtdragfacmean,dtdragdfacmean,dtcoolfacmean,dtviscfacmean) &
!$omp reduction(+:dtradfacmean,dtcleanfacmean) &
!$omp reduction(max:dtohmfacmax,dthallfacmax,dtambifacmax,dtdustfacmax,dtradfacmax,dtcleanfacmax) &
!$omp reduction(max:dtfrcfacmax,dtfrcngfacmax,dtdragfacmax,dtdragdfacmax,dtcoolfacmax,dtviscfacmax) &
!$omp reduction(max:nbinmaxnew) &
#endif
!$omp reduction(+:ndustres,dustresfacmean,ndense) &
!$omp reduction(min:dtrad) &
!$omp reduction(min:dtohm,dthall,dtambi,dtdiff) &
!$omp reduction(min:dtcourant,dtforce,dtvisc) &
!$omp reduction(max:dtmaxi,dustresfacmax) &
!$omp reduction(min:dtmini) &
!$omp shared(dustfrac) &
!$omp shared(ddustevol) &
!$omp shared(deltav) &
!$omp shared(ibin_wake,ibinnow_m1) &
!$omp shared(t1) &
!$omp shared(t2) &
!$omp shared(tcpu1) &
!$omp shared(tcpu2) &
!$omp shared(tc1,tcpuc1,tc2,tcpuc2)

 if (exchange) call init_cell_exchange(stack_remote)

 !$omp single
 call get_timings(t1,tcpu1)
 !$omp end single

 !$omp do schedule(dynamic,ncellchunk)
 over_cells: do ia=1,nactive_leaves
    icell = active_leaves(ia)

    !--skip empty cells AND inactive cells
    if (leaf_is_active(icell) <= 0) cycle over_cells

    cell%icell = icell

    call start_cell(cell,iphase,xyzh,vxyzu,gradh,divcurlv,divcurlB,dvdx,Bevol, &
                    dustfrac,dustprop,fxyz_dragold,eta_nimhd,eos_vars,alphaind,stressmax,&
                    rad,radprop,dens,metrics,apr_level,dt)
    if (cell%npcell == 0) cycle over_cells

    call get_cell_location(icell,cell%xpos,cell%xsizei,cell%rcuti)

    !--get the neighbour list and fill the cell cache
    call get_neighbour_list(icell,listneigh,nneigh,xyzh,xyzcache,maxcellcache, &
                           getj=.true.,f=cell%fgrav,remote_export=remote_export)

    cell%owner = id
    do_export = any(remote_export)

    !--without self-gravity, send each task only the particles that interact with its
    !  particles (with self-gravity, the leaves the dual tree walk paired with the cell)
    if (do_export .and. .not.gravity) then
       call particle_targets(cell,remote_export,ptargets)
       do_export = any(remote_export)
    endif

    if (exchange) then
       call recv_cells(stack_remote,cell_counters)
       if (do_export) then
          call reserve_stack(stack_waiting,cell%waiting_index)
          if (gravity) then
             ! to each task, with its leaves that the dual tree walk paired with the cell
             call send_cell_with_leaves(cell,stack_remote,cell_counters)
          else
             call send_cell(cell,remote_export,stack_remote,cell_counters,ptargets)
          endif
       endif
    endif

    call compute_cell(cell,listneigh,nneigh,Bevol,xyzh,vxyzu,fxyzu, &
                      iphase,divcurlv,divcurlB,alphaind,eta_nimhd,eos_vars, &
                      dustfrac,dustprop,fxyz_dragold,gradh,ibinnow_m1,ibin_wake,stressmax,xyzcache,&
                      rad,radprop,dens,metrics,apr_level,dt)

    if (do_export) then
       call write_cell(stack_waiting,cell)
    else
       call finish_cell_and_store_results(icall,cell,fxyzu,xyzh,vxyzu,poten,dt,dvdx,&
                             divBsymm,divcurlB,divcurlv,dBevol,ddustevol,deltav,dustgasprop,Vrel_disp,fxyz_drag,fext,dragreg,&
                             filfac,dtcourant,dtforce,dtvisc,dtohm,dthall,dtambi,dtdiff,dtmini,dtmaxi, &
#ifdef IND_TIMESTEPS
                             nbinmaxnew,ncheckbin, &
                             ndtforce,ndtforceng,ndtcool,ndtdrag,ndtdragd, &
                             ndtvisc,ndtohm,ndthall,ndtambi,ndtdust,ndtrad,ndtclean, &
                             dtitmp,dtrat, &
                             dtfrcfacmean ,dtfrcngfacmean,dtdragfacmean,dtdragdfacmean,dtcoolfacmean, &
                             dtfrcfacmax  ,dtfrcngfacmax ,dtdragfacmax ,dtdragdfacmax ,dtcoolfacmax, &
                             dtviscfacmean,dtohmfacmean  ,dthallfacmean,dtambifacmean ,dtdustfacmean, &
                             dtviscfacmax ,dtohmfacmax   ,dthallfacmax ,dtambifacmax  ,dtdustfacmax, &
                             dtradfacmean ,dtcleanfacmean, &
                             dtradfacmax  ,dtcleanfacmax, &
#endif
                             ndustres,dustresfacmax,dustresfacmean, &
                             rad,drad,radprop,dtrad)
    endif

 enddo over_cells
 !$omp enddo
 !$omp single
 call get_timings(tc2,tcpuc2)
 if (exchange) then
    call increment_timer(itimer_force_lcomp,tc2-t1,tcpuc2-tcpu1)
    call record_send_wait(itimer_force_lsend)
 endif
 !$omp end single

 if (exchange) then
    call recv_while_wait(stack_remote,cell_counters)
    call reset_cell_counters(cell_counters)
 endif

 !$omp single
 call get_timings(t2,tcpu2)
 call increment_timer(itimer_force_local,t2-t1,tcpu2-tcpu1)
 call get_timings(t1,tcpu1)
 !$omp end single
 !$omp barrier

 igot_remote: if (exchange .and. force_pool%n > 0) then
    !$omp single
    call get_timings(tc1,tcpuc1)
    !$omp end single
    !$omp do schedule(dynamic,ncellchunk)
    over_remote: do i = 1,force_pool%n
       call get_packed_cell(force_pool,i,cell,leaves,nleaves)

       if (nleaves > 0) then
          ! the trial neighbours are the particles of the leaves the owner's dual
          ! tree walk paired with the cell; its long-range gravity is the owner's
          call get_leaf_neighbours(cell%xpos,leaves,nleaves,listneigh,nneigh,xyzcache,maxcellcache)
          cell%fgrav = 0.
       else
          call get_neighbour_list(-1,listneigh,nneigh,xyzh,xyzcache,maxcellcache, &
                                  getj=.true.,f=cell%fgrav,&
                                  cell_xpos=cell%xpos,cell_xsizei=cell%xsizei,cell_rcuti=cell%rcuti)
       endif

       call compute_cell(cell,listneigh,nneigh,Bevol,xyzh,vxyzu,fxyzu, &
                         iphase,divcurlv,divcurlB,alphaind,eta_nimhd,eos_vars, &
                         dustfrac,dustprop,fxyz_dragold,gradh,ibinnow_m1,ibin_wake,stressmax,xyzcache,&
                         rad,radprop,dens,metrics,apr_level,dt)

       remote_export = .false.
       remote_export(cell%owner+1) = .true. ! use remote_export array to send back to the owner

       call send_cell(cell,remote_export,stack_waiting,cell_counters) ! send the cell back to owner

    enddo over_remote
    !$omp enddo
    !$omp single
    call get_timings(tc2,tcpuc2)
    call increment_timer(itimer_force_rcomp,tc2-tc1,tcpuc2-tcpuc1)
    call record_send_wait(itimer_force_rsend)
    !$omp end single

    !$omp single
    call clear_pool(force_pool,release=.false.)
    !$omp end single

 endif igot_remote

 if (exchange) call recv_while_wait(stack_waiting,cell_counters)

 iam_waiting: if (exchange .and. stack_waiting%n > 0) then
    !$omp do schedule(dynamic,ncellchunk)
    over_waiting: do i = 1, stack_waiting%n
       cell = get_cell(stack_waiting,i)

       call finish_cell_and_store_results(icall,cell,fxyzu,xyzh,vxyzu,poten,dt,dvdx, &
                                          divBsymm,divcurlB,divcurlv,dBevol,ddustevol,deltav,dustgasprop,Vrel_disp, &
                                          fxyz_drag,fext,dragreg, &
                                          filfac,dtcourant,dtforce,dtvisc,dtohm,dthall,dtambi,dtdiff,dtmini,dtmaxi, &
#ifdef IND_TIMESTEPS
                                          nbinmaxnew,ncheckbin, &
                                          ndtforce,ndtforceng,ndtcool,ndtdrag,ndtdragd, &
                                          ndtvisc,ndtohm,ndthall,ndtambi,ndtdust,ndtrad,ndtclean, &
                                          dtitmp,dtrat, &
                                          dtfrcfacmean ,dtfrcngfacmean,dtdragfacmean,dtdragdfacmean,dtcoolfacmean, &
                                          dtfrcfacmax  ,dtfrcngfacmax ,dtdragfacmax ,dtdragdfacmax ,dtcoolfacmax, &
                                          dtviscfacmean,dtohmfacmean  ,dthallfacmean,dtambifacmean ,dtdustfacmean, &
                                          dtviscfacmax ,dtohmfacmax   ,dthallfacmax ,dtambifacmax  ,dtdustfacmax, &
                                          dtradfacmean ,dtcleanfacmean, &
                                          dtradfacmax  ,dtcleanfacmax, &
#endif
                                          ndustres,dustresfacmax,dustresfacmean, &
                                          rad,drad,radprop,dtrad)

    enddo over_waiting
    !$omp enddo

    stack_waiting%n = 0

 endif iam_waiting

 if (exchange) call finish_cell_exchange(stack_remote)

!$omp single
 call get_timings(t2,tcpu2)
 call increment_timer(itimer_force_remote,t2-t1,tcpu2-tcpu1)
!$omp end single

#ifdef GRAVITY
 if (icreate_sinks > 0) then
    rhomax_thread = 0.
    ipart_rhomax_thread = 0
    !$omp do
    over_parts: do i=1,npart
       hi = xyzh(4,i)
#ifdef IND_TIMESTEPS
       if (iactive(iphase(i)) .and..not.isdead_or_accreted(hi)) then
#else
       if (.not.isdead_or_accreted(hi)) then
#endif
          if (maxphase==maxp) then
             iamtypei = iamtype(iphase(i))
             if (.not.is_accretable(iamtypei)) cycle over_parts
          else
             iamtypei = igas
          endif
          if (use_apr) then
             pmassi = aprmassoftype(iamtypei,apr_level(i))
          else
             pmassi = massoftype(iamtypei)
          endif
          rhoi = rho(i)
          if (rhoi > rho_crit) then
             if (rhoi > rhomax_thread) then
                !
                !--find the maximum density on particles outside the
                !  allowed minimum distance from other sink particles
                !
                use_part = .true.
                over_ptmass: do j=1,nptmass
                   if (icreate_sinks==2 .and. xyzmh_ptmass(ihacc,j)<h_acc ) cycle
                   if (xyzmh_ptmass(4,j) > 0. .and.       &
                       (xyzh(1,i) - xyzmh_ptmass(1,j))**2 &
                     + (xyzh(2,i) - xyzmh_ptmass(2,j))**2 &
                     + (xyzh(3,i) - xyzmh_ptmass(3,j))**2 < r_crit2) then
                      ndense   = ndense + 1
                      use_part = .false.
                      exit over_ptmass
                   endif
                enddo over_ptmass
                if (use_part) then
                   rhomax_thread = rhoi
                   ipart_rhomax_thread = i
                endif
             endif
          endif
       endif
    enddo over_parts
    !$omp enddo
    if (rhomax_thread > rho_crit) then
       !$omp critical(rhomaxadd)
       if (rhomax_thread > rhomax) then
          rhomax = rhomax_thread
          ipart_rhomax = ipart_rhomax_thread
       endif
       !$omp end critical(rhomaxadd)
    endif
 endif
#endif
!$omp end parallel

 if (mpi) then
    if (use_sinktree) then
       fxyz_ptmass_tree   = reduceall_mpi('+',fxyz_ptmass_tree)
       bin_info(ipertg,:) = reduceall_mpi('+',bin_info(ipertg,:))

       ! one reduction for all sink pairs, rather than one per sink
       shortsinktree(1:nptmass,1:nptmass) = reshape(reduceall_mpi('max',&
          reshape(shortsinktree(1:nptmass,1:nptmass),[nptmass*nptmass])),[nptmass,nptmass])
    endif
 endif

#ifdef GRAVITY
 if (reduceall_mpi('max',ipart_rhomax) > 0) then
    call reduceloc_mpi('max',rhomax,id_rhomax)
    if (id /= id_rhomax) ipart_rhomax = -1
 endif
 if (icreate_sinks > 0 .and. ipart_rhomax > 0 .and. iverbose>=1) then
    print*,' got rhomax = ',rhomax*unit_density,' on particle ',ipart_rhomax !,rhoh(xyzh(4,ipart_rhomax))
 endif
 ndense = int(reduce_mpi('+',ndense))
 if (ndense > 0) call summary_variable('dense',iosumdense,ndense,0.)
#endif

#ifdef DUST
 ndrag = int(reduceall_mpi('+',ndrag))
 if (ndrag > 0) then
    nstokes = int(reduce_mpi('+',nstokes))
    nsuper =  int(reduce_mpi('+',nsuper))
    frac_stokes = nstokes/real(ndrag)
    frac_super  = nsuper/real(ndrag)
    if (iverbose >= 1 .and. id==master) then
       if (nstokes > 0) call warning('force','using Stokes drag regime',var='%Stokes',val=100.*frac_stokes)
       if (nsuper > 0)  call warning('force','supersonic Epstein regime',val=100.*frac_super,var='%super')
    endif
    if (nstokes > 0) call summary_variable('dust',iosumdgs,nstokes,100.*frac_stokes)
    if (nsuper  > 0) call summary_variable('dust',iosumdge,nsuper ,100.*frac_super )
 else
    frac_stokes = 0.
    frac_super  = 0.
 endif
 if (ndustres > 0) call summary_variable('dust',iosumdgr,ndustres  ,dustresfacmean/real(ndustres), dustresfacmax )
#endif

#ifdef IND_TIMESTEPS
 ! check for nbinmaxnew = 0, can happen if all particles
 ! are dead/inactive, e.g. after sink creation or if all
 ! have moved to a higher ibin; the following step on the
 ! higher ibin will yeild non-zero and modify nbinmax
 ! appropriately. With MPI this must be a global check, otherwise
 ! a task with no active particles would stop nbinmax decreasing:
 ! such a task offers -1, so nbinmax is kept only if no task set a bin
 if (ncheckbin == 0) nbinmaxnew = -1
 nbinmaxnew = int(reduceall_mpi('max',nbinmaxnew))
 if (nbinmaxnew >= 0) nbinmax = int(nbinmaxnew,kind=1)
 ! the particles each constraint set the timestep of, summed over tasks in one reduction
 ndtsum = reduce_mpi('+',[ndtforce,ndtforceng,ndtcool,ndtdrag,ndtdragd,ndtdust,ndtrad,ndtclean])
 ndtforce   = int(ndtsum(1))
 ndtforceng = int(ndtsum(2))
 ndtcool    = int(ndtsum(3))
 ndtdrag    = int(ndtsum(4))
 ndtdragd   = int(ndtsum(5))
 ndtdust    = int(ndtsum(6))
 ndtrad     = int(ndtsum(7))
 ndtclean   = int(ndtsum(8))

 !  Print warning statements, if required
 if (iverbose >= 1 .and. id==master) then
    if (ndtforce   > 0) write(iprint,*) 'force controlling timestep on ',ndtforce,' gas particles'
    if (ndtforceng > 0) write(iprint,*) 'force controlling timestep on ',ndtforce,' non-gas particles'
    if (ndtcool    > 0) write(iprint,*) 'cooling controlling timestep on ',ndtcool,' particles'
    if (ndtdrag    > 0) write(iprint,*) 'drag controlling timestep on ',ndtdrag,' gas particles'
    if (ndtdragd   > 0) write(iprint,*) 'drag controlling timestep on ',ndtdrag,' dust particles'
    if (ndtdust    > 0) write(iprint,*) 'dust diffusion controlling timestep on ',ndtdust,' particles'
    if (ndtrad     > 0) write(iprint,*) 'radiation diffusion controlling timestep on ',ndtrad,' particles'
    if (ndtclean   > 0) write(iprint,*) 'B-cleaning controlling timestep on ',ndtclean,' particles'
    if (ndtvisc    > 0) then
       write(iprint,*)   'thread ',id,' WARNING: viscosity           constraining timestep on ',ndtvisc,' particles by factor ', &
                       dtviscfacmean/real(ndtvisc)
    endif
    if (mhd_nonideal) then
       if (ndtohm  > 0) &
        write(iprint,'(a,Es16.9,I8,a,I8,a,2F9.2)') 'WARNING: at (time, step) = ',time,nsteps, &
                                                   ', ohmic resistivity   constraining timestep on ',ndtohm, &
                                                   ' particles by (ave, max) factor of',dtohmfacmean/real(ndtohm),dtohmfacmax
       if (ndthall > 0) &
        write(iprint,'(a,Es16.9,I8,a,I8,a,2F9.2)') 'WARNING: at (time, step) = ',time,nsteps, &
                                                   ', Hall Effect         constraining timestep on ',ndthall, &
                                                   ' particles by (ave, max) factor of',dthallfacmean/real(ndthall),dthallfacmax
       if (ndtambi > 0) &
        write(iprint,'(a,Es16.9,I8,a,I8,a,2F9.2)') 'WARNING: at (time, step) = ',time,nsteps, &
                                                   ', ambipolar diffusion constraining timestep on ',ndtambi, &
                                                   ' particles by (ave, max) factor of',dtambifacmean/real(ndtambi),dtambifacmax
    endif
 endif
 !  Save values for summary
 if (ndtforce   > 0)  call summary_variable('dt',iosumdtf  ,ndtforce  ,dtfrcfacmean  /real(ndtforce)  ,dtfrcfacmax  )
 if (ndtforceng > 0)  call summary_variable('dt',iosumdtfng,ndtforceng,dtfrcngfacmean/real(ndtforceng),dtfrcngfacmax)
 if (ndtcool    > 0)  call summary_variable('dt',iosumdtc  ,ndtcool   ,dtcoolfacmean /real(ndtcool)   ,dtcoolfacmax )
 if (ndtdrag    > 0)  call summary_variable('dt',iosumdtd  ,ndtdrag   ,dtdragfacmean /real(ndtdrag)   ,dtdragfacmax )
 if (ndtdragd   > 0)  call summary_variable('dt',iosumdtdd ,ndtdragd  ,dtdragdfacmean/real(ndtdragd)  ,dtdragdfacmax)
 if (ndtvisc    > 0)  call summary_variable('dt',iosumdtv  ,ndtvisc   ,dtviscfacmean /real(ndtvisc)   ,dtviscfacmax)
 if (ndtdust    > 0)  call summary_variable('dt',iosumdte  ,ndtdust   ,dtdustfacmean /real(ndtdust)   ,dtdustfacmax)
 if (mhd_nonideal) then
    if (ndtohm  > 0)  call summary_variable('dt',iosumdto  ,ndtohm    ,dtohmfacmean  /real(ndtohm)    ,dtohmfacmax  )
    if (ndthall > 0)  call summary_variable('dt',iosumdth  ,ndthall   ,dthallfacmean /real(ndthall)   ,dthallfacmax )
    if (ndtambi > 0)  call summary_variable('dt',iosumdta  ,ndtambi   ,dtambifacmean /real(ndtambi)   ,dtambifacmax )
 endif
 if (ndtrad     > 0)  call summary_variable('dt',iosumdtr  ,ndtrad    ,dtradfacmean  /real(ndtrad)    ,dtradfacmax  )
 if (ndtclean   > 0)  call summary_variable('dt',iosumdtB  ,ndtclean  ,dtcleanfacmean/real(ndtclean)  ,dtcleanfacmax)
#else

 ! the timestep constraints over all tasks, in one reduction (the largest as minus the smallest)
 dtred = reduceall_mpi('min',[dtcourant,dtforce,dtvisc,dtmini,-dtmaxi,dtohm,dthall,dtambi,dtrad])
 dtcourant = dtred(1)
 dtforce   = dtred(2)
 dtvisc    = dtred(3)
 dtmini    = dtred(4)
 dtmaxi    = -dtred(5)

 if (iverbose >= 2 .and. id==master) write(iprint,*) 'dtmin = ',C_Cour*dtmini, ' dtmax = ',C_cour*dtmaxi, &
    ' dtmax/dtmin = ',dtmaxi/(dtmini + epsilon(0.)),'dtcour/dtf = ',(C_cour*dtcourant)/(C_force*dtforce + epsilon(0.))
 if ( dtforce < dtcourant ) call summary_variable('dt',iosumdtf,0,0.0)
 if ( dtvisc  < dtcourant ) call summary_variable('dt',iosumdtv,0,0.0)
 if ( mhd_nonideal ) then
    dtohm    = dtred(6)
    dthall   = dtred(7)
    dtambi   = dtred(8)
    if ( dthall < dtcourant ) call summary_variable('dt',iosumdth,0,0.0)
    if ( dtohm  < dtcourant ) call summary_variable('dt',iosumdto,0,0.0)
    if ( dtambi < dtcourant ) call summary_variable('dt',iosumdta,0,0.0)

    minglobdt = min(dtvisc,dtohm,dthall,dtambi)

    if (minglobdt < dtcourant) then
       dtcourant = minglobdt
       if      (abs(dtcourant-dtvisc) < tiny(dtcourant) ) then
          if (iverbose >= 1 .and. id==master) call warning('force','viscosity constraining timestep')
          call summary_variable('dt',iosumdtv,0,0.0,0.0, .true. )
       elseif (abs(dtcourant-dthall) < tiny(dtcourant) ) then
          if (iverbose >= 1 .and. id==master) call warning('force','Hall Effect constraining timestep')
          call summary_variable('dt',iosumdth,0,0.0,0.0, .true. )
       elseif (abs(dtcourant-dtohm ) < tiny(dtcourant) ) then
          if (iverbose >= 1 .and. id==master) call warning('force','ohmic resistivity constraining timestep')
          call summary_variable('dt',iosumdto,0,0.0,0.0, .true. )
       elseif (abs(dtcourant-dtambi) < tiny(dtcourant) ) then
          if (iverbose >= 1 .and. id==master) call warning('force','ambipolar diffusion constraining timestep')
          call summary_variable('dt',iosumdta,0,0.0,0.0, .true. )
       endif
    endif
 else
    if (dtvisc < dtcourant) then
       dtcourant = dtvisc
       if (iverbose >= 1 .and. id==master) call warning('force','viscosity constraining timestep')
       call summary_variable('dt',iosumdtv,0,0.0,0.0, .true. )
    endif
 endif

 if (do_radiation) then
    dtrad = dtred(9)
    if (dtrad < dtcourant) then
       call summary_variable('dt',iosumdtr,0,0.0)
       if (iverbose >= 1 .and. id==master) &
          call warning('force','radiation is constraining timestep')
       call summary_variable('dt',iosumdtr,0,0.0,0.0,.true.)
    endif
 endif

 if ( dtforce < dtcourant ) call summary_variable('dt',iosumdtf,0,0.0,0.0, .true. )
#endif

end subroutine force

!----------------------------------------------------------------
!+
!  Internal subroutine that computes the force summations
!
!  MAKE SURE THIS ROUTINE IS INLINED BY THE COMPILER
!+
!----------------------------------------------------------------
subroutine compute_forces(i,iamgasi,iamdusti,xpartveci,hi,hi1,hi21,hi41,gradhi,gradsofti, &
                          beta, &
                          pmassi,listneigh,nneigh,xyzcache,fsum,vsigmax, &
                          ifilledcellcache,realviscosity,useresistiveheat, &
                          xyzh,vxyzu,Bevol,iphasei,iphase,massoftype, &
                          divcurlB,eta_nimhd, eos_vars, &
                          dustfrac,dustprop,fxyz_drag,gradh,divcurlv,alphaind, &
                          alphau,alphaB,bulkvisc,stressmax,&
                          ndrag,nstokes,nsuper,ts_min,ibinnow_m1,ibin_wake,ibin_neighi,&
                          ignoreself,rad,radprop,dens,metrics,apr_level,dt)
 use kernel,      only:radkern2,grkern,wkern,wkern_drag,cnormk,cnormk_drag
 use derivutils,  only:get_grkern_corrected
 use part,        only:igas,idust,isink,iohm,ihall,iambi,maxphase,iactive,xyzmh_ptmass,&
                       iamtype,iamdust,get_partinfo,mhd,maxvxyzu,maxdvdx,igasP,ics,iradP,itemp,&
                       ihsoft
 use dim,         only:maxalpha,maxp,mhd_nonideal,gravity,gr,use_apr,isothermal,&
                       use_sinktree,disc_viscosity,track_lum,igradomega,igradsoft,igradzeta
 use part,        only:rho,dvdx,aprmassoftype,shortsinktree
 use nicil,       only:nimhd_get_jcbcb,nimhd_get_dBdt
 use eos,         only:ieos,eos_is_non_ideal,use_var_comp,icooling
 use eos_stamatellos, only:getopac_opdep
 use HIIRegion,   only:iH2R,is_ionised
 use part,        only:imu
#ifdef GRAVITY
 use kernel,      only:kernel_softening
 use ptmass,      only:use_regnbody
#endif
#ifdef PERIODIC
 use boundary,    only:dxbound,dybound,dzbound
#endif
 use dim,         only:use_dust,use_dustgrowth,ind_timesteps
 use dust,        only:get_ts,idrag,icut_backreaction,ilimitdustflux,irecon,drag_implicit
 use part,        only:ndustsmall,grainsize,graindens,filfac
 use options,     only:use_porosity,use_dustfrac,ireconav,limit_radiation_flux,two_kernel
 use growth,      only:get_size
#ifdef IND_TIMESTEPS
 use part,        only:ibin_old,iamboundary
 use timestep_ind,only:get_dt
#endif
 use timestep,    only:bignumber,overcleanfac
 use units,       only:get_c_code
 use metric_tools,only:imet_minkowski,imetric
 use utils_gr,    only:get_bigv
 use radiation_utils, only:get_rad_R
 use io,          only:fatal
 integer,         intent(in)    :: i
 logical,         intent(in)    :: iamgasi,iamdusti
 real,            intent(inout) :: xpartveci(:)
 real(kind=8),    intent(in)    :: hi1,hi21,hi41,gradhi,gradsofti
 real,            intent(in)    :: hi,beta
 real,            intent(in)    :: pmassi
 integer,         intent(in)    :: listneigh(:)
 integer,         intent(in)    :: nneigh
 real,            intent(in)    :: xyzcache(nforcecache,maxcellcache)
 real,            intent(out)   :: fsum(maxfsum)
 real,            intent(out)   :: vsigmax
 logical,         intent(in)    :: ifilledcellcache
 logical,         intent(in)    :: realviscosity,useresistiveheat
 real,            intent(in)    :: xyzh(:,:)
 real,            intent(inout) :: vxyzu(:,:)
 real,            intent(in)    :: Bevol(:,:)
 real(kind=4),    intent(in)    :: divcurlB(:,:)
 real,            intent(in)    :: dustfrac(:,:)
 real,            intent(in)    :: dustprop(:,:)
 real,            intent(in)    :: fxyz_drag(:,:)
 integer(kind=1), intent(in)    :: iphasei
 integer(kind=1), intent(in)    :: iphase(:)
 real,            intent(in)    :: massoftype(:)
 real,            intent(in)    :: eta_nimhd(:,:)
 real,            intent(in)    :: eos_vars(:,:)
 real(kind=4),    intent(in)    :: alphaind(:,:)
 real(kind=4),    intent(in)    :: gradh(:,:),divcurlv(:,:)
 real,            intent(in)    :: alphau,alphaB,bulkvisc,stressmax
 integer,         intent(inout) :: ndrag,nstokes,nsuper
 real,            intent(out)   :: ts_min
 integer(kind=1), intent(inout) :: ibin_wake(:) ! inout to avoid compiler warning
 integer(kind=1), intent(out)   :: ibin_neighi
 integer(kind=1), intent(in)    :: ibinnow_m1
 logical,         intent(in)    :: ignoreself
 real,            intent(in)    :: rad(:,:),dens(:),metrics(:,:,:,:)
 real,            intent(inout) :: radprop(:,:)
 integer(kind=1), intent(in)    :: apr_level(:)
 real,            intent(in)    :: dt
 integer :: j,n,iamtypej
 integer(kind=1) :: iphasej
 logical :: iactivej,iamgasj,iamdustj,sinkinpair,iamsinki,iamsinkj,is_neigh
 logical :: need_stress,need_dvdxj,need_hj,cached
 real    :: hi41cnormk,zetaomegai,pmassi1,fac_zetai,visc_fac_i,alpha_cs_i,rij1_projv
 real    :: rij2,q2i,qi,xj,yj,zj,dx,dy,dz,runix,runiy,runiz,rij1
 real    :: grkerni,grgrkerni,dvx,dvy,dvz,projv,denij,vsigi,vsigu,dudtdissi
 real    :: grkern_tildei,grkern_tildej,omegai,zetai,zetaomegaj
#ifdef GRAVITY
 real    :: softomegaj
#endif
 real    :: projBi,projBj,dBx,dBy,dBz,dB2,projdB
 real    :: dendissterm,dBdissterm,dudtresist,dpsiterm,pmassonrhoi
 real    :: gradpi,projsxi,projsyi,projszi
 real    :: gradp,projsx,projsy,projsz,Bxj,Byj,Bzj,Bj,Bj1,psij
 real    :: grkernj,grgrkernj,autermj,avBtermj,vsigj,spsoundj,tempj
 real    :: gradpj,pro2j,projsxj,projsyj,projszj,sxxj,sxyj,sxzj,syyj,syzj,szzj,dBrhoterm
 real    :: visctermisoj,visctermanisoj,enj,hj,alphaj,pmassj,rho1j
 real    :: rhoj,prj,rhoav1
 real    :: hj1,hj21,q2j,qj,vwavej
 real    :: dvdxi(9),dvdxj(9)
#ifdef GRAVITY
 real    :: fmi,fmj,dsofti,dsoftj,hsoft1,hsoft21,q2softi
#endif
 real    :: phi,phii,phij,fgrav,fgravi,fgravj,termi
 integer :: iregime,idusttype,l
 real    :: dragterm,dragheating,wdrag,dv2,tsijtmp
 real    :: grkernav,tsj(maxdusttypes),dustfracterms(maxdusttypes),term
 real    :: projvdust
 real    :: projvstar,projf_drag,epstsj,sdrag1,sdrag2!,rhogas1i
 real    :: winter
 real    :: dBevolx,dBevoly,dBevolz,divBsymmterm,divBdiffterm
 real    :: rho21i,rho21j,Bxi,Byi,Bzi,psii,pmjrho21grkerni,pmjrho21grkernj
 real    :: auterm,avBterm,vsigB
 real    :: jcbcbj(3),jcbj(3),dBnonideal(3),dBnonidealj(3),divBi,curlBi(3),curlBj(3)
 real    :: vsigavi,vsigavj
 real    :: dustfraci(maxdusttypes),dustfracj(maxdusttypes),tsi(maxdusttypes)
 real    :: sqrtrhodustfraci(maxdusttypes),sqrtrhodustfracj(maxdusttypes)
 real    :: dustfracisum,dustfracjsum,rhogasj,epstsi!,rhogas1j
 real    :: vwavei,rhoi,rho1i,spsoundi,tempi
 real    :: sxxi,sxyi,sxzi,syyi,syzi,szzi
 real    :: visctermiso,visctermaniso
 real    :: pri,pro2i
 real    :: etaohmi,etahalli,etaambii
 real    :: jcbcbi(3),jcbi(3)
 real    :: alphai,grainmassi,graindensi,filfaci
 logical :: usej
 integer :: iamtypei
 real    :: radFi(3),radFj(3),radRj,radDFWi,radDFWj,c_code,radkappai,radkappaj,&
            radDi,radDj,radeni,radenj,radlambdai,radlambdaj
 real    :: xi,yi,zi,densi,eni,metrici(0:3,0:3,2)
 real    :: vxi,vyi,vzi,vxj,vyj,vzj,projvi,projvj
 real    :: fxi_drag,fyi_drag,fzi_drag,dti
 real    :: qrho2i,qrho2j
 integer :: ii,ia,ib,ic
 real    :: densj
 real    :: bigvi(1:3),bigv2i,alphagri,lorentzi
 real    :: veli(3),vij,rhat(3)
 real    :: bigv2j,alphagrj,enthi,enthj
 real    :: du_losi,du_losj,lorentzj,projbigvi,projbigvj
 real    :: bigvj(1:3),velj(3),metricj(0:3,0:3,2),dvlos,u0max
 real    :: radPj,fgravxi,fgravyi,fgravzi
 real    :: gradP_cooli,gradP_coolj

 need_stress = (mhd .or. realviscosity)
 need_dvdxj  = (maxdvdx==maxp .and. (realviscosity .or. use_dustgrowth .or. &
                (use_dust .and. idrag > 0 .and. irecon >= 0)))
 need_hj     = (disc_viscosity .or. (use_dust .and. use_dustfrac .and. ilimitdustflux))

 ! unpack
 xi            = xpartveci(ixi)
 yi            = xpartveci(iyi)
 zi            = xpartveci(izi)
 vxi           = xpartveci(ivxi)
 vyi           = xpartveci(ivyi)
 vzi           = xpartveci(ivzi)
 eni           = xpartveci(ieni)
 vwavei        = xpartveci(ivwavei)
 rhoi          = xpartveci(irhoi)
 zetai         = xpartveci(izetai)
 omegai        = gradhi
 spsoundi      = xpartveci(ispsoundi)
 tempi         = xpartveci(itempi)
 pri           = xpartveci(ipri)
 pro2i         = xpartveci(ipro2i)
 alphai        = xpartveci(ialphai)
 sxxi = 0.; sxyi = 0.; sxzi = 0.; syyi = 0.; syzi = 0.; szzi = 0.
 visctermiso = 0.; visctermaniso = 0.; divBi = 0.
 etaohmi = 0.; etahalli = 0.; etaambii = 0.; jcbcbi = 0.; jcbi = 0.; curlBi = 0.
 fxi_drag = 0.; fyi_drag = 0.; fzi_drag = 0.; dvdxi = 0.
 if (need_stress) then
    sxxi          = xpartveci(isxxi)
    sxyi          = xpartveci(isxyi)
    sxzi          = xpartveci(isxzi)
    syyi          = xpartveci(isyyi)
    syzi          = xpartveci(isyzi)
    szzi          = xpartveci(iszzi)
    visctermiso   = xpartveci(ivisctermisoi)
    visctermaniso = xpartveci(ivisctermanisoi)
 endif
 if (mhd_nonideal) then
    etaohmi  = xpartveci(ietaohmi)
    etahalli = xpartveci(ietahalli)
    etaambii = xpartveci(ietaambii)
    jcbcbi   = xpartveci(ijcbcbxi:ijcbcbzi)
    jcbi     = xpartveci(ijcbxi:ijcbzi)
    curlBi   = xpartveci(icurlBxi:icurlBzi)
 endif
 if (mhd) divBi = xpartveci(idivBi)

 if (gr) then
    densi      = xpartveci(idensGRi)
    ii = imetricstart
    do ic = 1,2
       do ib = 0,3
          do ia = 0,3
             metrici(ia,ib,ic) = xpartveci(ii)
             ii = ii + 1
          enddo
       enddo
    enddo
 endif

 if (use_dustgrowth) then
    grainmassi = xpartveci(igrainmassi)
    graindensi = xpartveci(igraindensi)
    filfaci    = xpartveci(ifilfaci)
 endif
 if (use_dust) then
    fxi_drag = xpartveci(ifxi_drag)
    fyi_drag = xpartveci(ifyi_drag)
    fzi_drag = xpartveci(ifzi_drag)
 endif
 if (ind_timesteps) dti = xpartveci(idti)
 if (maxdvdx==maxp .and. (use_dust .or. gr)) dvdxi(1:9) = xpartveci(idvxdxi:idvzdzi)

 if (gr) then
    veli = [vxi,vyi,vzi]
    call get_bigv(metrici,veli,bigvi,bigv2i,alphagri,lorentzi)
 endif

 iamtypei = iamtype(iphasei)
 if (iamtypei == isink) then
    rho1i = 0.
    iamsinki = .true.
 else
    rho1i = 1./rhoi
    iamsinki = .false.
 endif

 fsum(:) = 0.
 vsigmax = 0.
 pmassonrhoi = pmassi*rho1i

 ! default settings for active/phase if iphase not used
 iactivej = .true.
 iamtypej = igas
 iamgasj  = .true.
 iamdustj = .false.
 iamsinkj = .false.

 ! to find max ibin of all of i's neighbours
 ibin_neighi = 0_1

 ! dust
 ts_min = bignumber

 ! radiation
 c_code = 0.
 if (do_radiation) c_code = get_c_code()

 ! loop-invariant kernel gradient and disc-viscosity factors for particle i
 hi41cnormk = real(hi41)*cnormk
 zetaomegai = real(zetai*omegai)
 if (pmassi > tiny(pmassi)) then
    pmassi1 = 1./pmassi
 else
    pmassi1 = 0.
 endif
 fac_zetai  = 1. + zetaomegai*pmassi1
 visc_fac_i = -0.5*rho1i*hi
 alpha_cs_i = alphai*spsoundi

 ! various pre-calculated quantities
 if (mhd) then
    Bxi  = xpartveci(iBevolxi)*rhoi
    Byi  = xpartveci(iBevolyi)*rhoi
    Bzi  = xpartveci(iBevolzi)*rhoi
    psii = xpartveci(ipsi)
 else
    Bxi  = 0.0
    Byi  = 0.0
    Bzi  = 0.0
    psii = 0.0
 endif
 if (use_dust .and. use_dustfrac) then
    dustfraci(:) = xpartveci(idustfraci:idustfraciend)
    dustfracisum = sum(dustfraci(:))
    if (ilimitdustflux) then
       tsi(:) = min(xpartveci(itstop:itstopend),hi/spsoundi) ! flux limiter from Ballabio et al. (2018)
    else
       tsi(:) = xpartveci(itstop:itstopend)
    endif
    epstsi = sum(dustfraci(:)*tsi(:))
!--sqrt(epsilon/1-epsilon) method (Ballabio et al. 2018)
    sqrtrhodustfraci(:) = sqrt(dustfraci(:)/(1.-dustfraci(:)))
 else
    dustfraci(:) = 0.
    dustfracisum = 0.
    tsi(:)       = 0.
    epstsi       = 0.
    sqrtrhodustfraci(:) = 0.
 endif
 rho21i = rho1i*rho1i
 ! shock conductivity / resistivity (mass applied in pair loop)
 auterm  = 0.5*rho1i*alphau
 avBterm = 0.5*alphaB*rho21i
!
!--initialise the following to zero for the case
!
 usej      = .false.
 grkernj   = 0.
 alphaj    = alphai
 dvdxj(:)  = 0.
 rhoj      = 0.
 rho1j     = 0.
 hj        = 0.
 gradpj    = 0.
 projsxj   = 0.
 projsyj   = 0.
 projszj   = 0.
 sxxj = 0.; sxyj = 0.; sxzj = 0.; syyj = 0.; syzj = 0.; szzj = 0.
 dudtdissi  = 0.
 dudtresist = 0.
 dpsiterm   = 0.
 autermj    = 0.
 avBtermj   = 0.
 vsigavi    = 0.
 vsigavj    = 0.
 fgravi = 0.
 fgravj = 0.
 phii   = 0.
 phij   = 0.
 phi    = 0.
 dBnonideal(:) = 0.0
 Bxj = 0.
 Byj = 0.
 Bzj = 0.
 psij = 0.
 visctermisoj = 0.
 visctermanisoj = 0.
 fgravxi = 0.
 fgravyi = 0.
 fgravzi = 0.
 if (icooling == 9) then
    gradP_cooli=0.
    gradP_coolj=0.
 endif

 loop_over_neighbours2: do n = 1,nneigh

    j = abs(listneigh(n))
    if ((ignoreself) .and. (i==j)) cycle loop_over_neighbours2

    if (use_sinktree) then
       iamsinkj   = (j > maxpsph)
       sinkinpair = (iamsinki .or. iamsinkj)
       if (iamsinkj .and. iamsinki) then ! check if sink pair
          shortsinktree(j-maxpsph,i-maxpsph) = 1
          cycle ! exit force on this pair, will be treated in substep
       endif
    else
       iamsinkj   = .false.
       sinkinpair = .false.
    endif

    cached = (ifilledcellcache .and. n <= maxcellcache)
    if (cached) then
       ! positions from cache are already mod boundary
       xj  = xyzcache(1,n)
       yj  = xyzcache(2,n)
       zj  = xyzcache(3,n)
       hj1 = xyzcache(ih1,n)
    elseif (iamsinkj) then
       xj  = xyzmh_ptmass(1,j-maxpsph)
       yj  = xyzmh_ptmass(2,j-maxpsph)
       zj  = xyzmh_ptmass(3,j-maxpsph)
       hj1 = 1./xyzmh_ptmass(ihsoft,j-maxpsph)
    else
       xj  = xyzh(1,j)
       yj  = xyzh(2,j)
       zj  = xyzh(3,j)
       hj1 = 1./xyzh(4,j)
    endif
    dx = xi - xj
    dy = yi - yj
    dz = zi - zj
#ifdef PERIODIC
    if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*SIGN(1.0,dx)
    if (abs(dy) > 0.5*dybound) dy = dy - dybound*SIGN(1.0,dy)
    if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*SIGN(1.0,dz)
#endif
    rij2 = dx*dx + dy*dy + dz*dz
    q2i  = rij2*hi21
    hj21 = hj1*hj1
    q2j  = rij2*hj21

    is_neigh = (q2i < radkern2 .or. q2j < radkern2)

    if (use_sinktree) is_neigh = is_neigh .and. (.not.sinkinpair)

    is_sph_neighbour: if (is_neigh) then

       if (maxphase==maxp) then
          iphasej = iphase(j)
          if (abs(int(iphasej)) == igas) then
             iamtypej = igas
             iamgasj  = .true.
             iamdustj = .false.
          else
             call get_partinfo(iphasej,iactivej,iamgasj,iamdustj,iamtypej)
          endif
       endif

       if (rij2 > tiny(rij2)) then
          rij1 = 1./sqrt(rij2)
          qi   = (rij2*rij1)*hi1  ! this is qi = rij*hi1
       else
          rij1 = 0.
          qi   = 0.
       endif

       ! neighbour mass from the cache (or tables if uncached); its density and gradh
       ! products are read here, only for actual neighbours
       if (cached) then
          pmassj = xyzcache(im,n)
       elseif (iamsinkj) then
          pmassj = xyzmh_ptmass(4,j-maxpsph)
       elseif (use_apr) then
          pmassj = aprmassoftype(iamtypej,apr_level(j))
       else
          pmassj = massoftype(iamtypej)
       endif
       if (iamsinkj) then
          rhoj = 0.
       else
          rhoj = rho(j)
       endif

       grkern_tildei = 0.
       grkern_tildej = 0.
#ifdef GRAVITY
       dsofti = 0.
       dsoftj = 0.
       fmi = 0.
       fmj = 0.
#endif

       if (q2i < radkern2) then
          if (.not.two_kernel) then
             grkern_tildei = grkern(q2i,qi)*hi41cnormk
             if (pmassj == pmassi) then
                grkerni = grkern_tildei*fac_zetai
             elseif (pmassj > tiny(pmassj)) then
                grkerni = grkern_tildei*(1. + zetaomegai/pmassj)
             else
                grkerni = grkern_tildei
             endif
          else
             call get_grkern_corrected(q2i,qi,real(hi41),zetaomegai,pmassj,grkerni,grkern_tildei)
          endif
#ifdef GRAVITY
          call kernel_softening(q2i,qi,phii,fmi)
          phii   = phii*hi1
          fmi    = fmi*hi21
          dsofti = gradsofti*grkern_tildei*omegai
#endif
       else
          grkerni = 0.
#ifdef GRAVITY
          phii   = -rij1
          fmi    = rij1*rij1
#endif
       endif

       runix = dx*rij1
       runiy = dy*rij1
       runiz = dz*rij1
       !
       !--compute the contribution neighbours with h_j and grad W (h_j)
       !
       if (q2j < radkern2) then
          qj = (rij2*rij1)*hj1
          if (iamsinkj) then
             zetaomegaj = 0.
#ifdef GRAVITY
             softomegaj = 0.
#endif
          else
             zetaomegaj = real(gradh(igradzeta,j))*real(gradh(igradomega,j))
#ifdef GRAVITY
             softomegaj = real(gradh(igradsoft,j))*real(gradh(igradomega,j))
#endif
          endif
          if (.not.two_kernel) then
             grkern_tildej = grkern(q2j,qj)*(hj21*hj21)*cnormk
             grkernj       = grkern_tildej*(1. + zetaomegaj*pmassi1)
          else
             call get_grkern_corrected(q2j,qj,hj21*hj21,zetaomegaj,pmassi,grkernj,grkern_tildej)
          endif
#ifdef GRAVITY
          call kernel_softening(q2j,qj,phij,fmj)
          fmj    = fmj*hj21
          dsoftj = softomegaj*grkern_tildej
#endif
          usej = .true.
       else
          grkernj = 0.
#ifdef GRAVITY
          fmj    = rij1*rij1
#endif
          usej = .false.
       endif
       if (mhd) usej = .true.
       if (use_dust) usej = .true.
       if (maxvxyzu >= 4 .and. .not.gravity) usej = .true.
#ifdef IND_TIMESTEPS
       if (maxphase == maxp) then
          ! Particle j is a neighbour of an active particle;
          ! flag it to see if it needs to be woken up next step.
          if (iamtypej == igas .or. .not.iamboundary(iamtypej)) then
             if (ibin_wake(j) < ibinnow_m1) ibin_wake(j) = ibinnow_m1
             ibin_neighi = max(ibin_neighi,ibin_old(j))
          endif
          if (use_dust .and. drag_implicit) then
             dti = min(dti,get_dt(dt,ibin_old(j)))
          endif
       endif
#endif

#ifdef GRAVITY
       ! derivation of this term has been performed carefully by DJP to be
       ! correct when h is computed from number density, the expression
       ! reduces to that given in PM07 when m_i=m_j
       fgrav = 0.5*pmassj*(fmi + fmj) + 0.5*(dsofti + dsoftj*(pmassj*pmassi1))
#else
       fgrav = 0.
#endif

       !--get dv : needed for timestep and av term
       vxj = vxyzu(1,j)
       vyj = vxyzu(2,j)
       vzj = vxyzu(3,j)
       dvx = vxi - vxj
       dvy = vyi - vyj
       dvz = vzi - vzj

       ! do the projection here
       projv = dvx*runix + dvy*runiy + dvz*runiz

       if (iamgasj .and. .not.isothermal) then
          enj = vxyzu(4,j)
          if (eos_is_non_ideal(ieos) .or. use_var_comp) then  ! only do this if eos requires temperature in physical units
             tempj = eos_vars(itemp,j)
             denij = 0.5*(eni/max(tempi,1.) + enj/max(tempj,1.))*(tempi - tempj)  !dU = c_V * dT, but with a floor to avoid issues with very low temperatures
          else
             denij = eni - enj
          endif
       else
          denij = 0.
          enj = 0.
       endif

       if (gr) then
          !-- Get velocites required in GR shock capturing
          projvi = vxi*runix + vyi*runiy + vzi*runiz
          projvj = vxj*runix + vyj*runiy + vzj*runiz
          velj  = [vxj,vyj,vzj]
          metricj(0:3,0:3,1:2) = metrics(:,:,:,j)
          call get_bigv(metricj,velj,bigvj,bigv2j,alphagrj,lorentzj)

          ! Reduce problem to 1D along the line of sight
          projbigvi = bigvi(1)*runix + bigvi(2)*runiy + bigvi(3)*runiz !dot_product(bigvi,rij)
          projbigvj = bigvj(1)*runix + bigvj(2)*runiy + bigvj(3)*runiz

          ! limited change in the line of sight coordinate velocity between the
          ! particles, used to reconstruct the viscosity jump to their midpoint
          dvlos = 0.
          if (ireconav >= 0) then
             dvdxj(:) = dvdx(:,j)
             call reconstruct_dv_gr(runix,runiy,runiz,rij2*rij1,dvdxi,dvdxj,dvlos,ireconav)
          endif

          ! Relativistic version of vi-vj
          vij = abs((projbigvi-projbigvj)/(1.-projbigvi*projbigvj))
       endif

       if (iamgasi .and. iamgasj) then
          !--work out vsig for timestepping and av
          if (gr) then
             ! fastest signal speed between particles, cs + vij added relativistically
             ! so that vsig < 1 (Liptai & Price 2019)
             vsigi     = (spsoundi + vij)/(1. + spsoundi*vij)
             vsigavi   = alphai*vsigi
          else
             vsigi     = max(vwavei - beta*projv,0.)
             if (.not.disc_viscosity) vsigavi = max(alphai*vwavei - beta*projv,0.)
          endif
          if (vsigi > vsigmax) vsigmax = vsigi

          if (mhd) then
             Bxj  = Bevol(1,j)*rhoj
             Byj  = Bevol(2,j)*rhoj
             Bzj  = Bevol(3,j)*rhoj
             psij = Bevol(4,j)

             dBx = Bxi - Bxj
             dBy = Byi - Byj
             dBz = Bzi - Bzj
             projBi = Bxi*runix + Byi*runiy + Bzi*runiz
             if (usej) projBj = Bxj*runix + Byj*runiy + Bzj*runiz
             projdB = dBx*runix + dBy*runiy + dBz*runiz
             dB2 = dBx*dBx + dBy*dBy + dBz*dBz
             divBdiffterm = -pmassj*projdB*grkerni
          endif
       else
          !-- v_sig for pairs of particles that are not gas-gas
          vsigi = max(-projv,0.0)
          if (vsigi > vsigmax) vsigmax = vsigi
          vsigavi = 0.
          if (mhd) then
             dBx = 0.; dBy = 0.; dBz = 0.; dB2 = 0.
             projBi = 0.; projBj = 0.; divBdiffterm = 0.
          endif
       endif

       !--HII regions: count the ionised gas neighbours of i,
       !  also those whose kernel does not reach i (usej false with gravity)
       if (iH2R > 0 .and. iamgasj) then
          if (is_ionised(eos_vars(imu,j))) fsum(ifronti) = fsum(ifronti) + 1.
       endif

       !--get terms required for particle j
       if (usej) then
          if (need_hj) hj = 1./hj1
          rho1j    = 1./rhoj
          rho21j   = rho1j*rho1j

          if (need_dvdxj) dvdxj(:) = dvdx(:,j)

          if (iamgasj) then
             if (use_dustfrac) then
                dustfracj(:) = dustfrac(:,j)
                dustfracjsum = sum(dustfracj(:))
                rhogasj      = rhoj*(1. - dustfracjsum)
                !--sqrt(epsilon/1-epsilon) method (Ballabio et al. 2018)
                sqrtrhodustfracj(:) = sqrt(dustfracj(:)/(1.-dustfracj(:)))
             else
                if (use_dust) then
                   dustfracj(:) = 0.
                   dustfracjsum = 0.
                   rhogasj      = rhoj
                   sqrtrhodustfracj(:) = 0.
                endif
             endif

             if (maxalpha==maxp) alphaj  = alphaind(1,j)

             prj = eos_vars(igasP,j)
             spsoundj = eos_vars(ics,j)
             radPj = 0.
             if (do_radiation) radPj = radprop(iradP,j)
             !
             !--calculate j terms (which were precalculated outside loop for i)
             !
             if (need_stress) then
                call get_stress(prj,spsoundj,rhoj,rho1j,xj,yj,zj,Bxj,Byj,Bzj, &
                           pro2j,vwavej, &
                           sxxj,sxyj,sxzj,syyj,syzj,szzj,visctermisoj,visctermanisoj, &
                           realviscosity,bulkvisc,dvdxj,stressmax,radPj)
             else
                if (do_radiation) then
                   pro2j  = (prj + radPj)*rho1j*rho1j
                   vwavej = sqrt(spsoundj*spsoundj + 4.*radPj/(3.*rhoj))
                else
                   pro2j  = prj*rho1j*rho1j
                   vwavej = spsoundj
                endif
             endif

             ! shock conductivity / resistivity (mass applied in pair loop)
             if (maxvxyzu >= 4) autermj  = 0.5*rho1j*alphau
             if (mhd)           avBtermj = 0.5*alphaB*rho21j

             if (gr) then
                ! as for particle i
                vsigj   = (spsoundj + vij)/(1. + spsoundj*vij)
                vsigavj = alphaj*vsigj
             else
                vsigj = max(vwavej - beta*projv,0.)
                if (.not.disc_viscosity) vsigavj = max(alphaj*vwavej - beta*projv,0.)
             endif
             if (vsigj > vsigmax) vsigmax = vsigj
          else
             vsigj = max(-projv,0.)
             if (vsigj > vsigmax) vsigmax = vsigj
             vsigavj = 0.; vwavej = 0.; avBtermj = 0.; autermj = 0. ! avoid compiler warnings
             if (need_stress) then
                sxxj = 0.; sxyj = 0.; sxzj = 0.; syyj = 0.; syzj = 0.; szzj = 0.
             endif
             pro2j = 0.; prj = 0.
             if (use_dust) then
                dustfracj = 0.; dustfracjsum = 0.; sqrtrhodustfracj = 0.
             endif
          endif
       else ! set to zero terms which are used below without an if (usej)
          rho1j     = 0.
          rho21j    = 0.
          gradpj    = 0.
          if (maxvxyzu >= 4) autermj = 0.
          if (mhd) then
             avBtermj = 0.; psij = 0.; projBj = 0.
          endif
          if (need_stress) then
             projsxj = 0.; projsyj = 0.; projszj = 0.
             sxxj = 0.; sxyj = 0.; sxzj = 0.; syyj = 0.; syzj = 0.; szzj = 0.
          endif
          prj = 0.; pro2j = 0.; vwavej = 0.; vsigavj = 0.; spsoundj = 0.
          if (use_dust) then
             dustfracj = 0.; dustfracjsum = 0.; sqrtrhodustfracj = 0.
          endif
          if (need_dvdxj) dvdxj(:) = 0.
       endif

       ifgas: if (iamgasi .and. iamgasj) then

          !
          !--artificial viscosity term
          !
          qrho2i = 0.
          qrho2j = 0.
          if (gr) then
             densj = dens(j)
             enthi  = 1.+eni+pri/densi
             enthj  = 1.+enj+prj/densj
             ! jump in the covariant 4-velocity along the line of sight, evaluated
             ! with the metric of each particle so that it has the same sign as
             ! projv, giving positive shock heating
             rhat = [runix,runiy,runiz]
             ! limit U^0 of the line of sight states to twice the largest U^0 = W/alpha of
             ! the pair, needed near a horizon (see get_u_los); no effect in flat space
             u0max = 2.*max(lorentzi/alphagri,lorentzj/alphagrj)
             du_losi = get_du_los(metrici(:,:,1),projvi,projvj,rhat,dvlos,u0max)
             du_losj = get_du_los(metricj(:,:,1),projvi,projvj,rhat,dvlos,u0max)
          endif

          if (disc_viscosity) then
             !
             !--This is for "physical" disc viscosity
             !  (We multiply by h/rij, use cs for the signal speed, apply to both approaching/receding,
             !   with beta viscosity only applied to approaching pairs)
             !
             if (gr) then
                if (projv < 0.) then
                   qrho2i = -0.5*rho1i*vsigavi*enthi*du_losi*hi*rij1
                   if (usej) qrho2j = -0.5*rho1j*vsigavj*enthj*du_losj*hj*rij1
                else
                   qrho2i = -0.5*rho1i*alphai*spsoundi*enthi*du_losi*hi*rij1
                   if (usej) qrho2j = -0.5*rho1j*alphaj*spsoundj*enthj*du_losj*hj*rij1
                endif
                if (maxvxyzu >= 4 .or. track_lum) &
                   dudtdissi = -0.5*pmassj*rho1i*alphai*spsoundi*enthi*du_losi*hi*rij1*projv*grkerni
             else
                rij1_projv = rij1*projv
                if (projv < 0.) then
                   qrho2i = visc_fac_i*(alpha_cs_i - beta*projv)*rij1_projv
                   if (usej) qrho2j = -0.5*rho1j*(alphaj*spsoundj - beta*projv)*hj*rij1_projv
                else
                   qrho2i = visc_fac_i*alpha_cs_i*rij1_projv
                   if (usej) qrho2j = -0.5*rho1j*alphaj*spsoundj*hj*rij1_projv
                endif
                if (maxvxyzu >= 4 .or. track_lum) &
                   dudtdissi = pmassj*visc_fac_i*alpha_cs_i*rij1_projv*projv*grkerni
             endif
          else
             if (projv < 0.) then
                if (gr) then
                   qrho2i = -0.5*rho1i*vsigavi*enthi*du_losi
                   if (usej) qrho2j = -0.5*rho1j*vsigavj*enthj*du_losj
                else
                   qrho2i = -0.5*rho1i*vsigavi*projv
                   if (usej) qrho2j = -0.5*rho1j*vsigavj*projv
                endif
             endif
             !--energy conservation from artificial viscosity
             if (maxvxyzu >= 4 .or. track_lum) dudtdissi = pmassj*qrho2i*projv*grkerni
          endif

          !--add av term to pressure
          gradpi = pmassj*(pro2i + qrho2i)*grkerni
          if (usej) gradpj = pmassj*(pro2j + qrho2j)*grkernj
          !-- calculate grad P from gas pressure alone for cooling
          ! .not. mhd required to past jetnimhd test
          if (icooling == 9 .and. .not. mhd) then
             gradP_cooli = pmassj*pri*rho1i*rho1i*grkerni
             gradP_coolj = 0.
             if (usej) gradp_coolj = pmassj*prj*rho1j*rho1j*grkernj
          endif

          !--artificial thermal conductivity (need j term)
          if (maxvxyzu >= 4) then
             if (gr) then
                denij = alphagri*eni/lorentzi - alphagrj*enj/lorentzj
                if (imetric==imet_minkowski) then  ! Eq 60 in LP19
                   rhoav1 = 2./(enthi*densi + enthj*densj)
                   vsigu = min(1.,sqrt(abs(pri-prj)*rhoav1))
                else
                   vsigu = abs(vij)  ! Eq 61 in LP19
                endif
             elseif (gravity) then
                vsigu = abs(projv)
             else
                rhoav1 = 2./(rhoi + rhoj)
                vsigu = sqrt(abs(pri - prj)*rhoav1)
             endif
             dendissterm = vsigu*denij*pmassj*(auterm*grkerni + autermj*grkernj)
          else
             dendissterm = 0.
          endif

          if (mhd) then
             !
             ! artificial resistivity
             !
             vsigB = sqrt((dvx - projv*runix)**2 + (dvy - projv*runiy)**2 + (dvz - projv*runiz)**2)
             dBdissterm = pmassj*(avBterm*grkerni + avBtermj*grkernj)*vsigB

             !--energy dissipation due to artificial resistivity
             if (useresistiveheat) dudtresist = -0.5*dB2*dBdissterm

             pmjrho21grkerni = pmassj*rho21i*grkerni
             pmjrho21grkernj = pmassj*rho21j*grkernj

             termi        = pmjrho21grkerni*projBi
             divBsymmterm =  termi + pmjrho21grkernj*projBj
             dBrhoterm    = -termi
             !
             ! grad psi term for divergence cleaning
             ! cleaning evolving d/dt (psi/c_h) as in Tricco, Price & Bate (2016)
             !
             dpsiterm = overcleanfac*(pmjrho21grkerni*psii*vwavei + pmjrho21grkernj*psij*vwavej)
             ! coefficient for associated cleaning timestep
             Bj = sqrt(Bxj**2 + Byj**2 + Bzj**2)
             if (Bj > 0.0) then
                Bj1 = 1.0/Bj
             else
                Bj1 = 0.0
             endif
             !
             ! non-ideal MHD terms
             !
             if (mhd_nonideal) then
                call nimhd_get_dBdt(dBnonideal,etaohmi,etahalli,etaambii,curlBi,jcbi,jcbcbi,runix,runiy,runiz)
                dBnonideal = dBnonideal*pmjrho21grkerni
                curlBj = divcurlB(2:4,j)
                call nimhd_get_jcbcb(jcbcbj,jcbj,curlBj,Bxj,Byj,Bzj,Bj1)
                call nimhd_get_dBdt(dBnonidealj,eta_nimhd(iohm,j),eta_nimhd(ihall,j),eta_nimhd(iambi,j) &
                                   ,curlBj,jcbj,jcbcbj,runix,runiy,runiz)
                dBnonideal = dBnonideal + dBnonidealj*pmjrho21grkernj
             endif
             !
             ! dB/dt evolution equation
             !
             dBevolx = dBrhoterm*dvx + dBdissterm*dBx - dpsiterm*runix - dBnonideal(1)
             dBevoly = dBrhoterm*dvy + dBdissterm*dBy - dpsiterm*runiy - dBnonideal(2)
             dBevolz = dBrhoterm*dvz + dBdissterm*dBz - dpsiterm*runiz - dBnonideal(3)
          endif
          !
          !--get projection of anisotropic part of stress tensor
          !  in direction of particle pair (only non-zero for MHD or physical viscosity)
          !
          if (need_stress) then
             projsxi = pmassj*(sxxi*runix + sxyi*runiy + sxzi*runiz)*grkerni
             projsyi = pmassj*(sxyi*runix + syyi*runiy + syzi*runiz)*grkerni
             projszi = pmassj*(sxzi*runix + syzi*runiy + szzi*runiz)*grkerni
             if (usej) then
                projsxj = pmassj*(sxxj*runix + sxyj*runiy + sxzj*runiz)*grkernj
                projsyj = pmassj*(sxyj*runix + syyj*runiy + syzj*runiz)*grkernj
                projszj = pmassj*(sxzj*runix + syzj*runiy + szzj*runiz)*grkernj
             endif
             !
             !--physical viscosity term (direct second derivatives)
             !
             if (realviscosity .and. maxdvdx /= maxp) then
                grgrkerni = -2.*grkerni*rij1
                gradpi = gradpi + pmassj*visctermiso*projv*grgrkerni
                projsxi = projsxi + pmassj*visctermaniso*dvx*grgrkerni
                projsyi = projsyi + pmassj*visctermaniso*dvy*grgrkerni
                projszi = projszi + pmassj*visctermaniso*dvz*grgrkerni
                dudtdissi = dudtdissi + pmassj*grgrkerni*(visctermiso*projv**2 &
                                    + visctermaniso*(dvx*dvx + dvy*dvy + dvz*dvz))
                if (usej) then
                   grgrkernj = -2.*grkernj*rij1
                   gradpj = gradpj + pmassj*visctermisoj*projv*grgrkernj
                   projsxj = projsxj + pmassj*visctermanisoj*dvx*grgrkernj
                   projsyj = projsyj + pmassj*visctermanisoj*dvy*grgrkernj
                   projszj = projszj + pmassj*visctermanisoj*dvz*grgrkernj
                endif
             endif

             !--terms used in force
             gradp  = gradpi + gradpj
             projsx = projsxi + projsxj
             projsy = projsyi + projsyj
             projsz = projszi + projszj

             fsum(ifxi) = fsum(ifxi) - runix*(gradp + fgrav) - projsx
             fsum(ifyi) = fsum(ifyi) - runiy*(gradp + fgrav) - projsy
             fsum(ifzi) = fsum(ifzi) - runiz*(gradp + fgrav) - projsz
          else
             gradp = gradpi + gradpj
             fsum(ifxi) = fsum(ifxi) - runix*(gradp + fgrav)
             fsum(ifyi) = fsum(ifyi) - runiy*(gradp + fgrav)
             fsum(ifzi) = fsum(ifzi) - runiz*(gradp + fgrav)
          endif
          if (gravity) fsum(ipot) = fsum(ipot) + pmassj*phii ! no need to symmetrise (see PM07)

          if (icooling == 9) then
             fsum(igradpxi) = fsum(igradpxi) + runix*(gradP_cooli + gradP_coolj)
             fsum(igradpyi) = fsum(igradpyi) + runiy*(gradP_cooli + gradP_coolj)
             fsum(igradpzi) = fsum(igradpzi) + runiz*(gradP_cooli + gradP_coolj)
          endif

          !--calculate divv for use in du, h prediction, av switch etc.
          fsum(idrhodti) = fsum(idrhodti) + pmassj*projv*grkerni

          if (maxvxyzu >= 4 .or. track_lum) then
             !--viscous heating
             fsum(idudtdissi) = fsum(idudtdissi) + dudtdissi + dudtresist
             !--energy dissipation due to conductivity
             fsum(idendtdissi) = fsum(idendtdissi) + dendissterm
          endif

          !--add contribution to particle i's force
          if (mhd) then
             !--div B in symmetric form (for source term subtraction)
             fsum(idivBsymi) = fsum(idivBsymi) + divBsymmterm
             fsum(idBevolxi) = fsum(idBevolxi) + dBevolx
             fsum(idBevolyi) = fsum(idBevolyi) + dBevoly
             fsum(idBevolzi) = fsum(idBevolzi) + dBevolz
             !--div B in difference form for dpsi/dt evolution
             fsum(idivBdiffi) = fsum(idivBdiffi) + divBdiffterm
          endif

          if (do_radiation) then
             radDFWj = 0.
             if (usej) then
                radFj(1:3) = radprop(ifluxx:ifluxz,j)
                radkappaj = radprop(ikappa,j)
                radenj = rad(iradxi,j)
                radRj = get_rad_R(rhoj,radenj,radFj,radkappaj)

                if (limit_radiation_flux) then
                   radlambdaj = (2. + radRj)/(6. + 3*radRj + radRj*radRj)
                else
                   radlambdaj = 1./3.
                endif

                radDj = c_code*radlambdaj/radkappaj/rhoj

                radDFWj = pmassj*radDj*grkernj*rho21j &
                          *(radFj(1)*runix + radFj(2)*runiy + radFj(3)*runiz)
             endif
             radFi(1:3) = xpartveci(iradfxi:iradfzi)
             radkappai = xpartveci(iradkappai)
             radeni = xpartveci(iradxii)
             radlambdai = xpartveci(iradlambdai)

             radDi = c_code*radlambdai/radkappai/rhoi

             ! TWO FIRST DERIVATIVES !
             radDFWi = pmassj*radDi*grkerni*rho21i*&
                (radFi(1)*runix + radFi(2)*runiy + radFi(3)*runiz)

             fsum(idradi) = fsum(idradi) + (radDFWi + radDFWj)
             ! BROOKSHAW !
             ! fsum(idradi) = fsum(idradi) + pmassj/rhoi/rhoj*&
             !                                ((4*radDi*radDj)/(radDi+radDj))*&
             !                                (rhoi*radeni-rhoj*radenj)*grkerni*rij1
          endif

          if (use_dust .and. use_dustfrac) then
             tsj = 0.
             do l=1,ndustsmall
                ! get stopping time - for one fluid dust we do not know deltav, but it is small by definition
                if (use_dustgrowth) then !- only work for ndustsmall=1 though
                   if (use_porosity) then
                      call get_ts(idrag,l,get_size(grainmassi,graindensi,filfaci),&
                      graindensi*filfaci,rhogasj,rhoj*dustfracjsum,spsoundj,0.,tsj(l),iregime)
                   else
                      call get_ts(idrag,l,get_size(grainmassi,graindensi),&
                      graindensi,rhogasj,rhoj*dustfracjsum,spsoundj,0.,tsj(l),iregime)
                   endif
                else
                   call get_ts(idrag,l,grainsize(l),graindens(l),rhogasj,rhoj*dustfracjsum,spsoundj,0.,tsj(l),iregime)
                endif
             enddo
             if (ilimitdustflux) tsj(:)   = min(tsj(:),hj/spsoundj) ! flux limiter from Ballabio et al. (2018)
             epstsj   = sum(dustfracj(:)*tsj(:))

             !! Check that weighted sums of Tsj and tilde(Tsj) are equal (see Hutchison et al. 2017)
             !if (ndustsmall>1) then
             !   if (abs(sum(dustfracj*tsj) - sum(dustfracj*(tsj-epstsj))/(1. - dustfracjsum)) > 1e-14) &
             !      print*,'Stop! tsj or epstsj in force is incorrect!'
             !else
             !   if (abs(tsj(1) - (tsj(1)-epstsj)/(1.-dustfracj(1)))>1e-14) &
             !      print*,'Warning! error in tsj is = ',tsj(1)-(tsj(1)-epstsj)/(1.-dustfracjsum)
             !endif

             do l=1,ndustsmall
                if (dustfraci(l) > 0. .or. dustfracj(l) > 0.) then
                   ! define average of kernels
                   grkernav = 0.5*(grkerni + grkernj)

                   !--sqrt(epsilon/1-epsilon) method (Ballabio et al. 2018)
                   dustfracterms(l) = pmassj*sqrtrhodustfracj(l)*rho1j     &
                                      *((tsi(l)-epstsi)*(1.-dustfraci(l))/(1.-dustfracisum)   &
                                        +(tsj(l)-epstsj)*(1.-dustfracj(l))/(1.-dustfracjsum)) &
                                      *(pri - prj)*grkernav*rij1

                   fsum(iddustevoli+(l-1)) = fsum(iddustevoli+(l-1)) - dustfracterms(l)

                   !--sqrt(rho*epsilon) method and sqrt(epsilon/1-epsilon) method (Ballabio et al. 2018)
                   if (maxvxyzu >= 4) fsum(idudtdusti+(l-1)) = fsum(idudtdusti+(l-1)) - sqrtrhodustfraci(l)*dustfracterms(l)*denij
                endif
                ! Equation 270 in Phantom paper
                if (dustfraci(l) < 1.) then
                   term = tsi(l)/(1. - dustfracisum)*pmassj*(pro2i*grkerni + pro2j*grkernj)
                   fsum(ideltavxi+(l-1)) = fsum(ideltavxi+(l-1)) + term*runix
                   fsum(ideltavyi+(l-1)) = fsum(ideltavyi+(l-1)) + term*runiy
                   fsum(ideltavzi+(l-1)) = fsum(ideltavzi+(l-1)) + term*runiz
                   if (use_dustgrowth) then  ! get dust-dust velocities when dust as a mixture
                      ! true answer: v_d = v + (1-dustfracjsum)*deltav
                      ! here we assume barycentric velocity representative as dust velocity,
                      ! should be ok in terminal velocity approx.

                      projvdust = projv ! (vdustxj-vdustxi)*runix + (vdustyj-vdustyi)*runiy + (vdustzj-vdustzi)*runiz
                      call reconstruct_dv(projvdust,dx,dy,dz,runix,runiy,runiz,dvdxi,dvdxj,projvstar,0)  ! get dvdx for dust ? we can use the barycentric one assuming dust is coupled ?
                      if (q2i < q2j) then  ! use the drag kernel
                         wdrag = wkern_drag(q2i,qi)*hi21*hi1*cnormk_drag
                      else
                         wdrag = wkern_drag(q2j,qj)*hj21*hj1*cnormk_drag
                      endif
                      if (projvstar < 0. .and. dustfraci(l) > 0.) then  ! projvstar < 0 = particles are crossing
                         fsum(ivreldispxi) = fsum(ivreldispxi) + 3.*pmassj*projvstar*runix*wdrag/(rhoi*dustfraci(l))
                         fsum(ivreldispyi) = fsum(ivreldispyi) + 3.*pmassj*projvstar*runiy*wdrag/(rhoi*dustfraci(l))
                         fsum(ivreldispzi) = fsum(ivreldispzi) + 3.*pmassj*projvstar*runiz*wdrag/(rhoi*dustfraci(l))
                      endif
                   endif
                endif
             enddo
          endif

       else !ifgas
          !
          !  gravity between particles of different types, or between gas pairs that are hidden by a sink
          !
          fsum(ifxi) = fsum(ifxi) - fgrav*runix
          fsum(ifyi) = fsum(ifyi) - fgrav*runiy
          fsum(ifzi) = fsum(ifzi) - fgrav*runiz
          fsum(ipot) = fsum(ipot) + pmassj*phii ! no need to symmetrise (see PM07)

          !
          ! gas-dust: compute drag terms
          !
          if (use_dust .and. idrag>0) then
             if (iamgasi .and. iamdustj .and. icut_backreaction==0) then
                projvstar = projv
                if (irecon >= 0) call reconstruct_dv(projv,dx,dy,dz,runix,runiy,runiz,dvdxi,dvdxj,projvstar,irecon)
                dv2 = projvstar**2 ! dvx*dvx + dvy*dvy + dvz*dvz
                if (q2i < q2j) then
                   wdrag = wkern_drag(q2i,qi)*hi21*hi1*cnormk_drag
                else
                   wdrag = wkern_drag(q2j,qj)*hj21*hj1*cnormk_drag
                endif
                if (use_dustgrowth) then
                   if (use_porosity) then
                      call get_ts(idrag,1,get_size(dustprop(1,j),dustprop(2,j),filfac(j)),&
                      dustprop(2,j)*filfac(j),rhoi,rhoj,spsoundi,dv2,tsijtmp,iregime)
                   else
                      call get_ts(idrag,1,get_size(dustprop(1,j),dustprop(2,j)),&
                      dustprop(2,j),rhoi,rhoj,spsoundi,dv2,tsijtmp,iregime)
                   endif
                else
                   !--the following works for large grains only (not hybrid large and small grains)
                   idusttype = iamtypej - idust + 1
                   call get_ts(idrag,idusttype,grainsize(idusttype),graindens(idusttype),rhoi,rhoj,spsoundi,dv2,tsijtmp,iregime)
                endif
                ndrag = ndrag + 1
                if (iregime > 2)  nstokes = nstokes + 1
                if (iregime == 2) nsuper = nsuper + 1
                if (drag_implicit) then
                   ! implicit drag, slightly modified version of Loren-Aguilar & Bate 2014, 2015
                   if (ind_timesteps) then
                      call get_drag_terms(tsijtmp,dti,sdrag1,sdrag2,fxi_drag,fyi_drag,fzi_drag,&
                                       runix,runiy,runiz,fxyz_drag(:,j),projf_drag)
                   else
                      call get_drag_terms(tsijtmp,dt,sdrag1,sdrag2,fxi_drag,fyi_drag,fzi_drag,&
                                       runix,runiy,runiz,fxyz_drag(:,j),projf_drag)
                   endif
                   dragterm = 3.*pmassj*(sdrag1*projvstar - sdrag2*projf_drag)/(rhoi + rhoj)*wdrag
                else
                   ! explicit drag, with timestep condition
                   dragterm = 3.*pmassj/((rhoi + rhoj)*tsijtmp)*projvstar*wdrag
                endif
                ts_min = min(ts_min,tsijtmp)
                !store acceleration without drag here fr the next iteration
                fsum(ifdragxi) = fsum(ifdragxi) - dragterm*runix
                fsum(ifdragyi) = fsum(ifdragyi) - dragterm*runiy
                fsum(ifdragzi) = fsum(ifdragzi) - dragterm*runiz
                if (maxvxyzu >= 4 .or. track_lum) then
                   !--energy dissipation due to drag
                   dragheating = dragterm*projv
                   fsum(idudtdissi) = fsum(idudtdissi) + dragheating
                endif
             elseif (iamdusti .and. iamgasj) then
                projvstar = projv
                if (irecon >= 0) call reconstruct_dv(projv,dx,dy,dz,runix,runiy,runiz,dvdxi,dvdxj,projvstar,irecon)
                dv2 = projvstar**2 !dvx*dvx + dvy*dvy + dvz*dvz
                if (q2i < q2j) then
                   wdrag = wkern_drag(q2i,qi)*hi21*hi1*cnormk_drag
                else
                   wdrag = wkern_drag(q2j,qj)*hj21*hj1*cnormk_drag
                endif
                if (use_dustgrowth) then
                   if (use_porosity) then
                      call get_ts(idrag,1,get_size(grainmassi,graindensi,filfaci),&
                      graindensi*filfaci,rhoj,rhoi,spsoundj,dv2,tsijtmp,iregime)
                   else
                      call get_ts(idrag,1,get_size(grainmassi,graindensi),graindensi,rhoj,rhoi,spsoundj,dv2,tsijtmp,iregime)
                   endif
                   if (q2i < q2j) then
                      winter = wkern(q2i,qi)*hi21*hi1*cnormk
                   else
                      winter = wkern(q2j,qj)*hj21*hj1*cnormk
                   endif
                   !--following quantities are weighted by mass rather than mass/density
                   fsum(idensgasi) = fsum(idensgasi) + pmassj*winter
                   fsum(idvix)     = fsum(idvix)     + pmassj*dvx*winter
                   fsum(idviy)     = fsum(idviy)     + pmassj*dvy*winter
                   fsum(idviz)     = fsum(idviz)     + pmassj*dvz*winter
                   fsum(icsi)      = fsum(icsi)      + pmassj*spsoundj*winter
                else
                   !--the following works for large grains only (not hybrid large and small grains)
                   idusttype = iamtypei - idust + 1
                   call get_ts(idrag,idusttype,grainsize(idusttype),graindens(idusttype),rhoj,rhoi,spsoundj,dv2,tsijtmp,iregime)
                endif
                if (drag_implicit) then
                   ! implicit drag, slightly modified version of Loren-Aguilar & Bate 2014, 2015
                   if (ind_timesteps) then
                      call get_drag_terms(tsijtmp,dti,sdrag1,sdrag2,fxi_drag,fyi_drag,fzi_drag,&
                                       runix,runiy,runiz,fxyz_drag(:,j),projf_drag)
                   else
                      call get_drag_terms(tsijtmp,dt,sdrag1,sdrag2,fxi_drag,fyi_drag,fzi_drag,&
                                       runix,runiy,runiz,fxyz_drag(:,j),projf_drag)
                   endif
                   dragterm = 3.*pmassj*(sdrag1*projvstar - sdrag2*projf_drag)/(rhoi + rhoj)*wdrag
                else
                   ! explicit drag, with timestep condition
                   dragterm = 3.*pmassj/((rhoi + rhoj)*tsijtmp)*projvstar*wdrag
                endif
                ts_min = min(ts_min,tsijtmp)
                ndrag = ndrag + 1
                if (iregime > 2)  nstokes = nstokes + 1
                if (iregime == 2) nsuper = nsuper + 1
                fsum(ifdragxi) = fsum(ifdragxi) - dragterm*runix ! + because projv is opposite
                fsum(ifdragyi) = fsum(ifdragyi) - dragterm*runiy
                fsum(ifdragzi) = fsum(ifdragzi) - dragterm*runiz
             endif
          endif
          ! dust-dust velocities when dust as particles
          if (use_dustgrowth) then
             if (iamdusti .and. iamdustj) then ! dust-dust velocities
                if (q2i < q2j) then
                   wdrag = wkern_drag(q2i,qi)*hi21*hi1*cnormk_drag
                else
                   wdrag = wkern_drag(q2j,qj)*hj21*hj1*cnormk_drag
                endif
                if (use_dustgrowth) then
                   call reconstruct_dv(projv,dx,dy,dz,runix,runiy,runiz,dvdxi,dvdxj,projvstar,0) ! get projvstar, no slope limiter needed as we just need the relative velocity
                   if (projvstar<0) then  ! projvstar > 0 = particles are not crossing
                      fsum(ivreldispxi) = fsum(ivreldispxi) + 3.*pmassj*projvstar*runix*wdrag/rhoi
                      fsum(ivreldispyi) = fsum(ivreldispyi) + 3.*pmassj*projvstar*runiy*wdrag/rhoi
                      fsum(ivreldispzi) = fsum(ivreldispzi) + 3.*pmassj*projvstar*runiz*wdrag/rhoi
                   endif
                endif
             endif
          endif
       endif ifgas

#ifdef GRAVITY
    else !is_sph_neighbour or sinkinpair
       !
       !--if particle is a trial neighbour, but not an SPH neighbour
       !  then compute the 1/r^2 force contribution
       !  (no softening here, as by definition we
       !   are outside the kernel radius)
       !
       rij1 = 1./sqrt(rij2)

       if (iamsinkj) then
          ! mass is not cached in xyzcache, always read from xyzmh_ptmass
          pmassj = xyzmh_ptmass(4,j-maxpsph)
       elseif (cached) then
          pmassj = xyzcache(im,n)
       else
          if (maxphase==maxp) iamtypej = iamtype(iphase(j))
          if (use_apr) then
             pmassj = aprmassoftype(iamtypej,apr_level(j))
          else
             pmassj = massoftype(iamtypej)
          endif
       endif

       !
       ! set up the softening lenght if sink in a pair
       !
       if (sinkinpair) then
          if (hi1 == 0. .or. hj1 == 0.) then
             q2softi = bignumber
          else
             hsoft1  = min(hi1,real(hj1,kind=8))
             hsoft21 = hsoft1*hsoft1
             q2softi = rij2/hsoft21
          endif
       else
          q2softi = bignumber
       endif

       if (q2softi < radkern2) then ! compute gravitation interaction
          qi  = (rij2*rij1)*hsoft1
          q2i = qi*qi
          call kernel_softening(q2i,qi,phii,fmi)
          fgrav  = fmi*hsoft21*rij1
          phii   = hsoft1*phii
       else
          fgrav  = rij1*rij1*rij1
          phii   = -rij1
       endif

       fgravj = fgrav*pmassj

       if (sinkinpair) then ! accumulate on fsum
          if (iamsinki .and. use_regnbody) fsum(ipertouti) = fsum(ipertouti) + fgravj
          fsum(ifonrmaxi) = max(fsum(ifonrmaxi),fgravj)
          fsum(ifskxi)    = fsum(ifskxi) - dx*fgravj
          fsum(ifskyi)    = fsum(ifskyi) - dy*fgravj
          fsum(ifskzi)    = fsum(ifskzi) - dz*fgravj
          fsum(ipot)      = fsum(ipot) + pmassj*phii
       else
          fsum(ifxi)      = fsum(ifxi) - dx*fgravj
          fsum(ifyi)      = fsum(ifyi) - dy*fgravj
          fsum(ifzi)      = fsum(ifzi) - dz*fgravj
          fsum(ipot)      = fsum(ipot) + pmassj*phii
       endif
#endif
    endif is_sph_neighbour

 enddo loop_over_neighbours2

 ! the timestep minimum over neighbours so far, carried to the next block of neighbours
 if (ind_timesteps) xpartveci(idti) = dti

end subroutine compute_forces

!----------------------------------------------------------------
!+
!  Fast 2-pass hydro pair-force path for pure-gas runs (no MHD,
!  dust, radiation, self-gravity, GR, physical viscosity, or
!  two-kernel). Uses unit-stride SoA distances, branchless hit
!  compaction, tiled batch kernel gradients, and a lazy per-cell
!  neighbour attribute cache.
!+
!----------------------------------------------------------------
subroutine compute_forces_gas(i,xpartveci,hi,hi1,hi21,hi41,gradhi,beta,pmassi,&
                              listneigh,nneigh,xc,yc,zc,hj1c,xyzcache,jcache,icache,attr_state,&
                              ifilledcellcache,fsum,vsigmax,ts_min,ibinnow_m1,ibin_wake,ibin_neighi,&
                              ignoreself,vxyzu,iphase,massoftype,eos_vars,gradh,alphaind,alphau,apr_level)
 use boundary,    only:dxbound,dybound,dzbound
 use kernel,      only:radkern2,grkern_batch,cnormk
 use part,        only:igas,maxphase,maxvxyzu,igasP,ics,rho,aprmassoftype,get_partinfo, &
                       ibin_old,iamboundary
 use dim,         only:maxalpha,maxp,periodic,use_apr,disc_viscosity,track_lum, &
                       ind_timesteps,igradomega,igradzeta
 use neighkdtree, only:nneighblock
 use timestep,    only:bignumber
 integer,         intent(in)    :: i,nneigh
 real,            intent(in)    :: xpartveci(:)
 real,            intent(in)    :: hi,beta,pmassi,alphau
 real(kind=8),    intent(in)    :: hi1,hi21,hi41,gradhi
 integer,         intent(in)    :: listneigh(:)
 real,            intent(in)    :: xc(nneighblock),yc(nneighblock),zc(nneighblock),hj1c(nneighblock)
 real,            intent(in)    :: xyzcache(nforcecache,maxcellcache)
 real,            intent(inout) :: jcache(13,nneighblock)
 integer(kind=1), intent(inout) :: icache(nneighblock),attr_state(nneighblock)
 logical,         intent(in)    :: ifilledcellcache,ignoreself
 real,            intent(out)   :: fsum(:),vsigmax,ts_min
 integer(kind=1), intent(in)    :: ibinnow_m1
 integer(kind=1), intent(inout) :: ibin_wake(:)
 integer(kind=1), intent(out)   :: ibin_neighi
 real,            intent(in)    :: vxyzu(:,:),massoftype(:),eos_vars(:,:)
 integer(kind=1), intent(in)    :: iphase(:),apr_level(:)
 real(kind=4),    intent(in)    :: gradh(:,:),alphaind(:,:)
 integer, parameter :: ntile = 64
 integer         :: n,j,k,k1,k2,t,nt,nhit,iamtypej
 integer         :: hit_n(nneighblock+1),t_n(ntile),t_j(ntile)
 integer(kind=1) :: iphasej
 logical         :: iactivej,iamgasj,iamdustj,usej
 real            :: r2_buf(nneighblock),t_r2(ntile),t_rij1(ntile),t_hj1(ntile),t_hj21(ntile)
 real            :: t_q2i(ntile),t_qi(ntile),t_q2j(ntile),t_qj(ntile),t_grki(ntile),t_grkj(ntile)
 real            :: xi,yi,zi,vxi,vyi,vzi,eni,rhoi,rho1i,pri,pro2i,spsoundi,vwavei,alphai,zetai
 real            :: hi41cnormk,zetaomegai,pmassi1,fac_zetai,visc_fac_i,alpha_cs_i,auterm,tiny_r2
 real            :: dx,dy,dz,r2,rij,rij1,q2i,q2j,hj1,hj21,runix,runiy,runiz
 real            :: pmassj,rhoj,rho1j,prj,pro2j,spsoundj,alphaj,zetaomegaj,hj,enj
 real            :: grkerni,grkernj,grkern_tildei,grkern_tildej
 real            :: dvx,dvy,dvz,projv,vsigi,vsigj,vsigavi,vsigavj,rij1_projv
 real            :: qrho2i,qrho2j,gradpi,gradpj,gradp,dudtdissi,denij,rhoav1,vsigu,autermj
 real            :: s_fx,s_fy,s_fz,s_drhodt,s_dudtdiss,s_dendtdiss

 xi       = xpartveci(ixi)
 yi       = xpartveci(iyi)
 zi       = xpartveci(izi)
 vxi      = xpartveci(ivxi)
 vyi      = xpartveci(ivyi)
 vzi      = xpartveci(ivzi)
 eni      = xpartveci(ieni)
 vwavei   = xpartveci(ivwavei)
 rhoi     = xpartveci(irhoi)
 zetai    = xpartveci(izetai)
 spsoundi = xpartveci(ispsoundi)
 pri      = xpartveci(ipri)
 pro2i    = xpartveci(ipro2i)
 alphai   = xpartveci(ialphai)
 rho1i    = 1./rhoi

 hi41cnormk = real(hi41)*cnormk
 zetaomegai = real(zetai*gradhi)
 if (pmassi > tiny(pmassi)) then
    pmassi1 = 1./pmassi
 else
    pmassi1 = 0.
 endif
 fac_zetai  = 1. + zetaomegai*pmassi1
 visc_fac_i = -0.5*rho1i*hi
 alpha_cs_i = alphai*spsoundi
 auterm     = 0.5*rho1i*alphau
 tiny_r2    = tiny(r2)

 s_fx = 0.; s_fy = 0.; s_fz = 0.
 s_drhodt = 0.; s_dudtdiss = 0.; s_dendtdiss = 0.
 vsigmax = 0.; ts_min = bignumber; ibin_neighi = 0_1
 vsigavi = 0.; vsigavj = 0.; dudtdissi = 0.

 ! Pass 1: unit-stride squared distances
 if (periodic) then
    do n = 1,nneigh
       dx = xi - xc(n)
       dy = yi - yc(n)
       dz = zi - zc(n)
       if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*sign(1.0,dx)
       if (abs(dy) > 0.5*dybound) dy = dy - dybound*sign(1.0,dy)
       if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*sign(1.0,dz)
       r2_buf(n) = dx*dx + dy*dy + dz*dz
    enddo
 else
    do n = 1,nneigh
       dx = xi - xc(n)
       dy = yi - yc(n)
       dz = zi - zc(n)
       r2_buf(n) = dx*dx + dy*dy + dz*dz
    enddo
 endif

 ! Branchless hit compaction: q2i < radkern2 .or. q2j < radkern2
 nhit = 0
 do n = 1,nneigh
    hit_n(nhit+1) = n
    r2 = r2_buf(n)
    nhit = nhit + merge(1,0,(real(r2*hi21) < radkern2) .or. (r2*hj1c(n)*hj1c(n) < radkern2))
 enddo

 ! Pass 2: tiled kernel-gradient evaluation + lazy per-cell attribute cache + sequential force sums
 over_tiles: do k1 = 1,nhit,ntile
    k2 = min(k1+ntile-1,nhit)
    nt = 0
    do k = k1,k2
       n = hit_n(k)
       j = abs(listneigh(n))
       if (ignoreself .and. i==j) cycle
       nt = nt + 1
       t_n(nt)   = n
       t_j(nt)   = j
       t_r2(nt)  = r2_buf(n)
       t_hj1(nt) = hj1c(n)
    enddo
    if (nt == 0) cycle over_tiles

    do t = 1,nt
       if (t_r2(t) > tiny_r2) then
          t_rij1(t) = 1./sqrt(t_r2(t))
          rij       = t_r2(t)*t_rij1(t)
       else
          t_rij1(t) = 0.
          rij       = 0.
       endif
       t_q2i(t)  = real(t_r2(t)*hi21)
       t_qi(t)   = real(rij*hi1)
       t_hj21(t) = t_hj1(t)*t_hj1(t)
       t_q2j(t)  = t_r2(t)*t_hj21(t)
       t_qj(t)   = rij*t_hj1(t)
    enddo

    call grkern_batch(nt,t_q2i,t_qi,t_grki)
    call grkern_batch(nt,t_q2j,t_qj,t_grkj)

    do t = 1,nt
       n    = t_n(t)
       j    = t_j(t)
       hj1  = t_hj1(t)
       hj21 = t_hj21(t)
       q2i  = t_q2i(t)
       q2j  = t_q2j(t)
       rij1 = t_rij1(t)

       if (attr_state(n) == 0_1) then
          if (maxphase == maxp) then
             iphasej = iphase(j)
             if (abs(int(iphasej)) == igas) then
                iamtypej = igas
                iamgasj  = .true.
             else
                call get_partinfo(iphasej,iactivej,iamgasj,iamdustj,iamtypej)
             endif
          else
             iamtypej = igas
             iamgasj  = .true.
          endif
          icache(n) = int(iamtypej,kind=1)
          if (iamgasj) then
             jcache(1:3,n) = vxyzu(1:3,j)
             rhoj = rho(j)
             if (rhoj > 0.) then
                rho1j = 1./rhoj
             else
                rho1j = 0.
             endif
             prj = eos_vars(igasP,j)
             jcache(4,n) = rhoj
             jcache(5,n) = rho1j
             jcache(6,n) = prj
             jcache(7,n) = prj*rho1j*rho1j
             jcache(8,n) = eos_vars(ics,j)
             if (maxalpha == maxp) then
                jcache(9,n) = alphaind(1,j)
             else
                jcache(9,n) = 0.
             endif
             jcache(10,n) = real(gradh(igradzeta,j))*real(gradh(igradomega,j))
             if (disc_viscosity .and. hj1 > 0.) then
                jcache(11,n) = 1./hj1
             else
                jcache(11,n) = 0.
             endif
             if (ifilledcellcache .and. n <= maxcellcache) then
                jcache(12,n) = xyzcache(im,n)
             elseif (use_apr) then
                jcache(12,n) = aprmassoftype(iamtypej,apr_level(j))
             else
                jcache(12,n) = massoftype(iamtypej)
             endif
             if (maxvxyzu >= 4) then
                jcache(13,n) = vxyzu(4,j)
             else
                jcache(13,n) = 0.
             endif
             attr_state(n) = 1_1
          else
             attr_state(n) = -1_1
          endif
       endif

       iamtypej = int(icache(n))
       if (ind_timesteps .and. maxphase == maxp) then
          if (iamtypej == igas .or. .not.iamboundary(iamtypej)) then
             if (ibin_wake(j) < ibinnow_m1) ibin_wake(j) = ibinnow_m1
             ibin_neighi = max(ibin_neighi,ibin_old(j))
          endif
       endif

       dx = xi - xc(n)
       dy = yi - yc(n)
       dz = zi - zc(n)
       if (periodic) then
          if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*sign(1.0,dx)
          if (abs(dy) > 0.5*dybound) dy = dy - dybound*sign(1.0,dy)
          if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*sign(1.0,dz)
       endif
       runix = dx*rij1
       runiy = dy*rij1
       runiz = dz*rij1

       if (attr_state(n) /= 1_1) then
          dvx   = vxi - vxyzu(1,j)
          dvy   = vyi - vxyzu(2,j)
          dvz   = vzi - vxyzu(3,j)
          projv = dvx*runix + dvy*runiy + dvz*runiz
          vsigi = max(-projv,0.)
          if (vsigi > vsigmax) vsigmax = vsigi
          cycle
       endif

       dvx   = vxi - jcache(1,n)
       dvy   = vyi - jcache(2,n)
       dvz   = vzi - jcache(3,n)
       projv = dvx*runix + dvy*runiy + dvz*runiz

       pmassj = jcache(12,n)
       if (q2i < radkern2) then
          grkern_tildei = t_grki(t)*hi41cnormk
          if (pmassj == pmassi) then
             grkerni = grkern_tildei*fac_zetai
          elseif (pmassj > tiny(pmassj)) then
             grkerni = grkern_tildei*(1. + zetaomegai/pmassj)
          else
             grkerni = grkern_tildei
          endif
       else
          grkerni = 0.
       endif

       if (q2j < radkern2) then
          zetaomegaj    = jcache(10,n)
          grkern_tildej = t_grkj(t)*(hj21*hj21)*cnormk
          grkernj       = grkern_tildej*(1. + zetaomegaj*pmassi1)
          usej          = .true.
       else
          grkernj = 0.
          usej    = (maxvxyzu >= 4)
       endif

       vsigi = max(vwavei - beta*projv,0.)
       if (.not.disc_viscosity) vsigavi = max(alphai*vwavei - beta*projv,0.)
       if (vsigi > vsigmax) vsigmax = vsigi

       if (usej) then
          rho1j    = jcache(5,n)
          pro2j    = jcache(7,n)
          spsoundj = jcache(8,n)
          if (maxalpha == maxp) then
             alphaj = jcache(9,n)
          else
             alphaj = alphai
          endif
          vsigj = max(spsoundj - beta*projv,0.)
          if (.not.disc_viscosity) vsigavj = max(alphaj*spsoundj - beta*projv,0.)
          if (vsigj > vsigmax) vsigmax = vsigj
       else
          rho1j = 0.; pro2j = 0.; spsoundj = 0.; alphaj = alphai
       endif

       qrho2i = 0.; qrho2j = 0.
       if (disc_viscosity) then
          rij1_projv = rij1*projv
          hj         = jcache(11,n)
          if (projv < 0.) then
             qrho2i = visc_fac_i*(alpha_cs_i - beta*projv)*rij1_projv
             if (usej) qrho2j = -0.5*rho1j*(alphaj*spsoundj - beta*projv)*hj*rij1_projv
          else
             qrho2i = visc_fac_i*alpha_cs_i*rij1_projv
             if (usej) qrho2j = -0.5*rho1j*alphaj*spsoundj*hj*rij1_projv
          endif
          if (maxvxyzu >= 4 .or. track_lum) dudtdissi = pmassj*visc_fac_i*alpha_cs_i*rij1_projv*projv*grkerni
       else
          if (projv < 0.) then
             qrho2i = -0.5*rho1i*vsigavi*projv
             if (usej) qrho2j = -0.5*rho1j*vsigavj*projv
          endif
          if (maxvxyzu >= 4 .or. track_lum) dudtdissi = pmassj*qrho2i*projv*grkerni
       endif

       gradpi = pmassj*(pro2i + qrho2i)*grkerni
       if (usej) then
          gradpj = pmassj*(pro2j + qrho2j)*grkernj
       else
          gradpj = 0.
       endif
       gradp    = gradpi + gradpj
       s_fx     = s_fx - runix*gradp
       s_fy     = s_fy - runiy*gradp
       s_fz     = s_fz - runiz*gradp
       s_drhodt = s_drhodt + pmassj*projv*grkerni

       if (maxvxyzu >= 4 .or. track_lum) then
          s_dudtdiss = s_dudtdiss + dudtdissi
          if (maxvxyzu >= 4) then
             rhoj        = jcache(4,n)
             prj         = jcache(6,n)
             enj         = jcache(13,n)
             denij       = eni - enj
             rhoav1      = 2./(rhoi + rhoj)
             vsigu       = sqrt(abs(pri - prj)*rhoav1)
             autermj     = 0.5*rho1j*alphau
             s_dendtdiss = s_dendtdiss + vsigu*denij*pmassj*(auterm*grkerni + autermj*grkernj)
          endif
       endif
    enddo
 enddo over_tiles

 fsum(ifxi)        = s_fx
 fsum(ifyi)        = s_fy
 fsum(ifzi)        = s_fz
 fsum(ipot)        = 0.
 fsum(idrhodti)    = s_drhodt
 fsum(idudtdissi)  = s_dudtdiss
 fsum(idendtdissi) = s_dendtdiss

end subroutine compute_forces_gas

!----------------------------------------------------------------
!+
!  Internal subroutine that computes pressure and other derived
!  quantities necessary to get a force, given that we have rho.
!+
!----------------------------------------------------------------
subroutine get_stress(pri,spsoundi,rhoi,rho1i,xi,yi,zi, &
                 Bxi,Byi,Bzi, &
                 pro2i,vwavei, &
                 sxxi,sxyi,sxzi,syyi,syzi,szzi,visctermiso,visctermaniso, &
                 realviscosity,bulkvisc,dvdx,stressmax, &
                 radPi)

 use dim,             only:maxdvdx,maxp
 use part,            only:mhd,strain_from_dvdx
 use viscosity,       only:shearfunc

 real,    intent(in)  :: pri,spsoundi,rhoi,rho1i,xi,yi,zi
 real,    intent(in)  :: Bxi,Byi,Bzi
 real,    intent(out) :: pro2i,vwavei
 real,    intent(out) :: sxxi,sxyi,sxzi,syyi,syzi,szzi
 real,    intent(out) :: visctermiso,visctermaniso
 logical, intent(in)  :: realviscosity
 real,    intent(in)  :: bulkvisc,stressmax
 real,    intent(in)  :: dvdx(9)
 real,    intent(in)  :: radPi

 real :: Bro2i,Brhoxi,Brhoyi,Brhozi
 real :: stressiso,term,graddivvcoeff,del2vcoeff,strain(6)
 real :: shearvisc,etavisc,valfven2i

 sxxi = 0.
 sxyi = 0.
 sxzi = 0.
 syyi = 0.
 syzi = 0.
 szzi = 0.
 visctermiso   = 0.
 visctermaniso = 0.
 stressiso     = 0.

 if (realviscosity) then
    !--get shear viscosity coefficient from function
    shearvisc = shearfunc(xi,yi,zi,spsoundi)
    etavisc   = rhoi*shearvisc
!
!--add physical viscosity terms to stress tensor
!  (construct S^ij/ rho^2 for use in the force equation)
!
    if (maxdvdx==maxp) then
       strain = strain_from_dvdx(dvdx)
       !--get stress (multiply by coefficient for use in second derivative)
       term = -shearvisc*rho1i  ! shearvisc = eta/rho, so this is eta/rho**2
       sxxi = term*strain(1)
       sxyi = term*strain(2)
       sxzi = term*strain(3)
       syyi = term*strain(4)
       syzi = term*strain(5)
       szzi = term*strain(6)
       ! div v from the trace of dvdx, which (unlike divcurlv) is not updated during
       ! the force calculation, so both particles in a pair see the same value
       stressiso = (2./3.*shearvisc - bulkvisc)*(dvdx(1) + dvdx(5) + dvdx(9))*rho1i + stressmax
    else
       graddivvcoeff = 0.5*(bulkvisc*rhoi + etavisc/3.)   ! 0.5 here is because we
       del2vcoeff    = 0.5*etavisc                   ! average between particle pairs

       !--construct isotropic and anisotropic terms from above
       visctermiso   = 2.5*graddivvcoeff*rho1i*rho1i
       visctermaniso = (del2vcoeff - 0.5*graddivvcoeff)*rho1i*rho1i
    endif
 endif

 if (mhd) then
!
!--construct useful terms based on the B-field
!
    Brhoxi = Bxi*rho1i
    Brhoyi = Byi*rho1i
    Brhozi = Bzi*rho1i

    Bro2i     = Brhoxi*Brhoxi + Brhoyi*Brhoyi + Brhozi*Brhozi
    valfven2i = Bro2i*rhoi
    vwavei    = sqrt(spsoundi*spsoundi + valfven2i)

    !--MHD terms in stress tensor
    sxxi  = sxxi - Brhoxi*Brhoxi
    sxyi  = sxyi - Brhoxi*Brhoyi
    sxzi  = sxzi - Brhoxi*Brhozi
    syyi  = syyi - Brhoyi*Brhoyi
    syzi  = syzi - Brhoyi*Brhozi
    szzi  = szzi - Brhozi*Brhozi
!
!--construct total isotropic pressure term (gas + magnetic + stress)
!
    pro2i = (pri + radPi)*rho1i*rho1i + stressiso + 0.5*Bro2i

 else
!
!--construct m*p/(rho^2 \Omega) in force equation using pressure
!
    pro2i  = (pri + radPi)*rho1i*rho1i + stressiso
    vwavei = spsoundi

    if (do_radiation) then
       vwavei = sqrt(vwavei*vwavei + 4.*radPi/(3.*rhoi))  ! Commercon et al. (2011)
    endif
 endif

end subroutine get_stress

!----------------------------------------------------------------

subroutine start_cell(cell,iphase,xyzh,vxyzu,gradh,divcurlv,divcurlB,dvdx,Bevol, &
                     dustfrac,dustprop,fxyz_drag,eta_nimhd,eos_vars,alphaind,stressmax,&
                     rad,radprop,dens,metrics,apr_level,dt)

 use io,        only:fatal
 use options,   only:alpha,use_dustfrac,limit_radiation_flux
 use dim,       only:maxp,ndivcurlB,maxdvdx,maxalpha,maxvxyzu,mhd,mhd_nonideal,&
                use_dustgrowth,gr,use_dust,ind_timesteps,use_apr,use_sinktree,&
                igradzeta,igradsoft
 use part,      only:iamgas,maxphase,igas,isink,massoftype,get_partinfo,&
                     iohm,ihall,iambi,ndustsmall,iradP,igasP,ics,itemp,aprmassoftype,ihsoft,&
                     xyzmh_ptmass,rho
 use viscosity, only:irealvisc,bulkvisc
 use dust,      only:get_ts,idrag
 use options,   only:use_porosity,implicit_radiation
 use part,      only:grainsize,graindens,filfac
 use growth,    only:get_size
 use part,        only:ibin_old
 use timestep_ind,    only:get_dt
 use nicil,           only:nimhd_get_jcbcb
 use radiation_utils, only:get_rad_R
 type(cellforce), intent(inout) :: cell
 integer(kind=1), intent(in)    :: iphase(:)
 real,            intent(in)    :: xyzh(:,:)
 real,            intent(inout) :: vxyzu(:,:)
 real(kind=4),    intent(in)    :: gradh(:,:)
 real(kind=4),    intent(in)    :: divcurlv(:,:)
 real(kind=4),    intent(in)    :: divcurlB(:,:)
 real(kind=4),    intent(in)    :: dvdx(:,:)
 real,            intent(in)    :: Bevol(:,:)
 real,            intent(in)    :: dustfrac(:,:)
 real,            intent(in)    :: dustprop(:,:)
 real,            intent(in)    :: fxyz_drag(:,:)
 real,            intent(in)    :: eta_nimhd(:,:)
 real(kind=4),    intent(in)    :: alphaind(:,:)
 real,            intent(in)    :: stressmax
 real,            intent(in)    :: rad(:,:)
 real,            intent(inout) :: radprop(:,:)
 real,            intent(in)    :: dens(:)
 real,            intent(in)    :: metrics(:,:,:,:)
 real,            intent(in)    :: eos_vars(:,:)
 real,            intent(in)    :: dt
 integer(kind=1), intent(in)    :: apr_level(:)
 real         :: radRi
 real         :: radPi

 real         :: dvdxi(9),curlBi(3),jcbcbi(3),jcbi(3)
 real         :: hi,rhoi,rho1i,pmassi,eni
 real(kind=8) :: hi1
 real         :: dustfraci(maxdusttypes),dustfracisum,rhogasi,pro2i,pri,spsoundi,tempi
 real         :: sxxi,sxyi,sxzi,syyi,syzi,szzi,visctermiso,visctermaniso
 real         :: tstopi(maxdusttypes)
 real         :: Bxi,Byi,Bzi,B2i,Bi1
 real         :: vwavei,alphai
 integer      :: i,j,iamtypei,ip,ii,ia,ib,ic
 real         :: densi
 integer      :: iregime
 real         :: dti

 logical :: iactivei,iamgasi,iamdusti,iamsinki,realviscosity

 realviscosity = (irealvisc > 0)
 dvdxi(:) = 0.

 cell%npcell = 0
 over_parts: do ip = inoderange(1,cell%icell),inoderange(2,cell%icell)
    i = inodeparts(ip)
    if (i < 0) then
       cycle over_parts
    endif
    if (maxphase==maxp) then
       call get_partinfo(iphase(i),iactivei,iamgasi,iamdusti,iamtypei)
       if (iamtypei == isink) then
          iamsinki = .true.
       else
          iamsinki = .false.
       endif
    else
       iactivei = .true.
       iamtypei = igas
       iamdusti = .false.
       iamgasi  = .true.
       iamsinki = .false.
    endif
    if (.not.iactivei .and. .not. (do_radiation .and. implicit_radiation)) then ! handles boundaries + case where first particle in cell is inactive
       cycle over_parts
    endif

    if (iamtypei == isink) then
       pmassi = xyzmh_ptmass(4,i-maxpsph)
       hi = xyzmh_ptmass(ihsoft,i-maxpsph)
       if (hi < 0.) call fatal('force','negative smoothing length',i,var='h',val=hi)
       rhoi  = 0.
       rho1i = 0.
    else
       if (use_apr) then
          pmassi = aprmassoftype(iamtypei,apr_level(i))
       else
          pmassi = massoftype(iamtypei)
       endif

       hi = xyzh(4,i)
       if (hi < 0.) call fatal('force','negative smoothing length',i,var='h',val=hi)

       hi1  = 1./abs(hi)
       rhoi = rho(i)
       rho1i = 1./rhoi
       !
       !--velocity gradients, used for reconstruction and physical viscosity
       !
       if (maxdvdx==maxp .and. realviscosity) dvdxi(:) = dvdx(:,i)
    endif

    if (iamgasi) then
       if (maxvxyzu >= 4) then
          eni = vxyzu(4,i)
       else
          eni = 0.0
       endif

       !
       ! one-fluid dust properties
       !
       if (use_dustfrac) then
          dustfraci(:) = dustfrac(:,i)
          dustfracisum = sum(dustfraci)
          rhogasi      = rhoi*(1. - dustfracisum)
          do j=1,ndustsmall
             if (dustfraci(j) > 1. .or. dustfraci(j) < 0.) call fatal('force','invalid eps',var='dustfrac',val=dustfraci(j))
          enddo
          if (dustfracisum > 1.) call fatal('force','invalid eps',var='sum of dustfrac',val=dustfracisum)
       else
          dustfraci(:) = 0.
          dustfracisum = 0.
          rhogasi      = rhoi
       endif

       if (mhd) then
          Bxi = Bevol(1,i) * rhoi ! B/rho -> B (conservative to primitive)
          Byi = Bevol(2,i) * rhoi
          Bzi = Bevol(3,i) * rhoi
          if (mhd_nonideal) then
             B2i = Bxi**2 + Byi**2 + Bzi**2
             if (B2i > 0.0) then
                Bi1 = 1.0/sqrt(B2i)
             else
                Bi1 = 0.0
             endif
             curlBi = divcurlB(2:4,i)
             call nimhd_get_jcbcb(jcbcbi,jcbi,curlBi,Bxi,Byi,Bzi,Bi1)
          endif
       endif

       if (gr) densi = dens(i)
       pri = eos_vars(igasP,i)
       spsoundi = eos_vars(ics,i)
       tempi = eos_vars(itemp,i)
       radPi = 0.
       if (do_radiation) radPi = radprop(iradP,i)
       !
       ! calculate terms required in the force evaluation
       !
       call get_stress(pri,spsoundi,rhoi,rho1i, &
                  xyzh(1,i),xyzh(2,i),xyzh(3,i), &
                  Bxi,Byi,Bzi, &
                  pro2i, &
                  vwavei,sxxi,sxyi,sxzi,syyi,syzi,szzi, &
                  visctermiso,visctermaniso,realviscosity,bulkvisc,dvdxi,stressmax, &
                  radPi)

       !
       ! get stopping time - for one fluid dust we don't know deltav, but as small by definition we assume=0
       !
       tstopi = 0.
       if (use_dust .and. use_dustfrac .and. iamgasi) then
          do j=1,ndustsmall
             if (use_dustgrowth) then
                if (use_porosity) then
                   call get_ts(idrag,j,get_size(dustprop(1,i),dustprop(2,i),filfac(j)),&
                   dustprop(2,i)*filfac(j),rhogasi,rhoi*dustfracisum,spsoundi,0.,tstopi(j),iregime)
                else
                   call get_ts(idrag,j,get_size(dustprop(1,i),dustprop(2,i)),&
                   dustprop(2,i),rhogasi,rhoi*dustfracisum,spsoundi,0.,tstopi(j),iregime)
                endif
             else
                call get_ts(idrag,j,grainsize(j),graindens(j),rhogasi,rhoi*dustfracisum,spsoundi,0.,tstopi(j),iregime)
             endif
          enddo
       endif

    else ! not a gas particle
       vwavei = 0.
       rhogasi = 0.
       pri = 0.
       pro2i = 0.
       sxxi = 0.
       sxyi = 0.
       sxzi = 0.
       syyi = 0.
       syzi = 0.
       szzi = 0.
       visctermiso = 0.
       visctermaniso = 0.
       dustfraci = 0.
       tempi = 0.
       densi = 0.
    endif

    !
    !-- cell packing
    !
    cell%npcell                                    = cell%npcell + 1
    if (iamtypei == isink .and. use_sinktree) then ! sink in the cell only need pos mass hsoft
       cell%arr_index(cell%npcell)                 = i
       cell%iphase(cell%npcell)                    = isink
       cell%xpartvec(ixi,cell%npcell)              = xyzmh_ptmass(1,i-maxpsph)
       cell%xpartvec(iyi,cell%npcell)              = xyzmh_ptmass(2,i-maxpsph)
       cell%xpartvec(izi,cell%npcell)              = xyzmh_ptmass(3,i-maxpsph)
       cell%xpartvec(imsinki,cell%npcell)          = pmassi
       cell%xpartvec(ihi,cell%npcell)              = hi
    else ! other type of particle
       cell%arr_index(cell%npcell)                    = ip
       cell%iphase(cell%npcell)                       = iphase(i)
       cell%xpartvec(ixi,cell%npcell)                 = xyzh(1,i)
       cell%xpartvec(iyi,cell%npcell)                 = xyzh(2,i)
       cell%xpartvec(izi,cell%npcell)                 = xyzh(3,i)
       cell%xpartvec(ihi,cell%npcell)                 = xyzh(4,i)
       cell%xpartvec(igradhi1,cell%npcell)            = gradh(1,i)
       cell%xpartvec(izetai,cell%npcell)              = gradh(igradzeta,i)
#ifdef GRAVITY
       cell%xpartvec(igradhi2,cell%npcell)            = gradh(igradsoft,i)
#endif
       cell%xpartvec(ivxi,cell%npcell)                = vxyzu(1,i)
       cell%xpartvec(ivyi,cell%npcell)                = vxyzu(2,i)
       cell%xpartvec(ivzi,cell%npcell)                = vxyzu(3,i)
       if (maxvxyzu >= 4) then
          cell%xpartvec(ieni,cell%npcell)             = vxyzu(4,i)
       endif
       if (mhd) then
          if (iamgasi) then
             cell%xpartvec(iBevolxi,cell%npcell)      = Bevol(1,i)
             cell%xpartvec(iBevolyi,cell%npcell)      = Bevol(2,i)
             cell%xpartvec(iBevolzi,cell%npcell)      = Bevol(3,i)
             cell%xpartvec(ipsi,cell%npcell)          = Bevol(4,i)

             cell%xpartvec(idivBi,  cell%npcell)      = divcurlB(1,i)
             cell%xpartvec(icurlBxi,cell%npcell)      = divcurlB(2,i)
             cell%xpartvec(icurlByi,cell%npcell)      = divcurlB(3,i)
             cell%xpartvec(icurlBzi,cell%npcell)      = divcurlB(4,i)
          else
             cell%xpartvec(iBevolxi:ipsi,cell%npcell) = 0. ! to avoid compiler warning
          endif
       endif
       if (use_apr) then
          cell%apr(cell%npcell)                        = apr_level(i)
       else
          cell%apr(cell%npcell)                        = 1
       endif

       alphai = alpha
       if (maxalpha==maxp) then
          alphai = alphaind(1,i)
       endif
       cell%xpartvec(ialphai,cell%npcell)            = alphai
       cell%xpartvec(irhoi,cell%npcell)              = rhoi
       cell%xpartvec(idustfraci:idustfraciend,cell%npcell) = dustfraci
       if (iamgasi) then
          cell%xpartvec(ivwavei,cell%npcell)         = vwavei
          cell%xpartvec(irhogasi,cell%npcell)        = rhogasi
          cell%xpartvec(ipri,cell%npcell)            = pri
          cell%xpartvec(ispsoundi,cell%npcell)       = spsoundi
          cell%xpartvec(itempi,cell%npcell)          = tempi
          cell%xpartvec(isxxi,cell%npcell)           = sxxi
          cell%xpartvec(isxyi,cell%npcell)           = sxyi
          cell%xpartvec(isxzi,cell%npcell)           = sxzi
          cell%xpartvec(isyyi,cell%npcell)           = syyi
          cell%xpartvec(isyzi,cell%npcell)           = syzi
          cell%xpartvec(iszzi,cell%npcell)           = szzi
          cell%xpartvec(ivisctermisoi,cell%npcell)   = visctermiso
          cell%xpartvec(ivisctermanisoi,cell%npcell) = visctermaniso
          cell%xpartvec(ipro2i,cell%npcell)          = pro2i
          if (use_dustfrac) then
             cell%xpartvec(itstop:itstopend,cell%npcell) = tstopi
          endif
          if (do_radiation) then
             radRi = get_rad_R(rhoi,rad(iradxi,i),radprop(ifluxx:ifluxz,i),radprop(ikappa,i))
             cell%xpartvec(iradxii,cell%npcell)         = rad(iradxi,i)
             cell%xpartvec(iradfxi:iradfzi,cell%npcell) = radprop(ifluxx:ifluxz,i)
             cell%xpartvec(iradkappai,cell%npcell)      = radprop(ikappa,i)
             if (limit_radiation_flux) then
                cell%xpartvec(iradlambdai,cell%npcell) = (2. + radRi)/(6. + 3.*radRi + radRi*radRi)
             else
                cell%xpartvec(iradlambdai,cell%npcell) = 1./3.
             endif
             cell%xpartvec(iradrbigi,cell%npcell)       = radRi
          endif

       endif
       ! timestep for implicit drag, on both gas and dust particles
       if (use_dust .and. ind_timesteps) then
          dti = get_dt(dt,ibin_old(i))
          cell%xpartvec(idti,cell%npcell) = dti
       endif
       if (mhd_nonideal) then
          cell%xpartvec(ietaohmi,cell%npcell)        = eta_nimhd(iohm,i)
          cell%xpartvec(ietahalli,cell%npcell)       = eta_nimhd(ihall,i)
          cell%xpartvec(ietaambii,cell%npcell)       = eta_nimhd(iambi,i)
          cell%xpartvec(ijcbcbxi,cell%npcell)        = jcbcbi(1)
          cell%xpartvec(ijcbcbyi,cell%npcell)        = jcbcbi(2)
          cell%xpartvec(ijcbcbzi,cell%npcell)        = jcbcbi(3)
          cell%xpartvec(ijcbxi,cell%npcell)          = jcbi(1)
          cell%xpartvec(ijcbyi,cell%npcell)          = jcbi(2)
          cell%xpartvec(ijcbzi,cell%npcell)          = jcbi(3)
       endif

       if (gr) then
          cell%xpartvec(idensGRi,cell%npcell)        = densi
          ii = imetricstart
          do ic = 1,2
             do ib = 1,4
                do ia = 1,4
                   cell%xpartvec(ii,cell%npcell)     = metrics(ia,ib,ic,i)
                   ii = ii + 1
                enddo
             enddo
          enddo
       endif

       if (use_dustgrowth) then
          cell%xpartvec(igrainmassi,cell%npcell)     = dustprop(1,i)
          cell%xpartvec(igraindensi,cell%npcell)     = dustprop(2,i)
          cell%xpartvec(ifilfaci,cell%npcell)        = filfac(i)
       endif
       if (use_dust) then
          cell%xpartvec(ifxi_drag,cell%npcell)       = fxyz_drag(1,i)
          cell%xpartvec(ifyi_drag,cell%npcell)       = fxyz_drag(2,i)
          cell%xpartvec(ifzi_drag,cell%npcell)       = fxyz_drag(3,i)
       endif
       if (maxdvdx==maxp .and. (realviscosity .or. use_dust .or. gr)) then
          cell%xpartvec(idvxdxi:idvzdzi,cell%npcell) = dvdx(1:9,i)
       endif
    endif
 enddo over_parts

end subroutine start_cell

subroutine compute_cell(cell,listneigh,nneigh,Bevol,xyzh,vxyzu,fxyzu, &
                        iphase,divcurlv,divcurlB,alphaind,eta_nimhd, eos_vars, &
                        dustfrac,dustprop,fxyz_drag,gradh,ibinnow_m1,ibin_wake,stressmax,xyzcache,&
                        rad,radprop,dens,metrics,apr_level,dt)
 use io,              only:error,id,nprocs
 use dim,             only:maxvxyzu,use_apr,use_sinktree,gravity,use_dust,gr,mpi
 use options,         only:implicit_radiation,two_kernel
 use neighkdtree,     only:nneighblock
 use part,            only:get_partinfo,mhd,igas,isink,maxphase,massoftype,aprmassoftype
 use viscosity,       only:irealvisc,bulkvisc
 use eos,             only:iresistive_heating,ieos,icooling,eos_is_non_ideal,use_var_comp
 use HIIRegion,       only:iH2R
 use shock_capturing, only:beta,alphau,alphaB

 type(cellforce), intent(inout) :: cell

 integer,         intent(in)    :: listneigh(:)
 integer,         intent(in)    :: nneigh
 real,            intent(in)    :: Bevol(:,:)
 real,            intent(in)    :: xyzh(:,:)
 real,            intent(inout) :: vxyzu(:,:)
 real,            intent(in)    :: fxyzu(:,:)
 integer(kind=1), intent(in)    :: iphase(:)
 real(kind=4),    intent(in)    :: divcurlv(:,:)
 real(kind=4),    intent(in)    :: divcurlB(:,:)
 real(kind=4),    intent(in)    :: alphaind(:,:)
 real,            intent(in)    :: eta_nimhd(:,:)
 real,            intent(in)    :: dustfrac(:,:)
 real,            intent(in)    :: dustprop(:,:)
 real,            intent(in)    :: fxyz_drag(:,:)
 real,            intent(in)    :: eos_vars(:,:)
 real(kind=4),    intent(in)    :: gradh(:,:)
 integer(kind=1), intent(inout) :: ibin_wake(:)
 integer(kind=1), intent(in)    :: ibinnow_m1
 real,            intent(in)    :: stressmax
 real,            intent(in)    :: xyzcache(nforcecache,maxcellcache)
 real,            intent(in)    :: rad(:,:)
 real,            intent(inout) :: radprop(:,:)
 real,            intent(in)    :: dens(:),metrics(:,:,:,:)
 real,            intent(in)    :: dt
 integer(kind=1), intent(in)    :: apr_level(:)

 real                            :: hi
 real(kind=8)                    :: hi1,hi21,hi31,hi41
 real(kind=8)                    :: gradhi,gradsofti
 real                            :: pmassi

 integer                         :: iamtypei

 logical                         :: iactivei
 logical                         :: iamgasi
 logical                         :: iamdusti
 logical                         :: iamsinki

 logical                         :: realviscosity
 logical                         :: useresistiveheat
 logical                         :: ignoreself,do_fast_gas,full_fsum

 integer                         :: i,ip,j,n,n1,n2,nb,ncached
 real                            :: fsum(maxfsum),vsigmax,tsmin,fonrmaxi
 real                            :: xc(nneighblock),yc(nneighblock),zc(nneighblock),hj1c(nneighblock)
 real                            :: jcache(13,nneighblock)
 integer(kind=1)                 :: ibinneigh,iphasei,icache(nneighblock),attr_state(nneighblock)

 realviscosity    = (irealvisc > 0)
 useresistiveheat = (iresistive_heating > 0)
 do_fast_gas      = (.not. gravity .and. .not. use_sinktree .and. .not. mhd .and. &
                     .not. use_dust .and. .not. do_radiation .and. .not. gr .and. &
                     .not. realviscosity .and. .not. two_kernel .and. &
                     icooling /= 9 .and. iH2R == 0 .and. &
                     .not. (eos_is_non_ideal(ieos) .or. use_var_comp))
 full_fsum        = (gravity .or. mhd .or. use_dust .or. do_radiation .or. &
                     use_sinktree .or. icooling == 9 .or. iH2R > 0 .or. (mpi .and. nprocs > 1))

 over_blocks: do n1 = 1,max(nneigh,1),nneighblock
    n2 = min(n1+nneighblock-1,nneigh)
    nb = n2 - n1 + 1
    if (do_fast_gas .and. nb > 0) then
       ncached = merge(min(nb,maxcellcache),0,n1 == 1)
       do n = 1,ncached
          xc(n)   = xyzcache(1,n)
          yc(n)   = xyzcache(2,n)
          zc(n)   = xyzcache(3,n)
          hj1c(n) = xyzcache(ih1,n)
       enddo
       do n = ncached+1,nb
          j = abs(listneigh(n1+n-1))
          xc(n)   = xyzh(1,j)
          yc(n)   = xyzh(2,j)
          zc(n)   = xyzh(3,j)
          hj1c(n) = 1./xyzh(4,j)
       enddo
       attr_state(1:nb) = 0_1
    endif
    over_parts: do ip = 1,cell%npcell

       if (maxphase==maxp) then
          iphasei = cell%iphase(ip)
          if (iphasei == igas) then
             iactivei = .true.
             iamtypei = igas
             iamdusti = .false.
             iamgasi  = .true.
             iamsinki = .false.
          elseif (iphasei == -igas) then
             iactivei = .false.
             iamtypei = igas
             iamdusti = .false.
             iamgasi  = .true.
             iamsinki = .false.
          else
             call get_partinfo(iphasei,iactivei,iamgasi,iamdusti,iamtypei)
             iamsinki = (iamtypei == isink)
          endif
       else
          iactivei = .true.
          iamtypei = igas
          iamdusti = .false.
          iamgasi  = .true.
          iamsinki = .false.
       endif

       if (.not.iactivei .and. .not. (do_radiation .and. implicit_radiation)) then ! handles case where first particle in cell is inactive
          cycle over_parts     ! also boundary particles are inactive
       endif

       if (use_apr) then
          pmassi = aprmassoftype(iamtypei,cell%apr(ip))
       elseif (iamtypei == isink .and. use_sinktree) then
          pmassi = cell%xpartvec(imsinki,ip)
       else
          pmassi = massoftype(iamtypei)
       endif

       hi    = cell%xpartvec(ihi,ip)
       hi1   = 1./hi

       if (iamsinki) then
          if (hi == 0.) hi1 = 0
          gradhi = 0.
          gradsofti = 0.
       endif
       !--sink indices are the same on every task (used to flag sink pairs in shortsinktree);
       !  gas indices are only known on the owner (used to exclude self)
       if (iamsinki) then
          i = cell%arr_index(ip)
       elseif (cell%owner /= id) then
          i = 0
       else
          i = inodeparts(cell%arr_index(ip))
       endif
       if (.not.iamsinki) then
          if (cell%xpartvec(igradhi1,ip) > 0.) then
             gradhi = cell%xpartvec(igradhi1,ip)
          else
             call error('force','stored gradh is zero, resetting to 1')
             gradhi = 1.
          endif
#ifdef GRAVITY
          gradsofti = cell%xpartvec(igradhi2,ip)
#endif
       endif

       hi21  = hi1*hi1
       hi31  = hi1*hi21
       hi41  = hi21*hi21
       !
       !--loop over current particle's neighbours (includes self)
       !
       ignoreself = (cell%owner == id)
       if (do_fast_gas .and. iamgasi .and. .not. iamsinki) then
          call compute_forces_gas(i,cell%xpartvec(:,ip),hi,hi1,hi21,hi41,gradhi,beta,pmassi, &
                            listneigh(n1:n2),nb,xc,yc,zc,hj1c,xyzcache,jcache,icache,attr_state, &
                            (n1==1),fsum,vsigmax,tsmin,ibinnow_m1,ibin_wake,ibinneigh, &
                            ignoreself,vxyzu,iphase,massoftype,eos_vars,gradh,alphaind,alphau,apr_level)
       else
          call compute_forces(i,iamgasi,iamdusti,cell%xpartvec(:,ip),hi,hi1,hi21,hi41,gradhi,gradsofti, &
                            beta, &
                            pmassi,listneigh(n1:n2),nb,xyzcache,fsum,vsigmax, &
                            (n1==1),realviscosity,useresistiveheat, &
                            xyzh,vxyzu,Bevol,cell%iphase(ip),iphase,massoftype, &
                            divcurlB,eta_nimhd,eos_vars, &
                            dustfrac,dustprop,fxyz_drag,gradh,divcurlv,alphaind, &
                            alphau,alphaB,bulkvisc,stressmax, &
                            cell%ndrag,cell%nstokes,cell%nsuper,tsmin,ibinnow_m1,ibin_wake,ibinneigh, &
                            ignoreself,rad,radprop,dens,metrics,apr_level,dt)
       endif
       if (n1 == 1) then
          if (full_fsum) then
             cell%fsums(:,ip) = fsum
          else
             cell%fsums(1:idendtdissi,ip) = fsum(1:idendtdissi)
          endif
          cell%vsigmax(ip)   = vsigmax
          cell%tsmin(ip)     = tsmin
          cell%ibinneigh(ip) = ibinneigh
       else
          if (full_fsum) then
             ! sums add over blocks, but the largest sink force is a maximum
             fonrmaxi                 = max(cell%fsums(ifonrmaxi,ip),fsum(ifonrmaxi))
             cell%fsums(:,ip)         = cell%fsums(:,ip) + fsum
             cell%fsums(ifonrmaxi,ip) = fonrmaxi
          else
             cell%fsums(1:idendtdissi,ip) = cell%fsums(1:idendtdissi,ip) + fsum(1:idendtdissi)
          endif
          cell%vsigmax(ip)   = max(cell%vsigmax(ip),vsigmax)
          cell%tsmin(ip)     = min(cell%tsmin(ip),tsmin)
          cell%ibinneigh(ip) = max(cell%ibinneigh(ip),ibinneigh)
       endif

    enddo over_parts
 enddo over_blocks

end subroutine compute_cell

subroutine finish_cell_and_store_results(icall,cell,fxyzu,xyzh,vxyzu,poten,dt,dvdx,&
                                         divBsymm,divcurlB,divcurlv,dBevol,ddustevol,deltav,dustgasprop,Vrel_disp, &
                                         fxyz_drag,fext,dragreg, &
                                         filfac,dtcourant,dtforce,dtvisc,dtohm,dthall,dtambi,dtdiff,dtmini,dtmaxi, &
#ifdef IND_TIMESTEPS
                                         nbinmaxnew,ncheckbin, &
                                         ndtforce,ndtforceng,ndtcool,ndtdrag,ndtdragd, &
                                         ndtvisc,ndtohm,ndthall,ndtambi,ndtdust,ndtrad,ndtclean, &
                                         dtitmp,dtrat, &
                                         dtfrcfacmean ,dtfrcngfacmean,dtdragfacmean,dtdragdfacmean,dtcoolfacmean, &
                                         dtfrcfacmax  ,dtfrcngfacmax ,dtdragfacmax ,dtdragdfacmax ,dtcoolfacmax,  &
                                         dtviscfacmean,dtohmfacmean  ,dthallfacmean,dtambifacmean ,dtdustfacmean, &
                                         dtviscfacmax ,dtohmfacmax   ,dthallfacmax ,dtambifacmax  ,dtdustfacmax,  &
                                         dtradfacmean ,dtcleanfacmean, &
                                         dtradfacmax  ,dtcleanfacmax, &
#endif
                                         ndustres,dustresfacmax,dustresfacmean,&
                                         rad,drad,radprop,dtrad)

 use io,             only:fatal,warning,nprocs
 use dim,            only:mhd,mhd_nonideal,track_lum,use_dust,maxdvdx,use_dustgrowth,gr,use_krome,driving,isothermal,&
                          store_dust_temperature,do_nucleation,update_muGamma,h2chemistry,use_apr,use_sinktree,gravity,&
                          ind_timesteps,ndivcurlB,mpi
 use eos,            only:ieos,icooling,iopacity_type,ipdv_heating,ishock_heating,correct_entropy_derivative
 use options,        only:alpha,use_dustfrac,implicit_radiation,use_porosity
 use part,           only:iboundary,igas,isink,maxphase,maxvxyzu,nptmass,xyzmh_ptmass,eos_vars, &
                          massoftype,get_partinfo,tstop,strain_from_dvdx,ithick,iradP,sinks_have_heating,&
                          luminosity,nucleation,idK2,idkappa,dust_temp,ndustsmall,imu,&
                          igamma,aprmassoftype,iX,iZ
 use cooling,        only:energ_cooling,cooling_in_step
 use ptmass_heating, only:energ_sinkheat
 use nuclear_burning,only:inuclear,energ_nuclear,can_burn
 use part,           only:xspecies
 use dust,           only:drag_implicit
 use part,           only:bin_info,ipertg,fxyz_ptmass_tree
#ifdef IND_TIMESTEPS
 use part,           only:ibin
 use timestep_ind,   only:get_newbin,check_dtmin
#endif
 use viscosity,      only:bulkvisc,dt_viscosity,irealvisc,shearfunc
 use kernel,         only:kernel_softening
 use neighkdtree,    only:get_distance_from_centre_of_mass,expand_fgrav_in_taylor_series
 use nicil,          only:nicil_get_dudt_nimhd,nicil_get_dt_nimhd
 use timestep,       only:C_cour,C_force,C_cool,C_rad,bignumber,dtmax,psidecayfac,overcleanfac
 use units,          only:get_c_code
 use eos_shen,       only:eos_shen_get_dTdu
 use metric_tools,   only:unpack_metric
 use utils_gr,       only:get_u0
 use io,             only:error
 use growth,         only:get_size
 use dust,           only:idrag,get_ts
 use physcon,        only:fourpi
 use growth,         only:Omega_k
 use io,             only:warning
 use physcon,        only:c,kboltz
 use eos_stamatellos,only:duSPH,gradP_cool
 use HIIRegion,      only:iH2R,is_ionised,is_fully_ionised
 integer,         intent(in)    :: icall
 type(cellforce), intent(inout) :: cell
 real,            intent(inout) :: fxyzu(:,:)
 real,            intent(in)    :: xyzh(:,:)
 real,            intent(inout) :: vxyzu(:,:)
 real,            intent(in)    :: dt
 real(kind=4),    intent(in)    :: dvdx(:,:)
 real(kind=4),    intent(out)   :: poten(:)
 real(kind=4),    intent(out)   :: divBsymm(:)
 real(kind=4),    intent(inout) :: divcurlB(:,:)
 real(kind=4),    intent(out)   :: divcurlv(:,:)
 real,            intent(out)   :: dBevol(:,:)
 real,            intent(out)   :: ddustevol(:,:)
 real,            intent(out)   :: deltav(:,:,:)
 real,            intent(out)   :: dustgasprop(:,:)
 real,            intent(out)   :: Vrel_disp(:)
 real,            intent(in)    :: filfac(:)
 integer,         intent(out)   :: dragreg(:)
 real,            intent(inout) :: fxyz_drag(:,:)
 real,            intent(in)    :: fext(:,:)
 real,            intent(inout) :: dtcourant,dtforce,dtvisc
 real,            intent(inout) :: dtohm,dthall,dtambi,dtdiff,dtmini,dtmaxi
#ifdef IND_TIMESTEPS
 integer, intent(inout) :: nbinmaxnew,ncheckbin
 integer, intent(inout) :: ndtforce,ndtforceng,ndtcool,ndtdrag,ndtdragd
 integer, intent(inout) :: ndtvisc,ndtohm,ndthall,ndtambi,ndtdust,ndtrad,ndtclean
 real,    intent(inout) :: dtitmp,dtrat
 real,    intent(inout) :: dtfrcfacmean,dtfrcngfacmean,dtdragfacmean,dtdragdfacmean,dtcoolfacmean
 real,    intent(inout) :: dtfrcfacmax,dtfrcngfacmax,dtdragfacmax,dtdragdfacmax,dtcoolfacmax
 real,    intent(inout) :: dtviscfacmean,dtohmfacmean,dthallfacmean,dtambifacmean,dtdustfacmean
 real,    intent(inout) :: dtviscfacmax,dtohmfacmax,dthallfacmax,dtambifacmax,dtdustfacmax
 real,    intent(inout) :: dtradfacmean,dtcleanfacmean
 real,    intent(inout) :: dtradfacmax,dtcleanfacmax
#endif
 integer, intent(inout) :: ndustres
 real,    intent(inout) :: dustresfacmean,dustresfacmax
 real,    intent(in)    :: rad(:,:),radprop(:,:)
 real,    intent(out)   :: drad(:,:)
 real,    intent(inout) :: dtrad
 real    :: c_code,dtradi,radlambdai,radkappai
 real    :: xpartveci(maxxpartveciforce),fsum(maxfsum)
 real    :: rhoi,rho1i,rhogasi,hi,hi1,pmassi,tempi,gammai
 real    :: Bxyzi(3),curlBi(3),dvdxi(9),straini(6)
 real    :: xi,yi,zi,B2i,f2i,divBsymmi,betai,frac_divB,divBi,vcleani,fonrmaxi
 real    :: pri,spsoundi,drhodti,divvi,shearvisc,fac,pdv_work
 real    :: psii,dtau
 real    :: eni,dudtnonideal
 real    :: dustfraci(maxdusttypes),dustfracisum
 real    :: tstopi(maxdusttypes),tseff,dtdustdenom
 real    :: etaambii,etahalli,etaohmi
 real    :: vsigmax,vwavei,fxyz4
 real    :: dudt_radi
 real    :: potensoft0,dum,dx,dy,dz,fxi,fyi,fzi,poti,epoti
 real    :: vsigdtc,dtc,dtf,dti,dtcool,dtdiffi,ts_min,dudti
 real    :: dtohmi,dtambii,dthalli,dtvisci,dtdrag,dtdusti,dtclean
 integer :: iamtypei
 logical :: iactivei,iamgasi,iamdusti,iamsinki,realviscosity,full_fsum
 integer(kind=1)       :: ibin_neighi,iphasei
#ifdef IND_TIMESTEPS
 logical               :: allow_decrease,dtcheck
 character(len=16)     :: dtchar
#endif
 real    :: tstopint,gmassi,gdensi
 integer :: ireg
 integer               :: ip,i
 real                  :: densi,vxi,vyi,vzi,u0i,dudtcool,dudtheat,dudtnuc
 real                  :: posi(3),veli(3),gcov(0:3,0:3),metrici(0:3,0:3,2)
 integer               :: ii,ia,ib,ic,ierror
 eni = 0.
 realviscosity = (irealvisc > 0)
 full_fsum     = (gravity .or. mhd .or. use_dust .or. do_radiation .or. &
                  use_sinktree .or. icooling == 9 .or. iH2R > 0 .or. (mpi .and. nprocs > 1))

 over_parts: do ip = 1,cell%npcell

    if (maxphase==maxp) then
       iphasei = cell%iphase(ip)
       if (iphasei == igas) then
          iactivei = .true.
          iamtypei = igas
          iamdusti = .false.
          iamgasi  = .true.
          iamsinki = .false.
       elseif (iphasei == -igas) then
          iactivei = .false.
          iamtypei = igas
          iamdusti = .false.
          iamgasi  = .true.
          iamsinki = .false.
       else
          call get_partinfo(iphasei,iactivei,iamgasi,iamdusti,iamtypei)
          iamsinki = (iamtypei == isink)
       endif
    else
       iactivei = .true.
       iamtypei = igas
       iamdusti = .false.
       iamgasi  = .true.
       iamsinki = .false.
    endif

    if (.not.iactivei .and. .not. (do_radiation .and. implicit_radiation)) then ! handles case where first particle in cell is inactive
       cycle over_parts
    endif
    if (iamsinki) then
       pmassi = cell%xpartvec(imsinki,ip)
       i = cell%arr_index(ip)
    elseif (use_apr) then
       pmassi = aprmassoftype(iamtypei,cell%apr(ip))
       i = inodeparts(cell%arr_index(ip))
    else
       pmassi = massoftype(iamtypei)
       i = inodeparts(cell%arr_index(ip))
    endif

    if (full_fsum) then
       fsum(:) = cell%fsums(:,ip)
    else
       fsum(1:idendtdissi) = cell%fsums(1:idendtdissi,ip)
    endif
    xpartveci(:)  = cell%xpartvec(:,ip)
    if (icooling == 9 .and. .not.iamsinki) gradP_cool(i) = sqrt(fsum(igradpxi)**2 + fsum(igradpyi)**2 + fsum(igradpzi)**2)
    if (ind_timesteps) ibin_neighi   = cell%ibinneigh(ip)

    dtc     = dtmax
    dtf     = bignumber
    dtcool  = bignumber
    dtvisci = bignumber
    dtohmi  = bignumber
    dthalli = bignumber
    dtambii = bignumber
    dtdiffi = bignumber
    dtclean = bignumber
    dtdusti = bignumber
    dtdrag  = bignumber
    dtradi  = bignumber

    xi         = xpartveci(ixi)
    yi         = xpartveci(iyi)
    zi         = xpartveci(izi)
    hi         = xpartveci(ihi)
    hi1        = 1./hi
    spsoundi   = xpartveci(ispsoundi)
    tempi      = xpartveci(itempi)
    vsigmax    = cell%vsigmax(ip)
    ts_min     = cell%tsmin(ip)
    tstopi     = 0.
    dustfraci  = 0.
    dustfracisum = 0.
    gammai     = eos_vars(igamma,i)
    fonrmaxi   = 0.

    vxi = xpartveci(ivxi)
    vyi = xpartveci(ivyi)
    vzi = xpartveci(ivzi)

    u0i = 1.
    if (gr) then
       veli = (/vxi,vyi,vzi/)
       posi = (/xi,yi,zi/)

       densi = xpartveci(idensGRi)
       ii = imetricstart
       do ic = 1,2
          do ib = 0,3
             do ia = 0,3
                metrici(ia,ib,ic) = xpartveci(ii)
                ii = ii + 1
             enddo
          enddo
       enddo

       call unpack_metric(metrici,gcov=gcov)
       call get_u0(gcov,veli,u0i,ierror)
       if (ierror > 0) call error('get_u0 in force','1/sqrt(-v_mu v^mu) ---> non-negative: v_mu v^mu')
    endif

    if (iamgasi) then
       rhoi    = xpartveci(irhoi)
       if (.not.gr) densi = rhoi
       rho1i   = 1./rhoi
       rhogasi = xpartveci(irhogasi)
       pri     = xpartveci(ipri)
       vwavei  = xpartveci(ivwavei)

       if (mhd) then
          Bxyzi(1) = xpartveci(iBevolxi) * rhoi
          Bxyzi(2) = xpartveci(iBevolyi) * rhoi
          Bxyzi(3) = xpartveci(iBevolzi) * rhoi
          B2i      = Bxyzi(1)**2 + Bxyzi(2)**2 + Bxyzi(3)**2
          divBi    = xpartveci(idivBi)
       endif

       if (mhd_nonideal) then
          curlBi(1) = xpartveci(icurlBxi)
          curlBi(2) = xpartveci(icurlByi)
          curlBi(3) = xpartveci(icurlBzi)
          etaohmi   = xpartveci(ietaohmi)
          etaambii  = xpartveci(ietaambii)
          etahalli  = xpartveci(ietahalli)
       endif

       if (maxvxyzu >= 4) then
          eni = xpartveci(ieni)
       endif
       if (maxdvdx == maxp .and. realviscosity) then
          dvdxi(:) = xpartveci(idvxdxi:idvzdzi)
       else
          dvdxi(:) = 0.
       endif

       if (use_dustfrac) then
          dustfraci(:) = xpartveci(idustfraci:idustfraciend)
          dustfracisum = sum(dustfraci(:))
          tstopi(:)    = xpartveci(itstop:itstopend)
       endif
    else
       densi = 0.
       rho1i = 0.
       vwavei = 0.
       pri = 0.
       rhogasi = 0.  ! Initialize rhogasi for non-gas particles
    endif

    if (gravity) then
       !--add self-contribution
       if (iamsinki) then
          epoti = 0.5*pmassi*fsum(ipot)
       else
          call kernel_softening(0.,0.,potensoft0,dum)
          epoti = 0.5*pmassi*(fsum(ipot) + pmassi*potensoft0*hi1)
       endif
       !
       !--add contribution from distant nodes, expand these in Taylor series about node centre
       !  use xcen directly, -1 is placeholder
       !
       call get_distance_from_centre_of_mass(cell%icell,xi,yi,zi,dx,dy,dz)
       call expand_fgrav_in_taylor_series(cell%fgrav,dx,dy,dz,fxi,fyi,fzi,poti)
       fsum(ifxi) = fsum(ifxi) - fxi
       fsum(ifyi) = fsum(ifyi) - fyi
       fsum(ifzi) = fsum(ifzi) - fzi
       epoti = epoti - 0.5*pmassi*poti
       poten(i) = real(epoti,kind=kind(poten))
       if (use_sinktree) then
          if (iamsinki) then
             fxyz_ptmass_tree(1,i-maxpsph) = fsum(ifxi) + fsum(ifskxi)
             fxyz_ptmass_tree(2,i-maxpsph) = fsum(ifyi) + fsum(ifskyi)
             fxyz_ptmass_tree(3,i-maxpsph) = fsum(ifzi) + fsum(ifskzi)
             bin_info(ipertg,i-maxpsph)    = fsum(ipertouti)
             cycle
          endif
       endif
    endif

    if (mhd .and. iamgasi) then
       !
       !--for MHD, need to make the force stable when beta < 1.  In this regime,
       !  subtract off the B(div B)/rho term (Borve, Omang & Trulsen 2001, 2005);
       !  outside of this regime, do nothing, but (smoothly) transition between
       !  regimes.  Tests in Feb 2018 suggested that beginning the transition
       !  too close to beta = 1 lead to some inaccuracies, and that the optimal
       !  transition range was 2-10 or 2-5, depending on the test.
       !
       divBsymmi  = fsum(idivBsymi)
       if (B2i > 0.0) then
          betai = 2.0*pri/B2i
          if (betai < 2.0) then
             frac_divB = 1.0
          elseif (betai < 10.0) then
             frac_divB = (10.0 - betai)*0.125
          else
             frac_divB = 0.0
          endif
       else
          frac_divB = 0.0
       endif
       fsum(ifxi) = fsum(ifxi) - Bxyzi(1)*divBsymmi*frac_divB
       fsum(ifyi) = fsum(ifyi) - Bxyzi(2)*divBsymmi*frac_divB
       fsum(ifzi) = fsum(ifzi) - Bxyzi(3)*divBsymmi*frac_divB
       divBsymm(i) = real(rhoi*divBsymmi,kind=kind(divBsymm)) ! for output store div B as rho*div B
       !
       ! store difference-operator div B (same sum as used for cleaning)
       !
       if (ndivcurlB >= 1) then
          divcurlB(1,i) = real(fsum(idivBdiffi)*rho1i,kind=kind(divcurlB))
       endif
    endif

    f2i = fsum(ifxi)**2 + fsum(ifyi)**2 + fsum(ifzi)**2

    if (driving) then
       ! force is first initialised in driving routine
       fxyzu(1,i) = fxyzu(1,i) + fsum(ifxi)
       fxyzu(2,i) = fxyzu(2,i) + fsum(ifyi)
       fxyzu(3,i) = fxyzu(3,i) + fsum(ifzi)
    else
       fxyzu(1,i) = fsum(ifxi)
       fxyzu(2,i) = fsum(ifyi)
       fxyzu(3,i) = fsum(ifzi)
    endif
    if (use_dust) then
       if (drag_implicit) then
          fxyz_drag(1,i) = fsum(ifdragxi)
          fxyz_drag(2,i) = fsum(ifdragyi)
          fxyz_drag(3,i) = fsum(ifdragzi)
       endif
       fxyzu(1,i) = fxyzu(1,i) + fsum(ifdragxi)
       fxyzu(2,i) = fxyzu(2,i) + fsum(ifdragyi)
       fxyzu(3,i) = fxyzu(3,i) + fsum(ifdragzi)
    elseif (use_sinktree) then
       fxyzu(1,i) = fxyzu(1,i) + fsum(ifskxi)
       fxyzu(2,i) = fxyzu(2,i) + fsum(ifskyi)
       fxyzu(3,i) = fxyzu(3,i) + fsum(ifskzi)
       fonrmaxi   = fsum(ifonrmaxi)
    endif

    drhodti = fsum(idrhodti)

    isgas: if (iamgasi) then
       divvi = -drhodti*rho1i
       divcurlv(1,i) = real(divvi,kind=kind(divcurlv)) ! store divv from forces

       if (.not.isothermal .or. track_lum) then
          if (maxdvdx == maxp .and. realviscosity) then
             shearvisc = shearfunc(xi,yi,zi,spsoundi)
             straini   = strain_from_dvdx(dvdxi(:))
             fsum(idudtdissi) = fsum(idudtdissi) + (bulkvisc - 2./3.*shearvisc)*divvi**2 &
                           + 0.5*shearvisc*(straini(1)**2 + 2.*(straini(2)**2 + straini(3)**2 + straini(5)**2) &
                           + straini(4)**2 + straini(6)**2)
          endif
          fxyz4 = 0.
          if (ien_type == ien_entropy_s) then
             ! energy variable is the entropy s as in Tds/dt = du - P/rho**2 d(rho)/dt
             ! with ishock_heating=0 the entropy of each particle is conserved
             if (ishock_heating > 0) fxyz4 = fxyz4 + real(u0i/tempi*(fsum(idudtdissi) + fsum(idendtdissi))/kboltz)
          elseif (ien_type == ien_entropy) then
             ! energy variable is the entropy K = P/rho**gamma
             ! add shock heating and conductivity (with ishock_heating=0 each K is conserved)
             fac = (gammai - 1.)*densi**(1.-gammai)
             if (ishock_heating > 0) fxyz4 = fxyz4 + fac*u0i*(fsum(idudtdissi) + fsum(idendtdissi))
             ! store the dissipated energy in the luminosity array (does not include pdV work in this case)
             if (track_lum) luminosity(i) = real(pmassi*u0i*(fsum(idendtdissi)+fsum(idudtdissi)),kind=kind(luminosity))
          else ! eni is the internal energy (cannot be used with gr)
             if (rhogasi > tiny(rhogasi)) then
                fac = rhoi/rhogasi
             else
                fac = 0.
             endif
             pdv_work = fac*pri*rho1i*rho1i*drhodti
             if (ipdv_heating > 0) fxyz4 = fxyz4 + pdv_work
             if (ishock_heating > 0) then
                ! warn if entropy derivative is negative, means 2nd law of thermodynamics is violated
                if (fsum(idudtdissi) < -epsilon(0.)) &
                   call warning('force','-ve entropy derivative',i,var='dudt_diss',val=fsum(idudtdissi))
                fxyz4 = fxyz4 + fac*fsum(idudtdissi)
             endif
             !
             !--store pdV work and shock heating in separate array needed for some applications
             !  this is a kind of luminosity if it were all radiated
             !
             if (track_lum) then
                dudt_radi = pdv_work + fac*fsum(idudtdissi)
                luminosity(i) = real(pmassi*dudt_radi,kind=kind(luminosity))
             endif
             if (mhd_nonideal) then
                call nicil_get_dudt_nimhd(dudtnonideal,etaohmi,etaambii,rhoi,curlBi,Bxyzi)
                fxyz4 = fxyz4 + fac*dudtnonideal
             endif
             !--add conductivity and resistive heating
             fxyz4 = fxyz4 + fac*fsum(idendtdissi)
             !--add nuclear heating
             if (inuclear > 0 .and. allocated(xspecies)) then
                if (can_burn(xi,yi,zi,nptmass,xyzmh_ptmass)) then
                   dudtnuc = energ_nuclear(rhoi,tempi,xspecies(:,i))
                   fxyz4 = fxyz4 + fac*dudtnuc
                   ! limit the timestep so that burning cannot change the thermal energy by more
                   ! than a fraction C_cool in one step. The composition changes by much less than
                   ! this, since the energy available from the fuel far exceeds the thermal energy
                   if (fac*dudtnuc > 0.) dtcool = min(dtcool,C_cool*vxyzu(4,i)/(fac*dudtnuc))
                endif
             endif
             !--add sink heating
             if (sinks_have_heating(nptmass,xyzmh_ptmass)) then
                call energ_sinkheat(nptmass,xyzmh_ptmass,xi,yi,zi,dudtheat)
                fxyz4 = fxyz4 + fac*dudtheat
             endif
             ! extra terms in du/dt from one fluid dust
             if (use_dustfrac) fxyz4 = fxyz4 + 0.5*fac*rho1i*sum(fsum(idudtdusti:idudtdustiend))
             !--add cooling, if not already done in the step routine
             if (icooling > 0 .and. dt > 0. .and. .not. cooling_in_step) then
                if (h2chemistry) then
                   !
                   ! Call cooling routine, requiring total density, some distance measure and
                   ! abundances in the 'abund' format
                   !
                   call energ_cooling(xi,yi,zi,vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,&
                        dust_temp(i),eos_vars(imu,i), eos_vars(igamma,i),&
                        X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
                elseif (store_dust_temperature) then
                   ! cooling with stored dust temperature
                   if (do_nucleation) then
                      call energ_cooling(xi,yi,zi,vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,&
                           dust_temp(i),eos_vars(imu,i),eos_vars(igamma,i),nucleation(idK2,i),nucleation(idkappa,i),&
                           X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
                   elseif (update_muGamma) then
                      call energ_cooling(xi,yi,zi,vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,&
                           dust_temp(i),eos_vars(imu,i),eos_vars(igamma,i),&
                           X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
                   else
                      call energ_cooling(xi,yi,zi,vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,dust_temp(i),&
                           X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
                   endif
                else
                   ! cooling without stored dust temperature
                   call energ_cooling(xi,yi,zi,vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,&
                        X_local=eos_vars(iX,i),Z_local=eos_vars(iZ,i))
                endif
                fxyz4 = fxyz4 + fac*dudtcool
             endif
          endif
          if (do_radiation .and. implicit_radiation) then
             luminosity(i) = real(pmassi*fxyz4,kind=kind(luminosity))
          else
             if (maxvxyzu >= 4) then
                fxyzu(4,i) = fxyz4
                !--HII regions: the neutral gas away from the ionisation front (no ionised
                !  neighbour) is isothermal, its shocks are not heated
                if (iH2R > 0) then
                   if (is_fully_ionised(eos_vars(imu,i)) .or. &
                       (.not.is_ionised(eos_vars(imu,i)) .and. fsum(ifronti) <= 0.)) fxyzu(4,i) = 0.
                endif
                if (icooling == 9) then
                   call energ_cooling(xi,yi,zi,vxyzu(4,i),rhoi,dt,divcurlv(1,i),dudtcool,duhydro=fxyz4,ipart=i)
                   dusph(i) = fxyz4
                endif
             endif
          endif
       endif
       if (mhd) then
          !
          ! sum returns d(B/rho)/dt, just what we want!
          !
          dBevol(1,i) = fsum(idBevolxi)
          dBevol(2,i) = fsum(idBevolyi)
          dBevol(3,i) = fsum(idBevolzi)
          !
          ! hyperbolic/parabolic cleaning terms (dpsi/dt) from Tricco & Price (2012)
          !
          if (psidecayfac > 0.) then
             vcleani = overcleanfac*vwavei
             dtau = psidecayfac*vcleani*hi1
             !
             ! we clean using the difference operator for div B
             !
             psii = xpartveci(ipsi)

             ! new cleaning evolving d/dt (psi/c_h)
             dBevol(4,i) = -vcleani*fsum(idivBdiffi)*rho1i - psii*dtau - 0.5*psii*divvi
             dtclean   = C_cour*hi/(vcleani + tiny(0.))
          endif
       endif

       if (use_dustfrac) then
          !--sqrt(epsilon/1-epsilon) method (Ballabio et al. 2018)
          ddustevol(:,i) = 0.5*(fsum(iddustevoli:iddustevoliend)*rho1i/((1.-dustfraci(1:maxdustsmall))**2.))
          deltav(1,:,i)  = fsum(ideltavxi:ideltavxiend)
          deltav(2,:,i)  = fsum(ideltavyi:ideltavyiend)
          deltav(3,:,i)  = fsum(ideltavzi:ideltavziend)
          if (use_dustgrowth) then !-get dust velocity dispersion in the kernel for dust as a mixture
             Vrel_disp(i) = sqrt(fsum(ivreldispxi)**2 + fsum(ivreldispyi)**2 + fsum(ivreldispzi)**2)
          endif
       endif
       ! timestep based on Courant condition
       vsigdtc = max(vsigmax,vwavei)
       if (vsigdtc > tiny(vsigdtc)) then
          dtc = C_cour*hi/(vsigdtc*max(alpha,1.0))
       endif

       ! cooling timestep dt < fac*u/(du/dt)
       if (maxvxyzu >= 4 .and. .not. gr .and. .not. (ieos==23)) then ! not with gr which uses entropy
          if (eni + dtc*fxyzu(4,i) < epsilon(0.) .and. eni > epsilon(0.)) then
             fxyzu(4,i) =  fxyzu(4,i)/(1.-dtc*fxyzu(4,i)/eni) ! change dudt to avoid negative energy
          endif
       endif

       ! as above for GR entropy variables, using the implied du/dt over a Courant step
       if (gr .and. eni > epsilon(0.) .and. (ien_type == ien_entropy_s .or. ien_type == ien_entropy)) then
          if (ien_type == ien_entropy_s) then
             dudti = kboltz*tempi*fxyzu(4,i)  ! du = kT ds
          else
             dudti = fxyzu(4,i)/((gammai - 1.)*densi**(1. - gammai))  ! u = K rho**(gamma-1)/(gamma-1)
          endif
          fxyzu(4,i) = correct_entropy_derivative(ien_type,dtc*dudti/eni,fxyzu(4,i),dtc,&
                                                  ieos,posi,densi,eni,pri)
       endif

       ! timestep based on non-ideal MHD
       if (mhd_nonideal) then
          call nicil_get_dt_nimhd(dtohmi,dthalli,dtambii,hi,etaohmi,etahalli,etaambii)
          dtdiffi = min(dtohmi,dtambii)
          dtdiff  = min(dtdiff,dtdiffi)
       endif

       ! timestep from physical viscosity
       dtvisci = dt_viscosity(xi,yi,zi,hi,spsoundi)

       ! Check to ensure we have enough resolution for gas-dust pairs, where
       ! ts_min is already minimised over all dust neighbours for gas particle i
       if (ts_min < bignumber) then
          if (hi > ts_min*spsoundi) then
             ndustres       = ndustres + 1
             dustresfacmean = dustresfacmean + hi/(ts_min*spsoundi)
             dustresfacmax  = max(dustresfacmax, hi/(ts_min*spsoundi))
          endif
       endif

    else ! not gas
       if (use_dustgrowth .and. iamdusti) then
          !- return interpolations to their respective arrays
          dustgasprop(2,i) = fsum(idensgasi) !- rhogas
          if (dustgasprop(2,i) > 0.) then
             !- interpolations are mass weighted, divide result by rhog,i
             dustgasprop(4,i) = sqrt(fsum(idvix)**2 + fsum(idviy)**2 + fsum(idviz)**2)/dustgasprop(2,i) !- |dv|
             dustgasprop(1,i) = fsum(icsi)/dustgasprop(2,i) !- sound speed
          else
             dustgasprop(4,i) = 0.
             dustgasprop(1,i) = 0.
          endif

          !- get the Stokes number with get_ts using the interpolated quantities
          rhoi             = xpartveci(irhoi)
          gdensi           = xpartveci(igraindensi)
          gmassi           = xpartveci(igrainmassi)
          if (use_porosity) then
             call get_ts(idrag,1,get_size(gmassi,gdensi,filfac(i)),gdensi*filfac(i),&
             dustgasprop(2,i),rhoi,dustgasprop(1,i),dustgasprop(4,i)**2,tstopint,ireg)
             dragreg(i) = ireg
          else
             call get_ts(idrag,1,get_size(gmassi,gdensi),gdensi,&
             dustgasprop(2,i),rhoi,dustgasprop(1,i),dustgasprop(4,i)**2,tstopint,ireg)
          endif
          dustgasprop(3,i) = tstopint * Omega_k(i) !- Stokes number

          !-get dust relative velocity in the kernel, sum all dimensions quadratically
          Vrel_disp(i) = sqrt(fsum(ivreldispxi)**2 + fsum(ivreldispyi)**2 + fsum(ivreldispzi)**2)
       endif

       if (maxvxyzu > 4) fxyzu(4,i) = 0.
       ! timestep based on Courant condition for non-gas particles
       vsigdtc = vsigmax
       if (vsigdtc > tiny(vsigdtc)) then
          dtc = C_cour*hi/vsigdtc
       endif
    endif isgas

    ! initialise timestep to Courant timestep & perform sanity check
    dti = dtc
    if (dtc < tiny(dtc) .or. dtc > huge(dtc)) call fatal('force','invalid dtc',var='dtc',val=dtc)

    ! timestep based on force condition
    if (abs(f2i) > epsilon(f2i)) then
       dtf = C_force*sqrt(hi/sqrt(f2i))
    endif

    if (abs(fonrmaxi)> epsilon(fonrmaxi)) then
       dtf = min(dtf,C_force*1./sqrt(fonrmaxi))
    endif

    ! one fluid dust timestep
    if (use_dustfrac .and. iamgasi) then
       if (minval(dustfraci(1:ndustsmall)) > 0. .and. spsoundi > 0. .and. dustfracisum > epsilon(0.)) then
          tseff = (1.-dustfracisum)/dustfracisum*sum(dustfraci(1:ndustsmall)*tstopi(1:ndustsmall))
          dtdustdenom = dustfracisum*tseff*spsoundi**2
          if (dtdustdenom > tiny(dtdustdenom)) then
             dtdusti = C_force*hi*hi/dtdustdenom
          endif
       endif
    endif

    ! stopping time and timestep based on it (when using dust-as-particles)
    if (use_dust .and. use_dustfrac) then
       tstop(:,i) = tstopi(:)
    elseif (use_dust .and. .not.use_dustfrac) then
       tstop(:,i) = ts_min
       if (drag_implicit) then
          dtdrag = 90.*ts_min
       else
          dtdrag = 0.9*ts_min
       endif
    endif

    if (do_radiation .and. iamgasi .and. .not.implicit_radiation) then
       if (radprop(ithick,i) < 0.5) then
          drad(iradxi,i) = 0.
       else
          if (iopacity_type == 0) then ! infinite opacity equals no radiation diffusion
             drad(iradxi,i) = radprop(iradP,i)*drhodti*rho1i*rho1i
             dtradi = bignumber
          else
             drad(iradxi,i) = fsum(idradi) + radprop(iradP,i)*drhodti*rho1i*rho1i
             c_code     = get_c_code()
             radkappai  = xpartveci(iradkappai)
             radlambdai = xpartveci(iradlambdai)
             ! eq30 Whitehouse & Bate 2004
             dtradi = C_rad*hi*hi*rhoi*radkappai/c_code/radlambdai
             ! additional timestep constraint to ensure that
             ! radiation energy is positive after the integration
             if ((rad(iradxi,i) + dtradi*drad(iradxi,i)) < 0) then
                if (rad(iradxi,i) > 0.) dtradi = -rad(iradxi,i)/drad(iradxi,i)/1e1
                call warning('force','radiation may become negative, limiting timestep')
             endif
          endif
       endif
    endif

#ifdef IND_TIMESTEPS
    !-- The new timestep for particle i
    dtitmp = min(dtf,dtcool,dtclean,dtvisci,dtdrag,dtohmi,dthalli,dtambii,dtdusti,dtradi)

    if (dtitmp < dti + tiny(dtitmp) .and. dtitmp < dtmax) then
       dti     = dtitmp
       if (dti < tiny(dti) .or. dti > huge(dti)) call fatal('force','invalid dti',var='dti',val=dti) ! sanity check
       dtcheck = .true.
       dtrat   = dtc/dti
       if ( iamgasi ) then
          call check_dtmin(dtcheck,dti,dtf    ,dtrat,ndtforce  ,dtfrcfacmean  ,dtfrcfacmax  ,dtchar,'dt_gasforce' )
          call check_dtmin(dtcheck,dti,dtcool ,dtrat,ndtcool   ,dtcoolfacmean ,dtcoolfacmax ,dtchar,'dt_cool'     )
          call check_dtmin(dtcheck,dti,dtvisci,dtrat,ndtvisc   ,dtviscfacmean ,dtviscfacmax ,dtchar,'dt_visc'     )
          call check_dtmin(dtcheck,dti,dtdrag ,dtrat,ndtdrag   ,dtdragfacmean ,dtdragfacmax ,dtchar,'dt_gasdrag'  )
          call check_dtmin(dtcheck,dti,dtohmi ,dtrat,ndtohm    ,dtohmfacmean  ,dtohmfacmax  ,dtchar,'dt_ohm'      )
          call check_dtmin(dtcheck,dti,dthalli,dtrat,ndthall   ,dthallfacmean ,dthallfacmax ,dtchar,'dt_hall'     )
          call check_dtmin(dtcheck,dti,dtambii,dtrat,ndtambi   ,dtambifacmean ,dtambifacmax ,dtchar,'dt_ambi'     )
          call check_dtmin(dtcheck,dti,dtdusti,dtrat,ndtdust   ,dtdustfacmean ,dtdustfacmax ,dtchar,'dt_dust'     )
          call check_dtmin(dtcheck,dti,dtradi ,dtrat,ndtrad    ,dtradfacmean  ,dtradfacmax  ,dtchar,'dt_radiation')
          call check_dtmin(dtcheck,dti,dtclean,dtrat,ndtclean  ,dtcleanfacmean,dtcleanfacmax,dtchar,'dt_clean'    )
       else
          call check_dtmin(dtcheck,dti,dtf    ,dtrat,ndtforceng,dtfrcngfacmean,dtfrcngfacmax,dtchar,'dt_force'    )
          call check_dtmin(dtcheck,dti,dtdrag ,dtrat,ndtdragd  ,dtdragdfacmean,dtdragdfacmax,dtchar,'dt_drag'     )
       endif
       if (dtcheck) call fatal('force','unknown dti',var='dti',val=dti)
    else
       dtchar = 'dt_courant'
    endif
    !
    allow_decrease = (icall < 2)
    call get_newbin(dti,dtmax,ibin(i),allow_decrease,dtchar=dtchar) ! get new timestep bin based on dti
    !
    ! Saitoh-Makino limiter, do not allow timestep to be more than 1 bin away from neighbours
    !
    ibin(i) = max(ibin(i),ibin_neighi-1_1)
    !
    ! find the new maximum value of ibin
    nbinmaxnew = max(nbinmaxnew,int(ibin(i)))
    ncheckbin  = ncheckbin + 1

#else
    ! global timestep needs to be minimum over all particles

    dtcourant = min(dtcourant,dtc)
    dtforce   = min(dtforce,dtf,dtcool,dtdrag,dtdusti,dtclean)

    dtvisc    = min(dtvisc,dtvisci)
    if (mhd_nonideal .and. iamgasi) then
       dtohm  = min(dtohm,  dtohmi  )
       dthall = min(dthall, dthalli )
       dtambi = min(dtambi, dtambii )
    endif
    dtmini  = min(dtmini,dti)
    dtmaxi  = max(dtmaxi,dti)
    dtrad   = min(dtrad,dtradi)

#endif
 enddo over_parts
end subroutine finish_cell_and_store_results

!-----------------------------------------------------------------------------
!+
!  Apply reconstruction to velocity gradients
!  As described in Price & Laibe (2020), MNRAS 495, 3929-3934
!+
!-----------------------------------------------------------------------------
subroutine reconstruct_dv(projv,dx,dy,dz,rx,ry,rz,dvdxi,dvdxj,projvstar,ilimiter)
 real,    intent(in)  :: projv,dx,dy,dz,rx,ry,rz,dvdxi(9),dvdxj(9)
 real,    intent(out) :: projvstar
 integer, intent(in)  :: ilimiter
 real :: slopei,slopej,slope,sep

 sep = 0.5
 ! CAUTION: here we use dx, not the unit vector to
 ! define the projected slope. This is fine as
 ! long as the slope limiter is linear, otherwise
 ! one should use the unit vector
 slopei = dx*(rx*dvdxi(1) + ry*dvdxi(4) + rz*dvdxi(7)) &
        + dy*(rx*dvdxi(2) + ry*dvdxi(5) + rz*dvdxi(8)) &
        + dz*(rx*dvdxi(3) + ry*dvdxi(6) + rz*dvdxi(9))

 slopej = dx*(rx*dvdxj(1) + ry*dvdxj(4) + rz*dvdxj(7)) &
        + dy*(rx*dvdxj(2) + ry*dvdxj(5) + rz*dvdxj(8)) &
        + dz*(rx*dvdxj(3) + ry*dvdxj(6) + rz*dvdxj(9))

 if (ilimiter > 0) then
    slope = slope_limiter(slopei,slopej)
    projvstar = projv - 2.*sep*slope
 else
    !
    !--reconstruction with no slope limiter
    !  (mainly useful for testing purposes)
    !
    projvstar = projv - sep*(slopei + slopej)
 endif
 ! apply entropy condition
 !if (projvstar*projv < 0.) projvstar = sign(1.0,projv)*min(abs(projv),abs(projvstar))
 !projvstar = sign(1.0,projv)*min(abs(projv),abs(projvstar))

end subroutine reconstruct_dv

!-----------------------------------------------------------------------------
!+
!  Limited change in the line of sight coordinate velocity between a pair
!  of particles, from the coordinate velocity gradients, for use in
!  reconstructing the GR viscosity jump to the midpoint of the pair
!+
!-----------------------------------------------------------------------------
subroutine reconstruct_dv_gr(rx,ry,rz,dr,dvdxi,dvdxj,slope,ilimiter)
 real,    intent(in)  :: rx,ry,rz,dr,dvdxi(9),dvdxj(9)
 real,    intent(out) :: slope
 integer, intent(in)  :: ilimiter
 real :: slopei,slopej

 ! derivative of the projected velocity along the unit vector r,
 ! multiplied by the separation dr to give the change between particles
 slopei = rx*(rx*dvdxi(1) + ry*dvdxi(4) + rz*dvdxi(7)) &
        + ry*(rx*dvdxi(2) + ry*dvdxi(5) + rz*dvdxi(8)) &
        + rz*(rx*dvdxi(3) + ry*dvdxi(6) + rz*dvdxi(9))

 slopej = rx*(rx*dvdxj(1) + ry*dvdxj(4) + rz*dvdxj(7)) &
        + ry*(rx*dvdxj(2) + ry*dvdxj(5) + rz*dvdxj(8)) &
        + rz*(rx*dvdxj(3) + ry*dvdxj(6) + rz*dvdxj(9))

 if (ilimiter > 0) then
    slope = dr*slope_limiter_gr(slopei,slopej,ilimiter)
 else
    !
    !--reconstruction with no slope limiter
    !  (mainly useful for testing purposes)
    !
    slope = 0.5*dr*(slopei + slopej)
 endif

end subroutine reconstruct_dv_gr

!-----------------------------------------------------------------------------
!+
!  Jump in the covariant 4-velocity along the line of sight, U_i rhat^i,
!  between particles a and b, evaluated with a single metric. With
!  reconstruction, dvlos is the limited change in line of sight coordinate
!  velocity between the particles (zero = no reconstruction). The jump is
!  scaled by the fraction of the velocity jump that remains after
!  reconstruction, |dv*|/max(|dv|,|dv*|), which lies between 0 and 1. This
!  keeps the sign of the unreconstructed jump, so the shock heating stays
!  positive, and is bounded where dv -> 0. u0max limits U^0 of the
!  line of sight states (see get_u_los)
!+
!-----------------------------------------------------------------------------
pure real function get_du_los(gcov,projva,projvb,rhat,dvlos,u0max) result(du_los)
 use utils_gr, only:get_u_los
 real, intent(in) :: gcov(0:3,0:3),projva,projvb,rhat(3),dvlos,u0max
 real :: dv,dvstar,denom

 du_los = get_u_los(gcov,projva,rhat,u0max) - get_u_los(gcov,projvb,rhat,u0max)
 if (abs(dvlos) > 0.) then
    dv     = projva - projvb
    dvstar = dv - dvlos
    denom  = max(abs(dv),abs(dvstar))
    if (denom > 0.) then
       du_los = du_los*abs(dvstar)/denom
    else
       du_los = 0.
    endif
 endif

end function get_du_los

!-----------------------------------------------------------------------------
!+
!  Slope limiter used for velocity gradient reconstruction,
!  as described in Price & Laibe (2020), MNRAS 495, 3929-3934
!+
!-----------------------------------------------------------------------------
real function slope_limiter(sl,sr) result(s)
 real, intent(in) :: sl,sr
! integer, intent(in) :: ilimiter

 s = 0.

 ! Van Leer monotonised central (MC)
 if (sl*sr > 0.) s = sign(1.0,sl)*min(abs(0.5*(sl + sr)),2.*abs(sl),2.*abs(sr))

 ! Van Leer
 !if (sl*sr > 0.) s = 2.*sl*sr/(sl + sr)

 ! minmod
 !if (sl > 0. .and. sr > 0.) then
 !   s = min(abs(sl),abs(sr))
 !elseif (sl < 0. .and. sr < 0.) then
 !   s = -min(abs(sl),abs(sr))
 !endif

end function slope_limiter

!-----------------------------------------------------------------------------
!+
!  Slope limiter used for velocity gradient reconstruction,
!  as described in Price & Laibe (2020), MNRAS 495, 3929-3934
!+
!-----------------------------------------------------------------------------
real function slope_limiter_gr(sl,sr,ilimiter) result(s)
 real,    intent(in) :: sl,sr
 integer, intent(in) :: ilimiter

 s = 0.
 if (sl*sr > 0.) then
    if (ilimiter==2) then
       ! Van Leer monotonised central (MC)
       s = sign(1.0,sl)*min(abs(0.5*(sl + sr)),2.*abs(sl),2.*abs(sr))
    else
       ! Van Leer
       s = 2.*sl*sr/(sl + sr)
    endif
 endif

end function slope_limiter_gr

!-----------------------------------------------------------------------------
!+
!  Compute additional drag terms needed for the implicit scheme
!  As described in Loren-Anguilar & Bate (2015), MNRAS 454, 4114-4119
!+
!-----------------------------------------------------------------------------
subroutine get_drag_terms(tsijtmp,dt,sdrag1,sdrag2,fxi_drag,fyi_drag,fzi_drag,&
                          runix,runiy,runiz,fxyz_drag,projf_drag)
 real, intent(in)  :: tsijtmp,dt,fxi_drag,fyi_drag,fzi_drag,runix,runiy,runiz
 real, intent(in)  :: fxyz_drag(:)
 real, intent(out) :: sdrag1,sdrag2,projf_drag

 projf_drag = (fxi_drag - fxyz_drag(1))*runix + (fyi_drag - fxyz_drag(2))*runiy + (fzi_drag - fxyz_drag(3))*runiz

 if (dt > epsilon(0.)) then
    sdrag1 = (1. - exp(-dt/tsijtmp))/dt
    sdrag2 = ((dt+tsijtmp)*(1. - exp(-dt/tsijtmp)) - dt)/dt
 else
    sdrag1 = 1./tsijtmp
    sdrag2 = 0.
 endif
end subroutine get_drag_terms

!-----------------------------------------------------------------------
!+
!  the tasks each particle of an exported cell must be sent to: those with
!  particles within the kernel radius of either (force uses h_i and h_j),
!  a subset of the tasks found for the whole cell. Tasks that no particle
!  reaches are removed from remote_export
!+
!-----------------------------------------------------------------------
subroutine particle_targets(cell,remote_export,ptargets)
 use neighkdtree, only:get_particle_targets
 use kernel,      only:radkern
 type(cellforce), intent(in)    :: cell
 logical,         intent(inout) :: remote_export(:)
 logical,         intent(out)   :: ptargets(:,:)
 integer :: np

 np = cell%npcell

 ! a fraction more than the kernel radius, so that rounding can never drop a neighbour
 call get_particle_targets(np,cell%xpartvec(ixi:izi,1:np),radkern*cell%xpartvec(ihi,1:np)*(1. + 1.e-6),&
                           .true.,remote_export,ptargets)

end subroutine particle_targets

!-----------------------------------------------------------------------
!+
!  send a cell to each task with leaves that the dual tree walk paired
!  with it (listed in remote_leaves), with the owner's local index of
!  each leaf, in messages of at most maxcellleaves leaves
!+
!-----------------------------------------------------------------------
subroutine send_cell_with_leaves(cell,stack,counters)
 use io,          only:nprocs
 use neighkdtree, only:remote_leaves,nremote_leaves
 use mpikdtree,   only:remote_leaf_owner,remote_local_index
 use mpiderivs,   only:send_cell
 type(cellforce),  intent(in)    :: cell
 type(stackforce), intent(inout) :: stack
 integer,          intent(inout) :: counters(:,:)
 logical :: target(nprocs)
 integer :: iproc,k,n,nleaves,leaves(maxcellleaves)

 ! for each task, its leaves met by the walk, sent with the cell in messages of at most
 ! maxcellleaves leaves
 do iproc = 0,nprocs-1
    target = .false.
    target(iproc+1) = .true.

    ! its leaves met by the walk
    nleaves = 0
    do k = 1,nremote_leaves
       n = remote_leaves(k)
       if (remote_leaf_owner(n) /= iproc + 1) cycle
       nleaves = nleaves + 1
       leaves(nleaves) = abs(remote_local_index(n))
       if (nleaves == maxcellleaves) then
          call send_cell(cell,target,stack,counters,leaves=leaves(1:nleaves))
          nleaves = 0
       endif
    enddo
    if (nleaves > 0) call send_cell(cell,target,stack,counters,leaves=leaves(1:nleaves))
 enddo

end subroutine send_cell_with_leaves

end module forces
