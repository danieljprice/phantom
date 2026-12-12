!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module densityforce
!
! This module is the "guts" of the code
!  Calculates density by iteration with smoothing length
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: boundary, dim, io, io_summary, kdtree, kernel, mpidens,
!   mpiderivs, mpikdtree, mpimemory, mpiutils, neighkdtree, options, part,
!   timestep, timing, viscosity
!
 use dim,     only:maxdvdx,maxp,maxrhosum,maxdustlarge,minpart
 use dim,     only:calculate_density,calculate_divcurlB
 use kdtree,  only:inodeparts,inoderange,im
 use kernel,  only:cnormk,wab0,gradh0,dphidh0,radkern2,cnormk_tilde,wab0_tilde,gradh0_tilde
 use mpidens, only:celldens,stackdens
 use timing,  only:getused,printused,print_time

 implicit none

 public :: densityiterate,get_neighbour_stats,get_density_at_pos

 !--indexing for xpartveci array
 integer, parameter :: &
       ixi  = 1, &
       iyi  = 2, &
       izi  = 3, &
       ivxi = 4, &
       ivyi = 5, &
       ivzi = 6, &
       ieni = 7, &
       ifxi = 8, &
       ifyi = 9, &
       ifzi = 10, &
       iBevolxi = 11, &
       iBevolyi = 12, &
       iBevolzi = 13, &
       ipsi = 14, &
       irhoi_xpart = 15, &
       iradxii = 16

 !--indexing for rhosum array
 integer, parameter :: &
       irhoi            = 1, &
       igradhi          = 2, &
       igradsofti       = 3, &
       idivvi           = 4, &
       idvxdxi          = 5, &
       idvxdyi          = 6, &
       idvxdzi          = 7, &
       idvydxi          = 8, &
       idvydyi          = 9, &
       idvydzi          = 10, &
       idvzdxi          = 11, &
       idvzdyi          = 12, &
       idvzdzi          = 13, &
       idaxdxi          = 14, &
       idaxdyi          = 15, &
       idaxdzi          = 16, &
       idaydxi          = 17, &
       idaydyi          = 18, &
       idaydzi          = 19, &
       idazdxi          = 20, &
       idazdyi          = 21, &
       idazdzi          = 22, &
       irxxi            = 23, &
       irxyi            = 24, &
       irxzi            = 25, &
       iryyi            = 26, &
       iryzi            = 27, &
       irzzi            = 28, &
       idivBi           = 29, &
       idBxdxi          = 30, &
       idBxdyi          = 31, &
       idBxdzi          = 32, &
       idBydxi          = 33, &
       idBydyi          = 34, &
       idBydzi          = 35, &
       idBzdxi          = 36, &
       idBzdyi          = 37, &
       idBzdzi          = 38, &
       irhodusti        = 39, &
       irhodustiend     = 39 + (maxdustlarge - 1), &
       iradfxi          = irhodustiend + 1, &
       iradfyi          = irhodustiend + 2, &
       iradfzi          = irhodustiend + 3, &
       ini              = iradfzi + 1, &
       igradhni         = iradfzi + 2, &
       idivvti          = iradfzi + 3, & ! sums with grad Wtilde (no mass) of idivvi:idBzdzi
       iradfxti         = idivvti + (idBzdzi - idivvi + 1), & ! and of the radiation flux
       iradfyti         = iradfxti + 1, &
       iradfzti         = iradfxti + 2, &
       itilde           = idivvti - idivvi  ! offset from a sum to its grad Wtilde copy

 !--kernel related parameters
 !real, parameter    :: cnormk = 1./pi, wab0 = 1., gradh0 = -3.*wab0, radkern2 = 4F.0
 integer, parameter :: isizecellcache = 1000
 integer, parameter :: isizeneighcache = 0
 integer, parameter :: maxdensits = 100

 !--statistics which can be queried later
 integer, private         :: maxneighact,minneighact,ncalls_neigh
 integer(kind=8), private :: nneightry,maxneightry,nneighact,ncalc
 integer(kind=8), private :: nptot = -1

 private

contains

!----------------------------------------------------------------
!+
!  this is the main routine for the whole code
!+
!----------------------------------------------------------------
subroutine densityiterate(icall,npart,nactive,xyzh,vxyzu,divcurlv,divcurlB,Bevol,stressmax,&
                          fxyzu,fext,alphaind,gradh,rad,radprop,dvdx,apr_level)
 use dim,         only:maxp,curlv,ndivcurlB,maxalpha,mhd_nonideal,nalpha,&
                     use_dust,fast_divcurlB,mpi,gr,use_apr
 use io,          only:iprint,fatal,iverbose,id,master,real4,warning,error,nprocs
 use neighkdtree, only:leaf_is_active,get_neighbour_list,get_hmaxcell,&
                     listneigh,get_cell_location,set_hmaxcell,&
                     active_leaves,nactive_leaves,ncellchunk
 use mpikdtree,   only:sync_hmax_mpi
 use part,        only:mhd,get_partinfo,iactive,&
                       iphase,igas,idust,iamgas,periodic,all_active,dustfrac
 use mpiutils,    only:reduceall_mpi,barrier_mpi,reduce_mpi,reduceall_mpi
 use mpimemory,   only:reserve_stack,swap_stacks,reset_stacks,write_cell,get_cell
 use mpimemory,   only:stack_remote  => dens_stack_1
 use mpimemory,   only:dens_pool,get_packed_cell,clear_pool
 use mpimemory,   only:stack_waiting => dens_stack_2
 use mpimemory,   only:stack_redo    => dens_stack_3
 use mpidens,     only:nrhosum_pack
 use mpiderivs,   only:send_cell,recv_cells,init_cell_exchange,record_send_wait,&
                       finish_cell_exchange,recv_while_wait,reset_cell_counters,cell_counters,&
                       ndens_calls,ndens_rounds,nimport_part,nimport_useful,nresend_part,nresend_conv
 use timestep,    only:rhomaxnow
 use viscosity,   only:irealvisc
 use io_summary,  only:summary_variable,iosumhup,iosumhdn
 use timing,      only:increment_timer,get_timings,itimer_dens_local,itimer_dens_remote,&
                       itimer_dens_lcomp,itimer_dens_rcomp,&
                       itimer_dens_lsend,itimer_dens_rsend

 integer,         intent(in)    :: icall,npart,nactive
 integer(kind=1), intent(in)    :: apr_level(:)
 real,            intent(inout) :: xyzh(:,:)
 real,            intent(in)    :: vxyzu(:,:),fxyzu(:,:),fext(:,:)
 real,            intent(in)    :: Bevol(:,:)
 real(kind=4),    intent(out)   :: divcurlv(:,:)
 real(kind=4),    intent(out)   :: divcurlB(:,:)
 real(kind=4),    intent(out)   :: alphaind(:,:)
 real(kind=4),    intent(inout) :: gradh(:,:)  ! requires in for icall = 3
 real,            intent(out)   :: stressmax
 real,            intent(in)    :: rad(:,:)
 real,            intent(inout) :: radprop(:,:)
 real(kind=4),    intent(out)   :: dvdx(:,:)

 real,   save :: xyzcache(5,isizecellcache)
!$omp threadprivate(xyzcache)

 integer :: i,icell,ia
 integer :: nneigh,np
 integer :: nwarnup,nwarndown,nwarnroundoff

 logical :: getdv,realviscosity,getdB,converged

 real    :: rhomax

 logical                   :: redo_neighbours

 type(celldens)            :: cell

 integer                   :: n_remote_its,nlocal,nconv
 real                      :: ntotal
 logical                   :: remote_export(nprocs),do_export
 logical                   :: ptargets(minpart,nprocs) ! tasks each particle of a cell is sent to
 logical                   :: converged_part(minpart)
 logical                   :: iterations_finished
 logical                   :: exchange ! whether cells are exchanged with other MPI tasks

 real(kind=4)              :: t1,t2,tcpu1,tcpu2
 real(kind=4)              :: tc1,tcpuc1,tc2,tcpuc2 ! start and end of the compute loops

 !--the cell exchange is only needed with more than one MPI task
 exchange = mpi .and. nprocs > 1
 if (exchange) then
    call reset_stacks
    call reset_cell_counters(cell_counters)
 endif

 if (iverbose >= 3 .and. id==master) &
    write(iprint,*) ' cell cache =',isizecellcache,' neigh cache = ',isizeneighcache,' icall = ',icall

 if (icall==0 .or. icall==1) then
    call reset_neighbour_stats(nneightry,nneighact,maxneightry,maxneighact,minneighact,ncalc,ncalls_neigh)
    nwarnup       = 0
    nwarndown     = 0
    nwarnroundoff = 0
    np = 0
 endif

 !
 ! flag for whether or not we need to calculate velocity derivatives
 ! whilst doing the density iterations (needed for viscosity switches
 ! and for physical viscosity)
 !
 realviscosity = (irealvisc > 0)
 getdv = ((maxalpha==maxp .or. curlv) .and. (icall <= 1 .or. icall==3)) .or. &
         (maxdvdx==maxp .and. (use_dust .or. realviscosity .or. gr))
 getdB = (mhd .and. (ndivcurlB >= 4 .or. mhd_nonideal))

 if ( all_active ) stressmax  = 0.   ! condition is required for independent timestepping

 ! Flag for what to calculate.  To accurately calculate divcurlB, density calculation must be
 ! done first.  If calculating them sequentially, then only calculate the relevant parts for
 ! each calculation.
 ! Both logicals are .true. if fast_divcurlB = .true. set in config.F90
 if (.not. fast_divcurlB) then
    if (icall==3) then
       calculate_density  = .false.
       calculate_divcurlB = .true.
    else
       calculate_density  = .true.
       calculate_divcurlB = .false.
    endif
 endif

 ! initial guess for rho from h, but keep the summed density on the divcurlB-only pass
 if (calculate_density) call init_rho_from_h(npart,xyzh,apr_level)

 ! number of cells that only have neighbours on this MPI task
 nlocal = 0

 rhomax = 0.0
 ! density sums returned from other tasks: the grad Wtilde copies only with unequal masses
 nrhosum_pack = merge(maxrhosum,igradhni,use_wtot_sums())
!$omp parallel default(none) &
!$omp shared(icall) &
!$omp shared(leaf_is_active,active_leaves,nactive_leaves) &
!$omp shared(xyzh) &
!$omp shared(vxyzu) &
!$omp shared(fxyzu) &
!$omp shared(fext) &
!$omp shared(gradh) &
!$omp shared(iphase) &
!$omp shared(apr_level) &
!$omp shared(Bevol) &
!$omp shared(divcurlv) &
!$omp shared(divcurlB) &
!$omp shared(alphaind) &
!$omp shared(dustfrac) &
!$omp shared(dvdx) &
!$omp shared(id) &
!$omp shared(nprocs) &
!$omp shared(getdB) &
!$omp shared(getdv) &
!$omp shared(realviscosity) &
!$omp shared(iverbose) &
!$omp shared(iprint) &
!$omp shared(rad,radprop) &
!$omp shared(calculate_density) &
!$omp shared(stack_remote,dens_pool) &
!$omp shared(stack_waiting) &
!$omp shared(stack_redo) &
!$omp shared(iterations_finished) &
!$omp shared(n_remote_its) &
!$omp shared(t1) &
!$omp shared(t2) &
!$omp shared(tcpu1) &
!$omp shared(tcpu2) &
!$omp shared(tc1,tcpuc1,tc2,tcpuc2) &
!$omp shared(cell_counters,exchange,nimport_part,nimport_useful,nresend_part,nresend_conv) &
!$omp reduction(+:nlocal) &
!$omp private(do_export) &
!$omp private(ntotal) &
!$omp private(remote_export,ptargets) &
!$omp private(nneigh) &
!$omp private(cell) &
!$omp private(converged,nconv,converged_part) &
!$omp private(redo_neighbours) &
!$omp reduction(+:ncalc) &
!$omp reduction(+:np) &
!$omp reduction(max:maxneighact) &
!$omp reduction(min:minneighact) &
!$omp reduction(max:maxneightry) &
!$omp reduction(+:nneighact) &
!$omp reduction(+:nneightry) &
!$omp reduction(+:ncalls_neigh) &
!$omp reduction(+:stressmax) &
!$omp reduction(max:rhomax) &
!$omp private(i,icell,ia)

 if (exchange) call init_cell_exchange(stack_remote)

 !$omp single
 call get_timings(t1,tcpu1)
 !$omp end single

 !$omp do schedule(dynamic,ncellchunk)
 over_cells: do ia=1,nactive_leaves
    icell = active_leaves(ia)

    !--skip empty cells AND inactive cells
    if (leaf_is_active(icell) <= 0) cycle over_cells

    !--get the neighbour list and fill the cell cache
    call get_neighbour_list(icell,listneigh,nneigh,xyzh,xyzcache,isizecellcache,getj=.false., &
                           remote_export=remote_export,cache_h1=.false.)
    do_export = any(remote_export)
    cell%icell  = icell
    cell%owner  = id
    cell%nits   = 0
    cell%nneigh = 0

    call start_cell(cell,iphase,xyzh,vxyzu,fxyzu,fext,Bevol,rad,apr_level)
    call get_cell_location(icell,cell%xpos,cell%xsizei,cell%rcuti)
    call get_hmaxcell(icell,cell%hmax)

    !--send each task only the particles that have neighbours there
    if (do_export) then
       call particle_targets(cell,remote_export,ptargets)
       do_export = any(remote_export)
    endif

    if (exchange) then
       call recv_cells(stack_remote,cell_counters)
       if (do_export) then
          call reserve_stack(stack_waiting,cell%waiting_index)  ! make a reservation on the stack
          call send_cell(cell,remote_export,stack_remote,cell_counters,ptargets)  ! send the cell to remote
       endif
    endif

    call compute_cell(cell,listneigh,nneigh,getdv,getdB,Bevol,xyzh,vxyzu,fxyzu,fext,xyzcache,rad,apr_level)
    if (do_export) then
       call write_cell(stack_waiting,cell)
    else
       converged = (.not. calculate_density)
       converged_part(1:cell%npcell) = .false.
       local_its: do while (.not. converged)
          call finish_cell(cell,converged,converged_part=converged_part)
          call compute_hmax(cell,redo_neighbours)
          if (icall == 0) converged = .true.
          if (.not. converged) then
             if (redo_neighbours) then
                call set_hmaxcell(cell%icell,cell%hmax)
                call get_neighbour_list(-1,listneigh,nneigh,xyzh,xyzcache,isizecellcache,getj=.false., &
                                      cell_xpos=cell%xpos,cell_xsizei=cell%xsizei,cell_rcuti=cell%rcuti, &
                                      remote_export=remote_export,cache_h1=.false.)

                if (any(remote_export)) call particle_targets(cell,remote_export,ptargets)
                if (any(remote_export)) then
                   do_export = .true.
                   call reserve_stack(stack_waiting,cell%waiting_index)
                   call send_cell(cell,remote_export,stack_remote,cell_counters,ptargets)  ! send to remote
                endif
                ncalls_neigh = ncalls_neigh + 1
             endif

             if (do_export) then
                call compute_cell(cell,listneigh,nneigh,getdv,getdB,Bevol,xyzh,vxyzu,fxyzu,fext,xyzcache,rad,apr_level)
                call write_cell(stack_waiting,cell)
                exit local_its
             else
                call compute_cell(cell,listneigh,nneigh,getdv,getdB,Bevol,xyzh,vxyzu,fxyzu,fext,xyzcache,rad,apr_level,&
                                  converged_part=converged_part)
             endif

          endif
       enddo local_its
       if (.not. do_export) then
          call store_results(icall,cell,getdv,getdB,realviscosity,stressmax,xyzh,gradh,divcurlv, &
               divcurlB,alphaind,dvdx,vxyzu,&
               dustfrac,rhomax,nneightry,nneighact,maxneightry,maxneighact,minneighact,np,ncalc,radprop)
          nlocal = nlocal + 1
       endif
    endif
 enddo over_cells
 !$omp enddo
 !$omp single
 call get_timings(tc2,tcpuc2)
 if (exchange) then
    call increment_timer(itimer_dens_lcomp,tc2-t1,tcpuc2-tcpu1)
    call record_send_wait(itimer_dens_lsend)
 endif
 !$omp end single

 if (exchange) then
    call recv_while_wait(stack_remote,cell_counters)
 endif

 !$omp single
 call get_timings(t2,tcpu2)
 call increment_timer(itimer_dens_local,t2-t1,tcpu2-tcpu1)
 call get_timings(t1,tcpu1)

 if (iverbose>=6) then
    ntotal = real(nlocal) + real(stack_waiting%n)
    if (ntotal > 0) then
       write(iprint,*) id,'domain decomposition efficiency: local cells / ncells = ',real(nlocal)/ntotal
    else
       write(iprint,*) id,'domain decomposition efficiency: local cells / ncells = 0'
    endif
 endif

 n_remote_its = 0
 iterations_finished = .false.
 if (.not.exchange) iterations_finished = .true.
 !$omp end single
 !$omp barrier

 remote_its: do while(.not. iterations_finished)

    !$omp single
    n_remote_its = n_remote_its + 1
    !$omp end single
    call reset_cell_counters(cell_counters)
    !$omp barrier

    igot_remote: if (dens_pool%n > 0) then
       !$omp single
       call get_timings(tc1,tcpuc1)
       !$omp end single
       !$omp do schedule(dynamic,ncellchunk)
       over_remote: do i = 1,dens_pool%n
          call get_packed_cell(dens_pool,i,cell)

          ! icell is unused (-1 here)
          call get_neighbour_list(-1,listneigh,nneigh,xyzh,xyzcache,isizecellcache,getj=.false., &
                                  cell_xpos=cell%xpos,cell_xsizei=cell%xsizei,cell_rcuti=cell%rcuti, &
                                  cache_h1=.false.)

          call compute_cell(cell,listneigh,nneigh,getdv,getdB,Bevol,xyzh,vxyzu,fxyzu,fext,xyzcache,rad,apr_level)
          !$omp atomic
          nimport_part = nimport_part + cell%npcell
          !$omp atomic
          nimport_useful = nimport_useful + count(cell%nneigh(1:cell%npcell) > 0)
          remote_export = .false.
          remote_export(cell%owner+1) = .true. ! use remote_export array to send back to the owner

          call send_cell(cell,remote_export,stack_waiting,cell_counters) ! send the cell back to owner
       enddo over_remote
       !$omp enddo
       !$omp single
       call get_timings(tc2,tcpuc2)
       call increment_timer(itimer_dens_rcomp,tc2-tc1,tcpuc2-tcpuc1)
       call record_send_wait(itimer_dens_rsend)
       !$omp end single

       !$omp single
       call clear_pool(dens_pool,release=.false.)
       !$omp end single

    endif igot_remote

    if (exchange) call recv_while_wait(stack_waiting,cell_counters)
    call reset_cell_counters(cell_counters)
    !$omp barrier

    iam_waiting: if (exchange .and. stack_waiting%n > 0) then
       !$omp do schedule(dynamic,ncellchunk)
       over_waiting: do i = 1, stack_waiting%n
          cell = get_cell(stack_waiting,i)

          if (calculate_density) then
             call finish_cell(cell,converged,nconv)
             call compute_hmax(cell,redo_neighbours)
             if (icall == 0) converged = .true.  ! one pass only, as for local cells
          else
             converged = .true.
          endif

          ! check for incoming cells (if converged, this may not be checked until enxt cell)
          call recv_cells(stack_remote,cell_counters)

          if (.not. converged) then
             call set_hmaxcell(cell%icell,cell%hmax)
             call get_neighbour_list(-1,listneigh,nneigh,xyzh,xyzcache,isizecellcache,getj=.false., &
                                    cell_xpos=cell%xpos,cell_xsizei=cell%xsizei,cell_rcuti=cell%rcuti, &
                                    remote_export=remote_export,cache_h1=.false.)
             if (any(remote_export)) call particle_targets(cell,remote_export,ptargets)

             call reserve_stack(stack_redo,cell%waiting_index)
             call send_cell(cell,remote_export,stack_remote,cell_counters,ptargets) ! send the cell to remote
             !$omp atomic
             nresend_part = nresend_part + cell%npcell
             !$omp atomic
             nresend_conv = nresend_conv + nconv

             call compute_cell(cell,listneigh,nneigh,getdv,getdB,Bevol,xyzh,vxyzu,fxyzu,fext,xyzcache,rad,apr_level)
             call write_cell(stack_redo,cell)
          else
             call store_results(icall,cell,getdv,getdB,realviscosity,stressmax,xyzh,gradh,divcurlv, &
                  divcurlB,alphaind,dvdx,vxyzu, &
                  dustfrac,rhomax,nneightry,nneighact,maxneightry,maxneighact,minneighact,np,ncalc,radprop)
          endif

       enddo over_waiting
       !$omp enddo

       !$omp single
       stack_waiting%n = 0
       !$omp end single

    endif iam_waiting

    if (exchange) call recv_while_wait(stack_remote,cell_counters)

    !$omp single
    if (reduceall_mpi('max',stack_redo%n) > 0) then
       call swap_stacks(stack_waiting, stack_redo)
    else
       iterations_finished = .true.
    endif
    stack_redo%n = 0
    !$omp end single
    !$omp barrier

 enddo remote_its

 !$omp single
 call get_timings(t2,tcpu2)
 call increment_timer(itimer_dens_remote,t2-t1,tcpu2-tcpu1)
 !$omp end single

 if (exchange) call finish_cell_exchange(stack_remote)

 !$omp end parallel

 if (exchange) then
    ndens_calls  = ndens_calls + 1
    ndens_rounds = ndens_rounds + n_remote_its
 endif

 if (exchange) call sync_hmax_mpi

 if (calculate_density) then
    !--reduce values
    if (realviscosity .and. maxdvdx==maxp) then
       stressmax = reduceall_mpi('max',stressmax)
    endif
    rhomax    = reduceall_mpi('max',rhomax)
    rhomaxnow = rhomax

    if (realviscosity .and. maxdvdx==maxp .and. stressmax > 0. .and. iverbose > 0 .and. id==master) then
       call warning('force','applying negative stress correction',var='max',val=-stressmax)
    endif
    !
    !--warnings
    !
    if (icall==1) then
       if (nwarnup   > 0) call summary_variable('hupdn',iosumhup,0,real(nwarnup  ))
       if (nwarndown > 0) call summary_variable('hupdn',iosumhdn,0,real(nwarndown))
       if (iverbose  >=1) call reduce_and_print_warnings(nwarnup,nwarndown,nwarnroundoff)
    endif
    !
    !--diagnostics
    !
    if (icall==0 .or. icall==1) call reduce_and_print_neighbour_stats(np)
 endif

end subroutine densityiterate

!----------------------------------------------------------------
!+
!  set the stored density from the smoothing length
!
!  the density sums read rho for both the particle and its neighbours
!  when forming the B field and radiation difference operators, so the
!  array must already hold a sensible estimate on the first pass,
!  otherwise these terms are evaluated with meaningless densities.
!
!  For equal masses rho = m (hfact/h)^3 is exact, so it is always reset.
!  With APR neighbouring masses differ and this is not the density, so
!  only particles whose density has not yet been computed (rho <= 0)
!  are set; the others keep the density from the previous calculation
!+
!----------------------------------------------------------------
subroutine init_rho_from_h(npart,xyzh,apr_level)
 use dim,  only:maxp,use_apr
 use part, only:rho,hfact,iphase,maxphase,massoftype,&
                aprmassoftype,igas,npartoftype,get_ntypes
 integer,         intent(in) :: npart
 real,            intent(in) :: xyzh(:,:)
 integer(kind=1), intent(in) :: apr_level(:)
 integer :: i,itype,ntypes
 real    :: hi,pmassi,tiny_h,hf_on_h

 tiny_h = tiny(tiny_h)
 ntypes = get_ntypes(npartoftype)

 if (.not. use_apr .and. ntypes == 1 .and. npartoftype(igas) > 0) then
    pmassi = massoftype(igas)
    !$omp parallel do default(none) schedule(static) &
    !$omp shared(npart,xyzh,rho,pmassi,hfact,tiny_h) &
    !$omp private(i,hi,hf_on_h)
    do i = 1,npart
       hi = xyzh(4,i)
       if (hi >= tiny_h) then
          hf_on_h = hfact/hi
          rho(i)  = pmassi*hf_on_h*hf_on_h*hf_on_h
       endif
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(none) schedule(static) &
    !$omp shared(npart,xyzh,rho,iphase,apr_level,maxp,maxphase,massoftype,aprmassoftype,hfact,tiny_h) &
    !$omp private(i,itype,hi,pmassi,hf_on_h)
    do i = 1,npart
       hi = xyzh(4,i)
       if (hi < tiny_h) cycle
       if (use_apr .and. rho(i) > 0.) cycle
       if (maxphase==maxp) then
          itype = abs(int(iphase(i)))
       else
          itype = igas
       endif
       if (use_apr) then
          pmassi = aprmassoftype(itype,apr_level(i))
       else
          pmassi = massoftype(itype)
       endif
       hf_on_h = hfact/hi
       rho(i)  = pmassi*hf_on_h*hf_on_h*hf_on_h
    enddo
    !$omp end parallel do
 endif

end subroutine init_rho_from_h

!----------------------------------------------------------------
!+
!  Internal subroutine that computes the contribution to
!  the density sums from a list of neighbours
!
!  MAKE SURE THIS ROUTINE IS INLINED BY THE COMPILER
!+
!----------------------------------------------------------------
pure subroutine get_density_sums(i,xpartveci,hi,hi1,hi21,iamtypei,iamgasi,iamdusti,apri,&
                                 listneigh,nneigh,nneighi,xc,yc,zc,xyzcache,rhosum,&
                                 ifilledcellcache,use_attr_cache,full_rhosum,nrhosum_copy,&
                                 vcache,fcache,icache,attr_cached,getdv,getdB,&
                                 realviscosity,vxyzu,Bevol,fxyzu,fext,ignoreself,rad,apr_level)
 use boundary,    only:dxbound,dybound,dzbound
 use kernel,      only:get_kernel,get_kernel_grav1,get_kernel_tilde
 use part,        only:iphase,iamdust,maxphase,ibasetype,igas,idust,rho
 use part,        only:massoftype,iradxi,aprmassoftype,agr
 use dim,         only:gravity,periodic,maxp,nalpha,use_dust,do_radiation,use_apr,maxpsph,curlv,gr
 use options,     only:implicit_radiation,two_kernel
 use neighkdtree, only:nneighblock
 integer,         intent(in)    :: i
 real,            intent(in)    :: xpartveci(:)
 real(kind=8),    intent(in)    :: hi,hi1,hi21
 integer,         intent(in)    :: iamtypei,apri
 logical,         intent(in)    :: iamgasi,iamdusti
 integer,         intent(in)    :: listneigh(:)
 integer(kind=1), intent(in)    :: apr_level(:)
 integer,         intent(in)    :: nneigh,nrhosum_copy
 integer,         intent(out)   :: nneighi
 real,            intent(in)    :: xc(:),yc(:),zc(:)
 real,            intent(in)    :: xyzcache(5,isizecellcache)
 real,            intent(out)   :: rhosum(:)
 logical,         intent(in)    :: ifilledcellcache,use_attr_cache,full_rhosum
 real,            intent(inout) :: vcache(3,nneighblock),fcache(3,nneighblock)
 integer(kind=1), intent(inout) :: icache(nneighblock)
 logical,         intent(inout) :: attr_cached(nneighblock)
 logical,         intent(in)    :: getdv,realviscosity
 logical,         intent(in)    :: getdB
 real,            intent(in)    :: vxyzu(:,:),fxyzu(:,:),fext(:,:)
 real,            intent(in)    :: Bevol(:,:)
 logical,         intent(in)    :: ignoreself
 real,            intent(in)    :: rad(:,:)
 integer, parameter          :: ntile = 64
 integer                     :: iamtypej
 integer                     :: j,n,k,k1,k2,t,nt,m,ns,iloc,nhit
 integer                     :: hit_n(nneighblock+1)
 real                        :: r2_buf(nneighblock)
 real                        :: t_r(ntile),t_q(ntile),t_w(ntile),t_grk(ntile),t_dphi(ntile)
 real                        :: t_wt(ntile),t_grkt(ntile),t_q2(ntile)
 integer                     :: t_n(ntile),t_j(ntile)
 real                        :: t_dx(ntile),t_dy(ntile),t_dz(ntile)
 real                        :: t_rx(ntile),t_ry(ntile),t_rz(ntile)
 real                        :: t_dvx(ntile),t_dvy(ntile),t_dvz(ntile)
 real                        :: t_dax(ntile),t_day(ntile),t_daz(ntile)
 real                        :: xi,yi,zi,vxi,vyi,vzi,fxi,fyi,fzi,eps_r
 real                        :: dx,dy,dz,runix,runiy,runiz
 real                        :: rij,rij1,qi,rij1grkern,fac_m
 real                        :: wabi,grkerni,dwdhi,dphidhi
 real                        :: wtilde,grkern_tilde,dwdhi_n
 real                        :: dvx,dvy,dvz,dax,day,daz
 real                        :: projdB,dBx,dBy,dBz,fxj,fyj,fzj
 real                        :: rhoi,rhoj,pmassj
 real                        :: dradenij,runix_t,runiy_t,runiz_t
 real                        :: s_rho,s_gradh,s_gradsoft,s_n,s_gradhn,s_divv
 real                        :: s_dvxdx,s_dvxdy,s_dvxdz
 real                        :: s_dvydx,s_dvydy,s_dvydz
 real                        :: s_dvzdx,s_dvzdy,s_dvzdz
 real                        :: s_daxdx,s_daxdy,s_daxdz
 real                        :: s_daydx,s_daydy,s_daydz
 real                        :: s_dazdx,s_dazdy,s_dazdz
 real                        :: s_rxx,s_rxy,s_rxz,s_ryy,s_ryz,s_rzz
 logical                     :: same_type,gas_gas,iamdustj
 logical                     :: wtot,need_gradv,do_derivs

 ! with unequal masses the derivatives need the extra sums over grad Wtilde
 wtot = use_wtot_sums()
 if (full_rhosum) rhosum(idivBi:nrhosum_copy) = 0.
 if (ignoreself) then
    nneighi = 1   ! self
 else
    nneighi = 0
 endif

 ! scalar accumulators for hydro sums
 s_rho      = 0.
 s_gradh    = 0.
 s_gradsoft = 0.
 s_n        = 0.
 s_gradhn   = 0.
 s_divv     = 0.
 s_dvxdx    = 0.; s_dvxdy = 0.; s_dvxdz = 0.
 s_dvydx    = 0.; s_dvydy = 0.; s_dvydz = 0.
 s_dvzdx    = 0.; s_dvzdy = 0.; s_dvzdz = 0.
 s_daxdx    = 0.; s_daxdy = 0.; s_daxdz = 0.
 s_daydx    = 0.; s_daydy = 0.; s_daydz = 0.
 s_dazdx    = 0.; s_dazdy = 0.; s_dazdz = 0.
 s_rxx      = 0.; s_rxy   = 0.; s_rxz   = 0.
 s_ryy      = 0.; s_ryz   = 0.; s_rzz   = 0.

 ! defaults for type determination
 same_type  = .true.
 gas_gas    = .true.
 iamdustj   = .false.
 iamtypej   = iamtypei
 need_gradv = (maxdvdx > 0 .or. curlv .or. nalpha > 1)
 do_derivs  = ((getdv .or. getdB .or. do_radiation) .and. calculate_divcurlB)

 dphidhi  = 0.
 dvx      = 0.; dvy = 0.; dvz = 0.
 dax      = 0.; day = 0.; daz = 0.
 dBx      = 0.; dBy = 0.; dBz = 0.
 dradenij = 0.
 eps_r    = epsilon(rij)

 xi  = xpartveci(ixi)
 yi  = xpartveci(iyi)
 zi  = xpartveci(izi)
 vxi = xpartveci(ivxi)
 vyi = xpartveci(ivyi)
 vzi = xpartveci(ivzi)
 if (nalpha > 1) then
    fxi = xpartveci(ifxi)
    fyi = xpartveci(ifyi)
    fzi = xpartveci(ifzi)
 else
    fxi = 0.; fyi = 0.; fzi = 0.
 endif

 ! Pass 1: branchless unit-stride distance squared (single store per trial neighbour)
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

 ! Branchless hit compaction: zero branch mispredictions on q2i < radkern2
 nhit = 0
 do n = 1,nneigh
    hit_n(nhit+1) = n
    nhit = nhit + merge(1,0,real(r2_buf(n)*hi21) < radkern2)
 enddo

 ! Pass 2: tiled kernel evaluation (no accumulators live across call) + call-free SIMD accumulation
 over_tiles: do k1 = 1,nhit,ntile
    k2 = min(k1+ntile-1,nhit)
    nt = 0
    do k = k1,k2
       n = hit_n(k)
       j = listneigh(n)
       if (ignoreself .and. j==i) cycle
       if (j > maxpsph) cycle
       nt = nt + 1
       t_n(nt)  = n
       t_j(nt)  = j
       t_r(nt)  = r2_buf(n)
       t_q2(nt) = real(r2_buf(n)*hi21)
    enddo
    if (nt == 0) cycle over_tiles

    do t = 1,nt
       t_r(t) = sqrt(t_r(t))
    enddo

    if (gravity) then
       do t = 1,nt
          qi     = real(t_r(t)*hi1)
          t_q(t) = qi
          call get_kernel_grav1(t_q2(t),qi,t_w(t),t_grk(t),t_dphi(t))
       enddo
    else
       do t = 1,nt
          qi     = real(t_r(t)*hi1)
          t_q(t) = qi
          call get_kernel(t_q2(t),qi,t_w(t),t_grk(t))
       enddo
    endif

    if (two_kernel) then
       do t = 1,nt
          call get_kernel_tilde(t_q2(t),t_q(t),t_wt(t),t_grkt(t))
       enddo
    endif

    ! Type filter, lazy attribute cache gather, scalar density sums, and compact derivative packing
    ns = 0
    do t = 1,nt
       n = t_n(t)
       j = t_j(t)

       if (use_attr_cache) then
          if (.not. attr_cached(n)) then
             vcache(1,n) = vxyzu(1,j)
             vcache(2,n) = vxyzu(2,j)
             vcache(3,n) = vxyzu(3,j)
             if (nalpha > 1) then
                if (gr) then
                   fcache(1,n) = agr(1,j)
                   fcache(2,n) = agr(2,j)
                   fcache(3,n) = agr(3,j)
                else
                   fcache(1,n) = fxyzu(1,j) + fext(1,j)
                   fcache(2,n) = fxyzu(2,j) + fext(2,j)
                   fcache(3,n) = fxyzu(3,j) + fext(3,j)
                endif
             endif
             if (maxphase==maxp) icache(n) = abs(iphase(j))
             attr_cached(n) = .true.
          endif
       endif

       if (maxphase==maxp) then
          if (use_attr_cache) then
             iamtypej = int(icache(n))
          else
             iamtypej = abs(int(iphase(j)))
          endif
          if (iamtypej == iamtypei) then
             same_type = .true.
             gas_gas   = iamgasi
             iamdustj  = .false.
          else
             iamdustj  = (use_dust .and. iamdust(iphase(j)))
             same_type = (ibasetype(iamtypej) == iamtypei)
             gas_gas   = (iamgasi .and. same_type)
          endif
       endif

       if (ifilledcellcache .and. n <= isizecellcache) then
          pmassj = xyzcache(im,n)
       elseif (use_apr) then
          pmassj = aprmassoftype(iamtypej,apr_level(j))
       else
          pmassj = massoftype(iamtypej)
       endif

       wabi    = t_w(t)
       grkerni = t_grk(t)
       qi      = t_q(t)

       if (same_type) then
          dwdhi   = (-qi*grkerni - 3.*wabi)
          s_rho   = s_rho + wabi*pmassj
          s_gradh = s_gradh + dwdhi*pmassj
          if (two_kernel) then
             wtilde       = t_wt(t)
             grkern_tilde = t_grkt(t)
             dwdhi_n      = (-qi*grkern_tilde - 3.*wtilde)
             s_n          = s_n + wtilde
             s_gradhn     = s_gradhn + dwdhi_n
          else
             wtilde       = wabi
             grkern_tilde = grkerni
             s_n          = s_n + wabi
             s_gradhn     = s_gradhn + dwdhi
          endif
          if (gravity) then
             dphidhi    = t_dphi(t)
             s_gradsoft = s_gradsoft + dphidhi*pmassj
          endif
          nneighi = nneighi + 1

          if (do_derivs) then
             dx = xi - xc(n)
             dy = yi - yc(n)
             dz = zi - zc(n)
             if (periodic) then
                if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*sign(1.0,dx)
                if (abs(dy) > 0.5*dybound) dy = dy - dybound*sign(1.0,dy)
                if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*sign(1.0,dz)
             endif
             rij        = t_r(t)
             rij1       = 1./(rij + eps_r)
             rij1grkern = rij1*grkerni
             fac_m      = rij1grkern*pmassj
             runix      = dx*fac_m
             runiy      = dy*fac_m
             runiz      = dz*fac_m

             if (getdv) then
                ns = ns + 1
                t_dx(ns) = dx
                t_dy(ns) = dy
                t_dz(ns) = dz
                t_rx(ns) = runix
                t_ry(ns) = runiy
                t_rz(ns) = runiz
                if (use_attr_cache) then
                   dvx = vxi - vcache(1,n)
                   dvy = vyi - vcache(2,n)
                   dvz = vzi - vcache(3,n)
                else
                   dvx = vxi - vxyzu(1,j)
                   dvy = vyi - vxyzu(2,j)
                   dvz = vzi - vxyzu(3,j)
                endif
                t_dvx(ns) = dvx
                t_dvy(ns) = dvy
                t_dvz(ns) = dvz
                if (need_gradv .and. nalpha > 1 .and. gas_gas) then
                   if (use_attr_cache) then
                      dax = fxi - fcache(1,n)
                      day = fyi - fcache(2,n)
                      daz = fzi - fcache(3,n)
                   else
                      if (gr) then
                         fxj = agr(1,j)
                         fyj = agr(2,j)
                         fzj = agr(3,j)
                      else
                         fxj = fxyzu(1,j) + fext(1,j)
                         fyj = fxyzu(2,j) + fext(2,j)
                         fzj = fxyzu(3,j) + fext(3,j)
                      endif
                      dax = fxi - fxj
                      day = fyi - fyj
                      daz = fzi - fzj
                   endif
                   t_dax(ns) = dax
                   t_day(ns) = day
                   t_daz(ns) = daz
                endif
             endif

             if (getdB .and. gas_gas) then
                rhoi = xpartveci(irhoi_xpart)
                rhoj = rho(j)
                dBx = xpartveci(iBevolxi)*rhoi - Bevol(1,j)*rhoj
                dBy = xpartveci(iBevolyi)*rhoi - Bevol(2,j)*rhoj
                dBz = xpartveci(iBevolzi)*rhoi - Bevol(3,j)*rhoj
                projdB = dBx*runix + dBy*runiy + dBz*runiz
                rhosum(idivBi)  = rhosum(idivBi) + projdB
                rhosum(idBxdxi) = rhosum(idBxdxi) + dBx*runix
                rhosum(idBxdyi) = rhosum(idBxdyi) + dBx*runiy
                rhosum(idBxdzi) = rhosum(idBxdzi) + dBx*runiz
                rhosum(idBydxi) = rhosum(idBydxi) + dBy*runix
                rhosum(idBydyi) = rhosum(idBydyi) + dBy*runiy
                rhosum(idBydzi) = rhosum(idBydzi) + dBy*runiz
                rhosum(idBzdxi) = rhosum(idBzdxi) + dBz*runix
                rhosum(idBzdyi) = rhosum(idBzdyi) + dBz*runiy
                rhosum(idBzdzi) = rhosum(idBzdzi) + dBz*runiz
             endif

             if (do_radiation .and. gas_gas .and. .not. implicit_radiation) then
                rhoi = xpartveci(irhoi_xpart)
                rhoj = rho(j)
                dradenij = rad(iradxi,j)*rhoj - xpartveci(iradxii)*rhoi
                rhosum(iradfxi) = rhosum(iradfxi) + dradenij*runix
                rhosum(iradfyi) = rhosum(iradfyi) + dradenij*runiy
                rhosum(iradfzi) = rhosum(iradfzi) + dradenij*runiz
             endif

             if (wtot) then
                runix_t = dx*rij1*grkern_tilde
                runiy_t = dy*rij1*grkern_tilde
                runiz_t = dz*rij1*grkern_tilde
                if (getdv) then
                   rhosum(idivvi+itilde) = rhosum(idivvi+itilde) + dvx*runix_t + dvy*runiy_t + dvz*runiz_t
                   if (need_gradv) then
                      call add_grad_tilde(rhosum,idvxdxi,dvx,runix_t,runiy_t,runiz_t)
                      call add_grad_tilde(rhosum,idvydxi,dvy,runix_t,runiy_t,runiz_t)
                      call add_grad_tilde(rhosum,idvzdxi,dvz,runix_t,runiy_t,runiz_t)
                      if (nalpha > 1 .and. gas_gas) then
                         call add_grad_tilde(rhosum,idaxdxi,dax,runix_t,runiy_t,runiz_t)
                         call add_grad_tilde(rhosum,idaydxi,day,runix_t,runiy_t,runiz_t)
                         call add_grad_tilde(rhosum,idazdxi,daz,runix_t,runiy_t,runiz_t)
                      endif
                      rhosum(irxxi+itilde) = rhosum(irxxi+itilde) - dx*runix_t
                      rhosum(irxyi+itilde) = rhosum(irxyi+itilde) - dx*runiy_t
                      rhosum(irxzi+itilde) = rhosum(irxzi+itilde) - dx*runiz_t
                      rhosum(iryyi+itilde) = rhosum(iryyi+itilde) - dy*runiy_t
                      rhosum(iryzi+itilde) = rhosum(iryzi+itilde) - dy*runiz_t
                      rhosum(irzzi+itilde) = rhosum(irzzi+itilde) - dz*runiz_t
                   endif
                endif
                if (getdB .and. gas_gas) then
                   rhosum(idivBi+itilde) = rhosum(idivBi+itilde) + dBx*runix_t + dBy*runiy_t + dBz*runiz_t
                   call add_grad_tilde(rhosum,idBxdxi,dBx,runix_t,runiy_t,runiz_t)
                   call add_grad_tilde(rhosum,idBydxi,dBy,runix_t,runiy_t,runiz_t)
                   call add_grad_tilde(rhosum,idBzdxi,dBz,runix_t,runiy_t,runiz_t)
                endif
                if (do_radiation .and. gas_gas .and. .not. implicit_radiation) then
                   rhosum(iradfxti) = rhosum(iradfxti) + dradenij*runix_t
                   rhosum(iradfyti) = rhosum(iradfyti) + dradenij*runiy_t
                   rhosum(iradfzti) = rhosum(iradfzti) + dradenij*runiz_t
                endif
             endif
          endif
       elseif (use_dust .and. (iamgasi .and. iamdustj)) then
          iloc = irhodusti + iamtypej - idust
          rhosum(iloc) = rhosum(iloc) + wabi*pmassj
       endif
    enddo

    ! Call-free, branchless SIMD FMA reductions for velocity/acceleration gradients and R-matrix
    if (ns > 0) then
       if (need_gradv) then
          do m = 1,ns
             s_dvxdx = s_dvxdx + t_dvx(m)*t_rx(m)
             s_dvxdy = s_dvxdy + t_dvx(m)*t_ry(m)
             s_dvxdz = s_dvxdz + t_dvx(m)*t_rz(m)
             s_dvydx = s_dvydx + t_dvy(m)*t_rx(m)
             s_dvydy = s_dvydy + t_dvy(m)*t_ry(m)
             s_dvydz = s_dvydz + t_dvy(m)*t_rz(m)
             s_dvzdx = s_dvzdx + t_dvz(m)*t_rx(m)
             s_dvzdy = s_dvzdy + t_dvz(m)*t_ry(m)
             s_dvzdz = s_dvzdz + t_dvz(m)*t_rz(m)
          enddo
          do m = 1,ns
             s_rxx = s_rxx - t_dx(m)*t_rx(m)
             s_rxy = s_rxy - t_dx(m)*t_ry(m)
             s_rxz = s_rxz - t_dx(m)*t_rz(m)
             s_ryy = s_ryy - t_dy(m)*t_ry(m)
             s_ryz = s_ryz - t_dy(m)*t_rz(m)
             s_rzz = s_rzz - t_dz(m)*t_rz(m)
          enddo
          if (nalpha > 1 .and. iamgasi) then
             do m = 1,ns
                s_daxdx = s_daxdx + t_dax(m)*t_rx(m)
                s_daxdy = s_daxdy + t_dax(m)*t_ry(m)
                s_daxdz = s_daxdz + t_dax(m)*t_rz(m)
                s_daydx = s_daydx + t_day(m)*t_rx(m)
                s_daydy = s_daydy + t_day(m)*t_ry(m)
                s_daydz = s_daydz + t_day(m)*t_rz(m)
                s_dazdx = s_dazdx + t_daz(m)*t_rx(m)
                s_dazdy = s_dazdy + t_daz(m)*t_ry(m)
                s_dazdz = s_dazdz + t_daz(m)*t_rz(m)
             enddo
          endif
       else
          do m = 1,ns
             s_divv = s_divv + t_dvx(m)*t_rx(m) + t_dvy(m)*t_ry(m) + t_dvz(m)*t_rz(m)
          enddo
       endif
    endif
 enddo over_tiles

 if (need_gradv .and. getdv .and. calculate_divcurlB) then
    s_divv = s_dvxdx + s_dvydy + s_dvzdz
 endif

 ! unpack scalar accumulators into rhosum
 rhosum(irhoi)      = s_rho
 rhosum(igradhi)    = s_gradh
 rhosum(igradsofti) = s_gradsoft
 rhosum(idivvi)     = s_divv
 rhosum(idvxdxi)    = s_dvxdx
 rhosum(idvxdyi)    = s_dvxdy
 rhosum(idvxdzi)    = s_dvxdz
 rhosum(idvydxi)    = s_dvydx
 rhosum(idvydyi)    = s_dvydy
 rhosum(idvydzi)    = s_dvydz
 rhosum(idvzdxi)    = s_dvzdx
 rhosum(idvzdyi)    = s_dvzdy
 rhosum(idvzdzi)    = s_dvzdz
 rhosum(idaxdxi)    = s_daxdx
 rhosum(idaxdyi)    = s_daxdy
 rhosum(idaxdzi)    = s_daxdz
 rhosum(idaydxi)    = s_daydx
 rhosum(idaydyi)    = s_daydy
 rhosum(idaydzi)    = s_daydz
 rhosum(idazdxi)    = s_dazdx
 rhosum(idazdyi)    = s_dazdy
 rhosum(idazdzi)    = s_dazdz
 rhosum(irxxi)      = s_rxx
 rhosum(irxyi)      = s_rxy
 rhosum(irxzi)      = s_rxz
 rhosum(iryyi)      = s_ryy
 rhosum(iryzi)      = s_ryz
 rhosum(irzzi)      = s_rzz
 rhosum(ini)        = s_n
 rhosum(igradhni)   = s_gradhn

end subroutine get_density_sums

!----------------------------------------------------------------
!+
!  Internal utility to extract the matrix used in exact linear
!  interpolations from the summations calculated during
!  the density loop
!+
!----------------------------------------------------------------
pure subroutine calculate_rmatrix_from_sums(rhosum,denom,rmatrix,idone)
 real,    intent(in)  :: rhosum(:)
 real,    intent(out) :: denom
 real,    intent(out) :: rmatrix(6)
 logical, intent(out) :: idone
 real :: rxxi,rxyi,rxzi,ryyi,ryzi,rzzi

 rxxi = rhosum(irxxi)
 rxyi = rhosum(irxyi)
 rxzi = rhosum(irxzi)
 ryyi = rhosum(iryyi)
 ryzi = rhosum(iryzi)
 rzzi = rhosum(irzzi)

 denom = rxxi*ryyi*rzzi + 2.*rxyi*rxzi*ryzi &
        - rxxi*ryzi*ryzi - ryyi*rxzi*rxzi - rzzi*rxyi*rxyi

 rmatrix(1) = ryyi*rzzi - ryzi*ryzi    ! xx
 rmatrix(2) = rxzi*ryzi - rzzi*rxyi    ! xy
 rmatrix(3) = rxyi*ryzi - rxzi*ryyi    ! xz
 rmatrix(4) = rzzi*rxxi - rxzi*rxzi    ! yy
 rmatrix(5) = rxyi*rxzi - rxxi*ryzi    ! yz
 rmatrix(6) = rxxi*ryyi - rxyi*rxyi    ! zz
 idone = .true.

end subroutine calculate_rmatrix_from_sums

!----------------------------------------------------------------
!+
!  Internal utility to extract div and curl v from the sums
!  calculated during the density loop
!+
!----------------------------------------------------------------
pure subroutine calculate_divcurlv_from_sums(rhosum,termnorm,divcurlvi,ndivcurlv,denom,rmatrix)
 use part, only:nalpha
 integer, intent(in)  :: ndivcurlv
 real,    intent(in)  :: rhosum(:),denom,rmatrix(6)
 real,    intent(in)  :: termnorm
 real,    intent(out) :: divcurlvi(5)
 real :: div_a
 real :: gradaxdx,gradaxdy,gradaxdz,gradaydx,gradaydy,gradaydz,gradazdx,gradazdy,gradazdz
 real :: ddenom,gradvxdxi,gradvxdyi,gradvxdzi
 real :: gradvydxi,gradvydyi,gradvydzi,gradvzdxi,gradvzdyi,gradvzdzi
 real :: dvxdxi,dvxdyi,dvxdzi,dvydxi,dvydyi,dvydzi,dvzdxi,dvzdyi,dvzdzi
 logical, parameter :: use_exact_linear = .true.

 !--initialise to zero
 divcurlvi = 0.

 !--divergence of the velocity field
 divcurlvi(1) = -rhosum(idivvi)*termnorm

 !--curl of the velocity field
 if (ndivcurlv >= 4) then
    divcurlvi(2) = -(rhosum(idvzdyi) - rhosum(idvydzi))*termnorm
    divcurlvi(3) = -(rhosum(idvxdzi) - rhosum(idvzdxi))*termnorm
    divcurlvi(4) = -(rhosum(idvydxi) - rhosum(idvxdyi))*termnorm
 endif

 !--time derivative of div v, needed for Cullen-Dehnen switch
 if (nalpha >= 2) then
    !--Divvdt For switch
    if (use_exact_linear .and. abs(denom) > tiny(denom)) then
       ddenom = 1./denom
       call exactlinear(gradaxdx,gradaxdy,gradaxdz,rhosum(idaxdxi),rhosum(idaxdyi),rhosum(idaxdzi),rmatrix,ddenom)
       call exactlinear(gradaydx,gradaydy,gradaydz,rhosum(idaydxi),rhosum(idaydyi),rhosum(idaydzi),rmatrix,ddenom)
       call exactlinear(gradazdx,gradazdy,gradazdz,rhosum(idazdxi),rhosum(idazdyi),rhosum(idazdzi),rmatrix,ddenom)
       div_a = -(gradaxdx + gradaydy + gradazdz)

       call exactlinear(gradvxdxi,gradvxdyi,gradvxdzi, &
                         rhosum(idvxdxi),rhosum(idvxdyi),rhosum(idvxdzi),rmatrix,ddenom)
       call exactlinear(gradvydxi,gradvydyi,gradvydzi, &
                         rhosum(idvydxi),rhosum(idvydyi),rhosum(idvydzi),rmatrix,ddenom)
       call exactlinear(gradvzdxi,gradvzdyi,gradvzdzi, &
                         rhosum(idvzdxi),rhosum(idvzdyi),rhosum(idvzdzi),rmatrix,ddenom)

       dvxdxi = -gradvxdxi
       dvxdyi = -gradvxdyi
       dvxdzi = -gradvxdzi
       dvydxi = -gradvydxi
       dvydyi = -gradvydyi
       dvydzi = -gradvydzi
       dvzdxi = -gradvzdxi
       dvzdyi = -gradvzdyi
       dvzdzi = -gradvzdzi
    else
       div_a = -termnorm*(rhosum(idaxdxi) + rhosum(idaydyi) + rhosum(idazdzi))
       dvxdxi = -termnorm*rhosum(idvxdxi)
       dvxdyi = -termnorm*rhosum(idvxdyi)
       dvxdzi = -termnorm*rhosum(idvxdzi)
       dvydxi = -termnorm*rhosum(idvydxi)
       dvydyi = -termnorm*rhosum(idvydyi)
       dvydzi = -termnorm*rhosum(idvydzi)
       dvzdxi = -termnorm*rhosum(idvzdxi)
       dvzdyi = -termnorm*rhosum(idvzdyi)
       dvzdzi = -termnorm*rhosum(idvzdzi)
    endif
    divcurlvi(5) = div_a - (dvxdxi**2 + dvydyi**2 + dvzdzi**2 + &
                             2.*(dvxdyi*dvydxi + dvxdzi*dvzdxi + dvydzi*dvzdyi))
 endif

end subroutine calculate_divcurlv_from_sums

!----------------------------------------------------------------
!+
!  Internal utility to extract div, curl and grad B from the sums
!  calculated during the density loop
!+
!----------------------------------------------------------------
pure subroutine calculate_divcurlB_from_sums(rhosum,termnorm,divcurlBi,ndivcurlB)
 integer, intent(in)  :: ndivcurlB
 real,    intent(in)  :: rhosum(:)
 real,    intent(in)  :: termnorm
 real,    intent(out) :: divcurlBi(ndivcurlB)

 ! we need these for adaptive resistivity switch
 if (ndivcurlB >= 1) divcurlBi(1) = -rhosum(idivBi)*termnorm
 if (ndivcurlB >= 4) then
    divcurlBi(2) = -(rhosum(idBzdyi) - rhosum(idBydzi))*termnorm
    divcurlBi(3) = -(rhosum(idBxdzi) - rhosum(idBzdxi))*termnorm
    divcurlBi(4) = -(rhosum(idBydxi) - rhosum(idBxdyi))*termnorm
 endif

end subroutine calculate_divcurlB_from_sums

!----------------------------------------------------------------
!+
!  whether derivatives use the corrected kernel gradient
!  grad W + (zeta/Omega) grad Wtilde / m_j, which differs from the
!  usual grad W / Omega when neighbouring masses differ (APR) or when
!  a separate kernel is used for the number density
!+
!----------------------------------------------------------------
pure logical function use_wtot_sums()
 use dim,     only:use_apr
 use options, only:two_kernel

 use_wtot_sums = (use_apr .or. two_kernel)

end function use_wtot_sums

!----------------------------------------------------------------
!+
!  add the grad Wtilde sums for one vector component
!+
!----------------------------------------------------------------
pure subroutine add_grad_tilde(rhosum,i0,q,rxt,ryt,rzt)
 real,    intent(inout) :: rhosum(:)
 integer, intent(in)    :: i0
 real,    intent(in)    :: q,rxt,ryt,rzt

 rhosum(i0+itilde)   = rhosum(i0+itilde)   + q*rxt
 rhosum(i0+itilde+1) = rhosum(i0+itilde+1) + q*ryt
 rhosum(i0+itilde+2) = rhosum(i0+itilde+2) + q*rzt

end subroutine add_grad_tilde

!----------------------------------------------------------------
!+
!  fold the grad Wtilde sums into the grad W sums using zeta/Omega,
!  so that derivatives are normalised by C/(rho h^4) with no 1/Omega
!  (Wtilde is the number density kernel, equal to W unless two_kernel)
!+
!----------------------------------------------------------------
pure subroutine fold_wtot_sums(rhosum,zeta,gradhi,cnorm_t)
 real,         intent(inout) :: rhosum(:)
 real,         intent(in)    :: zeta,cnorm_t
 real(kind=8), intent(in)    :: gradhi
 integer :: k
 real    :: fac_t

 fac_t = real(zeta*gradhi)*cnorm_t/cnormk
 do k=idivvi,idBzdzi
    rhosum(k) = rhosum(k) + fac_t*rhosum(k+itilde)
 enddo
 rhosum(iradfxi:iradfzi) = rhosum(iradfxi:iradfzi) + fac_t*rhosum(iradfxti:iradfzti)

end subroutine fold_wtot_sums

!----------------------------------------------------------------
!+
!  Internal utility to extract velocity gradients from summations
!  calculated during the density loop.
!+
!----------------------------------------------------------------
subroutine calculate_strain_from_sums(rhosum,termnorm,denom,rmatrix,dvdx,use_exact_linear)
 real, intent(in)  :: rhosum(:)
 real, intent(in)  :: termnorm,denom
 real, intent(in)  :: rmatrix(6)
 real, intent(out) :: dvdx(9)

 logical, intent(in), optional :: use_exact_linear
 real :: ddenom,gradvxdxi,gradvxdyi,gradvxdzi
 real :: gradvydxi,gradvydyi,gradvydzi,gradvzdxi,gradvzdyi,gradvzdzi
 real :: dvxdxi,dvxdyi,dvxdzi,dvydxi,dvydyi,dvydzi,dvzdxi,dvzdyi,dvzdzi

 logical :: flag_use_exact_linear

! catch use_exact_linear flag
 if (.not. present(use_exact_linear)) then
    flag_use_exact_linear = .false.
 else
    flag_use_exact_linear = use_exact_linear
 endif

 if ((abs(denom) > tiny(denom)) .and. flag_use_exact_linear) then ! do exact linear first derivatives
    ddenom = 1./denom
    call exactlinear(gradvxdxi,gradvxdyi,gradvxdzi, &
                     rhosum(idvxdxi),rhosum(idvxdyi),rhosum(idvxdzi),rmatrix,ddenom)
    call exactlinear(gradvydxi,gradvydyi,gradvydzi, &
                     rhosum(idvydxi),rhosum(idvydyi),rhosum(idvydzi),rmatrix,ddenom)
    call exactlinear(gradvzdxi,gradvzdyi,gradvzdzi, &
                     rhosum(idvzdxi),rhosum(idvzdyi),rhosum(idvzdzi),rmatrix,ddenom)

    !print*,'dvxdxi = ',-rhosum(idvxdxi)*termnorm,gradvxdxi
    dvxdxi = -gradvxdxi
    dvxdyi = -gradvxdyi
    dvxdzi = -gradvxdzi
    dvydxi = -gradvydxi
    dvydyi = -gradvydyi
    dvydzi = -gradvydzi
    dvzdxi = -gradvzdxi
    dvzdyi = -gradvzdyi
    dvzdzi = -gradvzdzi
 else

    !--these make rho*dv/dx_i
    dvxdxi = -rhosum(idvxdxi)*termnorm
    dvxdyi = -rhosum(idvxdyi)*termnorm
    dvxdzi = -rhosum(idvxdzi)*termnorm
    dvydxi = -rhosum(idvydxi)*termnorm
    dvydyi = -rhosum(idvydyi)*termnorm
    dvydzi = -rhosum(idvydzi)*termnorm
    dvzdxi = -rhosum(idvzdxi)*termnorm
    dvzdyi = -rhosum(idvzdyi)*termnorm
    dvzdzi = -rhosum(idvzdzi)*termnorm
 endif

 dvdx(:) = (/dvxdxi,dvxdyi,dvxdzi,dvydxi,dvydyi,dvydzi,dvzdxi,dvzdyi,dvzdzi/)

end subroutine calculate_strain_from_sums

!----------------------------------------------------------------
!+
!  Internal subroutine to get maximum of stress tensor
!  (to avoid tensile instability)
!+
!----------------------------------------------------------------
pure subroutine get_max_stress(dvdx,divvi,rho1i,stressmax,shearvisc,bulkvisc)
 use part, only:strain_from_dvdx
 real, intent(in)    :: dvdx(9), divvi, rho1i, shearvisc, bulkvisc
 real, intent(inout) :: stressmax
 real :: strainmax,stressiso,strain(6)

 strain = strain_from_dvdx(dvdx)

 ! shearvisc = eta/rho, so this is eta/rho**2
 strainmax = -shearvisc*rho1i*maxval(strain) ! 1/rho*L^2/T*1/L*L/T = 1/rho*L^2/T^2
 stressiso = (2./3.*shearvisc - bulkvisc)*divvi*rho1i ! NB: divv -ve at high Mach no.

 ! we initialise stressmax to zero, as for the purpose of preventing the
 ! tensile instability we only care if the total stress is negative
 ! if stress tensor is positive, don't need correction (stressmax=0)
 stressmax = max(stressmax,-(stressiso + strainmax))
 stressmax = 0.

end subroutine get_max_stress

!----------------------------------------------------------------
!+
!  Internal subroutine that inverts the matrix to get an
!  exact linear derivative
!+
!----------------------------------------------------------------
pure subroutine exactlinear(gradAx,gradAy,gradAz,dAx,dAy,dAz,rmatrix,ddenom)
 real, intent(out) :: gradAx,gradAy,gradAz
 real, intent(in)  :: dAx,dAy,dAz
 real, intent(in)  :: rmatrix(6)
 real, intent(in)  :: ddenom
 !
 !--we return the gradient as the following matrix inversion:
 !  gradAx =(dAx*termxx + dAy*termxy + dAz*termxz)*ddenom
 !  gradAy =(dAx*termxy + dAy*termyy + dAz*termyz)*ddenom
 !  gradAz =(dAx*termxz + dAy*termyz + dAz*termzz)*ddenom
 !
 gradAx =(dAx*rmatrix(1) + dAy*rmatrix(2) + dAz*rmatrix(3))*ddenom
 gradAy =(dAx*rmatrix(2) + dAy*rmatrix(4) + dAz*rmatrix(5))*ddenom
 gradAz =(dAx*rmatrix(3) + dAy*rmatrix(5) + dAz*rmatrix(6))*ddenom

end subroutine exactlinear

!----------------------------------------------------------------
!+
!  subroutine to reduce and print warnings across processors
!  related to h-rho iterations
!+
!----------------------------------------------------------------
subroutine reduce_and_print_warnings(nwarnup,nwarndown,nwarnroundoff)
 use mpiutils, only:reduce_mpi
 use io,       only:id,master,iprint
 integer, intent(inout) :: nwarnup,nwarndown,nwarnroundoff

 nwarnup       = int(reduce_mpi('+',nwarnup))
 nwarndown     = int(reduce_mpi('+',nwarndown))
 nwarnroundoff = int(reduce_mpi('+',nwarnroundoff))

 if (id==master .and. nwarnup > 0) then
    write(iprint,*) ' WARNING: restricted h jump (up) ',nwarnup,' times'
 endif
 if (id==master .and. nwarndown > 0) then
    write(iprint,*) ' WARNING: restricted h jump (down) ',nwarndown,' times'
 endif
 if (id==master .and. nwarnroundoff > 0) then
    write(iprint,*) ' WARNING: denom in exact linear gradients zero on ',nwarnroundoff,' particles'
 endif

end subroutine reduce_and_print_warnings

!----------------------------------------------------------------
!+
!  query function to return neighbour statistics
!  (must be called *after* density evaluation
!   and will be correct ONLY on the master thread)
!+
!----------------------------------------------------------------
subroutine get_neighbour_stats(trialmean,actualmean,maxtrial,maxactual,minactual,nrhocalc,nactualtot)
 real,            intent(out) :: trialmean,actualmean
 integer,         intent(out) :: maxtrial,maxactual,minactual
 integer(kind=8), intent(out) :: nrhocalc,nactualtot

 if (nptot > 0) then
    trialmean    = nneightry/real(nptot)
    actualmean   = nneighact/real(nptot)
    maxtrial     = int(maxneightry)
    maxactual    = maxneighact
    minactual    = minneighact
    nrhocalc     = ncalc
    nactualtot   = nneighact
 else ! densityforce has not been called
    trialmean = -1; actualmean   = -1
    maxtrial  = -1; maxactual    = -1
    minactual = -1
    nrhocalc  = -1; nactualtot   = -1
 endif

end subroutine get_neighbour_stats

subroutine reset_neighbour_stats(nneightry,nneighact,maxneightry,maxneighact,minneighact,ncalc,ncalls_neigh)
 integer,         intent(out) :: maxneighact,minneighact,ncalls_neigh
 integer(kind=8), intent(out) :: ncalc,nneightry,nneighact,maxneightry

 nneightry = 0
 nneighact = 0
 maxneightry = 0
 maxneighact = 0
 minneighact = huge(minneighact)
 ncalc = 0_8
 nneighact = 0
 ncalls_neigh = 0_8

end subroutine reset_neighbour_stats

!----------------------------------------------------------------
!+
!  function to collate neighbour-finding statistics across
!  processors and print the results
!+
!----------------------------------------------------------------
subroutine reduce_and_print_neighbour_stats(np)
 use mpiutils, only:reduce_mpi
 use io,       only:iprint,id,master,iverbose
 integer, intent(in) :: np

 nptot       = reduce_mpi('+',np)
 nneightry   = reduce_mpi('+',nneightry)
 nneighact   = reduce_mpi('+',nneighact)
 maxneightry = reduce_mpi('max',maxneightry)
 maxneighact = int(reduce_mpi('max',maxneighact))
 minneighact = int(reduce_mpi('min',minneighact))
 ncalls_neigh     = int(reduce_mpi('+',ncalls_neigh))
 ncalc       = reduce_mpi('+',ncalc)

 if (id==master .and. iverbose >= 2 .and. nptot > 0 .and. nneighact > 0) then
    write(iprint,"(1x,a,f11.2,2(a,f7.2))") 'trial neigh mean  :',nneightry/real(nptot), &
                 ', real neigh mean = ',nneighact/real(nptot), &
                 ' ratio try/act= ',nneightry/real(nneighact)
    write(iprint,"(1x,a,i11,a,i8,a,i8)") 'trial neigh max   :',maxneightry, &
                 ', max real neigh = ',maxneighact,', min = ',minneighact
    write(iprint,"(1x,a,i11,a,f7.3)") 'n neighbour calls :',ncalls_neigh, ', mean per part   = ',ncalls_neigh/real(nptot) + 1
    write(iprint,"(1x,a,i11,a,f7.3)") 'n density calcs   :',ncalc,', mean per part   = ',ncalc/real(nptot)
 endif

end subroutine reduce_and_print_neighbour_stats
!--------------------------------------------------------------------------
!+
!--------------------------------------------------------------------------
pure subroutine compute_cell(cell,listneigh,nneigh,getdv,getdB,Bevol,xyzh,vxyzu,fxyzu,fext, &
                             xyzcache,rad,apr_level,converged_part)
 use part,        only:get_partinfo,igas,maxphase,mhd
 use viscosity,   only:irealvisc
 use io,          only:id,nprocs
 use dim,         only:mpi,use_apr,use_dust,do_radiation,maxpsph
 use neighkdtree, only:nneighblock

 type(celldens), intent(inout) :: cell

 integer,         intent(in) :: listneigh(:)
 integer,         intent(in) :: nneigh
 logical,         intent(in) :: getdv
 logical,         intent(in) :: getdB
 real,            intent(in) :: Bevol(:,:)
 real,            intent(in) :: xyzh(:,:),vxyzu(:,:),fxyzu(:,:),fext(:,:)
 real,            intent(in) :: xyzcache(5,isizecellcache)
 real,            intent(in) :: rad(:,:)
 integer(kind=1), intent(in) :: apr_level(:)
 logical,         intent(in), optional :: converged_part(:)

 real                            :: xc(nneighblock),yc(nneighblock),zc(nneighblock)
 real                            :: vcache(3,nneighblock),fcache(3,nneighblock)
 integer(kind=1)                 :: icache(nneighblock),iphasei
 logical                         :: attr_cached(nneighblock)

 real(kind=8)                    :: hi
 real(kind=8)                    :: hi1,hi21

 integer                         :: iamtypei
 logical                         :: iactivei,iamgasi,iamdusti

 logical                         :: realviscosity,ignoreself,use_conv
 logical                         :: wtot,full_rhosum,use_attr_cache
 integer                         :: nneighi,apri,n_todo,nrhosum_copy
 integer                         :: i,j,n,lli,n1,n2,nb,ncached
 real                            :: rhosum(maxrhosum)

 use_conv = present(converged_part)
 if (use_conv) then
    n_todo = 0
    do i = 1,cell%npcell
       if (.not. converged_part(i)) n_todo = n_todo + 1
    enddo
 else
    n_todo = cell%npcell
 endif
 if (n_todo == 0) return

 realviscosity  = (irealvisc > 0)
 ignoreself     = (cell%owner == id)
 wtot           = use_wtot_sums()
 full_rhosum    = (mhd .or. use_dust .or. do_radiation .or. wtot .or. (mpi .and. nprocs > 1))
 nrhosum_copy   = merge(maxrhosum,igradhni,wtot)
 use_attr_cache = (n_todo >= 2 .and. getdv .and. calculate_divcurlB)

 over_blocks: do n1 = 1,max(nneigh,1),nneighblock
    n2 = min(n1+nneighblock-1,nneigh)
    nb = n2 - n1 + 1

    if (nb > 0) then
       if (n1 == 1 .and. nb <= isizecellcache) then
          do n = 1,nb
             xc(n) = xyzcache(1,n)
             yc(n) = xyzcache(2,n)
             zc(n) = xyzcache(3,n)
          enddo
       else
          ncached = 0
          if (n1 == 1) ncached = min(nb,isizecellcache)
          do n = 1,ncached
             xc(n) = xyzcache(1,n)
             yc(n) = xyzcache(2,n)
             zc(n) = xyzcache(3,n)
          enddo
          do n = ncached+1,nb
             j = listneigh(n1+n-1)
             if (j <= maxpsph) then
                xc(n) = xyzh(1,j)
                yc(n) = xyzh(2,j)
                zc(n) = xyzh(3,j)
             else
                xc(n) = 0.
                yc(n) = 0.
                zc(n) = 0.
             endif
          enddo
       endif
       if (use_attr_cache) attr_cached(1:nb) = .false.
    endif

    over_parts: do i = 1,cell%npcell
       if (use_conv) then
          if (converged_part(i)) cycle over_parts
       endif
       !--particle index is only known on the owner (used only to exclude self)
       if (ignoreself) then
          lli = inodeparts(cell%arr_index(i))
       else
          lli = 0
       endif
       ! note: only active particles have been sent here
       if (maxphase==maxp) then
          iphasei = cell%iphase(i)
          if (abs(int(iphasei)) == igas) then
             iactivei = .true.
             iamtypei = igas
             iamgasi  = .true.
             iamdusti = .false.
          else
             call get_partinfo(iphasei,iactivei,iamgasi,iamdusti,iamtypei)
          endif
       else
          iactivei = .true.
          iamtypei = igas
          iamgasi  = .true.
          iamdusti = .false.
       endif

       hi   = cell%h(i)
       hi1  = 1./hi
       hi21 = hi1*hi1

       if (use_apr) then
          apri = cell%apr(i)
       else
          apri = 1
       endif

       call get_density_sums(lli,cell%xpartvec(:,i),hi,hi1,hi21,iamtypei,iamgasi,iamdusti,&
                          apri,listneigh(n1:n2),nb,nneighi,xc,yc,zc,xyzcache,&
                          rhosum,(n1==1),use_attr_cache,full_rhosum,nrhosum_copy,&
                          vcache,fcache,icache,attr_cached,getdv,getdB,realviscosity,&
                          vxyzu,Bevol,fxyzu,fext,ignoreself,rad,apr_level)

       cell%nneightry = nneigh
       if (full_rhosum) then
          if (n1 == 1) then
             cell%rhosums(1:nrhosum_copy,i) = rhosum(1:nrhosum_copy)
             cell%nneigh(i)                 = nneighi
          else
             cell%rhosums(1:nrhosum_copy,i) = cell%rhosums(1:nrhosum_copy,i) + rhosum(1:nrhosum_copy)
             cell%nneigh(i)                 = cell%nneigh(i) + nneighi - merge(1,0,ignoreself)
          endif
       else
          if (n1 == 1) then
             cell%rhosums(1:irzzi,i)      = rhosum(1:irzzi)
             cell%rhosums(ini:igradhni,i) = rhosum(ini:igradhni)
             cell%nneigh(i)               = nneighi
          else
             cell%rhosums(1:irzzi,i)      = cell%rhosums(1:irzzi,i) + rhosum(1:irzzi)
             cell%rhosums(ini:igradhni,i) = cell%rhosums(ini:igradhni,i) + rhosum(ini:igradhni)
             cell%nneigh(i)               = cell%nneigh(i) + nneighi - merge(1,0,ignoreself)
          endif
       endif
    enddo over_parts
 enddo over_blocks

end subroutine compute_cell
!--------------------------------------------------------------------------
!+
!--------------------------------------------------------------------------
pure subroutine compute_hmax(cell,redo_neighbours)
 use kernel, only:radkern
 type(celldens), intent(inout) :: cell
 logical,        intent(out)   :: redo_neighbours
 real                          :: hmax_old,hmax

 redo_neighbours = .false.
 if (cell%npcell > 0) then
    hmax_old = cell%hmax
    hmax     = 1.01*maxval(cell%h(1:cell%npcell))
    if (hmax > hmax_old) redo_neighbours = .true.
    cell%hmax  = hmax
    cell%rcuti = radkern*hmax
 endif
end subroutine compute_hmax
!--------------------------------------------------------------------------
!+
!--------------------------------------------------------------------------
subroutine start_cell(cell,iphase,xyzh,vxyzu,fxyzu,fext,Bevol,rad,apr_level)
 use io,          only:fatal
 use dim,         only:maxp,maxvxyzu,do_radiation,use_apr,maxpsph,gr,nalpha
 use part,        only:maxphase,get_partinfo,mhd,igas,iamgas,&
                       iamboundary,ibasetype,iradxi,rho,agr

 type(celldens),  intent(inout) :: cell
 integer(kind=1), intent(in)    :: iphase(:)
 real,            intent(in)    :: xyzh(:,:)
 real,            intent(in)    :: vxyzu(:,:)
 real,            intent(in)    :: fxyzu(:,:)
 real,            intent(in)    :: fext(:,:)
 real,            intent(in)    :: Bevol(:,:)
 real,            intent(in)    :: rad(:,:)
 integer(kind=1), intent(in)    :: apr_level(:)

 integer(kind=1) :: iphasei
 integer :: i,ip
 integer :: iamtypei
 logical :: iactivei,iamgasi,iamdusti

 cell%npcell = 0
 over_parts: do ip = inoderange(1,cell%icell),inoderange(2,cell%icell)
    i = inodeparts(ip)

    if (i < 0 .or. i > maxpsph) then
       cycle over_parts
    endif

    if (maxphase==maxp) then
       iphasei = iphase(i)
       if (iphasei == igas) then
          iactivei = .true.
          iamtypei = igas
          iamdusti = .false.
          iamgasi  = .true.
       elseif (iphasei == -igas) then
          cycle over_parts
       else
          call get_partinfo(iphasei,iactivei,iamgasi,iamdusti,iamtypei)
          if (.not.iactivei) cycle over_parts
       endif
    else
       iactivei = .true.
       iamtypei = igas
       iamdusti = .false.
       iamgasi  = .true.
    endif

    cell%npcell = cell%npcell + 1

    cell%arr_index(cell%npcell)               = ip
    if (maxphase==maxp) then
       cell%iphase(cell%npcell)               = iphasei
    else
       cell%iphase(cell%npcell)               = iphase(i)
    endif

    cell%xpartvec(ixi,cell%npcell)            = xyzh(1,i)
    cell%xpartvec(iyi,cell%npcell)            = xyzh(2,i)
    cell%xpartvec(izi,cell%npcell)            = xyzh(3,i)

    cell%h(cell%npcell)                       = xyzh(4,i)
    cell%h_old(cell%npcell)                   = xyzh(4,i)

    cell%xpartvec(ivxi,cell%npcell)           = vxyzu(1,i)
    cell%xpartvec(ivyi,cell%npcell)           = vxyzu(2,i)
    cell%xpartvec(ivzi,cell%npcell)           = vxyzu(3,i)

    if (maxvxyzu >= 4) then
       cell%xpartvec(ieni,cell%npcell)        = vxyzu(4,i)
    endif

    if (nalpha > 1) then
       if (gr) then
          ! coordinate acceleration for the Cullen & Dehnen switch, not dp/dt
          cell%xpartvec(ifxi:ifzi,cell%npcell) = agr(1:3,i)
       else
          cell%xpartvec(ifxi,cell%npcell)      = fxyzu(1,i) + fext(1,i)
          cell%xpartvec(ifyi,cell%npcell)      = fxyzu(2,i) + fext(2,i)
          cell%xpartvec(ifzi,cell%npcell)      = fxyzu(3,i) + fext(3,i)
       endif
    else
       cell%xpartvec(ifxi:ifzi,cell%npcell)    = 0.
    endif

    if (mhd) then
       if (iamgasi) then
          cell%xpartvec(iBevolxi,cell%npcell) = Bevol(1,i)
          cell%xpartvec(iBevolyi,cell%npcell) = Bevol(2,i)
          cell%xpartvec(iBevolzi,cell%npcell) = Bevol(3,i)
          cell%xpartvec(ipsi,cell%npcell)     = Bevol(4,i)
       else
          cell%xpartvec(iBevolxi:ipsi,cell%npcell)   = 0. ! to avoid compiler warning
       endif
    endif

    if (mhd .or. do_radiation) then
       cell%xpartvec(irhoi_xpart,cell%npcell) = rho(i)
    else
       cell%xpartvec(irhoi_xpart,cell%npcell) = 0.
    endif
    if (do_radiation) cell%xpartvec(iradxii,cell%npcell) = rad(iradxi,i)

    if (use_apr) then
       cell%apr(cell%npcell)                     = apr_level(i)
    else
       cell%apr(cell%npcell)                     = 1
    endif

 enddo over_parts

end subroutine start_cell
!--------------------------------------------------------------------------
!+
!--------------------------------------------------------------------------
subroutine finish_cell(cell,cell_converged,nconverged,converged_part)
 use dim,      only:use_apr
 use io,       only:iprint,fatal
 use part,     only:get_partinfo,maxphase,massoftype,igas,aprmassoftype
 use options,  only:tolh

 type(celldens), intent(inout) :: cell
 logical,        intent(out)   :: cell_converged
 integer,        intent(out),   optional :: nconverged ! number of particles converged
 logical,        intent(inout), optional :: converged_part(:)
 real                           :: dhdni,omegat,nhi
 real                           :: rhoi,ni
 real(kind=8)                   :: gradhi
 real                           :: func,dfdh1,hi,hi_old,hnew
 real                           :: pmassi,xyzh(4)
 integer(kind=1)                :: iphasei
 integer                        :: i,iamtypei,apri
 logical                        :: iactivei,iamgasi,iamdusti,converged,use_conv

 cell%nits = cell%nits + 1
 cell_converged = .true.
 use_conv = present(converged_part)
 if (present(nconverged)) nconverged = 0
 over_parts: do i = 1,cell%npcell
    if (use_conv) then
       if (converged_part(i)) then
          if (present(nconverged)) nconverged = nconverged + 1
          cycle over_parts
       endif
    endif
    hi = cell%h(i)
    hi_old = cell%h_old(i)

    if (maxphase==maxp) then
       iphasei = cell%iphase(i)
       if (abs(int(iphasei)) == igas) then
          iamtypei = igas
       else
          call get_partinfo(iphasei,iactivei,iamgasi,iamdusti,iamtypei)
       endif
    else
       iamtypei = igas
    endif

    apri = cell%apr(i)
    if (use_apr) then
       pmassi = aprmassoftype(iamtypei,apri)
    else
       pmassi = massoftype(iamtypei)
    endif

    call finish_rhosum(cell%rhosums(:,i),pmassi,hi,.true.,rhoi=rhoi,ni=ni,&
                       gradhi=gradhi,dhdni_out=dhdni,omegat_out=omegat,nhi_out=nhi)

    func = nhi - ni
    if (omegat > tiny(omegat)) then
       dfdh1 = dhdni/omegat
    else
       dfdh1 = dhdni/abs(omegat + epsilon(omegat))
    endif
    hnew = hi - func*dfdh1
    if (hnew > 1.2*hi) then
       hnew      = 1.2*hi
    elseif (hnew < 0.8*hi) then
       hnew      = 0.8*hi
    endif

    converged = ((abs(hnew-hi)/hi_old) < tolh .and. omegat > 0. .and. hi > 0.)
    if (cell_converged) cell_converged = converged
    if (present(nconverged) .and. converged) nconverged = nconverged + 1

    if ((.not. converged) .and. (cell%nits >= maxdensits)) then
       xyzh(1) = cell%xpartvec(ixi,i)
       xyzh(2) = cell%xpartvec(iyi,i)
       xyzh(3) = cell%xpartvec(izi,i)
       write(iprint,*) 'ERROR: density iteration failed after ',cell%nits,' iterations'
       write(iprint,*) 'hnew = ',hnew,' hi_old = ',hi_old,' nneighi = ',cell%nneigh(i)
       write(iprint,*) 'rhoi = ',rhoi,' ni = ',ni,' gradhi = ',gradhi
       write(iprint,*) 'error = ',abs(hnew-hi)/hi_old,' tolh = ',tolh
       write(iprint,*) 'itype = ',iamtypei
       if (use_apr) write(iprint,*) 'apr_level = ',apri
       write(iprint,*) 'x,y,z = ',xyzh(1:3)
       write(iprint,*) 'vx,vy,vz = ',cell%xpartvec(ivxi:ivzi,i)
       call fatal('densityiterate','could not converge in density',inodeparts(cell%arr_index(i)),'error',abs(hnew-hi)/hi_old)
    endif

    if (converged) then
       cell%h(i) = hi
       if (use_conv) converged_part(i) = .true.
    else
       cell%h(i) = hnew
    endif

 enddo over_parts

end subroutine finish_cell
!--------------------------------------------------------------------------
!+
!--------------------------------------------------------------------------
pure subroutine finish_rhosum(rhosum,pmassi,hi,iterating,rhoi,ni,gradhi,zeta,gradsofti,dhdni_out,omegat_out,nhi_out)
 use part,    only:hfact
 use options, only:two_kernel
 real,         intent(in)  :: rhosum(maxrhosum)
 real,         intent(in)  :: pmassi
 real,         intent(in)  :: hi
 logical,      intent(in)  :: iterating
 real,         intent(out) :: rhoi
 real(kind=8), intent(out) :: gradhi
 real,         intent(out), optional :: ni
 real,         intent(out), optional :: zeta
 real(kind=8), intent(out), optional :: gradsofti
 real,         intent(out), optional :: dhdni_out
 real,         intent(out), optional :: omegat_out
 real,         intent(out), optional :: nhi_out

 real           :: omegat,dhdni,gradh_m,gradh_n,ni_loc,zeta_loc
 real           :: cnormn,wab0n,gradh0n,hf_on_h,nhi
 real(kind=8)   :: hi1,hi21,hi31,hi41

 hi1   = 1./hi
 hi21  = hi1*hi1
 hi31  = hi1*hi21
 hi41  = hi21*hi21

 ! number-density kernel is Wtilde when two_kernel, else same as W
 if (two_kernel) then
    cnormn  = cnormk_tilde
    wab0n   = wab0_tilde
    gradh0n = gradh0_tilde
 else
    cnormn  = cnormk
    wab0n   = wab0
    gradh0n = gradh0
 endif

 rhoi     = real(cnormk*(rhosum(irhoi) + wab0*pmassi)*hi31)
 ni_loc   = real(cnormn*(rhosum(ini) + wab0n)*hi31)
 gradh_m  = real(cnormk*(rhosum(igradhi) + gradh0*pmassi)*hi41)
 gradh_n  = real(cnormn*(rhosum(igradhni) + gradh0n)*hi41)
 hf_on_h  = abs(real(hfact*hi1))
 nhi      = hf_on_h*hf_on_h*hf_on_h
 dhdni    = -hi/(3.*nhi)
 omegat   = 1. - dhdni*gradh_n
 zeta_loc = dhdni*gradh_m
 gradhi   = 1./omegat

 if (present(ni)) ni = ni_loc
 if (present(zeta)) zeta = zeta_loc
 if (present(dhdni_out)) dhdni_out = dhdni
 if (present(omegat_out)) omegat_out = omegat
 if (present(nhi_out)) nhi_out = nhi
 if (.not. iterating) then
    ! NB: no cnormk in gradsoft; masses stay in sum m dphi/dh
    gradsofti = (rhosum(igradsofti) + dphidh0*pmassi)*hi21
    gradsofti = gradsofti*dhdni
 endif

end subroutine finish_rhosum
!--------------------------------------------------------------------------
!+
!--------------------------------------------------------------------------
subroutine store_results(icall,cell,getdv,getdb,realviscosity,stressmax,xyzh,&
                         gradh,divcurlv,divcurlB,alphaind,dvdx,vxyzu,&
                         dustfrac,rhomax,nneightry,nneighact,maxneightry,&
                         maxneighact,minneighact,np,ncalc,radprop)
 use part,        only:hn,get_partinfo,iamgas,&
                       mhd,maxphase,massoftype,igas,ndustlarge,ndustsmall,treecache,&
                       maxgradh,idust,ifluxx,ifluxz,ithick,aprmassoftype,rho
 use io,          only:fatal,real4
 use dim,         only:maxp,ndivcurlB,nalpha,use_dust,do_radiation,use_apr,gravity,&
                       igradomega,igradzeta,igradsoft
 use options,     only:use_dustfrac,implicit_radiation,two_kernel
 use viscosity,   only:bulkvisc,shearparam
 use neighkdtree, only:set_hmaxcell
 use kernel,      only:radkern
 use kdtree,      only:inodeparts

 integer,         intent(in)    :: icall
 type(celldens),  intent(in)    :: cell
 logical,         intent(in)    :: getdv
 logical,         intent(in)    :: getdB
 logical,         intent(in)    :: realviscosity
 real,            intent(inout) :: stressmax
 real,            intent(inout) :: xyzh(:,:)
 real(kind=4),    intent(inout) :: gradh(:,:)
 real(kind=4),    intent(inout) :: divcurlv(:,:)
 real(kind=4),    intent(inout) :: divcurlB(:,:)
 real(kind=4),    intent(inout) :: alphaind(:,:)
 real(kind=4),    intent(inout) :: dvdx(:,:)
 real,            intent(in)    :: vxyzu(:,:)
 real,            intent(out)   :: dustfrac(:,:)
 real,            intent(inout) :: rhomax
 integer(kind=8), intent(inout) :: nneightry
 integer(kind=8), intent(inout) :: nneighact
 integer(kind=8), intent(inout) :: maxneightry
 integer,         intent(inout) :: maxneighact
 integer,         intent(inout) :: minneighact
 integer,         intent(inout) :: np
 integer(kind=8), intent(inout) :: ncalc
 real,            intent(inout) :: radprop(:,:)

 real         :: rhosum(maxrhosum)

 integer(kind=1) :: iphasei
 integer      :: iamtypei,i,lli,l,apri,ndivcurlv
 logical      :: iactivei,iamgasi,iamdusti,wtot
 logical      :: igotrmatrix
 real         :: hi,hi1,hi21,hi31,hi41
 real         :: pmassi,rhoi,ni,zeta
 real(kind=8) :: gradhi,gradsofti
 real         :: divcurlvi(5),rmatrix(6),dvdxi(9)
 real         :: divcurlBi(ndivcurlB)
 real         :: rho1i,term,denom,rhodusti(maxdustlarge)

 wtot = use_wtot_sums()
 do i = 1,cell%npcell
    lli = inodeparts(cell%arr_index(i))
    hi = cell%h(i)

    if (hi < 0.) call fatal('densityiterate','hi < 0 after iterations',lli,var='h',val=hi)

    hi1   = 1./hi
    hi21  = hi1*hi1
    hi31  = hi1*hi21
    hi41  = hi21*hi21

    if (maxphase==maxp) then
       iphasei = cell%iphase(i)
       if (abs(int(iphasei)) == igas) then
          iactivei = .true.
          iamtypei = igas
          iamgasi  = .true.
          iamdusti = .false.
       else
          call get_partinfo(iphasei,iactivei,iamgasi,iamdusti,iamtypei)
       endif
    else
       iactivei = .true.
       iamtypei = igas
       iamgasi  = .true.
       iamdusti = .false.
    endif

    apri = cell%apr(i)
    if (use_apr) then
       pmassi = aprmassoftype(iamtypei,apri)
    else
       pmassi = massoftype(iamtypei)
    endif

    zeta = 0.
    if (calculate_density) then
       call finish_rhosum(cell%rhosums(:,i),pmassi,hi,.false.,rhoi=rhoi,ni=ni,gradhi=gradhi,&
                          zeta=zeta,gradsofti=gradsofti)

       !
       !--store final results of density iteration
       !
       xyzh(4,lli) = hn(ni)
       treecache(4,cell%arr_index(i)) = xyzh(4,lli)
       rho(lli) = rhoi

       if (xyzh(4,lli) < 0.) call fatal('densityiterate','setting negative h from hn',i,var='ni',val=real(ni))

       if (maxgradh==maxp) then
          gradh(igradomega,lli) = real(gradhi,kind=kind(gradh))
          gradh(igradzeta,lli)  = real(zeta,kind=kind(gradh))
          if (gravity) gradh(igradsoft,lli) = real(gradsofti,kind=kind(gradh))
       endif
       rhomax = max(rhomax,real(rhoi))
    else
       rhoi = rho(lli)
       if (maxgradh==maxp) zeta = real(gradh(igradzeta,lli))
    endif

    if (calculate_divcurlB) then
       gradhi = gradh(1,lli)
       rho1i  = 1./rhoi
       if (use_dust .and. .not. use_dustfrac) then
          !
          ! for 2-fluid dust compute dust density on gas particles
          ! and store it in dustfrac as dust-to-gas ratio
          ! so that rho times dustfrac gives dust density
          !
          dustfrac(:,lli) = 0.
          if (iamgasi) then
             do l=1,ndustlarge
                rhodusti(l) = cnormk*cell%rhosums(irhodusti+l-1,i)*hi31
                dustfrac(ndustsmall+l,lli) = rhodusti(l)*rho1i ! dust-to-gas ratio
             enddo
          endif
       endif
       !
       ! store divv and curl v and related quantities
       !
       igotrmatrix = .false.

       if (wtot) then
          rhosum = cell%rhosums(:,i)
          ! grad W + (zeta/Omega) grad Wtilde/m_j, normalised by C/(rho h^4)
          if (two_kernel) then
             call fold_wtot_sums(rhosum,zeta,gradhi,cnormk_tilde)
          else
             call fold_wtot_sums(rhosum,zeta,gradhi,cnormk)
          endif
          term = cnormk*rho1i*hi41
          if (getdv) then
             ndivcurlv = size(divcurlv,dim=1)
             call calculate_rmatrix_from_sums(rhosum,denom,rmatrix,igotrmatrix)
             call calculate_divcurlv_from_sums(rhosum,term,divcurlvi,ndivcurlv,denom,rmatrix)
             divcurlv(1:ndivcurlv,lli) = real(divcurlvi(1:ndivcurlv),kind=kind(divcurlv)) ! save to global memory
             if (nalpha >= 3) alphaind(3,lli) = real4(divcurlvi(5))
          else ! we always need div v for h prediction
             divcurlv(1,lli) = -real4(rhosum(idivvi)*term)
             if (nalpha >= 2) alphaind(2,lli) = 0.
          endif
          if (mhd .and. iamgasi) then
             if (getdB) then
                call calculate_divcurlB_from_sums(rhosum,term,divcurlBi,ndivcurlB)
                divcurlB(:,lli) = real(divcurlBi(:),kind=kind(divcurlB))
             else
                divcurlBi(:) = 0.
             endif
          endif
          if (maxdvdx==maxp .and. getdv) then
             if (.not.igotrmatrix) call calculate_rmatrix_from_sums(rhosum,denom,rmatrix,igotrmatrix)
             call calculate_strain_from_sums(rhosum,term,denom,rmatrix,dvdxi,.not.realviscosity)
             if (realviscosity) call get_max_stress(dvdxi,divcurlvi(1),rho1i,stressmax,shearparam,bulkvisc)
             dvdx(:,lli) = real(dvdxi(:),kind=kind(dvdx))
          endif
          if (do_radiation .and. iamgasi .and. .not. implicit_radiation) then
             radprop(ifluxx:ifluxz,lli) = rhosum(iradfxi:iradfzi)*term
          endif
       else
          ! equal masses: the same derivative is grad W/Omega (no copy of rhosums needed)
          term = real(cnormk*gradhi*rho1i*hi41)
          if (getdv) then
             ndivcurlv = size(divcurlv,dim=1)
             call calculate_rmatrix_from_sums(cell%rhosums(:,i),denom,rmatrix,igotrmatrix)
             call calculate_divcurlv_from_sums(cell%rhosums(:,i),term,divcurlvi,ndivcurlv,denom,rmatrix)
             divcurlv(1:ndivcurlv,lli) = real(divcurlvi(1:ndivcurlv),kind=kind(divcurlv)) ! save to global memory
             if (nalpha >= 3) alphaind(3,lli) = real4(divcurlvi(5))
          else ! we always need div v for h prediction
             divcurlv(1,lli) = -real4(cell%rhosums(idivvi,i)*term)
             if (nalpha >= 2) alphaind(2,lli) = 0.
          endif
          if (mhd .and. iamgasi) then
             if (getdB) then
                call calculate_divcurlB_from_sums(cell%rhosums(:,i),term,divcurlBi,ndivcurlB)
                divcurlB(:,lli) = real(divcurlBi(:),kind=kind(divcurlB))
             else
                divcurlBi(:) = 0.
             endif
          endif
          if (maxdvdx==maxp .and. getdv) then
             if (.not.igotrmatrix) call calculate_rmatrix_from_sums(cell%rhosums(:,i),denom,rmatrix,igotrmatrix)
             call calculate_strain_from_sums(cell%rhosums(:,i),term,denom,rmatrix,dvdxi,.not.realviscosity)
             if (realviscosity) call get_max_stress(dvdxi,divcurlvi(1),rho1i,stressmax,shearparam,bulkvisc)
             dvdx(:,lli) = real(dvdxi(:),kind=kind(dvdx))
          endif
          if (do_radiation .and. iamgasi .and. .not. implicit_radiation) then
             radprop(ifluxx:ifluxz,lli) = cell%rhosums(iradfxi:iradfzi,i)*term
          endif
       endif
    endif

    if (calculate_density) then
       ! stats
       nneightry = nneightry + cell%nneightry
       nneighact = nneighact + cell%nneigh(i)
       maxneightry = max(int(maxneightry),cell%nneightry)
       maxneighact = max(maxneighact,cell%nneigh(i))
       minneighact = min(minneighact,cell%nneigh(i))
    endif
 enddo
 np = np + cell%npcell
 ncalc = ncalc + cell%npcell * cell%nits

end subroutine store_results

subroutine get_density_at_pos(x,rho,itype)
 use neighkdtree, only:listneigh=>listneigh_global,getneigh_pos,leaf_is_active
 use kernel,      only:get_kernel,radkern2,cnormk
 use boundary,    only:dxbound,dybound,dzbound
 use dim,         only:periodic,maxphase,maxp,use_apr
 use part,        only:xyzh,iphase,iamtype,ibasetype,apr_level,massoftype,aprmassoftype
 real,    intent(in)  :: x(3)
 integer, intent(in)  :: itype
 real,    intent(out) :: rho
 integer, parameter :: maxcache = 12000
 real, save :: xyzcache(4,maxcache)
 integer :: n,j,iamtypej,nneigh
 real :: dx,dy,dz,hj1,rij2,q2j,qj,pmassj,wabi,grkerni
 logical :: same_type

 call getneigh_pos(x,0.,0.,listneigh,nneigh,xyzcache,maxcache,leaf_is_active,get_j=.true.)
 same_type=.true.
 rho = 0.
 loop_over_neigh: do n=1,nneigh
    j = listneigh(n)
    if (n <=maxcache) then
       ! positions from cache are already mod boundary
       dx = x(1) - xyzcache(1,n)
       dy = x(2) - xyzcache(2,n)
       dz = x(3) - xyzcache(3,n)
       hj1 = xyzcache(4,n)
    else
       dx = x(1) - xyzh(1,j)
       dy = x(2) - xyzh(2,j)
       dz = x(3) - xyzh(3,j)
       hj1 = 1./xyzh(4,j)
    endif
    if (periodic) then
       if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*SIGN(1.0,dx)
       if (abs(dy) > 0.5*dybound) dy = dy - dybound*SIGN(1.0,dy)
       if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*SIGN(1.0,dz)
    endif
    rij2 = dx*dx + dy*dy + dz*dz
    q2j = rij2*hj1*hj1
    if (q2j < radkern2) then
       !
       ! Density, gradh and div v are only computed using
       ! neighbours of the same type
       !
       if (maxphase==maxp) then
          iamtypej  = iamtype(iphase(j))
          same_type = ((itype == iamtypej) .or. (ibasetype(iamtypej)==itype))
       endif

       ! adjust masses for apr
       ! this defaults to massoftype if apr_level=1
       if (use_apr) then
          pmassj = aprmassoftype(iamtypej,apr_level(j))
       else
          pmassj = massoftype(iamtypej)
       endif
       if (same_type)  then
          qj = sqrt(q2j)
          call get_kernel(q2j,qj,wabi,grkerni)
          rho = rho + wabi*pmassj*hj1*hj1*hj1*cnormk
       endif
    endif
 enddo loop_over_neigh

end subroutine get_density_at_pos

!-----------------------------------------------------------------------
!+
!  the tasks each particle of an exported cell must be sent to: those with
!  particles within its own kernel radius (density uses h_i only), a subset
!  of the tasks found for the whole cell. Tasks that no particle reaches
!  are removed from remote_export
!+
!-----------------------------------------------------------------------
subroutine particle_targets(cell,remote_export,ptargets)
 use neighkdtree, only:get_particle_targets
 use kernel,      only:radkern
 type(celldens), intent(in)    :: cell
 logical,        intent(inout) :: remote_export(:)
 logical,        intent(out)   :: ptargets(:,:)
 integer :: np

 np = cell%npcell

 ! a fraction more than the kernel radius, so that rounding can never drop a neighbour
 call get_particle_targets(np,cell%xpartvec(ixi:izi,1:np),radkern*cell%h(1:np)*(1. + 1.e-6),&
                           .false.,remote_export,ptargets)

end subroutine particle_targets

end module densityforce
