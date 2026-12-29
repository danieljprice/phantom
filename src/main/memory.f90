!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module memory
!
! Wrapper routines for memory allocation
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: allocutils, dim, io, mpibalance, mpiderivs, mpimemory,
!   neighkdtree, part, ptmass_tree
!
 implicit none

contains

 !
 !--Allocate all allocatable arrays: mostly part arrays, and tree structures
 !
subroutine allocate_memory(ntot, part_only,reallocation,nfirsttouch)
 use io,          only:iprint,warning,nprocs,id,master
 use dim,         only:update_max_sizes,maxp,mpi
 use allocutils,  only:nbytes_allocated,bytes2human,set_first_touch
 use part,        only:allocate_part,use_dem,allocate_dem_spin
 use neighkdtree, only:allocate_neigh,leaf_is_active
 use ptmass_tree, only:allocate_ptmasstree
 use mpimemory,   only:allocate_mpi_memory
 use mpibalance,  only:allocate_balance_arrays
 use mpiderivs,   only:allocate_cell_comms_arrays

 integer(kind=8), intent(in) :: ntot
 logical,         intent(in), optional :: part_only,reallocation
 integer(kind=8), intent(in), optional :: nfirsttouch  ! particles to be read, on all tasks

 integer :: n
 logical :: part_only_,realloc_
 character(len=11) :: sizestring

 if (present(part_only)) then
    part_only_ = part_only
 else
    part_only_ = .false.
 endif

 if (present(reallocation)) then
    realloc_ = reallocation
 else
    realloc_ = .false.
 endif

 n = int(min(nprocs,4) * ntot / nprocs)

 if (nbytes_allocated > 0.0 .and. (n <= maxp .and. .not.realloc_)) then
    !
    ! just silently skip if arrays are already large enough
    ! but make sure additional arrays are allocated
    ! (this catches the case where first call was made with part_only=.true.)
    !
    if (.not.part_only_ .and. .not. allocated(leaf_is_active)) then
       !write(iprint, '(a)') '--> ALLOCATING KDTREE ARRAYS' ! no need to broadcast this
       call allocate_neigh()
    endif
    if (use_dem) call allocate_dem_spin
    ! skip remaining memory allocation (arrays already big enough)
    return
 endif

 if (nprocs == 1) then
    write(iprint, *)
    if (part_only_) then
       write(iprint, '(a)') '--> ALLOCATING PART ARRAYS'
    else
       write(iprint, '(a)') '--> ALLOCATING ALL ARRAYS'
    endif
 endif

 if (nbytes_allocated > 0.0) then
    call warning('memory', 'Attempting to allocate memory, but memory is already allocated.'// &
                           ' Deallocating and then allocating again.')
    call deallocate_memory(part_only=part_only_,reallocation=realloc_)
 endif

 call update_max_sizes(n,ntot)
 ! when the number of particles is known, the entries of the particle arrays they
 ! will use are first touched by the threads that will use them
 if (present(nfirsttouch)) call set_first_touch(maxp,int(nfirsttouch/nprocs))
 call allocate_part
 call set_first_touch(0,0)
 if (.not. part_only_) then
    call allocate_neigh
    call allocate_ptmasstree
    if (mpi) then
       call allocate_mpi_memory(npart=ntot) ! total number of particles on all tasks
       call allocate_balance_arrays
    endif
    call allocate_cell_comms_arrays ! some dummy arrays need to be allocated when mpi=.false.

 endif

 call bytes2human(nbytes_allocated, sizestring)
 if (nprocs == 1) then
    write(iprint, '(a)') '------------------------------------------------------------'
    write(iprint, *) 'Total memory allocated to arrays: ', sizestring,' n = ',n
    write(iprint, '(a)') '------------------------------------------------------------'
 else
    write(iprint, *) id, 'allocated ', sizestring
 endif

end subroutine allocate_memory

subroutine deallocate_memory(part_only,reallocation)
 use dim,         only:update_max_sizes,mpi
 use part,        only:deallocate_part
 use neighkdtree, only:deallocate_neigh
 use ptmass_tree, only:deallocate_ptmasstree
 use mpimemory,   only:deallocate_mpi_memory
 use mpibalance,  only:deallocate_balance_arrays
 use mpiderivs,   only:deallocate_cell_comms_arrays
 use allocutils,  only:nbytes_allocated

 logical, intent(in), optional :: part_only,reallocation
 logical :: part_only_,realloc_

 if (present(part_only)) then
    part_only_ = part_only
 else
    part_only_ = .false.
 endif

 if (present(reallocation)) then
    realloc_ = reallocation
 else
    realloc_ = .false.
 endif

 call deallocate_part
 call deallocate_ptmasstree
 if (.not. part_only_) then
    call deallocate_neigh
 endif

 if (mpi) then
    call deallocate_mpi_memory
    call deallocate_balance_arrays
 endif
 call deallocate_cell_comms_arrays

 nbytes_allocated = 0
 if (.not. realloc_) call update_max_sizes(0)

end subroutine deallocate_memory

end module memory
