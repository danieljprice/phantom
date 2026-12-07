!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module inject
!
! Default injection module that injects no particles. Winds from sink
! particles are injected by the main code (ptmass_wind), not here
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: infile_utils
!
 implicit none
 character(len=*), parameter, public :: inject_type = 'none'

 public :: init_inject,inject_particles,write_options_inject,read_options_inject,&
      set_default_options_inject,update_injected_par

 private

contains

!-----------------------------------------------------------------------
!+
!  Initialise the injection module (nothing to do)
!+
!-----------------------------------------------------------------------
subroutine init_inject(ierr)
 integer, intent(out) :: ierr

 ierr = 0

end subroutine init_inject

!-----------------------------------------------------------------------
!+
!  Inject particles (none are injected)
!+
!-----------------------------------------------------------------------
subroutine inject_particles(time,dtlast,xyzh,vxyzu,rho,xyzmh_ptmass,vxyz_ptmass,&
                            npart,npart_old,npartoftype,dtinject)
 real,    intent(in)    :: time,dtlast
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 real,    intent(in)    :: rho(:)
 real,    intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 integer, intent(inout) :: npart,npart_old
 integer, intent(inout) :: npartoftype(:)
 real,    intent(out)   :: dtinject

 dtinject = huge(dtinject)

end subroutine inject_particles

!-----------------------------------------------------------------------
!+
!  Update the injected particles (nothing to do)
!+
!-----------------------------------------------------------------------
subroutine update_injected_par

end subroutine update_injected_par

!-----------------------------------------------------------------------
!+
!  Write input options (none)
!+
!-----------------------------------------------------------------------
subroutine write_options_inject(iunit)
 integer, intent(in) :: iunit

end subroutine write_options_inject

!-----------------------------------------------------------------------
!+
!  Read input options (none)
!+
!-----------------------------------------------------------------------
subroutine read_options_inject(db,nerr)
 use infile_utils, only:inopts
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

end subroutine read_options_inject

!-----------------------------------------------------------------------
!+
!  Set default options (none)
!+
!-----------------------------------------------------------------------
subroutine set_default_options_inject(flag)
 integer, intent(in), optional :: flag

end subroutine set_default_options_inject

end module inject
