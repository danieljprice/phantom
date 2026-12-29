!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setasteroid
!
! Set up an asteroid as a uniform-density body in any of the shapes in
! setshape, made of dem grains (a rubble pile) or of SPH particles.
! This is a thin interface to set_star, which does the work
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: eos, mpidomain, options, part, setstar
!
 implicit none

 public :: set_defaults_asteroid,set_asteroid

 private

contains
!-----------------------------------------------------------------------
!+
!  default options for an asteroid: a rubble pile of dem grains
!+
!-----------------------------------------------------------------------
subroutine set_defaults_asteroid(ast)
 use setstar, only:star_t,set_defaults_star,iuniform
 type(star_t), intent(out) :: ast

 call set_defaults_star(ast)
 ast%iprofile = iuniform
 ast%r   = '1 km'      ! radius (see setshape for each shape)
 ast%m   = '2 g/cm^3'  ! mass or bulk density
 ast%np  = 2000        ! approximate number of grains or SPH particles
 ast%dem = .true.      ! dem grains (T) or SPH particles (F)

end subroutine set_defaults_asteroid

!-----------------------------------------------------------------------
!+
!  set up the asteroid ast, appended after npart, centred on x0
!  (default the origin) and moving with v0, spinning with the
!  spin_period about the spin_axis given in ast. SPH particles use
!  the equation of state in ieos (e.g. Tillotson)
!+
!-----------------------------------------------------------------------
subroutine set_asteroid(id,master,ast,relax,npart,npartoftype,massoftype,xyzh,vxyzu,&
                        xyzmh_ptmass,nptmass,ierr,x0,v0)
 use setstar,   only:star_t,set_star
 use part,      only:eos_vars,rad,vxyz_ptmass,hfact
 use options,   only:ieos
 use eos,       only:gamma,X_in,Z_in,use_var_comp
 use mpidomain, only:i_belong
 integer,      intent(in)    :: id,master
 type(star_t), intent(inout) :: ast
 logical,      intent(in)    :: relax
 integer,      intent(inout) :: npart,npartoftype(:),nptmass
 real,         intent(inout) :: massoftype(:),xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:)
 integer,      intent(out)   :: ierr
 real,         intent(in), optional :: x0(3),v0(3)
 real            :: rhozero
 integer(kind=8) :: ntot

 call set_star(id,master,ast,xyzh,vxyzu,eos_vars,rad,npart,npartoftype,massoftype,hfact,&
               xyzmh_ptmass,vxyz_ptmass,nptmass,ieos,gamma,X_in,Z_in,relax,use_var_comp,&
               .false.,rhozero,ntot,i_belong,ierr,x0=x0,v0=v0,write_files=.false.)

end subroutine set_asteroid

end module setasteroid
