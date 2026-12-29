!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module moddump
!
! Crop a body of particles (e.g. a relaxed rubble pile of dem grains)
! to one of the shapes in setshape, centred on its centre of mass, and
! set the particle mass so the body has the requested bulk density.
! The cut surface is not in equilibrium, so relax or evolve the body
! again afterwards.
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: centreofmass, io, part, prompting, setshape, units
!
 use setshape, only:shape_t
 implicit none
 character(len=*), parameter, public :: moddump_flags = ''

 type(shape_t)     :: shape
 character(len=20) :: r = '1 km'
 character(len=20) :: rho_bulk = '2 g/cm^3'

contains

subroutine modify_dump(npart,npartoftype,massoftype,xyzh,vxyzu)
 use part,         only:idem,igas,kill_particle,shuffle_part
 use prompting,    only:prompt
 use setshape,     only:set_shape_interactive,get_shape_dims,shape_volume,get_inside_mask,get_shape_file
 use centreofmass, only:reset_centreofmass
 use units,        only:check_and_convert,umass,unit_density
 use io,           only:id,master,fatal
 integer, intent(inout) :: npart
 integer, intent(inout) :: npartoftype(:)
 real,    intent(inout) :: massoftype(:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 logical, allocatable :: inside(:)
 real    :: rcode,dims(3),vol,rho
 integer :: i,ierr,nerr,itype,nkill

 if (npart < 1) call fatal('moddump_shape','no particles in dump')
 call set_shape_interactive(shape,r)
 call prompt('Enter the bulk density of the body (e.g. 2 g/cm^3)',rho_bulk)
 nerr = 0
 call check_and_convert(r,'radius','length',rcode,nerr)
 call get_shape_dims(shape,rcode,dims,nerr)
 call check_and_convert(rho_bulk,'density','density',rho,nerr)
 if (nerr > 0) call fatal('moddump_shape','could not read the shape or density')
 vol = shape_volume(shape%ishape,dims)
 !
 ! keep the particles inside the shape, about the centre of mass
 !
 call reset_centreofmass(npart,xyzh,vxyzu)
 allocate(inside(npart))
 call get_inside_mask(shape%ishape,dims,0,npart,xyzh,inside,ierr,meshfile=get_shape_file(shape))
 if (ierr /= 0) call fatal('moddump_shape','could not read shape file '//trim(shape%file))
 nkill = 0
 do i=1,npart
    if (.not.inside(i)) then
       call kill_particle(i,npartoftype)
       nkill = nkill + 1
    endif
 enddo
 call shuffle_part(npart)
 if (npart < 1) call fatal('moddump_shape','no particles inside the shape')
 !
 ! particle mass for the requested bulk density
 !
 itype = idem
 if (npartoftype(idem) < 1) itype = igas
 massoftype(itype) = rho*vol/real(npartoftype(itype))
 call reset_centreofmass(npart,xyzh,vxyzu)

 if (id==master) then
    print "(1x,a,i0,a,i0)",'particles kept = ',npart,' of ',npart+nkill
    print "(1x,a,1pg10.3,a,1pg10.3,a)",'body mass = ',rho*vol*umass,' g, bulk density = ',rho*unit_density,' g/cm^3'
 endif

end subroutine modify_dump

end module moddump
