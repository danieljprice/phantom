!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setrubblepile
!
! Set up a rubble-pile body made of dem grains, in any of the shapes
! in setshape. Without relaxation, grains fill the shape on a close
! packed lattice, just touching. With relaxation, grains are placed
! at random in a sphere enclosing the shape, relaxed under self-gravity
! and contacts (in a frame rotating with the body, if it spins), then
! cropped to the shape. About np grains fill the body, and the grain
! mass gives the requested mass or bulk density. A spinning body is
! set up with the z axis of its shape along the spin axis.
!
! Called from set_star for a uniform-density body with dem = T; the
! same body is otherwise made of SPH particles.
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: dem, eos, io, kernel, mpidomain, mpiutils, options, part,
!   physcon, relaxstar, setshape, setstar, spherical, units, vectorutils
!
 implicit none

 real, parameter :: packing0 = 0.45  ! initial volume fraction of grains, loosely packed
 real, parameter :: packing  = 0.63  ! volume fraction of grains in the relaxed body

 public :: set_rubblepile,set_body_spin,align_z_axis

 private

contains
!-----------------------------------------------------------------------
!+
!  a rubble pile of about np dem grains appended after npart, at rest
!  at the origin, filling the shape with dimensions dims and mass mbody
!  (code units), relaxed in a frame rotating with angular velocity spin.
!  Existing particles and sink particles are excluded from the relaxation
!+
!-----------------------------------------------------------------------
subroutine set_rubblepile(id,master,bodyshape,dims,mbody,np,relax,spin,npart,npartoftype,massoftype,&
                        xyzh,vxyzu,xyzmh_ptmass,nptmass,mbody_out,ierr)
 use part,      only:idem,set_particle_type,use_dem,allocate_dem_spin
 use kernel,    only:radkern
 use dem,       only:init_dem,kn_cgs
 use units,     only:udist,umass,utime,unit_density
 use physcon,   only:pi
 use setshape,  only:shape_t,shape_volume,shape_extent,crop_particles,ishape_mesh,&
                     get_shape_file,set_shape
 use spherical, only:set_sphere
 use relaxstar, only:relax_dem
 use mpidomain, only:i_belong
 use mpiutils,  only:reduceall_mpi
 use io,        only:error,warning
 integer,       intent(in)    :: id,master,nptmass,np
 type(shape_t), intent(in)    :: bodyshape
 logical,       intent(in)    :: relax
 real,          intent(in)    :: dims(3),mbody,spin
 integer,       intent(inout) :: npart,npartoftype(:)
 real,          intent(inout) :: massoftype(:),xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:)
 real,          intent(out)   :: mbody_out
 integer,       intent(out)   :: ierr
 real    :: vol,rext,rgrain,hgrain,rpile,psep,pmass,overlap,rn,kn_min,xcm(3)
 integer :: i,i1,npile,ierr_relax
 integer(kind=8) :: nptot,ngrains
 logical :: mass_is_set
 character(len=:), allocatable :: meshfile

 ierr = 0
 mbody_out = 0.
 meshfile = get_shape_file(bodyshape)
 vol  = shape_volume(bodyshape%ishape,dims)
 rext = shape_extent(bodyshape%ishape,dims,ierr,meshfile=meshfile)
 if (ierr /= 0 .or. np < 1 .or. mbody <= 0.) then
    call error('set_rubblepile','could not set up the body, check its options')
    ierr = max(ierr,1)
    return
 endif

 i1    = npart
 nptot = reduceall_mpi('+',int(npart,kind=8))
 if (relax) then
    !
    ! grains at random, loosely packed, in a sphere that holds enough grains
    ! to enclose the shape once they have settled, sized so np grains fill it
    !
    rgrain = (packing*vol/(4./3.*pi*np))**(1./3.)
    npile  = nint(packing*(1.1*rext/rgrain)**3)
    rpile  = rgrain*(npile/packing0)**(1./3.)
    psep   = 2.*rgrain
    call set_sphere('random',id,master,0.,rpile,psep,1.,npart,xyzh,nptot,&
                    np_requested=npile,mask=i_belong,verbose=.false.)
 else
    !
    ! grains on a close packed lattice filling the shape, just touching
    !
    call set_shape('closepacked',id,master,bodyshape%ishape,dims,1.,np,npart,xyzh,nptot,&
                   ierr,meshfile=meshfile,mask=i_belong,psep=psep)
    if (ierr /= 0) return
    rgrain = 0.5*psep
 endif
 !
 ! make the new particles dem grains of radius rgrain, at rest
 !
 hgrain = 2.*rgrain/radkern
 do i=i1+1,npart
    xyzh(4,i) = hgrain
    vxyzu(:,i) = 0.
    call set_particle_type(i,idem)
 enddo
 npartoftype(idem) = npartoftype(idem) + npart - i1
 use_dem = .true.
 call allocate_dem_spin
 !
 ! provisional grain mass, so the body has its mass during the relaxation
 !
 mass_is_set = (massoftype(idem) > 0.)
 if (.not.mass_is_set) massoftype(idem) = mbody/real(reduceall_mpi('+',npart - i1))
 !
 ! contacts stiff enough that grains overlap by less than about 1 per cent of
 ! their radius under the central pressure of the body, P_c = (2 pi/3) G rho^2 R^2,
 ! i.e. kn > 400 P_c R_grain
 !
 kn_min = 400.*2.*pi/3.*(mbody/vol)**2*rext**2*rgrain*real(umass/utime**2)
 if (kn_cgs < kn_min) then
    kn_cgs = real(10.**ceiling(log10(kn_min)))
    if (id==master) write(*,"(1x,a,1pg10.3,a)") 'raising kn_cgs to ',kn_cgs,&
       ' g/s^2 so grains overlap by less than 1% under self-gravity'
 endif
 call init_dem()

 if (relax) then
    !
    ! relax the grains, excluding existing particles and sinks
    !
    xyzh(4,1:i1) = -abs(xyzh(4,1:i1))
    xyzmh_ptmass(4,1:nptmass) = -abs(xyzmh_ptmass(4,1:nptmass))
    call relax_dem(i1,npart,xyzh,vxyzu,ierr_relax,omega=spin)
    if (ierr_relax /= 0) call warning('set_rubblepile','relaxation of the grains failed or did not converge')
    xyzh(4,1:i1) = abs(xyzh(4,1:i1))
    xyzmh_ptmass(4,1:nptmass) = abs(xyzmh_ptmass(4,1:nptmass))
    !
    ! crop to the shape, about the centre of the pile
    !
    xcm = get_centre(i1,npart,xyzh)
    do i=i1+1,npart
       xyzh(1:3,i) = xyzh(1:3,i) - xcm
    enddo
    npile = npart
    call crop_particles(bodyshape%ishape,dims,i1,npart,xyzh,ierr,meshfile=meshfile)
    if (ierr /= 0) return
    npartoftype(idem) = npartoftype(idem) - (npile - npart)
 endif
 !
 ! grain mass from the body mass, unless already set by another body
 !
 ngrains = reduceall_mpi('+',int(npart - i1,kind=8))
 rn = real(ngrains)
 if (mass_is_set) then
    if (abs(rn*massoftype(idem) - mbody) > 0.01*mbody) &
       call warning('set_rubblepile','grain mass already set, so the body mass differs from that requested')
 else
    massoftype(idem) = mbody/rn
 endif
 pmass = massoftype(idem)
 mbody_out = rn*pmass
 !
 ! check the overlap of the grains, and print a summary
 !
 overlap = reduceall_mpi('max',max_overlap(i1,npart,xyzh,rgrain))
 if (overlap > 0.01) call warning('set_rubblepile','grains overlap by more than 1% of their radius: increase kn_cgs')
 if (id==master) then
    write(*,"(1x,a,i0,a,1pg10.3,a)") 'rubble pile: ',ngrains,' grains of radius ',rgrain*real(udist),' cm'
    write(*,"(1x,a,1pg10.3)") 'maximum overlap/grain radius = ',overlap
    write(*,"(1x,a,1pg10.3,a,1pg10.3,a)") 'packing fraction = ',rn*4./3.*pi*rgrain**3/vol,&
                                          ', grain density = ',pmass/(4./3.*pi*rgrain**3)*real(unit_density),' g/cm^3'
    write(*,"(1x,a,1pg10.3,a,1pg10.3,a)") 'body mass = ',rn*pmass*real(umass),' g, bulk density = ',&
                                          rn*pmass/vol*real(unit_density),' g/cm^3'
    if (bodyshape%ishape==ishape_mesh) write(*,"(1x,a)") 'shape from '//trim(bodyshape%file)
 endif

end subroutine set_rubblepile

!-----------------------------------------------------------------------
!+
!  mean position of particles i1+1..npart, i.e. their centre of mass
!  (all particles in a body have the same mass)
!+
!-----------------------------------------------------------------------
function get_centre(i1,npart,xyzh) result(xcm)
 use mpiutils, only:reduceall_mpi
 integer, intent(in) :: i1,npart
 real,    intent(in) :: xyzh(:,:)
 real    :: xcm(3)
 integer :: n

 n = int(reduceall_mpi('+',npart - i1))
 xcm = reduceall_mpi('+',sum(xyzh(1:3,i1+1:npart),dim=2))/max(n,1)

end function get_centre

!-----------------------------------------------------------------------
!+
!  maximum overlap of grains of radius r, as a fraction of r (pairs of
!  grains on this MPI task only)
!+
!-----------------------------------------------------------------------
real function max_overlap(i1,npart,xyzh,r) result(overlap)
 integer, intent(in) :: i1,npart
 real,    intent(in) :: xyzh(:,:),r
 integer :: i,j

 overlap = 0.
 !$omp parallel do default(none) shared(i1,npart,xyzh,r) private(i,j) &
 !$omp reduction(max:overlap) schedule(dynamic)
 do i=i1+1,npart
    do j=i+1,npart
       overlap = max(overlap,(2.*r - norm2(xyzh(1:3,i) - xyzh(1:3,j)))/r)
    enddo
 enddo
 !$omp end parallel do

end function max_overlap

!-----------------------------------------------------------------------
!+
!  rotate particles i1+1..npart about the origin so that the z axis
!  points along axis
!+
!-----------------------------------------------------------------------
subroutine align_z_axis(i1,npart,xyzh,axis)
 use vectorutils, only:rotatevec,cross_product
 integer, intent(in)    :: i1,npart
 real,    intent(inout) :: xyzh(:,:)
 real,    intent(in)    :: axis(3)
 real, parameter :: zaxis(3) = (/0.,0.,1./)
 real    :: k(3),theta
 integer :: i

 k = cross_product(zaxis,axis)
 theta = acos(max(-1.,min(1.,axis(3)/norm2(axis))))
 if (norm2(k) <= epsilon(0.)) then
    if (theta < 1.) return  ! already along z
    k = (/1.,0.,0./)        ! antiparallel: flip about x
 endif
 do i=i1+1,npart
    call rotatevec(xyzh(1:3,i),k,theta)
 enddo

end subroutine align_z_axis

!-----------------------------------------------------------------------
!+
!  add solid-body rotation with angular velocity omega about the
!  centre of particles i1+1..npart; dem grains also get the same spin
!+
!-----------------------------------------------------------------------
subroutine set_body_spin(i1,npart,xyzh,vxyzu,omega)
 use part,        only:iphase,iamtype,idem,maxphase,maxp,massoftype,spinxyz
 use dem,         only:dem_radius,dem_inertia
 use vectorutils, only:cross_product
 integer, intent(in)    :: i1,npart
 real,    intent(in)    :: xyzh(:,:),omega(3)
 real,    intent(inout) :: vxyzu(:,:)
 real    :: xcm(3)
 integer :: i

 xcm = get_centre(i1,npart,xyzh)
 do i=i1+1,npart
    vxyzu(1:3,i) = vxyzu(1:3,i) + cross_product(omega,xyzh(1:3,i) - xcm)
    if (maxphase==maxp) then
       if (iamtype(iphase(i))==idem) spinxyz(:,i) = &
          dem_inertia(massoftype(idem),dem_radius(xyzh(4,i)))*omega
    endif
 enddo

end subroutine set_body_spin

end module setrubblepile
