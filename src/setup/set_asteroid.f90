!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setasteroid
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
! The options share their names with those for a uniform-density
! body in set_star (shape, Rstar, Mstar, np), so the same body can be
! set up either as dem grains or as SPH particles.
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: dem, eos, infile_utils, io, kernel, mpidomain, mpiutils,
!   options, part, physcon, relaxstar, setshape, setstar, spherical, units,
!   vectorutils
!
 use setshape, only:shape_t
 implicit none

 type asteroid_t
    type(shape_t)     :: shape
    character(len=20) :: r = '1 km'      ! radius (see setshape for each shape)
    character(len=20) :: m = '2 g/cm^3'  ! mass or bulk density
    integer           :: np = 2000       ! approximate number of grains or SPH particles
    logical           :: dem = .true.    ! dem grains (T) or SPH particles (F)
 end type asteroid_t

 real, parameter :: packing0 = 0.45  ! initial volume fraction of grains, loosely packed
 real, parameter :: packing  = 0.63  ! volume fraction of grains in the relaxed body

 public :: asteroid_t,set_asteroid,set_body_spin,align_z_axis,print_spin_period
 public :: write_options_asteroid,read_options_asteroid

 private

contains
!-----------------------------------------------------------------------
!+
!  set up a body appended after npart, made of dem grains (a rubble
!  pile) or of SPH particles (a uniform-density body, set by set_star),
!  centred on x0 (default the origin), moving with v0 and spinning with
!  angular velocity omega. Existing particles and sink particles are
!  excluded from the relaxation
!+
!-----------------------------------------------------------------------
subroutine set_asteroid(id,master,ast,relax,npart,npartoftype,massoftype,xyzh,vxyzu,&
                        xyzmh_ptmass,nptmass,ierr,x0,v0,omega,mbody_out)
 integer,          intent(in)    :: id,master,nptmass
 type(asteroid_t), intent(in)    :: ast
 logical,          intent(in)    :: relax
 integer,          intent(inout) :: npart,npartoftype(:)
 real,             intent(inout) :: massoftype(:),xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:)
 integer,          intent(out)   :: ierr
 real,             intent(in),  optional :: x0(3),v0(3),omega(3)
 real,             intent(out), optional :: mbody_out
 real    :: spin(3),mbody
 integer :: i,i1

 spin = 0.
 if (present(omega)) spin = omega
 i1 = npart
 if (ast%dem) then
    call set_dem_body(id,master,ast,relax,norm2(spin),npart,npartoftype,massoftype,&
                      xyzh,vxyzu,xyzmh_ptmass,nptmass,mbody,ierr)
 else
    call set_sph_body(id,master,ast,relax,npart,npartoftype,massoftype,&
                      xyzh,vxyzu,xyzmh_ptmass,nptmass,mbody,ierr)
 endif
 if (ierr /= 0) return
 if (present(mbody_out)) mbody_out = mbody
 !
 ! align the z axis with the spin axis, and spin the body
 !
 if (norm2(spin) > 0.) then
    call align_z_axis(i1,npart,xyzh,spin)
    call set_body_spin(i1,npart,xyzh,vxyzu,spin)
 endif
 !
 ! place the body at x0, moving with v0
 !
 do i=i1+1,npart
    if (present(x0)) xyzh(1:3,i) = xyzh(1:3,i) + x0
    if (present(v0)) vxyzu(1:3,i) = vxyzu(1:3,i) + v0
 enddo

end subroutine set_asteroid

!-----------------------------------------------------------------------
!+
!  a uniform-density body of SPH particles, at rest at the origin,
!  with the equation of state in ieos (e.g. Tillotson)
!+
!-----------------------------------------------------------------------
subroutine set_sph_body(id,master,ast,relax,npart,npartoftype,massoftype,&
                        xyzh,vxyzu,xyzmh_ptmass,nptmass,mbody,ierr)
 use setstar,   only:star_t,set_star,set_defaults_star,iuniform
 use part,      only:eos_vars,rad,vxyz_ptmass,hfact,igas
 use options,   only:ieos
 use eos,       only:gamma,X_in,Z_in,use_var_comp
 use mpidomain, only:i_belong
 use mpiutils,  only:reduceall_mpi
 integer,          intent(in)    :: id,master,nptmass
 type(asteroid_t), intent(in)    :: ast
 logical,          intent(in)    :: relax
 integer,          intent(inout) :: npart,npartoftype(:)
 real,             intent(inout) :: massoftype(:),xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:)
 real,             intent(out)   :: mbody
 integer,          intent(out)   :: ierr
 type(star_t)    :: star
 real            :: rhozero
 integer         :: nsinks,i1
 integer(kind=8) :: ntot

 call set_defaults_star(star)
 star%iprofile = iuniform
 star%shape    = ast%shape
 star%r        = ast%r
 star%m        = ast%m
 star%np       = ast%np
 nsinks = nptmass
 i1 = npart
 call set_star(id,master,star,xyzh,vxyzu,eos_vars,rad,npart,npartoftype,massoftype,hfact,&
               xyzmh_ptmass,vxyz_ptmass,nsinks,ieos,gamma,X_in,Z_in,relax,use_var_comp,&
               .false.,rhozero,ntot,i_belong,ierr,write_files=.false.)
 mbody = massoftype(igas)*real(reduceall_mpi('+',npart - i1))

end subroutine set_sph_body

!-----------------------------------------------------------------------
!+
!  a rubble pile of dem grains, at rest at the origin, relaxed in a
!  frame rotating with angular velocity spin
!+
!-----------------------------------------------------------------------
subroutine set_dem_body(id,master,ast,relax,spin,npart,npartoftype,massoftype,&
                        xyzh,vxyzu,xyzmh_ptmass,nptmass,mbody_out,ierr)
 use part,      only:idem,set_particle_type,use_dem
 use kernel,    only:radkern
 use dem,       only:init_dem,kn_cgs
 use units,     only:check_and_convert,is_density_unit,udist,umass,utime,unit_density
 use physcon,   only:pi
 use setshape,  only:get_shape_dims,shape_volume,shape_extent,crop_particles,ishape_mesh,&
                     get_shape_file,set_shape
 use spherical, only:set_sphere
 use relaxstar, only:relax_dem
 use mpidomain, only:i_belong
 use mpiutils,  only:reduceall_mpi
 use io,        only:error,warning
 integer,          intent(in)    :: id,master,nptmass
 type(asteroid_t), intent(in)    :: ast
 logical,          intent(in)    :: relax
 real,             intent(in)    :: spin
 integer,          intent(inout) :: npart,npartoftype(:)
 real,             intent(inout) :: massoftype(:),xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:)
 real,             intent(out)   :: mbody_out
 integer,          intent(out)   :: ierr
 real    :: r,rho0,mbody,vol,dims(3),rext,rgrain,hgrain,rpile,psep,pmass,overlap,rn,kn_min,xcm(3)
 integer :: i,i1,npile,nerr,ierr_relax
 integer(kind=8) :: nptot,ngrains
 logical :: mass_is_set
 character(len=:), allocatable :: meshfile

 ierr = 0
 nerr = 0
 !
 ! size, volume and mass of the body in code units
 !
 meshfile = get_shape_file(ast%shape)
 call check_and_convert(ast%r,'radius','length',r,nerr)
 call get_shape_dims(ast%shape,r,dims,nerr)
 vol = shape_volume(ast%shape%ishape,dims)
 if (is_density_unit(ast%m)) then
    call check_and_convert(ast%m,'density','density',rho0,nerr)
    mbody = rho0*vol
 else
    call check_and_convert(ast%m,'mass','mass',mbody,nerr)
 endif
 rext = shape_extent(ast%shape%ishape,dims,ierr,meshfile=meshfile)
 if (nerr > 0 .or. ierr /= 0 .or. ast%np < 1 .or. mbody <= 0.) then
    call error('set_asteroid','could not set up the body, check its options')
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
    rgrain = (packing*vol/(4./3.*pi*ast%np))**(1./3.)
    npile  = nint(packing*(1.1*rext/rgrain)**3)
    rpile  = rgrain*(npile/packing0)**(1./3.)
    psep   = 2.*rgrain
    call set_sphere('random',id,master,0.,rpile,psep,1.,npart,xyzh,nptot,&
                    np_requested=npile,mask=i_belong,verbose=.false.)
 else
    !
    ! grains on a close packed lattice filling the shape, just touching
    !
    call set_shape('closepacked',id,master,ast%shape%ishape,dims,1.,ast%np,npart,xyzh,nptot,&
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
    call crop_particles(ast%shape%ishape,dims,i1,npart,xyzh,ierr,meshfile=meshfile)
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
       call warning('set_asteroid','grain mass already set, so the body mass differs from that requested')
 else
    massoftype(idem) = mbody/rn
 endif
 pmass = massoftype(idem)
 mbody_out = rn*pmass
 !
 ! check the overlap of the grains, and print a summary
 !
 overlap = reduceall_mpi('max',max_overlap(i1,npart,xyzh,rgrain))
 if (overlap > 0.01) call warning('set_asteroid','grains overlap by more than 1% of their radius: increase kn_cgs')
 if (id==master) then
    write(*,"(1x,a,i0,a,1pg10.3,a)") 'rubble pile: ',ngrains,' grains of radius ',rgrain*real(udist),' cm'
    write(*,"(1x,a,1pg10.3)") 'maximum overlap/grain radius = ',overlap
    write(*,"(1x,a,1pg10.3,a,1pg10.3,a)") 'packing fraction = ',rn*4./3.*pi*rgrain**3/vol,&
                                          ', grain density = ',pmass/(4./3.*pi*rgrain**3)*real(unit_density),' g/cm^3'
    write(*,"(1x,a,1pg10.3,a,1pg10.3,a)") 'body mass = ',rn*pmass*real(umass),' g, bulk density = ',&
                                          rn*pmass/vol*real(unit_density),' g/cm^3'
    if (ast%shape%ishape==ishape_mesh) write(*,"(1x,a)") 'shape from '//trim(ast%shape%file)
 endif

end subroutine set_dem_body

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

!-----------------------------------------------------------------------
!+
!  write the options for a rubble pile, for body label c
!+
!-----------------------------------------------------------------------
subroutine write_options_asteroid(ast,c,iunit)
 use infile_utils, only:write_inopt
 use setshape,     only:write_options_shape
 type(asteroid_t), intent(in) :: ast
 character(len=*), intent(in) :: c
 integer,          intent(in) :: iunit

 call write_options_shape(ast%shape,ast%r,c,iunit)
 call write_inopt(ast%m,'Mstar'//trim(c),'mass of body '//trim(c)//' (code units or e.g. 1e15 g or bulk density 2 g/cm^3)',iunit)
 call write_inopt(ast%np,'np'//trim(c),'approximate number of dem grains',iunit)

end subroutine write_options_asteroid

!-----------------------------------------------------------------------
!+
!  read the options for a rubble pile, for body label c
!+
!-----------------------------------------------------------------------
subroutine read_options_asteroid(ast,db,c,nerr)
 use infile_utils, only:inopts,read_inopt
 use setshape,     only:read_options_shape
 type(asteroid_t), intent(inout) :: ast
 type(inopts),     intent(inout) :: db(:)
 character(len=*), intent(in)    :: c
 integer,          intent(inout) :: nerr

 call read_options_shape(ast%shape,ast%r,db,c,nerr)
 call read_inopt(ast%m,'Mstar'//trim(c),db,errcount=nerr)
 call read_inopt(ast%np,'np'//trim(c),db,errcount=nerr,min=1)

end subroutine read_options_asteroid

!----------------------------------------------------------------
!+
!  print the spin of a body, and how close it is to the spin
!  limit of a fluid body
!+
!----------------------------------------------------------------
subroutine print_spin_period(name,period_s,spin_axis,m_body,r_body)
 use units,   only:utime
 use physcon, only:twopi,hours
 character(len=*), intent(in) :: name
 real,             intent(in) :: period_s,spin_axis(3),m_body,r_body
 real :: omega,omega_crit,period_crit_s

 omega = twopi/(period_s/utime)
 omega_crit = sqrt(m_body/r_body**3)
 period_crit_s = twopi/omega_crit*utime
 print "(a,1pg10.3,a,1pg10.3,a)",' '//trim(name)//' spin period = ',period_s,' s (',period_s/hours,' hrs)'
 print "(a,3(1x,1pg10.3))",' '//trim(name)//' spin axis   = ',spin_axis
 print "(a,1pg10.3,a)",' '//trim(name)//' spin rate   = ',omega/utime,' rad/s'
 print "(a,1pg10.3)",' omega/omega_crit (fluid spin limit) = ',omega/omega_crit
 print "(a,1pg10.3,a,1pg10.3,a)",' fluid spin-limit period = ',period_crit_s,' s (',period_crit_s/hours,' hrs)'

end subroutine print_spin_period

end module setasteroid
