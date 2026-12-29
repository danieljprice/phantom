!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module setshape
!
! Fill a body of given shape with particles on a lattice. The shapes,
! with their dimensions dims(3), are
!   0: sphere      radius
!   1: cylinder    radius, height (along z)
!   2: ellipsoid   semi-axes a, b, c
!   3: box         side lengths in x, y, z
!   4: mesh file   volume-equivalent radius, for a closed triangle mesh
!                  in Wavefront .obj format, centred on its centroid
!                  and scaled to this volume
!
! :References: Moller & Trumbore (1997), J. Graphics Tools 2, 21
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: datafiles, infile_utils, io, mpiutils, physcon, prompting,
!   spherical, unifdis, units, vectorutils
!
 implicit none

 integer, parameter, public :: ishape_sphere    = 0, &
                               ishape_cylinder  = 1, &
                               ishape_ellipsoid = 2, &
                               ishape_box       = 3, &
                               ishape_mesh      = 4
 integer, parameter, public :: nshape_opts = 4

 character(len=*), parameter, public :: shape_opt(0:nshape_opts) = &
    (/'sphere   ','cylinder ','ellipsoid','box      ','mesh file'/)

 integer, parameter, public :: ierr_shape_file = 1, &
                               ierr_shape_type = 2

 !
 ! shape options as read from the .setup file; the first dimension
 ! (radius, semi-axis a or volume-equivalent radius) is given separately,
 ! except for a box, and dims holds the others (see get_shape_tags)
 !
 type shape_t
    integer :: ishape = ishape_sphere
    character(len=20)  :: dims(3) = '1.0'
    character(len=120) :: file = 'shape.obj'
 end type shape_t

 public :: shape_t
 public :: set_shape,shape_volume,shape_extent,inside_shape,get_inside_mask,crop_particles,get_shape_dims
 public :: set_shape_interactive,write_options_shape,read_options_shape,get_shape_file
 public :: read_obj_mesh,scale_mesh,mesh_volume,point_inside_mesh

 private

contains
!-----------------------------------------------------------------------
!+
!  fill a body of the given shape, centred on the origin, with
!  approximately np particles, appended after npart, returning the
!  lattice spacing in psep if requested
!+
!-----------------------------------------------------------------------
subroutine set_shape(lattice,id,master,ishape,dims,hfact,np,npart,xyzh,nptot,ierr,meshfile,mask,psep)
 use unifdis,   only:set_unifdis,mask_prototype
 use spherical, only:set_sphere
 use mpiutils,  only:reduceall_mpi
 character(len=*), intent(in)    :: lattice
 integer,          intent(in)    :: id,master,ishape,np
 real,             intent(in)    :: dims(3),hfact
 integer,          intent(inout) :: npart
 real,             intent(inout) :: xyzh(:,:)
 integer(kind=8),  intent(inout) :: nptot
 integer,          intent(out)   :: ierr
 character(len=*), intent(in), optional :: meshfile
 procedure(mask_prototype), optional :: mask
 real,             intent(out), optional :: psep
 real,    allocatable :: vertices(:,:)
 integer, allocatable :: faces(:,:)
 real    :: dx,xmax(3),xmin(3)
 integer :: npart_old
 integer(kind=8) :: nptot_old

 ierr = 0
 npart_old = npart
 nptot_old = nptot
 dx = shape_volume(ishape,dims)**(1./3.)/real(max(int(np**(1./3.)),1))
 if (present(psep)) psep = dx

 ! box enclosing the shape
 select case(ishape)
 case(ishape_sphere,ishape_cylinder)
    xmax = (/dims(1),dims(1),dims(1)/)
    if (ishape==ishape_cylinder) xmax(3) = 0.5*dims(2)
 case(ishape_ellipsoid)
    xmax = dims
 case(ishape_box)
    xmax = 0.5*dims
 case(ishape_mesh)
    call read_scaled_mesh(ishape,dims,vertices,faces,ierr,meshfile)
    if (ierr /= 0) return
    xmax = maxval(vertices,dim=2)
    xmin = minval(vertices,dim=2)
 case default
    ierr = ierr_shape_type
    return
 end select
 if (ishape /= ishape_mesh) xmin = -xmax

 select case(ishape)
 case(ishape_sphere)
    call set_sphere(lattice,id,master,0.,dims(1),dx,hfact,npart,xyzh,nptot,mask=mask)
 case(ishape_ellipsoid)
    call set_unifdis(lattice,id,master,xmin(1),xmax(1),xmin(2),xmax(2),xmin(3),xmax(3),dx,hfact,&
                     npart,xyzh,.false.,rellipsoid=dims,in_ellipsoid=.true.,nptot=nptot,centre=.true.,mask=mask)
 case(ishape_cylinder)
    call set_unifdis(lattice,id,master,xmin(1),xmax(1),xmin(2),xmax(2),xmin(3),xmax(3),dx,hfact,&
                     npart,xyzh,.false.,rcylmax=dims(1),nptot=nptot,centre=.true.,mask=mask)
 case default
    call set_unifdis(lattice,id,master,xmin(1),xmax(1),xmin(2),xmax(2),xmin(3),xmax(3),dx,hfact,&
                     npart,xyzh,.false.,nptot=nptot,centre=.true.,mask=mask)
 end select

 ! keep only the particles inside the shape, since the lattice can extend past its edges
 if (ishape /= ishape_sphere) then
    call crop_particles(ishape,dims,npart_old,npart,xyzh,ierr,meshfile=meshfile)
    nptot = nptot_old + reduceall_mpi('+',int(npart - npart_old,kind=8))
 endif

end subroutine set_shape

!-----------------------------------------------------------------------
!+
!  remove particles i1+1..npart whose centres are outside a shape
!  centred on the origin (positions and smoothing lengths only)
!+
!-----------------------------------------------------------------------
subroutine crop_particles(ishape,dims,i1,npart,xyzh,ierr,meshfile)
 integer,          intent(in)    :: ishape,i1
 real,             intent(in)    :: dims(3)
 integer,          intent(inout) :: npart
 real,             intent(inout) :: xyzh(:,:)
 integer,          intent(out)   :: ierr
 character(len=*), intent(in), optional :: meshfile
 logical, allocatable :: inside(:)
 integer :: i,j

 allocate(inside(npart))
 call get_inside_mask(ishape,dims,i1,npart,xyzh,inside,ierr,meshfile=meshfile)
 if (ierr /= 0) return
 j = i1
 do i=i1+1,npart
    if (inside(i)) then
       j = j + 1
       xyzh(:,j) = xyzh(:,i)
    endif
 enddo
 npart = j

end subroutine crop_particles

!-----------------------------------------------------------------------
!+
!  whether each of particles i1+1..npart is inside a shape centred on
!  the origin
!+
!-----------------------------------------------------------------------
subroutine get_inside_mask(ishape,dims,i1,npart,xyzh,inside,ierr,meshfile)
 integer,          intent(in)  :: ishape,i1,npart
 real,             intent(in)  :: dims(3),xyzh(:,:)
 logical,          intent(out) :: inside(:)
 integer,          intent(out) :: ierr
 character(len=*), intent(in), optional :: meshfile
 real,    allocatable :: vertices(:,:)
 integer, allocatable :: faces(:,:)
 integer :: i

 ierr = 0
 inside = .false.
 if (ishape==ishape_mesh) then
    call read_scaled_mesh(ishape,dims,vertices,faces,ierr,meshfile)
    if (ierr /= 0) return
    !$omp parallel do default(none) shared(i1,npart,xyzh,vertices,faces,inside) private(i)
    do i=i1+1,npart
       inside(i) = point_inside_mesh(xyzh(1:3,i),vertices,faces)
    enddo
    !$omp end parallel do
 else
    do i=i1+1,npart
       inside(i) = inside_shape(ishape,dims,xyzh(1:3,i))
    enddo
 endif

end subroutine get_inside_mask

!-----------------------------------------------------------------------
!+
!  radius of the smallest sphere about the origin enclosing a shape
!+
!-----------------------------------------------------------------------
real function shape_extent(ishape,dims,ierr,meshfile) result(rext)
 integer,          intent(in)  :: ishape
 real,             intent(in)  :: dims(3)
 integer,          intent(out) :: ierr
 character(len=*), intent(in), optional :: meshfile
 real,    allocatable :: vertices(:,:)
 integer, allocatable :: faces(:,:)

 ierr = 0
 select case(ishape)
 case(ishape_cylinder)
    rext = sqrt(dims(1)**2 + (0.5*dims(2))**2)
 case(ishape_ellipsoid)
    rext = maxval(dims)
 case(ishape_box)
    rext = 0.5*norm2(dims)
 case(ishape_mesh)
    rext = 0.
    call read_scaled_mesh(ishape,dims,vertices,faces,ierr,meshfile)
    if (ierr /= 0) return
    rext = sqrt(maxval(sum(vertices**2,dim=1)))
 case default
    rext = dims(1)
 end select

end function shape_extent

!-----------------------------------------------------------------------
!+
!  volume of a shape
!+
!-----------------------------------------------------------------------
real function shape_volume(ishape,dims) result(vol)
 use physcon, only:pi
 integer, intent(in) :: ishape
 real,    intent(in) :: dims(3)

 select case(ishape)
 case(ishape_cylinder)
    vol = pi*dims(1)**2*dims(2)
 case(ishape_ellipsoid)
    vol = 4./3.*pi*product(dims)
 case(ishape_box)
    vol = product(dims)
 case default
    vol = 4./3.*pi*dims(1)**3
 end select

end function shape_volume

!-----------------------------------------------------------------------
!+
!  whether a point is inside an analytic shape centred on the origin
!+
!-----------------------------------------------------------------------
logical function inside_shape(ishape,dims,x) result(inside)
 integer, intent(in) :: ishape
 real,    intent(in) :: dims(3),x(3)

 select case(ishape)
 case(ishape_cylinder)
    inside = (x(1)**2 + x(2)**2 <= dims(1)**2 .and. abs(x(3)) <= 0.5*dims(2))
 case(ishape_ellipsoid)
    inside = (sum((x/dims)**2) <= 1.)
 case(ishape_box)
    inside = all(abs(x) <= 0.5*dims)
 case default
    inside = (dot_product(x,x) <= dims(1)**2)
 end select

end function inside_shape

!-----------------------------------------------------------------------
!+
!  dimensions of the shape in code units, given the radius r (unused
!  for a box, for which r is returned as the radius of a sphere of the
!  same volume)
!+
!-----------------------------------------------------------------------
subroutine get_shape_dims(shape,r,dims,nerr)
 use units,   only:check_and_convert
 use io,      only:error
 use physcon, only:pi
 type(shape_t), intent(in)    :: shape
 real,          intent(inout) :: r
 real,          intent(out)   :: dims(3)
 integer,       intent(inout) :: nerr
 character(len=10) :: tags(3)
 character(len=40) :: labels(3)
 integer :: i,ndims,ioff

 dims = 0.
 dims(1) = r
 call get_shape_tags(shape%ishape,tags,labels,ndims)
 ioff = 1  ! r is the first dimension, except for a box
 if (shape%ishape==ishape_box) ioff = 0
 do i=1,ndims
    call check_and_convert(shape%dims(i),trim(tags(i)),'length',dims(i+ioff),nerr)
 enddo
 if (shape%ishape==ishape_box) r = (3.*shape_volume(shape%ishape,dims)/(4.*pi))**(1./3.)
 if (any(dims(1:ndims+ioff) <= 0.)) then
    call error('set_shape','dimensions of the shape must be positive')
    nerr = nerr + 1
 endif

end subroutine get_shape_dims

!-----------------------------------------------------------------------
!+
!  names of the shape dimensions besides the radius: the cylinder
!  height, the ellipsoid semi-axes b and c, or the box lengths
!+
!-----------------------------------------------------------------------
subroutine get_shape_tags(ishape,tags,labels,ndims)
 integer,           intent(in)  :: ishape
 character(len=10), intent(out) :: tags(3)
 character(len=40), intent(out) :: labels(3)
 integer,           intent(out) :: ndims

 tags = ''
 labels = ''
 select case(ishape)
 case(ishape_cylinder)
    ndims = 1
    tags(1) = 'height'
    labels(1) = 'cylinder z height'
 case(ishape_ellipsoid)
    ndims = 2
    tags(1:2) = (/'b_axis','c_axis'/)
    labels(1:2) = (/'ellipsoid semi-axis b','ellipsoid semi-axis c'/)
 case(ishape_box)
    ndims = 3
    tags = (/'lx','ly','lz'/)
    labels = (/'box length x','box length y','box length z'/)
 case default
    ndims = 0
 end select

end subroutine get_shape_tags

!-----------------------------------------------------------------------
!+
!  description of the radius for each shape
!+
!-----------------------------------------------------------------------
function radius_label(ishape,c) result(label)
 integer,          intent(in) :: ishape
 character(len=*), intent(in) :: c
 character(len=40) :: label

 select case(ishape)
 case(ishape_ellipsoid)
    label = 'ellipsoid semi-axis a'
 case(ishape_mesh)
    label = 'mesh volume-equivalent radius'
 case default
    label = 'radius of body '//trim(c)
 end select

end function radius_label

!-----------------------------------------------------------------------
!+
!  prompt for the shape and its dimensions, including the radius r
!+
!-----------------------------------------------------------------------
subroutine set_shape_interactive(shape,r)
 use prompting, only:prompt
 type(shape_t),    intent(inout) :: shape
 character(len=*), intent(inout) :: r
 character(len=10) :: tags(3)
 character(len=40) :: labels(3)
 integer :: i,ndims

 do i=0,nshape_opts
    write(*,"(i2,')',1x,a)") i,trim(shape_opt(i))
 enddo
 call prompt('Enter the shape of the body',shape%ishape,0,nshape_opts)
 if (shape%ishape==ishape_mesh) call prompt('Enter the .obj file',shape%file,noblank=.true.)
 if (shape%ishape /= ishape_box) &
    call prompt('Enter the '//trim(radius_label(shape%ishape,''))//' (e.g. 1*rsun)',r,noblank=.true.)
 call get_shape_tags(shape%ishape,tags,labels,ndims)
 do i=1,ndims
    call prompt('Enter the '//trim(labels(i)),shape%dims(i),noblank=.true.)
 enddo

end subroutine set_shape_interactive

!-----------------------------------------------------------------------
!+
!  write the shape and its dimensions, with the radius r written as
!  Rstar, for body label c
!+
!-----------------------------------------------------------------------
subroutine write_options_shape(shape,r,c,iunit)
 use infile_utils, only:write_inopt,get_optstring
 type(shape_t),    intent(in) :: shape
 character(len=*), intent(in) :: r,c
 integer,          intent(in) :: iunit
 character(len=120) :: string
 character(len=10)  :: tags(3)
 character(len=40)  :: labels(3)
 integer :: i,ndims

 call get_optstring(nshape_opts+1,shape_opt,string,9,from_zero=.true.)
 call write_inopt(shape%ishape,'ishape'//trim(c),trim(string),iunit)
 if (shape%ishape==ishape_mesh) call write_inopt(shape%file,'shapefile'//trim(c),'mesh file (.obj)',iunit)
 if (shape%ishape /= ishape_box) call write_inopt(r,'Rstar'//trim(c),&
    trim(radius_label(shape%ishape,c))//' (code units or e.g. 1 rsun)',iunit)
 call get_shape_tags(shape%ishape,tags,labels,ndims)
 do i=1,ndims
    call write_inopt(shape%dims(i),trim(tags(i))//trim(c),trim(labels(i))//' (code units or e.g. 1 km)',iunit)
 enddo

end subroutine write_options_shape

!-----------------------------------------------------------------------
!+
!  read the shape (a sphere if not given) and its dimensions, with the
!  radius r read from Rstar, for body label c
!+
!-----------------------------------------------------------------------
subroutine read_options_shape(shape,r,db,c,nerr)
 use infile_utils, only:inopts,read_inopt
 type(shape_t),    intent(inout) :: shape
 character(len=*), intent(inout) :: r
 type(inopts),     intent(inout) :: db(:)
 character(len=*), intent(in)    :: c
 integer,          intent(inout) :: nerr
 character(len=10) :: tags(3)
 character(len=40) :: labels(3)
 integer :: i,ndims,ierr

 call read_inopt(shape%ishape,'ishape'//trim(c),db,err=ierr,min=0,max=nshape_opts,default=ishape_sphere)
 if (shape%ishape==ishape_mesh) call read_inopt(shape%file,'shapefile'//trim(c),db,errcount=nerr)
 if (shape%ishape /= ishape_box) call read_inopt(r,'Rstar'//trim(c),db,errcount=nerr)
 call get_shape_tags(shape%ishape,tags,labels,ndims)
 do i=1,ndims
    call read_inopt(shape%dims(i),trim(tags(i))//trim(c),db,errcount=nerr)
 enddo

end subroutine read_options_shape

!-----------------------------------------------------------------------
!+
!  read vertices and triangular faces from a .obj file
!  (quadrilateral faces are split into two triangles)
!+
!-----------------------------------------------------------------------
subroutine read_obj_mesh(filename,vertices,faces,ierr)
 character(len=*),     intent(in)  :: filename
 real,    allocatable, intent(out) :: vertices(:,:)
 integer, allocatable, intent(out) :: faces(:,:)
 integer,              intent(out) :: ierr
 integer :: iu,nv,nf

 open(newunit=iu,file=trim(filename),status='old',action='read',iostat=ierr)
 if (ierr /= 0) then
    ierr = ierr_shape_file
    return
 endif
 ! first pass counts the vertices and triangles, second pass reads them
 call read_obj_lines(iu,nv,nf,ierr)
 allocate(vertices(3,nv),faces(3,nf))
 rewind(iu)
 call read_obj_lines(iu,nv,nf,ierr,vertices,faces)
 close(iu)
 if (nv < 4 .or. nf < 4) then
    ierr = ierr_shape_file
 elseif (minval(faces) < 1 .or. maxval(faces) > nv) then
    ierr = ierr_shape_file
 endif

end subroutine read_obj_mesh

!-----------------------------------------------------------------------
!+
!  read a mesh from an .obj file, centred on its centroid and scaled to
!  the volume of the shape
!+
!-----------------------------------------------------------------------
subroutine read_scaled_mesh(ishape,dims,vertices,faces,ierr,meshfile)
 integer,              intent(in)  :: ishape
 real,                 intent(in)  :: dims(3)
 real,    allocatable, intent(out) :: vertices(:,:)
 integer, allocatable, intent(out) :: faces(:,:)
 integer,              intent(out) :: ierr
 character(len=*),     intent(in), optional :: meshfile

 ierr = ierr_shape_file
 if (.not.present(meshfile)) return
 call read_obj_mesh(meshfile,vertices,faces,ierr)
 if (ierr /= 0) return
 call scale_mesh(vertices,faces,shape_volume(ishape,dims))

end subroutine read_scaled_mesh

!-----------------------------------------------------------------------
!+
!  count, and if the arrays are given read, the vertices and
!  triangles in an .obj file
!+
!-----------------------------------------------------------------------
subroutine read_obj_lines(iu,nv,nf,ierr,vertices,faces)
 integer, intent(in)    :: iu
 integer, intent(out)   :: nv,nf
 integer, intent(inout) :: ierr
 real,    intent(out), optional :: vertices(:,:)
 integer, intent(out), optional :: faces(:,:)
 integer :: ios,iosv,iface(4)
 character(len=512) :: line

 nv = 0
 nf = 0
 read(iu,"(a)",iostat=ios) line
 do while (ios == 0)
    line = adjustl(line)
    if (line(1:2)=='v ') then
       nv = nv + 1
       if (present(vertices)) then
          read(line(2:),*,iostat=iosv) vertices(:,nv)
          if (iosv /= 0) ierr = ierr_shape_file
       endif
    elseif (line(1:2)=='f ') then
       call parse_face(line(2:),iface)
       if (any(iface(1:3) < 0)) iface = iface + merge(nv+1,0,iface < 0)  ! relative indices
       nf = nf + 1
       if (present(faces)) faces(:,nf) = iface(1:3)
       if (iface(4) /= 0) then
          nf = nf + 1
          if (present(faces)) faces(:,nf) = (/iface(1),iface(3),iface(4)/)
       endif
    endif
    read(iu,"(a)",iostat=ios) line
 enddo

end subroutine read_obj_lines

!-----------------------------------------------------------------------
!+
!  vertex indices of a face from a line such as '1/1/1 2/2/2 3/3/3',
!  with iface(4)=0 for a triangle
!+
!-----------------------------------------------------------------------
subroutine parse_face(line,iface)
 character(len=*), intent(in)  :: line
 integer,          intent(out) :: iface(4)
 integer :: k,i1,i2,ios

 iface = 0
 i2 = 0
 do k=1,4
    ! next blank-separated token is line(i1:i2), of which only the part before any '/' is used
    i1 = verify(line(i2+1:),' ')
    if (i1==0) exit
    i1 = i2 + i1
    i2 = i1 + scan(line(i1:),' /') - 2
    read(line(i1:i2),*,iostat=ios) iface(k)
    i2 = i1 + index(line(i1:),' ') - 2
 enddo

end subroutine parse_face

!---------------------------------------------------------------------------
!+
!  shift a mesh so its centroid is at the origin and scale it to volume vol
!+
!---------------------------------------------------------------------------
subroutine scale_mesh(vertices,faces,vol)
 real,    intent(inout) :: vertices(:,:)
 integer, intent(in)    :: faces(:,:)
 real,    intent(in)    :: vol
 real    :: vmesh,xcen(3)
 integer :: i

 vmesh = mesh_volume(vertices,faces,xcen)
 do i=1,size(vertices,2)
    vertices(:,i) = (vertices(:,i) - xcen)*(vol/abs(vmesh))**(1./3.)
 enddo

end subroutine scale_mesh

!-----------------------------------------------------------------------
!+
!  volume and centroid of a closed mesh, summing the signed volumes of
!  the tetrahedra formed by each face and the origin
!+
!-----------------------------------------------------------------------
real function mesh_volume(vertices,faces,xcen) result(vol)
 use vectorutils, only:cross_product
 real,    intent(in)  :: vertices(:,:)
 integer, intent(in)  :: faces(:,:)
 real,    intent(out) :: xcen(3)
 real    :: v1(3),v2(3),v3(3),dvol
 integer :: i

 vol  = 0.
 xcen = 0.
 do i=1,size(faces,2)
    v1 = vertices(:,faces(1,i))
    v2 = vertices(:,faces(2,i))
    v3 = vertices(:,faces(3,i))
    dvol = dot_product(v1,cross_product(v2,v3))/6.
    vol  = vol + dvol
    xcen = xcen + 0.25*dvol*(v1 + v2 + v3)
 enddo
 if (abs(vol) > 0.) xcen = xcen/vol

end function mesh_volume

!-----------------------------------------------------------------------
!+
!  whether a point is inside a closed mesh, by counting the crossings
!  of a ray from the point
!+
!-----------------------------------------------------------------------
logical function point_inside_mesh(p,vertices,faces) result(inside)
 real,    intent(in) :: p(3),vertices(:,:)
 integer, intent(in) :: faces(:,:)
 real, parameter :: dir(3) = (/1.0,0.39271,0.18391/)  ! avoids rays along edges of regular meshes
 integer :: i,nhit

 nhit = 0
 do i=1,size(faces,2)
    if (ray_hits_triangle(p,dir,vertices(:,faces(1,i)),vertices(:,faces(2,i)),vertices(:,faces(3,i)))) &
       nhit = nhit + 1
 enddo
 inside = (mod(nhit,2)==1)

end function point_inside_mesh

!-----------------------------------------------------------------------
!+
!  ray-triangle intersection test (Moller & Trumbore 1997)
!+
!-----------------------------------------------------------------------
logical function ray_hits_triangle(orig,dir,v0,v1,v2) result(hit)
 use vectorutils, only:cross_product
 real, intent(in) :: orig(3),dir(3),v0(3),v1(3),v2(3)
 real, parameter :: eps = 1.e-12
 real :: edge1(3),edge2(3),h(3),s(3),q(3),a,u,v

 hit = .false.
 edge1 = v1 - v0
 edge2 = v2 - v0
 h = cross_product(dir,edge2)
 a = dot_product(edge1,h)
 if (abs(a) < eps*dot_product(edge1,edge1)) return  ! ray parallel to the triangle
 s = orig - v0
 u = dot_product(s,h)/a
 if (u < 0. .or. u > 1.) return
 q = cross_product(s,edge1)
 v = dot_product(dir,q)/a
 if (v < 0. .or. u + v > 1.) return
 hit = (dot_product(edge2,q)/a > 0.)

end function ray_hits_triangle

!-----------------------------------------------------------------------
!+
!  path to the mesh file of a shape: in the current directory, or in
!  data/shape_models, downloading it if necessary
!+
!-----------------------------------------------------------------------
function get_shape_file(shape) result(meshfile)
 use datafiles, only:find_phantom_datafile
 type(shape_t), intent(in)     :: shape
 character(len=:), allocatable :: meshfile

 meshfile = trim(shape%file)
 if (shape%ishape==ishape_mesh) meshfile = find_phantom_datafile(shape%file,'shape_models')

end function get_shape_file

end module setshape
