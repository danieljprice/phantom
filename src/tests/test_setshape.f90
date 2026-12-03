!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testsetshape
!
! Unit tests of setting up bodies of non-spherical shape
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: io, mpidomain, mpiutils, physcon, setshape, testutils
!
 use testutils, only:checkval,update_test_scores
 implicit none
 public :: test_setshape

 private

contains
!-----------------------------------------------------------------------
!+
!   unit tests of the setshape module
!+
!-----------------------------------------------------------------------
subroutine test_setshape(ntests,npass)
 use io,       only:id,master
 use mpiutils, only:barrier_mpi
 use setshape, only:nshape_opts
 integer, intent(inout) :: ntests,npass
 character(len=*), parameter :: cubefile = 'test_cube.obj'
 integer :: ishape,iu

 if (id==master) write(*,"(/,a,/)") '--> TESTING SHAPE SETUP'

 if (id==master) call write_cube_obj(cubefile)
 call barrier_mpi()  ! all tasks read the file
 call test_mesh(ntests,npass,cubefile)
 do ishape=0,nshape_opts
    call test_fill_shape(ntests,npass,ishape,cubefile)
 enddo
 call test_sphere_exactN(ntests,npass)
 call barrier_mpi()
 if (id==master) then
    open(newunit=iu,file=cubefile,status='old')
    close(iu,status='delete')
 endif

end subroutine test_setshape

!-----------------------------------------------------------------------
!+
!   reading a mesh, its volume and centroid, and inside/outside tests
!+
!-----------------------------------------------------------------------
subroutine test_mesh(ntests,npass,cubefile)
 use setshape, only:read_obj_mesh,mesh_volume,scale_mesh,point_inside_mesh,ierr_shape_file
 integer,          intent(inout) :: ntests,npass
 character(len=*), intent(in)    :: cubefile
 real, allocatable :: vertices(:,:)
 integer, allocatable :: faces(:,:)
 real    :: vol,xcen(3),xin(3),xout(3)
 integer :: ierr,nfail(8)
 real, parameter :: x0(3) = (/2.,3.,4./)  ! centre of the cube, of side 2

 nfail = 0
 call read_obj_mesh('does_not_exist.obj',vertices,faces,ierr)
 call checkval(ierr,ierr_shape_file,0,nfail(1),'missing mesh file gives error')
 if (allocated(vertices)) deallocate(vertices)
 if (allocated(faces)) deallocate(faces)

 call read_obj_mesh(cubefile,vertices,faces,ierr)
 call checkval(ierr,0,0,nfail(2),'read cube mesh')
 call checkval(size(faces,2),12,0,nfail(3),'quadrilateral faces split into triangles')
 vol = mesh_volume(vertices,faces,xcen)
 call checkval(vol,8.,1.e-15,nfail(4),'volume of cube mesh')
 call checkval(3,xcen,x0,1.e-15,nfail(5),'centroid of cube mesh')
 xin  = x0 + (/0.9,-0.7,0.3/)
 xout = x0 + (/1.1,0.,0./)
 call checkval(point_inside_mesh(xin,vertices,faces),.true.,nfail(6),'point inside mesh')
 call checkval(point_inside_mesh(xout,vertices,faces),.false.,nfail(7),'point outside mesh')
 call scale_mesh(vertices,faces,1.)
 vol = mesh_volume(vertices,faces,xcen)
 call checkval(vol,1.,4.e-16,nfail(8),'volume of scaled mesh')
 call update_test_scores(ntests,nfail,npass)

end subroutine test_mesh

!-----------------------------------------------------------------------
!+
!   fill a shape with particles and check that the particles are
!   inside it, centred on the origin, and have the right axis ratios
!+
!-----------------------------------------------------------------------
subroutine test_fill_shape(ntests,npass,ishape,cubefile)
 use setshape,  only:set_shape,shape_opt,ishape_cylinder,ishape_ellipsoid,&
                     ishape_box,ishape_mesh
 use mpidomain, only:i_belong
 use mpiutils,  only:reduceall_mpi
 use physcon,   only:pi
 integer,          intent(inout) :: ntests,npass
 integer,          intent(in)    :: ishape
 character(len=*), intent(in)    :: cubefile
 integer, parameter :: np = 4000
 real    :: xyzh(4,4*np),dims(3),xcom(3),x2(3),qexp(2),psep,tolq,tolcom
 integer :: npart,ierr,i,ninside,nfail(5)
 integer(kind=8) :: nptot
 character(len=20) :: label

 ! dimensions, and the expected ratios of the root mean square y and z to
 ! that of x (the second moments of a uniform body are a^2/5 for an
 ! ellipsoid, R^2/4 and H^2/12 for a cylinder and L^2/12 for a box)
 select case(ishape)
 case(ishape_cylinder)
    dims   = (/1.,3.,0./)
    qexp   = (/1.,dims(2)/(sqrt(3.)*dims(1))/)
    tolq   = 1.2e-2
    tolcom = 7.2e-2
 case(ishape_ellipsoid)
    dims   = (/1.,0.8,0.5/)
    qexp   = dims(2:3)/dims(1)
    tolq   = 2.6e-3
    tolcom = 1.7e-2
 case(ishape_box)
    dims   = (/1.,2.,0.5/)
    qexp   = dims(2:3)/dims(1)
    tolq   = 1.4e-2
    tolcom = 0.18
 case(ishape_mesh)
    ! a cube scaled to the volume of the unit sphere; the closepacked
    ! lattice is not symmetric in x, y and z
    dims   = (/1.,0.,0./)
    qexp   = 1.
    tolq   = 2.3e-2
    tolcom = 0.29
 case default
    dims   = (/1.,0.,0./)
    qexp   = 1.
    tolq   = 5.5e-3
    tolcom = 2.e-2
 end select
 label = shape_opt(ishape)

 npart = 0
 nptot = 0
 call set_shape('closepacked',0,0,ishape,dims,1.2,np,npart,xyzh,nptot,ierr,meshfile=cubefile,mask=i_belong)

 ninside = 0
 xcom = 0.
 x2 = 0.
 do i=1,npart
    if (inside(ishape,dims,xyzh(1:3,i))) ninside = ninside + 1
    xcom = xcom + xyzh(1:3,i)
    x2   = x2 + xyzh(1:3,i)**2
 enddo
 ninside = int(reduceall_mpi('+',ninside))
 xcom = reduceall_mpi('+',xcom)/real(nptot)
 x2   = reduceall_mpi('+',x2)
 psep = (4./3.*pi/real(nptot))**(1./3.)

 nfail = 0
 call checkval(ierr,0,0,nfail(1),'set_shape '//trim(label))
 call checkval(abs(nptot-np) < np/5,.true.,nfail(2),'about np particles in '//trim(label))
 call checkval(ninside,int(nptot),0,nfail(3),'all particles inside '//trim(label))
 call checkval(maxval(abs(xcom))/psep,0.,tolcom,nfail(4),'centre of '//trim(label)//' at origin')
 call checkval(2,sqrt(x2(2:3)/x2(1)),qexp,tolq,nfail(5),'axis ratios of '//trim(label))
 call update_test_scores(ntests,nfail,npass)

end subroutine test_fill_shape

!-----------------------------------------------------------------------
!+
!   set_sphere iterating to the requested number of particles counts
!   the particles on all MPI tasks
!+
!-----------------------------------------------------------------------
subroutine test_sphere_exactN(ntests,npass)
 use spherical, only:set_sphere
 use mpidomain, only:i_belong
 use mpiutils,  only:reduceall_mpi
 integer, intent(inout) :: ntests,npass
 integer, parameter :: np = 4000
 real    :: xyzh(4,2*np),psep
 integer :: npart,nfail(2)
 integer(kind=8) :: nptot

 npart = 0
 nptot = 0
 psep  = 0.1
 call set_sphere('closepacked',0,0,0.,1.,psep,1.2,npart,xyzh,nptot,&
                 exactN=.true.,np_requested=np,mask=i_belong,verbose=.false.)
 nfail = 0
 call checkval(int(reduceall_mpi('+',npart)),int(nptot),0,nfail(1),'nptot from set_sphere with exactN')
 call checkval(real(nptot),real(np),2.4e-2,nfail(2),'np from set_sphere with exactN')
 call update_test_scores(ntests,nfail,npass)

end subroutine test_sphere_exactN

!-----------------------------------------------------------------------
!+
!   whether a point is inside a shape (the cube mesh in the test is
!   scaled to the volume of a sphere of radius dims(1))
!+
!-----------------------------------------------------------------------
logical function inside(ishape,dims,x)
 use setshape, only:ishape_cylinder,ishape_ellipsoid,ishape_box,ishape_mesh
 use physcon,  only:pi
 integer, intent(in) :: ishape
 real,    intent(in) :: dims(3),x(3)

 select case(ishape)
 case(ishape_cylinder)
    inside = (x(1)**2 + x(2)**2 <= dims(1)**2 .and. abs(x(3)) <= 0.5*dims(2))
 case(ishape_ellipsoid)
    inside = (sum((x/dims)**2) <= 1.)
 case(ishape_box)
    inside = all(abs(x) <= 0.5*dims)
 case(ishape_mesh)
    inside = all(abs(x) <= 0.5*(4./3.*pi)**(1./3.)*dims(1))
 case default
    inside = (dot_product(x,x) <= dims(1)**2)
 end select

end function inside

!-----------------------------------------------------------------------
!+
!   write a cube of side 2 centred on (2,3,4), with quadrilateral faces
!   in the vertex/texture/normal format
!+
!-----------------------------------------------------------------------
subroutine write_cube_obj(filename)
 character(len=*), intent(in) :: filename
 integer :: iu,i,j,k

 open(newunit=iu,file=filename,status='replace',action='write')
 write(iu,"(a)") '# cube'
 do i=0,1
    do j=0,1
       do k=0,1
          write(iu,"(a,3(1x,f4.1))") 'v',1.+2.*i,2.+2.*j,3.+2.*k
       enddo
    enddo
 enddo
 ! vertex index is 1 + 4i + 2j + k; faces are ordered anticlockwise seen from outside
 write(iu,"(a)") 'f 1/1/1 2/2/2 4/4/4 3/3/3'
 write(iu,"(a)") 'f 5/5/5 7/7/7 8/8/8 6/6/6'
 write(iu,"(a)") 'f 1 5 6 2'
 write(iu,"(a)") 'f 3 4 8 7'
 write(iu,"(a)") 'f 1 3 7 5'
 write(iu,"(a)") 'f -7 -3 -1 -5'
 close(iu)

end subroutine write_cube_obj

end module testsetshape
