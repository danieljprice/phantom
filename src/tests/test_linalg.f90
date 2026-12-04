!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testlinalg
!
! Unit tests of linear algebra
!
! :References:
!
! :Owner: Mike Lau
!
! :Runtime parameters: None
!
! :Dependencies: io, linalg, testutils, vectorutils
!
 use testutils, only:checkval,update_test_scores
 use io,        only:id,master
 implicit none
 public :: test_linalg

 private
 real :: A(3,3)

contains
!--------------------------------------------
!+
!  Unit tests of the polynomial solvers
!+
!--------------------------------------------
subroutine test_linalg(ntests,npass)
 integer, intent(inout) :: ntests,npass

 if (id==master) write(*,"(/,a)") '--> TESTING LINEAR ALGEBRA'

 call test_matrix_inversion(ntests,npass)
 call test_get_eigenvectors(ntests,npass)

 if (id==master) write(*,"(/,a)") '<-- LINEAR ALGEBRA TESTS COMPLETE'

end subroutine test_linalg

!--------------------------------------------
!+
!  Unit tests of the quartic solver
!+
!--------------------------------------------
subroutine test_matrix_inversion(ntests,npass)
 use linalg, only:solve_bicgstab,get_Ax_interface
 use vectorutils, only:matrixinvert3D
 integer, intent(inout) :: ntests,npass
 integer :: ierr,nfail(2),n
 real, parameter :: tol = 1.e-6
 real :: Ainv(3,3),b(3),x(3),xexact(3)
 procedure(get_Ax_interface), pointer :: get_Ax_routine

 if (id==master) write(*,"(/,a)") '--> checking BiCGSTAB solver'

 A = reshape((/10.,2.,3.,&
               4.,-10.,2.,&
               2.,1.,-10./), (/3,3/))
 b = (/5.,0.,1./)
 x = (/0.,0.,0./) ! initial guess
 n = 3

 ! exact solution
 call matrixinvert3D(A,Ainv,ierr)
 xexact = matmul(Ainv,b)

 get_Ax_routine=>get_Ax_local
 call solve_bicgstab(n,b,get_Ax_routine,x,ierr)
 call checkval(ierr,0,0,nfail(1),'ierr=0')
 call checkval(3,x,xexact,tol,nfail(2),'xexact')

 call update_test_scores(ntests,nfail,npass)

end subroutine test_matrix_inversion

!--------------------------------------------
!+
!  matrix-vector product A x for the solver test
!+
!--------------------------------------------
function get_Ax_local(n,x) result(Ax)
 integer, intent(in) :: n
 real,    intent(in) :: x(n)
 real :: Ax(n)

 Ax = matmul(A,x)

end function get_Ax_local

!--------------------------------------------
!+
!  eigenvalues and eigenvectors of a symmetric
!  matrix with known eigenvalues, and the
!  principal moments of inertia of a box
!+
!--------------------------------------------
subroutine test_get_eigenvectors(ntests,npass)
 use linalg,      only:get_eigenvectors,get_inertia_tensor
 use vectorutils, only:rotatevec
 integer, intent(inout) :: ntests,npass
 integer :: nfail(4),i,j,k,n
 real :: R(3,3),M(3,3),eval(3),evec(3,3),resid,orth,xyz(3,1000),x0(3),inertia(3,3),Iexact(3)
 real, parameter :: lam(3) = (/1.,2.,3./), axis(3) = (/1.,2.,-0.5/), zaxis(3) = (/0.,0.,1./)

 if (id==master) write(*,"(/,a)") '--> checking symmetric eigen solver'
 ! M = R diag(lam) R^T for a rotation R
 do k=1,3
    R(:,k) = 0.
    R(k,k) = 1.
    call rotatevec(R(:,k),axis,0.7)
 enddo
 M = matmul(R,matmul(reshape((/lam(1),0.,0.,0.,lam(2),0.,0.,0.,lam(3)/),(/3,3/)),transpose(R)))
 call get_eigenvectors(M,eval,evec)
 resid = maxval(abs(matmul(M,evec) - evec*spread(eval,1,3)))
 orth  = maxval(abs(matmul(transpose(evec),evec) - reshape((/1.,0.,0.,0.,1.,0.,0.,0.,1./),(/3,3/))))

 ! principal moments of a 10x10x10 lattice in a box of sides 1, 2 and 3
 n = 0
 do k=1,10
    do j=1,10
       do i=1,10
          n = n + 1
          xyz(:,n) = (/(i-0.5)/10.,2.*(j-0.5)/10.,3.*(k-0.5)/10./)
       enddo
    enddo
 enddo
 x0 = (/0.5,1.,1.5/)
 call get_inertia_tensor(n,xyz,1./n,x0,inertia)
 call get_eigenvectors(inertia,eval,evec)

 nfail = 0
 call checkval(resid,0.,1.1e-15,nfail(1),'get_eigenvectors residual')
 call checkval(orth,0.,5.e-16,nfail(2),'get_eigenvectors orthonormal eigenvectors')
 ! I = M(b^2 + c^2)/12 for a box, with b^2 -> b^2 (1 - 1/10^2) on the lattice
 Iexact = (/1. + 4.,1. + 9.,4. + 9./)*(1. - 0.01)/12.
 call checkval(3,eval,Iexact,1.5e-14,nfail(3),'principal moments of a box')
 call checkval(3,abs(evec(:,1)),zaxis,1.e-15,nfail(4),'axis of smallest moment')
 call update_test_scores(ntests,nfail,npass)

end subroutine test_get_eigenvectors

end module testlinalg
