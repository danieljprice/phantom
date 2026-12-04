!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module linalg
!
! module containing utility routines for linear algebra
!
! :References: van der Horst (1992), SIAM J. Sci. Stat. Comput. 13, 1384;
!   Golub & Van Loan (2013), Matrix Computations, 4th ed., section 8.5
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: None
!
 implicit none

 public :: get_Ax_interface,solve_bicgstab,inverse
 public :: get_eigenvectors,get_inertia_tensor

 abstract interface
  function get_Ax_interface(n, x) result(Ax)
   integer, intent(in) :: n
   real,    intent(in) :: x(n)
   real :: Ax(n)
  end function get_Ax_interface

 end interface

 private

contains
!-----------------------------------------------------------------------
!+
!  Invert a matrix using Gauss-Jordan elimination
!+
!-----------------------------------------------------------------------
function inverse(matrix,n)
 integer, intent(in) :: n
 real,    intent(in) :: matrix(n,n)
 real :: a(n,2*n),temp(n,2*n)
 integer :: i,j,k
 real :: ratio,divisor
 real :: inverse(n,n)

 a(:,:) = 0.
 inverse(:,:) = 0.

 ! augmenting Identity Matrix of Order n
 do i=1,n
    do j=1,n
       a(i,j) = matrix(i,j)
    enddo
 enddo

 ! we should do a row swap if the elements on diagonal are 0
 do i=1,n
    do j=1,n
       if (i==j) then
          a(i,j+n) = 1.
       endif
    enddo
 enddo

 !we swap the rows if we enounter 0 as diagonal element
 temp = a(:,:)
 do i=1,n
    if (a(i,i)==0.0) then
       do j=1,n
          if (j  /=  i) then
             if (a(j,i)  /=  0.) then
                a(j,:) = temp(i,:)
                a(i,:) = temp(j,:)
                temp = a(:,:)
                exit
             endif
          endif
       enddo
    endif
 enddo

 !Applying Gauss-Jordan Elimination
 do i=1,n
    do j=1,n
       if (i  /=  j) then
          ratio = a(j,i)/a(i,i)
          do k=1,2*n
             a(j,k) = a(j,k) - ratio*a(i,k)
          enddo
       endif
    enddo
 enddo

 !dividing by the diagonal elements to get identity matrix
 do i=1,n
    divisor = a(i,i)
    do j=1,2*n
       a(i,j) = a(i,j)/divisor
    enddo
 enddo
 do i=1,n
    do j=1,n
       inverse(i,j)=a(i,j+n)
    enddo
 enddo

end function inverse

!-----------------------------------------------------------------------
!+
!  Solve a linear system of equations using the BiCGSTAB algorithm
!+
!-----------------------------------------------------------------------
subroutine solve_bicgstab(n,b,get_Ax,x,ierr)
 integer, intent(in)  :: n
 real,    intent(in)  :: b(n)
 real,    intent(out) :: x(n)
 integer, intent(out) :: ierr
 procedure(get_Ax_interface), pointer, intent(in) :: get_Ax
 real :: Ax(n),r(n),r0_tilde(n),p(n),v(n)
 integer, parameter :: maxits = 100
 integer :: i
 real :: alpha,omega,rho,rho_old

 ierr = 0
 x = 0.            ! initial guess x0
 Ax = get_Ax(n,x)
 r = b - Ax        ! initial residual r0 = b - Ax0
 r0_tilde = r      ! shadow residual r0_tilde (arbitrary choice, commonly r0_tilde = r0)
 p = 0.0           ! p0 = 0
 v = 0.0           ! v0 = 0
 rho_old = 1.0     ! rho0 = 1
 alpha = 1.0       ! alpha0 = 1
 omega = 1.0       ! omega0 = 1

 do i = 1,maxits ! maximum iterations
    ! Check for breakdown
    rho = dot_product(r0_tilde,r)
    if (abs(rho) < 1.e-20) then
       ierr = 2 ! breakdown
       return
    endif

    ! Call bicgstab_step to perform one iteration
    call bicgstab_step(n,x,get_Ax,r,r0_tilde,p,v,rho_old,alpha,omega)

    ! Step 12: Convergence check
    if (sqrt(dot_product(r,r)) < 1.e-12) exit
 enddo

 if (i > maxits) ierr = 1 ! convergence failure

end subroutine solve_bicgstab

!--------------------------------------------------------------------------------
!+
!  BiCGSTAB solver (van der Horst, 1992) for inverting A*x = b
!  This implements one step of the BiCGSTAB algorithm
!+
!--------------------------------------------------------------------------------
subroutine bicgstab_step(n,x,get_Ax_i,r,r0_tilde,p,v,rho_old,alpha,omega)
 integer, intent(in)    :: n
 real,    intent(inout) :: x(n),r(n),r0_tilde(n),p(n),v(n)
 procedure(get_Ax_interface), pointer :: get_Ax_i
 real, intent(inout) :: rho_old,alpha,omega
 real :: beta,rho
 real :: y(n),z(n),s(n),t(n)

 ! Step 1: Compute rho_i = (r0_tilde, r_i-1)
 rho = dot_product(r0_tilde,r)

 ! Step 2: Compute beta = (rho_i / rho_i-1)(alpha / omega_i-1)
 if (rho_old == 1.0) then
    beta = 0.0
 else
    beta = (rho/rho_old) * (alpha/omega)
 endif

 ! Step 3: Update p_i = r_i-1 + beta(p_i-1 - omega_i-1 v_i-1)
 p = r + beta * (p - omega * v)

 ! Step 4: Solve y from Ky = p_i (preconditioning step)
 ! For now, we'll use y = p_i (no preconditioning)
 y = p

 ! Step 5: Compute vᵢ = Ay
 v = get_Ax_i(n,y)

 ! Step 6: Compute alpha = rho_i / (r0_tilde, v_i)
 alpha = rho / dot_product(r0_tilde,v)

 ! Step 7: Compute s = r_i-1 - alpha * v_i
 s = r - alpha * v

 ! Step 8: Solve z from Kz = s (preconditioning step)
 ! For now, we'll use z = s (no preconditioning)
 z = s

 ! Step 9: Compute t = Az
 t = get_Ax_i(n,z)

 ! Step 10: Compute omega_i = (K1^-1 t, K1^-1 s) / (K1^-1 t, K1^-1 t)
 ! For now, we'll use omega_i = (t, s) / (t, t) (no preconditioning)
 omega = dot_product(t,s) / dot_product(t,t)

 ! Step 11: Update x_i = x_i-1 + alpha * y + omega_i * z
 x = x + alpha * y + omega * z

 ! Step 13: Update r_i = s - omega_i * t
 r = s - omega * t

 ! Store rho_i for next iteration
 rho_old = rho

end subroutine bicgstab_step

!-----------------------------------------------------------------------
!+
!  eigenvalues (ascending) and eigenvectors (columns of evec) of a
!  symmetric 3x3 matrix by cyclic Jacobi rotations (Jacobi 1846),
!  each a 2x2 symmetric Schur decomposition, B = J^T B J, that zeroes
!  one off-diagonal element (Golub & Van Loan 2013, algorithm 8.5.3)
!+
!-----------------------------------------------------------------------
subroutine get_eigenvectors(a,eval,evec)
 real, intent(in)  :: a(3,3)
 real, intent(out) :: eval(3),evec(3,3)
 real    :: b(3,3),theta,t,c,sn,g(3),offdiag
 integer :: isweep,p,q,k
 integer, parameter :: maxsweep = 50

 b = a
 evec = 0.
 do k=1,3
    evec(k,k) = 1.
 enddo
 do isweep=1,maxsweep
    offdiag = abs(b(1,2)) + abs(b(1,3)) + abs(b(2,3))
    if (offdiag <= epsilon(offdiag)*(abs(b(1,1)) + abs(b(2,2)) + abs(b(3,3)))) exit
    do p=1,2
       do q=p+1,3
          if (abs(b(p,q)) <= tiny(b)) cycle
          ! rotation J in the p-q plane, J_pp = J_qq = c, J_pq = -J_qp = s,
          ! taking the smaller root t = tan(angle) for stability
          theta = 0.5*(b(q,q) - b(p,p))/b(p,q)
          t  = sign(1.,theta)/(abs(theta) + sqrt(theta**2 + 1.))
          c  = 1./sqrt(t**2 + 1.)
          sn = t*c
          g = b(:,p)
          b(:,p) = c*g - sn*b(:,q)
          b(:,q) = sn*g + c*b(:,q)
          g = b(p,:)
          b(p,:) = c*g - sn*b(q,:)
          b(q,:) = sn*g + c*b(q,:)
          g = evec(:,p)
          evec(:,p) = c*g - sn*evec(:,q)
          evec(:,q) = sn*g + c*evec(:,q)
       enddo
    enddo
 enddo
 eval = (/b(1,1),b(2,2),b(3,3)/)
 ! sort in ascending order
 do p=1,2
    k = p - 1 + minloc(eval(p:3),dim=1)
    if (k /= p) then
       eval((/p,k/)) = eval((/k,p/))
       evec(:,(/p,k/)) = evec(:,(/k,p/))
    endif
 enddo

end subroutine get_eigenvectors

!-----------------------------------------------------------------------
!+
!  inertia tensor I_jk = sum m (r^2 delta_jk - x_j x_k) of n particles
!  of equal mass pmass about the point x0
!+
!-----------------------------------------------------------------------
subroutine get_inertia_tensor(n,xyz,pmass,x0,inertia)
 integer, intent(in)  :: n
 real,    intent(in)  :: xyz(:,:),pmass,x0(3)
 real,    intent(out) :: inertia(3,3)
 real    :: dx(3)
 integer :: i,k

 inertia = 0.
 do i=1,n
    dx = xyz(1:3,i) - x0
    do k=1,3
       inertia(:,k) = inertia(:,k) - pmass*dx*dx(k)
       inertia(k,k) = inertia(k,k) + pmass*dot_product(dx,dx)
    enddo
 enddo

end subroutine get_inertia_tensor

end module linalg
