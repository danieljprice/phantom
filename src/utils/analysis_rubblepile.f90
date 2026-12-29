!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module analysis
!
! Shape, spin and packing of a rubble pile made of dem grains (or of
! SPH particles if there are no grains), written to rubblepile.ev:
! the semi-axes of the uniform ellipsoid with the same principal moments
! of inertia, the bulk density and packing fraction, the spin period and
! axis from the angular momentum (including grain spins), and the bound
! mass fraction from the potential in the dump
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: centreofmass, dem, dim, linalg, part, physcon, units,
!   vectorutils
!
 implicit none
 character(len=20), parameter, public :: analysistype = 'rubblepile'
 logical, private :: firstcall = .true.

 public :: do_analysis

 private

contains

subroutine do_analysis(dumpfile,num,xyzh,vxyzu,particlemass,npart,time,iunit)
 use part,         only:idem,igas,npartoftype,massoftype,iphase,iamtype,maxphase,maxp,&
                        isdead_or_accreted,spinxyz,poten
 use dim,          only:gravity
 use linalg,       only:get_eigenvectors,get_inertia_tensor,inverse
 use vectorutils,  only:cross_product
 use dem,          only:dem_radius
 use units,        only:udist,utime,unit_density
 use physcon,      only:pi,twopi,hours
 character(len=*), intent(in) :: dumpfile
 integer,          intent(in) :: num,npart,iunit
 real,             intent(in) :: xyzh(:,:),vxyzu(:,:)
 real,             intent(in) :: particlemass,time
 real, allocatable :: xyz(:,:),vel(:,:),spin(:,:),phi(:)
 real    :: pmass,mbody,xcm(3),vcm(3),inertia(3,3),eval(3),evec(3,3),abc(3)
 real    :: angmom(3),omega(3),vol,packing,period,fbound,rgrain
 integer :: i,n,itype,iu
 logical :: is_dem

 ! particles of the body: dem grains, or gas if there are none
 itype = idem
 if (npartoftype(idem) < 1) itype = igas
 is_dem = (itype==idem)
 pmass = massoftype(itype)
 allocate(xyz(3,npart),vel(3,npart),spin(3,npart),phi(npart))
 n = 0
 rgrain = 0.
 do i=1,npart
    if (isdead_or_accreted(xyzh(4,i))) cycle
    if (maxphase==maxp) then
       if (iamtype(iphase(i)) /= itype) cycle
    endif
    n = n + 1
    xyz(:,n) = xyzh(1:3,i)
    vel(:,n) = vxyzu(1:3,i)
    spin(:,n) = 0.
    if (is_dem) spin(:,n) = spinxyz(:,i)
    phi(n) = 0.
    if (gravity) phi(n) = 2.*poten(i)/pmass
    if (is_dem) rgrain = dem_radius(xyzh(4,i))
 enddo
 if (n < 1) return
 mbody = n*pmass
 xcm = sum(xyz(:,1:n),dim=2)/n
 vcm = sum(vel(:,1:n),dim=2)/n
 !
 ! semi-axes of the uniform ellipsoid with the same principal moments
 ! A <= B <= C, e.g. A = M(b^2 + c^2)/5 about the longest axis a
 !
 call get_inertia_tensor(n,xyz,pmass,xcm,inertia)
 call get_eigenvectors(inertia,eval,evec)
 abc(1) = sqrt(max(2.5*(eval(2) + eval(3) - eval(1))/mbody,0.))
 abc(2) = sqrt(max(2.5*(eval(1) + eval(3) - eval(2))/mbody,0.))
 abc(3) = sqrt(max(2.5*(eval(1) + eval(2) - eval(3))/mbody,0.))
 vol = 4./3.*pi*product(abc)
 packing = 0.
 if (is_dem .and. vol > 0.) packing = n*4./3.*pi*rgrain**3/vol
 !
 ! angular velocity from the angular momentum about the centre of mass
 !
 angmom = sum(spin(:,1:n),dim=2)
 do i=1,n
    angmom = angmom + pmass*cross_product(xyz(:,i) - xcm,vel(:,i) - vcm)
 enddo
 omega = matmul(inverse(inertia,3),angmom)
 period = 0.
 if (norm2(omega) > 0.) period = twopi/norm2(omega)
 !
 ! mass bound to the body, from the potential in the dump (if present)
 !
 fbound = -1.
 if (any(phi(1:n) /= 0.)) fbound = count(0.5*sum((vel(:,1:n) - spread(vcm,2,n))**2,dim=1) + phi(1:n) < 0.)/real(n)

 if (firstcall) then
    open(newunit=iu,file='rubblepile.ev',status='replace')
    write(iu,"('#',11(1x,'[',i2.2,1x,a11,']'))") 1,'time',2,'a',3,'b/a',4,'c/a',5,'rho_bulk',6,'packing',&
          7,'period',8,'omega_x',9,'omega_y',10,'omega_z',11,'f_bound'
    firstcall = .false.
 else
    open(newunit=iu,file='rubblepile.ev',status='old',position='append')
 endif
 write(iu,"(11(1x,es18.10))") time,abc(1),abc(2)/abc(1),abc(3)/abc(1),mbody/vol,packing,period,omega,fbound
 close(iu)

 print "(1x,a,i0,a,3(1pg10.3,1x),a)",trim(dumpfile)//': ',n,' particles, semi-axes = ',abc*udist,'cm'
 print "(1x,a,2(1pg10.3,1x),a,1pg10.3,a,1pg10.3)",'b/a, c/a = ',abc(2)/abc(1),abc(3)/abc(1),&
       ', bulk density = ',mbody/vol*unit_density,' g/cm^3, packing = ',packing
 print "(1x,a,1pg10.3,a,1pg10.3)",'spin period = ',period*utime/hours,' hr, bound fraction = ',fbound

end subroutine do_analysis

end module analysis
