!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testdem
!
! Unit tests of the soft-sphere discrete element method (dem)
!
! :References: Schwartz, Richardson & Michel (2012), Granular Matter 14, 363
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: boundary, dem, deriv, dim, energies, eos, io, mpidomain,
!   part, step_lf_global, testutils, timestep, timestep_ind, unifdis, units,
!   vectorutils
!
 implicit none
 public :: test_dem

 private

contains
!-----------------------------------------------------------------------
!+
!   Unit tests of the dem contact forces
!+
!-----------------------------------------------------------------------
subroutine test_dem(ntests,npass)
 use io,    only:id,master
 use units, only:set_units
 use dem,   only:init_dem
 integer, intent(inout) :: ntests,npass

 if (id==master) write(*,"(/,a,/)") '--> TESTING DEM CONTACTS'

 call set_units(dist=1.d0,mass=1.d0,time=1.d0)
 call init_dem()
 call test_restitution(ntests,npass)
 call test_cohesion(ntests,npass)
 call test_conservation(ntests,npass)
 call test_step_dem(ntests,npass,elastic=.true.)
 call test_step_dem(ntests,npass,elastic=.false.)
 call test_gas_dem(ntests,npass)
 call test_hard_surface_sink(ntests,npass)

 if (id==master) write(*,"(/,a)") '<-- DEM TESTS COMPLETE'

end subroutine test_dem

!-----------------------------------------------------------------------
!+
!   head-on collision of two equal grains: the ratio of the outgoing
!   to incoming relative speed should be the coefficient of restitution
!+
!-----------------------------------------------------------------------
subroutine test_restitution(ntests,npass)
 use dem,       only:epsilon_n_dem,init_dem
 use testutils, only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer :: nfail(2),k
 real    :: eps(2),x(3,2),v(3,2),w(3,2),erest
 real, parameter :: tol = 2.e-4

 eps = (/0.5,0.9/)
 do k=1,size(eps)
    epsilon_n_dem = eps(k)
    call init_dem()
    x = 0.; v = 0.; w = 0.
    x(1,2) = 1.8 + 1.e-6   ! just apart
    v(1,1) = 1.;  v(1,2) = -1.
    call collide(x,v,w,nsteps=huge(0))
    erest = (v(1,2) - v(1,1))/2.
    call checkval(erest,eps(k),tol,nfail(k),'coefficient of restitution')
 enddo
 call update_test_scores(ntests,nfail,npass)
 epsilon_n_dem = 0.5
 call init_dem()

end subroutine test_restitution

!-----------------------------------------------------------------------
!+
!   static contact force with cohesion: k_n*delta - c*(2*beta*Rbar)^2
!+
!-----------------------------------------------------------------------
subroutine test_cohesion(ntests,npass)
 use dem,       only:get_ssdem_force,init_dem,cohesion_pa,kn_cgs,beta_dem
 use testutils, only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer :: nfail(1)
 real    :: f(3),dr(3),dtmin,r,overlap,fexact,zero3(3)
 real, parameter :: tol = 3.e-14  ! roundoff in the overlap

 cohesion_pa = 1.e3
 call init_dem()
 overlap = 0.01
 r = 2. - overlap
 f = 0.; dtmin = huge(dtmin); zero3 = 0.
 dr = (/r,0.,0./)
 call get_ssdem_force(1.,1.,1.,1.,1./r,dr,f,zero3,zero3,zero3,dtmin)
 ! 1 Pa = 10 dyn/cm^2, and Rbar = 1/2 for two grains of unit radius
 fexact = kn_cgs*overlap - 10.*cohesion_pa*beta_dem**2
 call checkval(f(1),fexact,tol,nfail(1),'contact force with cohesion')
 call update_test_scores(ntests,nfail,npass)
 cohesion_pa = 0.
 call init_dem()

end subroutine test_cohesion

!-----------------------------------------------------------------------
!+
!   oblique collision of two spinning grains of unequal size with
!   friction, rolling and twisting resistance and cohesion: linear and
!   total (orbital plus spin) angular momentum should be conserved
!+
!-----------------------------------------------------------------------
subroutine test_conservation(ntests,npass)
 use dem,       only:mu_s,mu_r,mu_t,cohesion_pa,init_dem
 use part,      only:allocate_dem_contacts,icontact
 use testutils, only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer :: nfail(4)
 real    :: x(3,2),v(3,2),w(3,2),p0(3),p1(3),l0(3),l1(3),w0(3,2)
 real, parameter :: tol = 6.e-15

 mu_s = 0.5; mu_r = 0.3; mu_t = 0.3; cohesion_pa = 10.
 call init_dem()
 call allocate_dem_contacts()
 icontact(:,1:2) = 0

 x = 0.; v = 0.
 ! offset collision, starting just apart
 x(:,1) = 0.;  v(:,1) = (/ 1.,0.2,0./)
 x(:,2) = (/2.,1.2,-0.1/)
 x(:,2) = x(:,2)*(1.8 + 1.e-6)/sqrt(dot_product(x(:,2),x(:,2)))
 v(:,2) = (/-1.,0.,0.1/)
 w(:,1) = (/0.,0.,3./)
 w(:,2) = (/1.,0.,-2./)
 w0 = w
 call get_momenta(x,v,w,p0,l0)
 call collide(x,v,w,nsteps=4000)
 call get_momenta(x,v,w,p1,l1)

 call checkval(3,p1,p0,tol,nfail(1),'linear momentum')
 call checkval(3,l1,l0,tol,nfail(2),'angular momentum')
 ! check that the grains really did exchange spin through friction
 call checkval(any(abs(w(:,1) - w0(:,1)) > 1.e-3),.true.,nfail(3),'friction changed the spin')
 call checkval(any(icontact(:,1) /= 0),.true.,nfail(4),'contact history recorded')
 call update_test_scores(ntests,nfail,npass)

 mu_s = 0.; mu_r = 0.; mu_t = 0.; cohesion_pa = 0.
 call init_dem()

end subroutine test_conservation

!-----------------------------------------------------------------------
!+
!   the same oblique collision of two spinning grains, but as dem
!   particles evolved with the code's own force and timestepping.
!   Linear and total angular momentum should be conserved to
!   round-off, and for elastic grains also the energy, to the
!   timestepping accuracy. With individual timesteps both grains
!   stay in the base timestep bin
!+
!-----------------------------------------------------------------------
subroutine test_step_dem(ntests,npass,elastic)
 use io,             only:id,master,iverbose
 use dim,            only:mpi,maxp,ind_timesteps
 use timestep_ind,   only:nbinmax
 use boundary,       only:set_boundary
 use part,           only:init_part,npart,npartoftype,massoftype,xyzh,vxyzu,fxyzu,fext,&
                          iphase,isetphase,maxphase,idem,spinxyz,use_dem,update_npartoftypetot
 use dem,            only:mu_s,mu_r,mu_t,cohesion_pa,epsilon_n_dem,epsilon_t_dem,&
                          init_dem,get_dem_dt,dem_radius
 use deriv,          only:get_derivs_global
 use step_lf_global, only:step,init_step
 use timestep,       only:dtmax
 use energies,       only:compute_energies,etot,xmom,ymom,zmom,angx,angy,angz
 use testutils,      only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 logical, intent(in)    :: elastic
 integer :: nfail(3),istep
 real    :: t,dt,dtext,dtnew,r,rcontact,e0,p0(3),l0(3),p1(3),l1(3),dx(3),tolen
 logical :: touched
 integer, parameter :: maxsteps = 100000
 real,    parameter :: tolmom = 1.5e-15

 if (mpi) then
    if (id==master) write(*,"(/,a)") '--> SKIPPING DEM TIMESTEPPING TEST (needs MPI=no)'
    return
 endif
 if (elastic) then
    epsilon_n_dem = 1.; epsilon_t_dem = 1.
 else
    mu_s = 0.5; mu_r = 0.3; mu_t = 0.3; cohesion_pa = 10.
 endif
 call init_dem()

 call init_part()
 iverbose = 0
 call set_boundary(-10.,10.,-10.,10.,-10.,10.)
 npart = 2
 npartoftype(:) = 0
 npartoftype(idem) = npart
 call update_npartoftypetot()
 use_dem = .true.
 massoftype(idem) = 1.
 if (maxphase==maxp) iphase(1:npart) = isetphase(idem,iactive=.true.)
 ! grain radii 1 and 0.8 (set by h), starting just apart
 xyzh(4,1) = 1.;  xyzh(4,2) = 0.8
 rcontact  = dem_radius(xyzh(4,1)) + dem_radius(xyzh(4,2))
 xyzh(1:3,1) = 0.
 xyzh(1:3,2) = (/2.,1.2,-0.1/)
 xyzh(1:3,2) = xyzh(1:3,2)*(rcontact + 1.e-6)/sqrt(dot_product(xyzh(1:3,2),xyzh(1:3,2)))
 vxyzu = 0.
 vxyzu(1:3,1) = (/ 1.,0.2,0./)
 vxyzu(1:3,2) = (/-1.,0.,0.1/)
 spinxyz(:,1) = (/0.,0.,3./)
 spinxyz(:,2) = (/1.,0.,-2./)
 fxyzu = 0.; fext = 0.

 t = 0.
 call get_derivs_global()
 call compute_energies(t)
 e0 = etot; p0 = (/xmom,ymom,zmom/); l0 = (/angx,angy,angz/)

 ! below the contact timestep, so that individual timesteps keep both grains in bin 0
 dt = 0.5*get_dem_dt(massoftype(idem))
 dtmax = dt
 nbinmax = 0
 call init_step(npart,t,dtmax)
 touched = .false.
 do istep=1,maxsteps
    t = t + dt
    dtext = dt
    call step(npart,npart,t,dt,dtext,dtnew)
    dx = xyzh(1:3,1) - xyzh(1:3,2)
    r  = sqrt(dot_product(dx,dx))
    if (r < rcontact) then
       touched = .true.
    elseif (touched) then
       exit
    endif
 enddo
 call compute_energies(t)
 p1 = (/xmom,ymom,zmom/); l1 = (/angx,angy,angz/)

 nfail = 0
 call checkval(3,p1,p0,tolmom,nfail(1),'linear momentum (timestepping)')
 call checkval(3,l1,l0,tolmom,nfail(2),'angular momentum (timestepping)')
 ! velocity-dependent forces are iterated only with global timesteps
 tolen = merge(1.8e-4,7.e-6,ind_timesteps)
 if (elastic) call checkval(etot,e0,tolen,nfail(3),'energy, elastic grains')
 call update_test_scores(ntests,nfail,npass)

 use_dem = .false.
 epsilon_n_dem = 0.5; epsilon_t_dem = 0.5
 mu_s = 0.; mu_r = 0.; mu_t = 0.; cohesion_pa = 0.
 call init_dem()

end subroutine test_step_dem

!-----------------------------------------------------------------------
!+
!   dem grains mixed with gas: the grains keep their h, and the gas
!   smoothing lengths and forces are the same as without the grains
!+
!-----------------------------------------------------------------------
subroutine test_gas_dem(ntests,npass)
 use io,        only:id,master,iverbose
 use dim,       only:maxp,maxvxyzu,periodic
 use boundary,  only:set_boundary,xmin,xmax,ymin,ymax,zmin,zmax
 use part,      only:init_part,npart,npartoftype,massoftype,xyzh,vxyzu,fxyzu,fext,hfact,&
                     iphase,isetphase,maxphase,igas,idem,use_dem,update_npartoftypetot
 use unifdis,   only:set_unifdis
 use mpidomain, only:i_belong
 use eos,       only:ieos,gamma,polyk,init_eos
 use deriv,     only:get_derivs_global
 use testutils, only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer, parameter :: ndem = 8
 integer :: nfail(4),ngas,i,ierr
 real    :: psep,hdem
 real, allocatable :: h0(:),f0(:,:),hstart(:)

 if (id==master) write(*,"(/,a)") '--> checking dem grains mixed with gas'
 call init_part()
 iverbose = 0
 call set_boundary(-0.5,0.5,-0.5,0.5,-0.5,0.5)
 psep = 1./16.
 npart = 0
 call set_unifdis('cubic',id,master,xmin,xmax,ymin,ymax,zmin,zmax,psep,hfact,npart,xyzh,&
                  periodic,mask=i_belong)
 ngas = npart
 npartoftype(:) = 0
 npartoftype(igas) = ngas
 massoftype(igas) = 1./real(ngas)
 if (maxphase==maxp) iphase(1:ngas) = isetphase(igas,iactive=.true.)
 vxyzu = 0.
 if (maxvxyzu >= 4) then
    ieos = 2; gamma = 5./3.; vxyzu(4,1:ngas) = 1.
 else
    ieos = 1; gamma = 1.; polyk = 1.
 endif
 call init_eos(ieos,ierr)
 fxyzu = 0.; fext = 0.
 use_dem = .false.
 call update_npartoftypetot()
 call get_derivs_global()
 ! reference: the same density and force evaluation, from the same h, without grains
 hstart = xyzh(4,1:ngas)
 call get_derivs_global()
 h0 = xyzh(4,1:ngas)
 f0 = fxyzu(1:3,1:ngas)
 xyzh(4,1:ngas) = hstart

 ! add a line of separated dem grains through the gas
 hdem = 0.02
 do i=1,ndem
    xyzh(1:3,ngas+i) = (/-0.4 + 0.1*i,0.013,-0.021/)
    xyzh(4,ngas+i)   = hdem
 enddo
 if (maxphase==maxp) iphase(ngas+1:ngas+ndem) = isetphase(idem,iactive=.true.)
 npart = ngas + ndem
 npartoftype(idem) = ndem
 massoftype(idem) = 1.e-3
 use_dem = .true.
 call update_npartoftypetot()
 call get_derivs_global()

 nfail = 0
 call checkval(ngas,xyzh(4,1:ngas),h0,1.e-15,nfail(1),'gas h unchanged by dem grains')
 ! the gas forces on the lattice are round-off, summed in a different order with the grains
 call checkval(ngas,fxyzu(1,1:ngas),f0(1,:),6.e-15,nfail(2),'gas force unchanged by dem grains')
 call checkval(ndem,xyzh(4,ngas+1:npart),hdem,0.,nfail(3),'dem grains keep their h')
 call checkval(ndem,fxyzu(1,ngas+1:npart),0.,0.,nfail(4),'no force on separated dem grains')
 call update_test_scores(ntests,nfail,npass)

 use_dem = .false.

end subroutine test_gas_dem

!-----------------------------------------------------------------------
!+
!   gas falling on to a sink with a hard surface (isink_potential=2):
!   the gas should not reach the surface or be accreted, and the
!   linear and angular momentum should be conserved to round-off, with
!   the energy conserved to the timestepping accuracy
!+
!-----------------------------------------------------------------------
subroutine test_hard_surface_sink(ntests,npass)
 use io,             only:id,master,iverbose
 use dim,            only:maxp,maxvxyzu,mpi,ind_timesteps
 use boundary,       only:set_boundary
 use part,           only:init_part,npart,npartoftype,massoftype,xyzh,vxyzu,fxyzu,fext,&
                          iphase,isetphase,maxphase,igas,update_npartoftypetot,&
                          nptmass,xyzmh_ptmass,vxyz_ptmass,ihacc,ihsoft,iReff
 use ptmass,         only:isink_potential
 use random,         only:ran2
 use eos,            only:ieos,gamma,init_eos
 use deriv,          only:get_derivs_global
 use step_lf_global, only:step,init_step
 use timestep,       only:dtmax
 use timestep_ind,   only:nbinmax
 use energies,       only:compute_energies,etot,xmom,ymom,zmom,angx,angy,angz
 use testutils,      only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer, parameter :: ngas = 400, nsteps = 500
 integer :: nfail(5),i,istep,ierr,iseed
 real    :: r,theta,phi,rmin,t,dt,dtext,dtnew,e0,p0(3),l0(3),p1(3),l1(3),tolen
 real, parameter :: rsurf = 1., tolmom = 1.e-15

 if (mpi) then
    if (id==master) write(*,"(/,a)") '--> SKIPPING HARD SURFACE SINK TEST (needs MPI=no)'
    return
 endif
 if (id==master) write(*,"(/,a)") '--> checking gas on a hard-surface sink'
 call init_part()
 iverbose = 0
 call set_boundary(-20.,20.,-20.,20.,-20.,20.)
 isink_potential = 2
 nptmass = 1
 xyzmh_ptmass(:,1) = 0.
 xyzmh_ptmass(4,1) = 1.
 xyzmh_ptmass(ihacc,1) = 0.1*rsurf
 xyzmh_ptmass(ihsoft,1) = 0.
 xyzmh_ptmass(iReff,1) = rsurf
 vxyz_ptmass(:,1) = 0.

 ! a shell of gas between 1.2 and 2 surface radii with random velocities
 iseed = -2365
 npart = ngas
 do i=1,ngas
    r     = rsurf*(1.2 + 0.8*ran2(iseed))
    theta = acos(2.*ran2(iseed) - 1.)
    phi   = 2.*acos(-1.)*ran2(iseed)
    xyzh(1:3,i) = r*(/sin(theta)*cos(phi),sin(theta)*sin(phi),cos(theta)/)
    xyzh(4,i)   = 0.4*rsurf
    vxyzu(1:3,i) = 0.3*(/ran2(iseed)-0.5,ran2(iseed)-0.5,ran2(iseed)-0.5/)
 enddo
 npartoftype(:) = 0
 npartoftype(igas) = ngas
 massoftype(igas) = 1.e-4/real(ngas)
 if (maxphase==maxp) iphase(1:ngas) = isetphase(igas,iactive=.true.)
 if (maxvxyzu >= 4) vxyzu(4,1:ngas) = 0.01
 ieos = 2; gamma = 5./3.
 if (maxvxyzu < 4) ieos = 1
 call init_eos(ieos,ierr)
 call update_npartoftypetot()
 fxyzu = 0.; fext = 0.

 t = 0.
 call get_derivs_global()
 call compute_energies(t)
 e0 = etot; p0 = (/xmom,ymom,zmom/); l0 = (/angx,angy,angz/)

 ! fixed dt, small enough that individual timesteps keep all particles in bin 0
 dt = 0.01
 dtmax = dt
 nbinmax = 0
 call init_step(npart,t,dtmax)
 rmin = huge(rmin)
 do istep=1,nsteps
    t = t + dt
    dtext = dt
    call step(npart,npart,t,dt,dtext,dtnew)
    do i=1,npart
       rmin = min(rmin,sqrt(dot_product(xyzh(1:3,i)-xyzmh_ptmass(1:3,1),xyzh(1:3,i)-xyzmh_ptmass(1:3,1))))
    enddo
 enddo
 call compute_energies(t)
 p1 = (/xmom,ymom,zmom/); l1 = (/angx,angy,angz/)

 nfail = 0
 call checkval(npart,ngas,0,nfail(1),'no gas accreted on to the sink')
 call checkval(rmin > 0.5*rsurf,.true.,nfail(2),'gas stays outside the surface')
 call checkval(3,p1,p0,tolmom,nfail(3),'linear momentum (hard surface)')
 call checkval(3,l1,l0,tolmom,nfail(4),'angular momentum (hard surface)')
 tolen = 1.e-6
 call checkval(etot,e0,tolen,nfail(5),'energy (hard surface)')
 call update_test_scores(ntests,nfail,npass)

 isink_potential = 0
 nptmass = 0
 if (ind_timesteps) nbinmax = 0

end subroutine test_hard_surface_sink

!-----------------------------------------------------------------------
!+
!   integrate two grains (radius 1 and 0.8, mass 1 and 0.5) through a
!   collision, stopping after nsteps or once they separate. The
!   integrator is first order, but conserves momentum exactly
!+
!-----------------------------------------------------------------------
subroutine collide(x,v,w,nsteps)
 use dem,  only:get_ssdem_force,kn_cgs,dem_predict_contacts,dem_commit_contacts
 use part, only:icontact_new
 real,    intent(inout) :: x(3,2),v(3,2),w(3,2)
 integer, intent(in)    :: nsteps
 real    :: m(2),rad(2),inertia(2),a(3,2),torque(3,2),dx(3),dv(3),dtmin,dt,r
 integer :: istep
 logical :: touched
 integer(kind=8), parameter :: iorig(2) = (/1_8,2_8/)

 m = (/1.,0.5/); rad = (/1.,0.8/)
 inertia = 0.4*m*rad**2
 dt = 1.e-3*sqrt(minval(m)/kn_cgs)
 touched = .false.
 do istep=1,nsteps
    a = 0.; torque = 0.
    if (allocated(icontact_new)) icontact_new(:,1:2) = 0
    dx = x(:,1) - x(:,2)
    r  = sqrt(dot_product(dx,dx))
    if (r < rad(1) + rad(2)) then
       touched = .true.
    elseif (touched) then
       exit
    endif
    dv    = v(:,1) - v(:,2)
    dtmin = huge(dtmin)
    call dem_predict_contacts(2,dt)
    call get_ssdem_force(rad(1),rad(2),m(1),m(2),1./r,dx,a(:,1),dv,&
                         w(:,1)/inertia(1),w(:,2)/inertia(2),dtmin,torque(:,1),1,iorig(2))
    call get_ssdem_force(rad(2),rad(1),m(2),m(1),1./r,-dx,a(:,2),-dv,&
                         w(:,2)/inertia(2),w(:,1)/inertia(1),dtmin,torque(:,2),2,iorig(1))
    call dem_commit_contacts(2,dt)
    ! w holds the spin angular momentum, as in the code
    v = v + a*dt
    w = w + torque*dt
    x = x + v*dt
 enddo

end subroutine collide

!-----------------------------------------------------------------------
!+
!   total linear and angular momentum of the two grains in collide
!+
!-----------------------------------------------------------------------
subroutine get_momenta(x,v,w,p,l)
 use vectorutils, only:cross_product
 real, intent(in)  :: x(3,2),v(3,2),w(3,2)
 real, intent(out) :: p(3),l(3)
 real :: m(2)
 integer :: i

 m = (/1.,0.5/)
 p = 0.; l = 0.
 do i=1,2
    p = p + m(i)*v(:,i)
    l = l + m(i)*cross_product(x(:,i),v(:,i)) + w(:,i)
 enddo

end subroutine get_momenta

end module testdem
