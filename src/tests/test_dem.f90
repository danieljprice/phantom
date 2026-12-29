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
! :Dependencies: boundary, dem, deriv, dim, energies, eos, io, kernel,
!   mpidomain, mpiutils, options, part, ptmass, random, shock_capturing,
!   step_lf_global, testutils, timestep, timestep_ind, unifdis, units,
!   vectorutils, viscosity
!
 implicit none
 public :: test_dem

 private

 ! two grains used in the collision tests, starting just apart:
 ! grain 2 lies in the direction xgrain2 from grain 1 at the origin,
 ! and sgrain is the spin angular momentum
 real, parameter :: mgrain(2)   = (/1.,0.5/)
 real, parameter :: rgrain(2)   = (/1.,0.8/)
 real, parameter :: sep0        = 1.8 + 1.e-6  ! sum of the radii, plus a small gap
 real, parameter :: xgrain2(3)  = (/2.,1.2,-0.1/)
 real, parameter :: vgrain(3,2) = reshape((/1.,0.2,0.,-1.,0.,0.1/),(/3,2/))
 real, parameter :: sgrain(3,2) = reshape((/0.,0.,3.,1.,0.,-2./),(/3,2/))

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
    x = 0.
    v = 0.
    w = 0.
    x(1,2) = sep0   ! just apart
    v(1,1) = 1.
    v(1,2) = -1.
    call collide(x,v,w,nsteps=huge(0))
    erest = (v(1,2) - v(1,1))/2.
    call checkval(erest,eps(k),tol,nfail(k),'coefficient of restitution')
 enddo
 call update_test_scores(ntests,nfail,npass)
 call reset_dem()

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
 real    :: f(3),dr(3),r,overlap,fexact,zero3(3)
 real, parameter :: tol = 3.e-14  ! roundoff in the overlap

 cohesion_pa = 1.e3
 call init_dem()
 overlap = 0.01
 r = 2. - overlap
 f = 0.
 zero3 = 0.
 dr = (/r,0.,0./)
 call get_ssdem_force(1.,1.,1.,1.,1./r,dr,f,zero3,zero3,zero3)
 ! 1 Pa = 10 dyn/cm^2, and Rbar = 1/2 for two grains of unit radius
 fexact = kn_cgs*overlap - 10.*cohesion_pa*beta_dem**2
 call checkval(f(1),fexact,tol,nfail(1),'contact force with cohesion')
 call update_test_scores(ntests,nfail,npass)
 call reset_dem()

end subroutine test_cohesion

!-----------------------------------------------------------------------
!+
!   oblique collision of two spinning grains of unequal size with
!   friction, rolling and twisting resistance and cohesion: linear and
!   total (orbital plus spin) angular momentum should be conserved
!+
!-----------------------------------------------------------------------
subroutine test_conservation(ntests,npass)
 use part,      only:allocate_dem_contacts,icontact
 use testutils, only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer :: nfail(4)
 real    :: x(3,2),v(3,2),w(3,2),p0(3),p1(3),l0(3),l1(3)
 real, parameter :: tol = 6.e-15

 call set_friction()
 call allocate_dem_contacts()
 icontact(:,1:2) = 0

 ! offset collision, starting just apart
 x(:,1) = 0.
 x(:,2) = xgrain2*sep0/sqrt(dot_product(xgrain2,xgrain2))
 v = vgrain
 w = sgrain
 call get_momenta(x,v,w,p0,l0)
 call collide(x,v,w,nsteps=4000)
 call get_momenta(x,v,w,p1,l1)

 call checkval(3,p1,p0,tol,nfail(1),'linear momentum')
 call checkval(3,l1,l0,tol,nfail(2),'angular momentum')
 ! check that the grains really did exchange spin through friction
 call checkval(any(abs(w(:,1) - sgrain(:,1)) > 1.e-3),.true.,nfail(3),'friction changed the spin')
 call checkval(any(icontact(:,1) /= 0),.true.,nfail(4),'contact history recorded')
 call update_test_scores(ntests,nfail,npass)
 call reset_dem()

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
 use mpidomain,      only:i_belong
 use part,           only:init_part,npart,npartoftype,massoftype,xyzh,vxyzu,fxyzu,fext,&
                          iphase,isetphase,maxphase,idem,spinxyz,use_dem,update_npartoftypetot,&
                          allocate_dem_spin
 use dem,            only:epsilon_n_dem,epsilon_t_dem,init_dem,get_dem_dt,dem_radius
 use deriv,          only:get_derivs_global
 use step_lf_global, only:step,init_step
 use timestep,       only:dtmax
 use energies,       only:compute_energies,etot,totmom,angtot
 use testutils,      only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 logical, intent(in)    :: elastic
 integer :: nfail(3),istep,k
 real    :: t,dt,dtext,dtnew,rcontact,etot_in,totmom_in,angtot_in,tolen
 real    :: x0(3,2),h0(2)
 integer, parameter :: nsteps = 200  ! about three contact times
 real,    parameter :: tolmom = 3.2e-15
 real,    parameter :: tolang = 4.5e-15

 if (mpi .and. .not.elastic) then
    if (id==master) write(*,"(/,a)") '--> SKIPPING DEM FRICTION TIMESTEPPING TEST (needs MPI=no)'
    return
 endif
 if (elastic) then
    epsilon_n_dem = 1.
    epsilon_t_dem = 1.
    call init_dem()
 else
    call set_friction()
 endif

 ! grain radii 1 and 0.8 (set by h), starting just apart
 h0 = (/1.,0.8/)
 rcontact = dem_radius(h0(1)) + dem_radius(h0(2))
 x0(:,1) = 0.
 x0(:,2) = xgrain2*(rcontact + 1.e-6)/sqrt(dot_product(xgrain2,xgrain2))

 call init_part()
 iverbose = 0
 call set_boundary(-10.,10.,-10.,10.,-10.,10.)
 npart = 0
 vxyzu = 0.
 call allocate_dem_spin
 do k=1,2
    if (.not.i_belong(int(k,kind=8))) cycle
    npart = npart + 1
    xyzh(1:3,npart)  = x0(:,k)
    xyzh(4,npart)    = h0(k)
    vxyzu(1:3,npart) = vgrain(:,k)
    spinxyz(:,npart) = sgrain(:,k)
    if (maxphase==maxp) iphase(npart) = isetphase(idem,iactive=.true.)
 enddo
 npartoftype(:) = 0
 npartoftype(idem) = npart
 call update_npartoftypetot()
 use_dem = .true.
 massoftype(idem) = 1.
 fxyzu = 0.
 fext = 0.

 t = 0.
 call get_derivs_global()
 call compute_energies(t)
 etot_in = etot
 totmom_in = totmom
 angtot_in = angtot

 ! below the contact timestep, so that individual timesteps keep both grains in bin 0
 dt = 0.5*get_dem_dt(massoftype(idem))
 dtmax = dt
 nbinmax = 0
 call init_step(npart,t,dtmax)
 do istep=1,nsteps
    t = t + dt
    dtext = dt
    call step(npart,npart,t,dt,dtext,dtnew)
 enddo
 call compute_energies(t)

 nfail = 0
 call checkval(totmom,totmom_in,tolmom,nfail(1),'linear momentum (timestepping)')
 call checkval(angtot,angtot_in,tolang,nfail(2),'angular momentum (timestepping)')
 ! velocity-dependent forces are iterated only with global timesteps
 tolen = merge(1.8e-4,7.e-6,ind_timesteps)
 if (elastic) call checkval(etot,etot_in,tolen,nfail(3),'energy, elastic grains')
 call update_test_scores(ntests,nfail,npass)

 use_dem = .false.
 call reset_dem()

end subroutine test_step_dem

!-----------------------------------------------------------------------
!+
!   dem grains mixed with gas: the grains keep their h, and the gas
!   smoothing lengths and (without self-gravity) forces are the same
!   as without the grains
!+
!-----------------------------------------------------------------------
subroutine test_gas_dem(ntests,npass)
 use io,        only:id,master,iverbose
 use dim,       only:maxp,maxvxyzu,periodic,gravity
 use boundary,  only:set_boundary,xmin,xmax,ymin,ymax,zmin,zmax
 use part,      only:init_part,npart,npartoftype,massoftype,xyzh,vxyzu,fxyzu,fext,hfact,&
                     iphase,isetphase,maxphase,igas,idem,use_dem,update_npartoftypetot,&
                     allocate_dem_spin
 use unifdis,   only:set_unifdis
 use mpidomain, only:i_belong
 use mpiutils,  only:reduceall_mpi
 use eos,       only:ieos,gamma,polyk,init_eos
 use deriv,     only:get_derivs_global
 use testutils, only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer, parameter :: ndem = 8
 integer :: nfail(4),ngas,nd,i,ierr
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
 massoftype(igas) = 1./real(reduceall_mpi('+',ngas))
 if (maxphase==maxp) iphase(1:ngas) = isetphase(igas,iactive=.true.)
 vxyzu = 0.
 if (maxvxyzu >= 4) then
    ieos = 2
    gamma = 5./3.
    vxyzu(4,1:ngas) = 1.
 else
    ieos = 1
    gamma = 1.
    polyk = 1.
 endif
 call init_eos(ieos,ierr)
 fxyzu = 0.
 fext = 0.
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
 nd = 0
 do i=1,ndem
    if (.not.i_belong(int(i,kind=8))) cycle
    nd = nd + 1
    xyzh(1:3,ngas+nd) = (/-0.4 + 0.1*i,0.013,-0.021/)
    xyzh(4,ngas+nd)   = hdem
    if (maxphase==maxp) iphase(ngas+nd) = isetphase(idem,iactive=.true.)
 enddo
 npart = ngas + nd
 npartoftype(idem) = nd
 massoftype(idem) = 1.e-3
 use_dem = .true.
 call allocate_dem_spin
 call update_npartoftypetot()
 call get_derivs_global()

 nfail = 0
 call checkval(ngas,xyzh(4,1:ngas),h0,1.e-15,nfail(1),'gas h unchanged by dem grains')
 call checkval(nd,xyzh(4,ngas+1:npart),hdem,0.,nfail(3),'dem grains keep their h')
 ! with self-gravity the grains and gas attract each other
 if (.not.gravity) then
    ! the gas forces on the lattice are round-off, summed in a different order with the grains
    call checkval(ngas,fxyzu(1,1:ngas),f0(1,:),7.e-15,nfail(2),'gas force unchanged by dem grains')
    call checkval(nd,fxyzu(1,ngas+1:npart),0.,0.,nfail(4),'no force on separated dem grains')
 endif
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
 use dim,            only:maxp,maxvxyzu,ind_timesteps,use_sinktree
 use boundary,       only:set_boundary
 use part,           only:init_part,npart,npartoftype,massoftype,xyzh,vxyzu,fxyzu,fext,hfact,&
                          iphase,isetphase,maxphase,igas,update_npartoftypetot,&
                          nptmass,xyzmh_ptmass,vxyz_ptmass,ihacc,ihsoft,iReff
 use ptmass,         only:isink_potential,use_fourthorder,use_regnbody,icreate_sinks,f_acc,&
                          set_integration_precision
 use random,         only:ran2
 use mpidomain,      only:i_belong
 use mpiutils,       only:reduceall_mpi
 use eos,            only:ieos,gamma,init_eos,ishock_heating,ipdv_heating
 use options,        only:icooling,idamp,iexternalforce
 use viscosity,      only:irealvisc
 use shock_capturing, only:set_defaults_shock_capturing
 use kernel,         only:hfact_default
 use deriv,          only:get_derivs_global
 use step_lf_global, only:step,init_step
 use timestep,       only:dtmax
 use timestep_ind,   only:nbinmax
 use energies,       only:compute_energies,etot,totmom,angtot
 use testutils,      only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer, parameter :: ngas = 400
 integer, parameter :: nsteps = 500
 integer :: nfail(5),i,istep,ierr,iseed
 real    :: r,theta,phi,rmin,t,dt,dtext,dtnew,etot_in,totmom_in,angtot_in,vgas(3)
 real, parameter :: rsurf  = 1.
 real, parameter :: x0(3)  = (/0.5,-0.3,0.2/)  ! sink position
 real, parameter :: v0(3)  = (/0.1,0.05,0./)   ! sink and gas bulk velocity
 real, parameter :: tolmom = 2.2e-15  ! openMP sums in a different order
 real, parameter :: tolang = 8.5e-16  ! MPI sums in a different order
 real, parameter :: tolen  = 7.e-8

 if (id==master) write(*,"(/,a)") '--> checking gas on a hard-surface sink'
 call init_part()
 iverbose = 0
 call set_boundary(-20.,20.,-20.,20.,-20.,20.)
 isink_potential = 2
 nptmass = 1
 ! sink offset and moving, so the total momentum and angular momentum are not small
 xyzmh_ptmass(:,1) = 0.
 xyzmh_ptmass(1:3,1) = x0
 xyzmh_ptmass(4,1) = 1.
 xyzmh_ptmass(ihacc,1) = 0.1*rsurf
 xyzmh_ptmass(ihsoft,1) = 0.
 xyzmh_ptmass(iReff,1) = rsurf
 vxyz_ptmass(:,1) = v0

 ! a shell of gas between 1.2 and 2 surface radii with random velocities;
 ! every MPI task draws the same random numbers but keeps only its own particles
 iseed = -2365
 npart = 0
 do i=1,ngas
    r     = rsurf*(1.2 + 0.8*ran2(iseed))
    theta = acos(2.*ran2(iseed) - 1.)
    phi   = 2.*acos(-1.)*ran2(iseed)
    vgas  = 0.3*(/ran2(iseed)-0.5,ran2(iseed)-0.5,ran2(iseed)-0.5/)
    if (.not.i_belong(int(i,kind=8))) cycle
    npart = npart + 1
    xyzh(1:3,npart)  = x0 + r*(/sin(theta)*cos(phi),sin(theta)*sin(phi),cos(theta)/)
    xyzh(4,npart)    = 0.4*rsurf
    vxyzu(1:3,npart) = v0 + vgas
 enddo
 npartoftype(:) = 0
 npartoftype(igas) = npart
 massoftype(igas) = 1.e-4/real(ngas)
 if (maxphase==maxp) iphase(1:npart) = isetphase(igas,iactive=.true.)
 if (maxvxyzu >= 4) vxyzu(4,1:npart) = 0.01
 ieos = 2
 gamma = 5./3.
 if (maxvxyzu < 4) ieos = 1
 call init_eos(ieos,ierr)
 ! conservative hydrodynamics
 ishock_heating = 1
 ipdv_heating   = 1
 icooling       = 0
 idamp          = 0
 iexternalforce = 0
 irealvisc      = 0
 call set_defaults_shock_capturing()
 hfact = hfact_default

 ! default sink integration
 use_fourthorder = .true.
 use_regnbody    = .false.
 use_sinktree    = .false.
 icreate_sinks   = 0
 f_acc           = 0.8
 call set_integration_precision

 call update_npartoftypetot()
 fxyzu = 0.
 fext = 0.

 t = 0.
 call get_derivs_global()
 call compute_energies(t)
 etot_in = etot
 totmom_in = totmom
 angtot_in = angtot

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

 nfail = 0
 rmin = reduceall_mpi('min',rmin)
 call checkval(int(reduceall_mpi('+',npartoftype(igas))),ngas,0,nfail(1),'no gas accreted on to the sink')
 call checkval(rmin > 0.5*rsurf,.true.,nfail(2),'gas stays outside the surface')
 call checkval(totmom,totmom_in,tolmom,nfail(3),'linear momentum (hard surface)')
 call checkval(angtot,angtot_in,tolang,nfail(4),'angular momentum (hard surface)')
 call checkval(etot,etot_in,tolen,nfail(5),'energy (hard surface)')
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
 use dem,  only:get_ssdem_force,kn_cgs,dem_inertia,dem_predict_contacts,dem_commit_contacts
 use part, only:icontact_new
 real,    intent(inout) :: x(3,2),v(3,2),w(3,2)
 integer, intent(in)    :: nsteps
 real    :: inertia(2),a(3,2),torque(3,2),dx(3),dv(3),dt,r
 integer :: istep
 logical :: touched
 integer(kind=8), parameter :: iorig(2) = (/1_8,2_8/)

 inertia = dem_inertia(mgrain,rgrain)
 dt = 1.e-3*sqrt(minval(mgrain)/kn_cgs)
 touched = .false.
 do istep=1,nsteps
    a = 0.
    torque = 0.
    if (allocated(icontact_new)) icontact_new(:,1:2) = 0
    dx = x(:,1) - x(:,2)
    r  = sqrt(dot_product(dx,dx))
    if (r < rgrain(1) + rgrain(2)) then
       touched = .true.
    elseif (touched) then
       exit
    endif
    dv = v(:,1) - v(:,2)
    call dem_predict_contacts(2,dt)
    call get_ssdem_force(rgrain(1),rgrain(2),mgrain(1),mgrain(2),1./r,dx,a(:,1),dv,&
                         w(:,1)/inertia(1),w(:,2)/inertia(2),torque(:,1),1,iorig(2))
    call get_ssdem_force(rgrain(2),rgrain(1),mgrain(2),mgrain(1),1./r,-dx,a(:,2),-dv,&
                         w(:,2)/inertia(2),w(:,1)/inertia(1),torque(:,2),2,iorig(1))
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
 integer :: i

 p = 0.
 l = 0.
 do i=1,2
    p = p + mgrain(i)*v(:,i)
    l = l + mgrain(i)*cross_product(x(:,i),v(:,i)) + w(:,i)
 enddo

end subroutine get_momenta

!-----------------------------------------------------------------------
!+
!   switch on friction, rolling and twisting resistance and cohesion
!+
!-----------------------------------------------------------------------
subroutine set_friction()
 use dem, only:mu_s,mu_r,mu_t,cohesion_pa,init_dem

 mu_s = 0.5
 mu_r = 0.3
 mu_t = 0.3
 cohesion_pa = 10.
 call init_dem()

end subroutine set_friction

!-----------------------------------------------------------------------
!+
!   restore the default dem options
!+
!-----------------------------------------------------------------------
subroutine reset_dem()
 use dem, only:epsilon_n_dem,epsilon_t_dem,mu_s,mu_r,mu_t,cohesion_pa,init_dem

 epsilon_n_dem = 0.5
 epsilon_t_dem = 0.5
 mu_s = 0.
 mu_r = 0.
 mu_t = 0.
 cohesion_pa = 0.
 call init_dem()

end subroutine reset_dem

end module testdem
