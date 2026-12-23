!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testgrowth
!
! Unit tests of the growth module
!
! :References:
!
! :Owner: Arnaud Vericel
!
! :Runtime parameters: None
!
! :Dependencies: boundary, checksetup, deriv, dim, dust, energies, eos,
!   growth, io, kernel, mpidomain, mpiutils, options, orbital_freq, part,
!   physcon, step_lf_global, testdust, testutils, timestep, unifdis, units
!
 use testutils, only:checkval,update_test_scores
 use io,        only:id,master
 use testdust,  only:test_dustybox
 implicit none
 public :: test_growth

 private

contains
!-----------------------------------------------------------------------
!+
!   Unit tests for dust growth using Stepinksi & Valageas method
!+
!-----------------------------------------------------------------------
subroutine test_growth(ntests,npass)
 use dim,      only:use_dust,use_dustgrowth
 use growth,   only:init_growth,ifrag,isnow
 use physcon,  only:solarm,au
 use units,    only:set_units
 use mpiutils, only:barrier_mpi
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(5),ierr !don't forget the dimension of nfailed
 logical, dimension(2)  :: logic = (/.false., .true./)
 integer                :: i,j

 if (use_dust .and. use_dustgrowth) then
    if (id==master) write(*,"(/,a)") '--> TESTING DUSTGROWTH MODULE'
 else
    if (id==master) write(*,"(/,a)") '--> SKIPPING DUSTGROWTH TEST (REQUIRES -DDUST -DDUSTGROWTH)'
    return
 endif

 call set_units(mass=solarm,dist=au,G=1.d0)

 if (id==master) write(*,"(/,a)") '--> testing growth initialisation'

 nfailed = 0
 do ifrag=0,2
    do isnow=0,2
       call init_growth(ierr)
       call checkval(ierr,0,0,nfailed(ifrag+isnow+1),'growth initialisation')
    enddo
 enddo
 call update_test_scores(ntests,nfailed,npass)

 !
 ! initial conditions for growth from dust nucleation
 !
 call test_nucleation_to_growth(ntests,npass)

 !
 ! orbital frequency options
 !
 call test_omega(ntests,npass)

 !
 ! The return of the dustybox test
 !
 call test_dustybox(ntests,npass)
 call barrier_mpi()

 !
 ! testing farmingbox with several config.
 !
 do i=1,2
    do j=1,2
       call test_farmingbox(ntests,npass,frag=logic(i),onefluid=logic(j))
       call barrier_mpi()
    enddo
 enddo

 if (id==master) write(*,"(/,a)") '<-- DUSTGROWTH TEST COMPLETE'

end subroutine test_growth

!-----------------------------------------------------------------------
!+
!   Check that dust fraction and grain properties are correctly set
!   from the moments of the dust nucleation model
!+
!-----------------------------------------------------------------------
subroutine test_nucleation_to_growth(ntests,npass)
 use growth,  only:set_dustprop_from_nucleation,get_size
 use part,    only:n_nucleation,idK0,idK1,idK3
 use physcon, only:rho_Cdust,a0_carbon,mass_carbon
 use units,   only:udist,unit_density
 integer, intent(inout) :: ntests,npass
 integer, parameter :: np = 3
 real,    parameter :: tol = 50.*epsilon(1.)  ! allows for single precision
 real,    parameter :: mass_per_H = 2.3e-24, amincgs = 1.e-8
 real    :: nucleation(n_nucleation,np),dustfrac(1,np),dustprop(2,np)
 real    :: aexact(np),fracexact(np)
 integer :: i,nfailed(3*np)

 if (id==master) write(*,"(/,a)") '--> testing initial conditions for growth from dust nucleation'

 nucleation = 0.
 !--particle 1: no grains formed, so minimum size and zero dust fraction
 aexact(1) = amincgs
 !--particle 2: mean grain radius a0 K1/K0 of 1000 monomers
 nucleation(idK0,2) = 1.e-12
 nucleation(idK1,2) = 1.e3*nucleation(idK0,2)
 nucleation(idK3,2) = 1.e-4
 aexact(2) = 1.e3*a0_carbon
 !--particle 3: grains smaller than the minimum size are set to the minimum size
 nucleation(idK0,3) = 1.e-12
 nucleation(idK1,3) = 0.5*nucleation(idK0,3)
 nucleation(idK3,3) = 1.e-5
 aexact(3) = amincgs
 fracexact = nucleation(idK3,:)*mass_carbon/mass_per_H

 call set_dustprop_from_nucleation(np,nucleation,mass_per_H,real(amincgs/udist),dustfrac,dustprop)

 nfailed = 0
 do i=1,np
    call checkval(dustfrac(1,i),fracexact(i),tol,nfailed(3*i-2),'dust fraction from K3')
    call checkval(real(dustprop(2,i)*unit_density/rho_Cdust),1.,tol,nfailed(3*i-1),'grain density')
    call checkval(real(get_size(dustprop(1,i),dustprop(2,i))*udist/aexact(i)),1.,tol,nfailed(3*i),'grain size from K1/K0')
 enddo
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_nucleation_to_growth

!-----------------------------------------------------------------------
!+
!   Check the different options for computing the orbital frequency
!+
!-----------------------------------------------------------------------
subroutine test_omega(ntests,npass)
 use orbital_freq, only:get_omega,iomega,isink_omega,iomega_origin,iomega_sink,iomega_sinks,iomega_wind
 use part,         only:ivwind,iReff
 use dim,          only:nsinkproperties
 integer, intent(inout) :: ntests,npass
 integer, parameter :: nsinks = 2
 real    :: xyzmh_ptmass(nsinkproperties,nsinks),x,y,z
 integer :: nfailed(5),iomega_prev,isink_prev
 real, parameter :: tol = 50.*epsilon(1.)  ! allows for single precision

 if (id==master) write(*,"(/,a)") '--> testing orbital frequency options'

 iomega_prev = iomega
 isink_prev  = isink_omega
 xyzmh_ptmass = 0.
 xyzmh_ptmass(1:4,1) = (/0.,0.,0.,2./)    ! star of mass 2 at the origin
 xyzmh_ptmass(1:4,2) = (/3.,0.,0.,0.5/)   ! companion of mass 0.5 at x=3
 xyzmh_ptmass(iReff,1)  = 0.5
 xyzmh_ptmass(ivwind,1) = 4.
 x = 1.; y = 0.; z = 0.

 nfailed = 0
 iomega = iomega_origin
 call checkval(get_omega(x,y,z,xyzmh_ptmass,nsinks,4.),2.,tol,nfailed(1),'Omega from central potential')
 !--far from the binary, Omega is Keplerian about the total mass at the centre of mass (x=0.6)
 iomega = iomega_sinks
 call checkval(get_omega(0.6,0.,1.e3,xyzmh_ptmass,nsinks,1.),sqrt(2.5/1.e9),1.e-5,nfailed(2),'Omega far from binary')
 iomega = iomega_sink
 isink_omega = 2
 call checkval(get_omega(x,y,z,xyzmh_ptmass,nsinks,1.),sqrt(0.5/8.),tol,nfailed(3),'Omega about a given sink')
 iomega = iomega_sinks
 call checkval(get_omega(x,y,z,xyzmh_ptmass,nsinks,1.),sqrt(2. + 0.5/8.),tol,nfailed(4),'Omega summed over all sinks')
 iomega = iomega_wind
 isink_omega = 1
 call checkval(get_omega(x,y,z,xyzmh_ptmass,nsinks,1.),8.,tol,nfailed(5),'Omega from wind crossing time')
 call update_test_scores(ntests,nfailed,npass)

 iomega = iomega_prev
 isink_omega = isink_prev

end subroutine test_omega

!-----------------------------------------------------------------------
!+
!   Dust growth in a periodic box (farmingbox test)
!+
!-----------------------------------------------------------------------
subroutine test_farmingbox(ntests,npass,frag,onefluid)
 use boundary,       only:set_boundary,xmin,xmax,ymin,ymax,zmin,zmax,dxbound,dybound,dzbound
 use kernel,         only:hfact_default
 use growth,         only:Omega_k
 use part,           only:init_part,igas,idust,npart,xyzh,vxyzu,npartoftype,&
                          massoftype,set_particle_type,&
                          fxyzu,fext,Bevol,dBevol,dustprop,ddustprop,&
                          dustfrac,dustevol,ddustevol,iphase,maxtypes,&
                          VrelVf,dustgasprop,alphaind,iamtype,&
                          ndustlarge,ndustsmall,deltav,this_is_a_test,periodic, &
                          npartoftypetot,update_npartoftypetot
 use step_lf_global, only:step,init_step
 use deriv,          only:get_derivs_global
 use energies,       only:compute_energies
 use testutils,      only:checkvalbuf,checkvalbuf_end
 use eos,            only:ieos,polyk,gamma,get_spsound
 use dust,           only:idrag,init_drag
 use growth,         only:ifrag,init_growth,isnow,vfrag,gsizemincgs,get_size,alpha_dg,ivrelkin
 use options,        only:alpha,alphamax,use_dustfrac
 use unifdis,        only:set_unifdis
 use dim,            only:periodic,mhd,use_dust,maxp,maxalpha
 use timestep,       only:dtmax
 use io,             only:iverbose
 use mpiutils,       only:reduceall_mpi
 use physcon,        only:au,solarm,Ro,pi,fourpi
 use units,          only:set_units,udist,unit_density!,unit_velocity
 use mpidomain,      only:i_belong
 use checksetup,     only:check_setup

 integer, intent(inout) :: ntests,npass
 logical, intent(in)    :: frag,onefluid

 integer :: nx,nerror,nwarn
 integer :: itype,npart_previous,i,j,nsteps,modu,noutputs
 integer :: ncheck(4),nerr(4)
 real    :: errmax(4)
 integer :: ierr,iam
 integer, parameter :: ngrid = 20000

 logical :: do_output = .false.
 real    :: deltax,dz,hfact,totmass,rhozero,time
 real    :: sinit,dens,t,tmax,dt,dtext,dtnew,guillaume,dtgratio,rhog,rhod
 real, allocatable :: Stcomp(:),Stini(:),cscomp(:),tau(:),s(:),timelim(:)

 real, parameter :: tolst = 5.e-4
 real, parameter :: tolcs = 5.e-4
 real, parameter :: tols  = 5.e-4
 real, parameter :: tolrho = 5.e-4

 character(len=15) :: stringfrag
 character(len=15) :: stringmethod

 ! initialise particle arrays to zero
 call init_part()

 allocate(Stcomp(ngrid),Stini(ngrid),cscomp(ngrid),tau(ngrid),s(ngrid),timelim(ngrid),stat=ierr)

 if (frag) then
    sinit       = 1./udist
    gsizemincgs = 1.e-3
    dtgratio    = 0.5
    stringfrag  = "fragmentation"
 else
    sinit       = 3.e-2/udist
    dtgratio    = 1.
    stringfrag  = "growth"
 endif

 if (onefluid) then
    use_dustfrac = .true.
    stringmethod = "one fluid"
    ndustsmall   = 1
    ndustlarge   = 0
    dtgratio     = 1.e-1
 else
    use_dustfrac = .false.
    stringmethod = "two fluid"
    ndustsmall   = 0
    ndustlarge   = 1
 endif
 dens  = 1./unit_density

 write(*,"(/,a)") '--> testing FARMINGBOX using: '//trim(stringfrag)//&
                ' and '//trim(stringmethod)//' dust method'
 !
 ! initialise
 !
 this_is_a_test = .true.

 !
 ! setup for dustybox problem
 !
 nx      = 16
 deltax  = 1./nx
 dz      = 2.*sqrt(6.)/nx
 call set_boundary(-0.5,0.5,-0.25,0.25,-dz,dz)
 hfact   = hfact_default
 rhozero = 1.e-11/unit_density
 totmass = rhozero*dxbound*dybound*dzbound
 if (onefluid) then
    rhog = rhozero * (1-dtgratio)
    rhod = dtgratio * rhozero
 else
    rhog = rhozero
    rhod = dtgratio * rhozero
 endif
 npart     = 0
 fxyzu     = 0.
 dustprop  = 0.
 ddustprop = 0.
 ddustevol = 0.
 dBevol    = 0.
 if (maxalpha==maxp) alphaind(:,:) = 0.

 !- setting gas particles
 itype = igas
 npart_previous = npart
 call set_unifdis('closepacked',id,master,xmin,xmax,ymin,ymax,zmin,zmax,&
                  deltax,hfact,npart,xyzh,periodic,verbose=.false.,mask=i_belong)
 do i=npart_previous+1,npart
    vxyzu(:,i)       = 0.
    fext(:,i)        = 0.
    if (mhd) Bevol(:,i) = 0.
    if (use_dust) then
       dustevol(:,i) = 0.
       dustfrac(:,i) = 0.
       deltav(:,:,i) = 0.
       dustgasprop(:,i) = 0.
       VrelVf(:,i)      = 0.
       if (use_dustfrac) then
          dustfrac(1,i) = dtgratio
          dustprop(1,i) = fourpi/3.*dens*sinit**3
          dustprop(2,i) = dens
       else
          dustprop(:,i) = 0.
          dustfrac(:,i) = 0.
       endif
    endif
    call set_particle_type(i,itype)
 enddo
 npartoftype(itype)    = npart - npart_previous
 call update_npartoftypetot
 massoftype(itype)     = totmass/npartoftypetot(itype)

 !- setting dust particles if not one fluid
 if (.not. use_dustfrac) then
    itype = idust
    npart_previous = npart
    call set_unifdis('closepacked',id,master,xmin,xmax,ymin,ymax,zmin,zmax,&
                     deltax,hfact,npart,xyzh,periodic,verbose=.false.,mask=i_belong)
    do i=npart_previous+1,npart
       vxyzu(:,i)       = 0.
       fext(:,i)        = 0.
       if (mhd) Bevol(:,i) = 0.
       if (use_dust) then
          dustevol(:,i) = 0.
          dustfrac(:,i) = 0.
          dustprop(1,i) = fourpi/3.*dens*sinit**3
          dustprop(2,i) = dens
          dustgasprop(:,i) = 0.
          VrelVf(:,i)      = 0.
       endif
       call set_particle_type(i,itype)
    enddo
    npartoftype(itype)    = npart - npart_previous
    npartoftypetot(itype) = reduceall_mpi('+',npartoftype(itype))
    massoftype(itype)     = dtgratio*totmass/npartoftypetot(itype)
 endif

 !
 ! check that particle setup is sensible
 !
 call check_setup(nerror,nwarn)

 !
 ! runtime parameters
 !

 ieos          = 1
 idrag         = 1
 if (frag) then
    ifrag      = 1
    alpha_dg   = 2.5e-2
 else
    ifrag      = 0
    alpha_dg   = 1.e-2
 endif
 ivrelkin     = 1
 isnow        = 0
 vfrag        = 1.e-11
 gsizemincgs  = 1.e-2
 polyk        = 1.e-3
 gamma        = 1.
 alpha        = 0.
 alphamax     = 0.
 iverbose     = 0

 !- timestepping
 dt         = 1.e-3
 tmax       = 0.2
 nsteps     = int(tmax/dt)
 noutputs   = 150
 if (noutputs > nsteps) noutputs = nsteps
 modu       = int(nsteps/noutputs)
 dtmax      = nsteps*dt

 timelim(:) = 1.e3
 ncheck(:)  = 0
 nerr(:)    = 0
 errmax(:)  = 0.

 t          = 0.

 call init_drag(ierr)
 call init_growth(ierr)

 call get_derivs_global()

 call init_step(npart,t,dtmax)

 do j=1,npart
    iam = iamtype(iphase(j))
    if (iam == idust .or. (use_dustfrac .and. iam == igas)) then
       cscomp(j)        = get_spsound(ieos,xyzh(:,j),rhog,vxyzu(:,j))
       Stini(j)         = sqrt(pi*gamma/8)*dens*sinit/((rhog+rhod)*cscomp(j)) * Omega_k(j)
       Stcomp(j)        = Stini(j)
       tau(j)           = 1/(sqrt(2**1.5*Ro*alpha_dg)*Omega_k(j))*(rhog+rhod)/rhod/sqrt(pi*gamma/8.)
       s(j)             = sinit
       timelim(j)       = 2*sqrt(Stini(j))*(1.+Stini(j)/3.)*tau(j)
    endif
 enddo
 if (frag) write(*,"(a,f5.1,a)") "Analytical solution no longer valid after t = ", minval(timelim), " (size < 0)"

 !
 ! run farmingbox problem
 !
 do i=1,nsteps
    dtext = dt
    call step(npart,npart,t,dt,dtext,dtnew)
    t = t + dt
    if (do_output .and. mod(i,modu)==0) then
       call write_file_err(i,t,xyzh,dustprop(1,:)*udist,s*udist,&
                           dustgasprop(3,:),Stcomp,npart,"farmingbox_")
    endif
    do j=1,npart
       iam = iamtype(iphase(j))
       if (iam == idust .or. (iam == igas .and. use_dustfrac)) then
          if (frag) then
             time   = - t/tau(j) + 2.*sqrt(Stini(j))*(1.+Stini(j)/3.)
          else
             time   = 2.*sqrt(Stini(j))*(1.+Stini(j)/3.) + t/tau(j)
          endif
          guillaume = (8.+9.*time*time+3.*time*sqrt(16.+9.*time*time))**(1./3.)
          Stcomp(j) = guillaume/2. + 2./guillaume - 2
          s(j)      = Stcomp(j)/(sqrt(pi*gamma/8)*dens/((rhog+rhod)*cscomp(j))*Omega_k(j))
          if (onefluid) then
             call checkvalbuf(dustgasprop(3,j)/Stcomp(j),1.,tolst,'St',nerr(1),ncheck(1),errmax(1))
             call checkvalbuf(get_size(dustprop(1,j),dustprop(2,j))/s(j),1.,tols,'size',nerr(2),ncheck(2),errmax(2))
          else
             call checkvalbuf(dustgasprop(3,j)/Stcomp(j),1.,tolst,'St',nerr(1),ncheck(1),errmax(1))
             call checkvalbuf(get_size(dustprop(1,j),dustprop(2,j))/s(j),1.,tols,'size',nerr(2),ncheck(2),errmax(2))
             call checkvalbuf(dustgasprop(1,j)/cscomp(j),1.,tolcs,'csound',nerr(3),ncheck(3),errmax(3))
             call checkvalbuf(dustgasprop(2,j)/rhozero,1.,tolrho,'rhogas',nerr(4),ncheck(4),errmax(4))
          endif
       endif
    enddo
 enddo
 if (onefluid) then
    call checkvalbuf_end('Stokes number evaluation matches exact solution',ncheck(1),nerr(1),errmax(1),tolst)
    call checkvalbuf_end('size evaluation matches exact solution',ncheck(2),nerr(2),errmax(2),tols)
 else
    call checkvalbuf_end('Stokes number interpolation matches exact solution',ncheck(1),nerr(1),errmax(1),tolst)
    call checkvalbuf_end('size evaluation matches exact solution',ncheck(2),nerr(2),errmax(2),tols)
    call checkvalbuf_end('sound speed interpolation matches exact number',ncheck(3),nerr(3),errmax(3),tolcs)
    call checkvalbuf_end('rhogas interpolation matches exact number',ncheck(4),nerr(4),errmax(4),tolrho)
 endif

 call update_test_scores(ntests,nerr,npass)

end subroutine test_farmingbox

subroutine write_file_err(step,t,xyzh,gsize,gsize_exact,St,St_exact,npart,prefix)
 use part,                     only:iamdust,iphase,iamgas
 real,             intent(in) :: t
 real,             intent(in) :: xyzh(:,:)
 real,             intent(in) :: St(:),St_exact(:)
 real(kind=8),     intent(in) :: gsize(:),gsize_exact(:)
 character(len=*), intent(in) :: prefix
 integer,          intent(in) :: npart,step
 character(len=30)             :: filename,str
 integer                       :: i,lu

 write(str,"(i000.4)") step
 filename = prefix//'dust_'//trim(adjustl(str))//'.txt'
 open(newunit=lu,file=filename,status='replace')
 write(lu,*) t
 do i=1,npart
    if (iamdust(iphase(i))) write(lu,*) xyzh(1,i),xyzh(2,i),xyzh(3,i),gsize(i),gsize_exact(i),&
        St(i),St_exact(i)
 enddo
 close(lu)

end subroutine write_file_err

end module testgrowth
