!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testptmass
!
! Unit tests of the ptmass/sink particles module
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: HIIRegion, apr, boundary, centreofmass, checksetup,
!   cons2prim, deriv, dim, energies, eos, eos_HIIR, extern_binary,
!   extern_gr, externalforces, gravwaveutils, infile_utils, io, kdtree,
!   kernel, metric, metric_tools, mpiutils, neighkdtree, omputils, options,
!   orbits, part, physcon, ptmass, ptmass_tree, random, setbinary, setdisc,
!   setorbit, setup_params, spherical, step_lf_global, stretchmap,
!   subgroup, substepping, table_utils, testutils, timestep, timing, units,
!   utils_subgroup
!
 use testutils, only:checkval,update_test_scores
 implicit none
 public :: test_ptmass

 private

 real :: gaussian_pos_fac  ! needed for sink creation test

contains

subroutine test_ptmass(ntests,npass,string)
 use io,      only:id,master,iskfile
 use eos,     only:polyk,gamma
 use part,    only:nptmass,gr,apr_level
 use options, only:iexternalforce,alpha
 use ptmass,  only:use_fourthorder,set_integration_precision
 use apr,     only:init_apr,use_apr
 character(len=*), intent(in)    :: string
 integer,          intent(inout) :: ntests,npass
 character(len=20) :: filename
 character(len=40) :: stringf
 integer :: itmp,ierr,itest,istart,imax
 logical :: do_test_binary,do_test_accretion,do_test_createsink,do_test_softening
 logical :: do_test_chinese_coin,do_test_merger,do_test_potential,do_test_HII,do_test_SDAR
 logical :: do_test_binary_gr,do_test_orbit,do_test_sinkgas,do_bench_HII
 logical :: testall

 if (id==master) write(*,"(/,a,/)") '--> TESTING PTMASS MODULE'

 do_test_binary = .false.
 do_test_accretion = .false.
 do_test_createsink = .false.
 do_test_softening = .false.
 do_test_merger = .false.
 do_test_potential = .false.
 do_test_chinese_coin = .false.
 do_test_HII = .false.
 do_test_SDAR = .false.
 do_test_binary_gr = .false.
 do_test_orbit = .false.
 do_test_sinkgas = .false.
 do_bench_HII = .false.
 testall = .false.
 istart = 1
 select case(trim(string))
 case('ptmassbinary')
    do_test_binary = .true.
 case('ptmassgenrel')
    do_test_binary_gr = .true.
 case('ptmassaccrete')
    do_test_accretion = .true.
 case('ptmasscreatesink','ptmasscreate')
    do_test_createsink = .true.
 case('ptmasssoftening','ptmasssoft')
    do_test_softening = .true.
 case('ptmassmerger','ptmassmerge')
    do_test_merger = .true.
 case('ptmasspotential','ptmasspot')
    do_test_potential = .true.
 case('ptmasschinchen','ptmasscoin','chinchen','coin','chinesecoin')
    do_test_chinese_coin = .true.
 case('ptmassfsi','fsi')
    istart = 2
    do_test_binary = .true.
    do_test_softening = .true.
    do_test_merger = .true.
 case('ptmassHII')
    do_test_HII = .true.
 case('ptmassHIIbench')
    do_bench_HII = .true.
 case('ptmassSDAR')
    do_test_SDAR = .true.
 case('ptmassorbit','ptmassflyby')
    do_test_orbit = .true.
 case('ptmasssinkgas','sinkgas')
    do_test_sinkgas = .true.
 case default
    testall = .true.
 end select
 !
 !--general settings
 !
 polyk = 0.
 gamma = 1.
 iexternalforce = 0
 alpha = 0.01
 imax = 2
 use_fourthorder = .false.
 if (use_apr) call init_apr(apr_level,ierr)
 !
 !  Test for sink particles in GR
 !
 if ((do_test_binary_gr .or. testall) .and. gr) then
    call set_integration_precision
    call test_sink_binary_gr(ntests,npass,string)
    imax = 1
 endif

 do itest=istart,imax
    !
    !  select order of integration
    !
    if (itest == 2) then
       use_fourthorder = .true.
       stringf = ' with Forward Symplectic Integrator'
    else
       use_fourthorder = .false.
       stringf = ' with Leapfrog integrator'
    endif
    call set_integration_precision
    !
    !  Tests of a sink particle binary
    !
    if (do_test_binary .or. testall) call test_binary(ntests,npass,stringf)
    !
    !  Test of softening between sinks
    !
    if (do_test_softening .or. testall) call test_softening(ntests,npass)
    !
    !  Test of Chinese Coin problem
    !
    if (do_test_chinese_coin .or. testall) call test_chinese_coin(ntests,npass,stringf)
    !
    !  Test sink particle mergers
    !
    if (do_test_merger .or. testall) call test_merger(ntests,npass)
    !
    !  Test of Orbit Reconstructor^TM
    !
    if (do_test_orbit .or. testall) call test_orbit_reconstructor_grid(ntests,npass,stringf)

 enddo
 !
 !  Test of sink particle potentials
 !
 if (do_test_potential .or. testall) call test_sink_potential(ntests,npass)
 !
 !  Test that sink particle options are written and read back correctly
 !
 if (testall) call test_ptmass_options(ntests,npass)
 !
 !  Test that sink-gas forces conserve momentum (with unequal gas masses if APR)
 !
 if (do_test_sinkgas .or. testall) call test_sinkgas_momentum(ntests,npass)
 !
 !  Tests of accrete_particle routine
 !
 if (do_test_accretion .or. testall) then
    do itest=1,3
       call test_accretion(ntests,npass,itest)
    enddo
    call test_ptmass_neigh(ntests,npass)
    call test_fast_accretion(ntests,npass)
 endif
 !
 !  Test sink particle creation
 !
 if (do_test_createsink .or. testall) call test_createsink(ntests,npass)

 if (do_test_SDAR .or. testall .and. .not.gr) call test_SDAR(ntests,npass)

 if (do_test_HII .or. testall .and. .not.gr) call test_HIIregion(ntests,npass)

 if (do_bench_HII) call bench_HIIregion()

 !reset stuff and clean up temporary files
 itmp    = 201
 nptmass = 0
 close(iskfile,iostat=ierr)
 write(filename,"(i3)") iskfile
 filename = 'fort.'//trim(adjustl(filename))
 open(unit=itmp,file=filename,status='old',iostat=ierr)
 close(itmp,status='delete',iostat=ierr)
 open(unit=itmp,file='Sink00.sink',status='old',iostat=ierr)
 close(itmp,status='delete',iostat=ierr)

 ! reset integration precision to default
 use_fourthorder = .true.
 call set_integration_precision
 alpha = 0.

 if (id==master) write(*,"(/,a)") '<-- PTMASS TEST COMPLETE'

end subroutine test_ptmass

!-----------------------------------------------------------------------
!+
!  check that the sink particle options survive a write/read of the
!  input file (use_sinktree and use_regnbody are written independently)
!+
!-----------------------------------------------------------------------
subroutine test_ptmass_options(ntests,npass)
 use dim,          only:use_sinktree
 use ptmass,       only:write_options_ptmass,read_options_ptmass,use_regnbody
 use infile_utils, only:open_db_from_file,close_db,inopts
 use io,           only:id,master
 use mpiutils,     only:barrier_mpi
 use testutils,    only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 type(inopts), allocatable :: db(:)
 integer :: nfailed(2),ierr,nerr
 logical :: use_sinktree_in,use_regnbody_in
 integer, parameter :: iunit = 25
 character(len=*), parameter :: filename = 'test_ptmass_options.in'

 if (id==master) write(*,"(/,a)") '--> testing write/read of sink particle options'
 use_sinktree_in = use_sinktree
 use_regnbody_in = use_regnbody

 ! sink tree on, subgroups off, so the two cannot be confused
 use_sinktree = .true.
 use_regnbody = .false.
 ! only one MPI task writes the file, and all wait for it before reading
 if (id==master) then
    open(unit=iunit,file=filename,status='replace',form='formatted')
    call write_options_ptmass(iunit)
    close(iunit)
 endif
 call barrier_mpi()

 use_sinktree = .false.
 nerr = 0
 call open_db_from_file(db,filename,iunit,ierr)
 call read_options_ptmass(db,nerr)
 call close_db(db)
 nfailed(:) = 0
 call checkval(use_sinktree,.true.,nfailed(1),'use_sinktree read back')
 call checkval(use_regnbody,.false.,nfailed(2),'use_regnbody read back')
 call update_test_scores(ntests,nfailed,npass)

 ! restore options and remove the file
 use_sinktree = use_sinktree_in
 use_regnbody = use_regnbody_in
 call barrier_mpi()
 if (id==master) then
    open(unit=iunit,file=filename,status='old',iostat=ierr)
    close(iunit,status='delete',iostat=ierr)
 endif

end subroutine test_ptmass_options

!-----------------------------------------------------------------------
!+
!  check that the sink-gas forces computed during substepping conserve
!  linear momentum; with APR alternate gas particles are refined so that
!  the back-reaction on the sink must use the mass of each particle
!+
!-----------------------------------------------------------------------
subroutine test_sinkgas_momentum(ntests,npass)
 use dim,         only:use_apr,use_sinktree
 use part,        only:init_part,npart,npartoftype,massoftype,xyzh,vxyzu,fext,igas,&
                       nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,&
                       dsdt_ptmass,ihacc,ihsoft,apr_level,set_particle_type,get_pmass,&
                       bin_info,group_info,nmatrix,sync_aprmassoftype,get_ntypes
 use substepping, only:get_force
 use random,      only:ran2
 use io,          only:id,master
 use mpiutils,    only:reduceall_mpi
 use testutils,   only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer :: i,iseed,nfailed(1),force_count,ntypes
 real    :: dtextforce,dmom(3),smom,pmassi
 real, parameter :: tol = 1.e-15

 ! with sinks in the tree the sink-gas forces are not computed here
 if (use_sinktree) return

 if (id==master) write(*,"(/,a)") '--> testing momentum conservation in sink-gas forces'
 call init_part()
 iseed = -7123
 npart = 1000
 do i=1,npart
    xyzh(1:3,i) = 0.8*(/ran2(iseed),ran2(iseed),ran2(iseed)/) - 0.4
    xyzh(4,i)   = 0.1
    vxyzu(:,i)  = 0.
    call set_particle_type(i,igas)
    if (use_apr .and. mod(i,2)==0) apr_level(i) = 2
 enddo
 npartoftype(igas) = npart
 massoftype(igas)  = 1.e-3
 call sync_aprmassoftype()
 ntypes = get_ntypes(npartoftype)

 nptmass = 1
 xyzmh_ptmass(:,1)     = 0.
 xyzmh_ptmass(4,1)     = 1.
 xyzmh_ptmass(ihacc,1) = 0.01
 xyzmh_ptmass(ihsoft,1) = 0.05
 vxyz_ptmass(:,1) = 0.
 fxyz_ptmass = 0.
 fxyz_ptmass_tree = 0.
 dsdt_ptmass = 0.
 fext(:,1:npart) = 0.
 force_count = 0
 dtextforce = huge(dtextforce)
 call get_force(nptmass,npart,1,ntypes,0.,dtextforce,xyzh,vxyzu,fext,xyzmh_ptmass,&
                vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,0.01,0.5,force_count,&
                .false.,bin_info,group_info,nmatrix)

 dmom = 0.
 smom = 0.
 do i=1,npart
    pmassi = get_pmass(i,.false.)
    dmom = dmom + pmassi*fext(1:3,i)
    smom = smom + pmassi*sqrt(dot_product(fext(1:3,i),fext(1:3,i)))
 enddo
 dmom = reduceall_mpi('+',dmom)
 smom = reduceall_mpi('+',smom)
 dmom = dmom + xyzmh_ptmass(4,1)*fxyz_ptmass(1:3,1)
 call checkval(sqrt(dot_product(dmom,dmom))/smom,0.,tol,nfailed(1),'sink-gas forces conserve momentum')
 call update_test_scores(ntests,nfailed,npass)

 ! restore equal masses for subsequent tests
 if (use_apr) apr_level(1:npart) = 1
 nptmass = 0

end subroutine test_sinkgas_momentum

!-----------------------------------------------------------------------
!+
!  Unit tests of a sink particle binary orbit
!+
!-----------------------------------------------------------------------
subroutine test_binary(ntests,npass,string)
 use dim,        only:periodic,gravity,ind_timesteps,use_sinktree,gr
 use io,         only:id,master,iverbose
 use physcon,    only:pi,deg_to_rad,solarm
 use ptmass,     only:get_accel_sink_sink,h_soft_sinksink, &
                      get_accel_sink_gas,f_acc,use_fourthorder
 use part,       only:nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,dsdt_ptmass,fext,&
                      npart,npartoftype,massoftype,xyzh,vxyzu,fxyzu,&
                      hfact,igas,epot_sinksink,init_part,iJ2,ispinx,ispiny,ispinz,iReff,istar,&
                      shortsinktree,fxyz_ptmass_tree,ihsoft,metrics_ptmass,metricderivs_ptmass,&
                      pxyzu_ptmass
 use energies,   only:angtot,etot,totmom,compute_energies,hp,hx
 use timestep,   only:dtmax,C_force,tolv
 use kdtree,     only:tree_accuracy
 use eos,        only:gamma,ieos,polyk,ipdv_heating,ishock_heating
 use setbinary,  only:set_binary
 use setdisc,    only:set_disc
 use units,      only:umass
 use mpiutils,   only:bcast_mpi,reduce_in_place_mpi
 use step_lf_global, only:init_step,step
 use gravwaveutils,  only:get_strain_from_circular_binary,get_G_on_dc4,calc_gravitwaves
 use testutils,      only:checkvalf,checkvalbuf,checkvalbuf_end
 use checksetup,     only:check_setup
 use deriv,          only:get_derivs_global
 use timing,         only:getused,printused
 use options,        only:iexternalforce
 use externalforces, only:iext_corotate,omega_corotate,externalforce_vdependent
 use cons2prim,      only:prim2consall
 use metric_tools,   only:init_metric
 use metric,         only:mass1
 integer,          intent(inout) :: ntests,npass
 character(len=*), intent(in)    :: string
 integer :: i,ierr,itest,nfailed(3),nsteps,nerr,nwarn,norbits
 integer :: merge_ij(2),merge_n,nparttot,nfailgw(2),ncheckgw(2)
 integer, parameter :: nbinary_tests = 6
 real :: m1,m2,a,ecc,hacc1,hacc2,dt,dtext,t,dtnew,tolen,tolmom,tolang,hp_exact,hx_exact
 real :: angmomin,etotin,totmomin,dum,dum2,omega,errmax,dtsinksink,fac,errgw(2)
 real :: angle,rin,rout,pos_fac,vel_fac
 real :: fxyz_sinksink(4,2),dsdt_sinksink(3,2) ! we only use 2 sink particles in the tests here
 real(kind=4) :: t1
 character(len=20) :: dumpfile
 real, parameter :: tolgw = 1.2e-2
 !
 !--no gas particles
 !
 call init_part()
 iverbose = 0
 tree_accuracy = 0.
 h_soft_sinksink = 0.
 calc_gravitwaves = .true.
 ipdv_heating = 0
 ishock_heating = 0
 mass1 = 0.

 tolv = 1e-2

 binary_tests: do itest = 1,nbinary_tests
    select case(itest)
    case(4)
       if (id==master) write(*,"(/,a)") '--> testing integration of binary orbit with oblateness'//trim(string)
    case(2,3)
       if (periodic) then
          if (id==master) write(*,"(/,a)") '--> skipping circumbinary disc test (-DPERIODIC is set)'
          cycle binary_tests
       else
          if (itest==3) then
             if (id==master) write(*,"(/,a)") '--> testing integration of disc around eccentric binary'//trim(string)
          else
             if (id==master) write(*,"(/,a)") '--> testing integration of circumbinary disc'//trim(string)
          endif
       endif
    case(5)
       if (use_sinktree .or. gr .or. periodic) then
          if (id==master) write(*,"(/,a)") '--> skipping integration of disc around oblate star (sinktree,gr,periodic)'
          cycle binary_tests
       else
          if (id==master) write(*,"(/,a)") '--> testing integration of disc around oblate star'//trim(string)
       endif
    case(6)
       if (id==master) write(*,"(/,a)") '--> testing integration of binary orbit in a corotating frame'//trim(string)
    case default
       if (id==master) write(*,"(/,a)") '--> testing integration of binary orbit'//trim(string)
    end select
    !
    !--setup sink-sink binary (no gas particles)
    !
!      time = 0.
    npart = 0
    npartoftype = 0
    nptmass = 0
    call set_units_for_tests(pos_fac,vel_fac)

    m1    = 1.*solarm/umass
    m2    = 1.*solarm/umass
    a     = 1.*pos_fac
    rin   = 1.5*a
    rout  = 15.*a
    if (itest==5) then
       m2 = 0.0
       rin = 1.*pos_fac
       rout = 5.*pos_fac
    endif
    if (itest==3 .or. itest==4) then
       ecc = 0.5
    else
       ecc = 0.
    endif
    hacc1  = 0.35*pos_fac
    hacc2  = 0.35*pos_fac
    C_force = 0.25
    t = 0.
    if (itest==3) C_force = 0.25
    omega = sqrt((m1+m2)/a**3)
    if (itest==6) then
       if (use_fourthorder .or. gr) cycle binary_tests ! corotating frame currently does not work with 4th order scheme
       iexternalforce = iext_corotate
       call set_binary(m1,m2,a,ecc,hacc1,hacc2,xyzmh_ptmass,vxyz_ptmass,nptmass,ierr,omega_corotate,&
                       verbose=.false.)
    else
       iexternalforce = 0
       call set_binary(m1,m2,a,ecc,hacc1,hacc2,xyzmh_ptmass,vxyz_ptmass,nptmass,ierr,verbose=.false.)
    endif

    if (ierr /= 0) nerr = nerr + 1

    if (itest==2 .or. itest==3 .or. itest==5) then
       !  add a circumbinary gas disc around it
       nparttot = 1000
       call set_disc(id,master,nparttot=nparttot,npart=npart,rmin=rin,rmax=rout,p_index=1.0,q_index=0.75,&
                     HoverR=0.1,disc_mass=0.01*m1,star_mass=m1+m2,gamma=gamma,&
                     particle_type=igas,particle_mass=massoftype(igas),hfact=hfact,xyzh=xyzh,vxyzu=vxyzu,&
                     polyk=polyk,verbose=.false.)
       npartoftype(igas) = npart
    endif

    if (use_sinktree) then
       shortsinktree = 1
       fxyz_ptmass_tree = 0.
       if (itest /= 4) then
          xyzmh_ptmass(ihsoft,1) = hacc1
          xyzmh_ptmass(ihsoft,2) = hacc1
       endif
    endif

    if (itest==4 .or. itest==5) then
       if (itest==5) nptmass = 1
       ! set oblateness
       xyzmh_ptmass(iJ2,1) = 0.01629
       angle = 45.*deg_to_rad
       xyzmh_ptmass(ispinx,1) = 1e2*sin(angle)
       xyzmh_ptmass(ispiny,1) = 0.
       xyzmh_ptmass(ispinz,1) = 1e2*cos(angle)
       xyzmh_ptmass(iReff,1) = hacc1
    endif

    ieos = 3
    if (gr) then
       ieos = 2
       gamma = 1.01
    endif
    !
    ! check that no errors occurred when setting up initial conditions
    !
    nfailed = 0
    call check_setup(nerr,nwarn)
    call checkval(nerr,0,0,nfailed(1),'no errors during disc setup')
    call update_test_scores(ntests,nfailed,npass)

    tolv = 1.e-2
    iverbose = 0
    fac = 1./get_G_on_dc4()
    !
    !--compute SPH forces
    !
    if (npart > 0) then
       fxyzu(:,:) = 0.
       call get_derivs_global()
    endif
    if (gr) then
       call init_metric(nptmass,xyzmh_ptmass,metrics_ptmass,metricderivs_ptmass)
       call prim2consall(nptmass,xyzmh_ptmass,metrics_ptmass,&
                         vxyz_ptmass,pxyzu_ptmass,use_sink=.true.)
    endif
    !
    ! initialise forces
    !
    if (id==master) then
       if (gr) then
          call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_sinksink,epot_sinksink,&
                                   dtsinksink,iexternalforce,0.,merge_ij,merge_n,dsdt_sinksink,&
                                   metrics_ptmass=metrics_ptmass,metricderivs_ptmass=metricderivs_ptmass,&
                                   vxyz_ptmass=vxyz_ptmass)
       else
          call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_sinksink,epot_sinksink,&
                                   dtsinksink,iexternalforce,0.,merge_ij,merge_n,dsdt_sinksink)
       endif
    endif
    fxyz_ptmass(:,:) = 0.
    dsdt_ptmass(:,:) = 0.
    call bcast_mpi(epot_sinksink)
    call bcast_mpi(dtsinksink)

    fext(:,1:npart) = 0.
    if (.not. use_sinktree) then
       do i=1,npart
          call get_accel_sink_gas(nptmass,xyzh(1,i),xyzh(2,i),xyzh(3,i),xyzh(4,i),xyzmh_ptmass,&
                fext(1,i),fext(2,i),fext(3,i),dum,massoftype(igas),fxyz_ptmass,dsdt_ptmass,dum,dum2)
       enddo
    endif
    if (id==master) then
       fxyz_ptmass(:,1:nptmass) = fxyz_ptmass(:,1:nptmass) + fxyz_sinksink(:,1:nptmass)
       dsdt_ptmass(:,1:nptmass) = dsdt_ptmass(:,1:nptmass) + dsdt_sinksink(:,1:nptmass)
    endif
    call reduce_in_place_mpi('+',fxyz_ptmass(:,1:nptmass))
    call reduce_in_place_mpi('+',dsdt_ptmass(:,1:nptmass))

    !
    !--take the sink-sink timestep specified by the get_forces routine
    !
    dt = C_force*dtsinksink
    if (m2 <= 0.) then
       dt = min(C_force*dtsinksink,4.e-3*sqrt(2.*pi/omega))
    elseif (itest==6) then
       dt = 1.25e-2    !time step of the system on a not corotating frame
    endif

    dtmax = dt  ! required prior to derivs call, as used to set ibin
    !
    !--evolve this for a number of orbits
    !
    call compute_energies(t)
    etotin   = etot
    totmomin = totmom
    angmomin = angtot

    !
    !--check that initial potential on the two sinks is correct
    !
    nfailed(:) = 0
    if (itest==1) then
       call checkval(epot_sinksink,-m1*m2/a,epsilon(0.),nfailed(1),'potential energy')
       call update_test_scores(ntests,nfailed,npass)
       !
       !--check initial angular momentum on the two sinks is correct
       !
       if (gr) then
          call checkval(angtot,m1*m2*sqrt(a/(m1 + m2)),2.5e-9,nfailed(1),'angular momentum')
       else
          call checkval(angtot,m1*m2*sqrt(a/(m1 + m2)),1e6*epsilon(0.),nfailed(1),'angular momentum')
       endif
       call update_test_scores(ntests,nfailed,npass)
    endif
    !
    !--determine number of steps per orbit for information
    !
    nsteps  = int(2.*pi/omega/dt) + 1
    if (itest==2 .or. itest==3 .or. itest==5) then
       norbits = 10
    else
       norbits = 100
    endif
    if (id==master) print*,'steps/orbit = ',nsteps,' norbits = ',norbits,' dt = ',dt
    nsteps = nsteps*norbits
    errmax = 0.; errgw = 0.
    nfailgw = 0; ncheckgw = 0
    dumpfile='test_00000'
    f_acc = 1.
    if (id==master) call getused(t1)
    call init_step(npart,t,dtmax)
    do i=1,nsteps
       dtext = dt
       if (id==master .and. iverbose > 2) write(*,*) ' t = ',t,' dt = ',dt
       call step(npart,npart,t,dt,dtext,dtnew)
       call compute_energies(t)
       errmax = max(errmax,abs(etot - etotin))
       !
       ! Check the gravitational wave strain if the binary is circular.
       ! There is a phase error that grows with time, so only check the first 10 orbits
       !
       if (calc_gravitwaves .and. abs(ecc) < epsilon(ecc) .and. itest==1 .and. t < 20.*pi/omega) then
          call get_strain_from_circular_binary(t+dt,m1,m2,a,0.,hx_exact,hp_exact)
          call checkvalbuf(10.+hx(1)*fac,10.+hx_exact*fac,tolgw,&
                           'gw strain (x)',nfailgw(1),ncheckgw(1),errgw(1))
          call checkvalbuf(10.+hp(1)*fac,10.+hp_exact*fac,tolgw,&
                           'gw strain (+)',nfailgw(2),ncheckgw(2),errgw(2))
       endif
       t = t + dt
    enddo
    call compute_energies(t)
    if (id==master) call printused(t1)
    nfailed(:) = 0
    tolmom = 2.e-14
    tolang = 2.5e-14
    select case(itest)
    case(5)
       tolen = 4.1e-1  ! locally isothermal disc, so energy is not conserved
    case(4)
       tolmom = 1.e-14
       if (use_fourthorder) then
          ! the non-central J2 force is evaluated at the extrapolated positions,
          ! so the orbital and spin torques balance only to the order of the scheme
          tolang = 9.e-12
          tolen = 5.e-5
       else
          tolen = 3.e-3
       endif
    case(3)
       if (ind_timesteps) then
          tolang = 2.1e-6
       else
          tolang = 6.e-10
       endif
       tolen = 1.2e-2
    case(2)
       tolen = 1.2e-3
       if (gravity) tolen = 3.1e-3
       if (use_fourthorder) tolang = 3.e-11
    case default
       if (calc_gravitwaves .and. itest==1) then
          call checkvalbuf_end('grav. wave strain (x)',ncheckgw(1),nfailgw(1),errgw(1),tolgw)
          call checkvalbuf_end('grav. wave strain (+)',ncheckgw(2),nfailgw(2),errgw(2),tolgw)
          call update_test_scores(ntests,nfailgw(1:2),npass)
       endif
       if (use_fourthorder) then
          tolen = 1.e-13
       else
          tolen = 3.e-8
       endif
       if (gr) tolang = 2.e-6
    end select
    !
    !--check energy conservation
    !
    call checkval(angtot,angmomin,tolang,nfailed(1),'angular momentum')
    call checkval(totmom,totmomin,tolmom,nfailed(2),'linear momentum')
    call checkval(etotin+errmax,etotin,tolen,nfailed(3),'total energy')
    do i=1,3
       call update_test_scores(ntests,nfailed(i:i),npass)
    enddo

    ! reset iexternalforce
    iexternalforce = 0
 enddo binary_tests

end subroutine test_binary

!-----------------------------------------------------------------------
!+
!  Test that binary setup in GR using sink particles is OK.
!+
!-----------------------------------------------------------------------
subroutine test_sink_binary_gr(ntests,npass,string)
 use io,             only:master,iverbose
 use part,           only:init_part,npart,npartoftype,nptmass,xyzmh_ptmass,vxyz_ptmass,&
                          epot_sinksink,metrics_ptmass,metricderivs_ptmass,pxyzu_ptmass,&
                          fxyz_ptmass
 use timestep,       only:C_force,dtextforce
 use physcon,        only:solarm,pi
 use units,          only:set_units
 use setbinary,      only:set_binary
 use metric,         only:mass1
 use checksetup,     only:check_setup
 use testutils,      only:checkval,checkvalf,update_test_scores
 use ptmass,         only:get_accel_sink_sink
 use metric_tools,   only:init_metric
 use cons2prim,      only:prim2consall
 use extern_gr,      only:get_grforce_all
 use energies,       only:angtot,etot,totmom,compute_energies,epot
 use step_lf_global, only:step
 integer,          intent(inout) :: ntests,npass
 character(len=*), intent(in)    :: string
 real    :: fxyz_sinksink(4,2),dsdt_sinksink(3,2) ! we only use 2 sink particles in the tests here
 real    :: m1,m2,a,ecc,hacc1,hacc2,t,dt,tol_en
 real    :: dtsinksink,tol,omega,errmax,dis,dtext,dtnew
 real    :: angmomin,etotin,totmomin,dtorb,vphi
 integer :: ierr,nerr,nfailed(6),nwarn,nsteps,i,ntypes
 integer :: merge_ij(2),merge_n,norbits
 character(len=20) :: dumpfile
 !
 !--no gas particles
 !
 call init_part()
 !
 !--set quantities
 !
 npartoftype = 0
 npart   = 0
 nptmass = 0
 m1      = 1.e-6
 m2      = 1.e-6
 a       = 2.35 ! udist in GR is 1.48E+11. 5 Rsun in code units
 ecc     = 0.   ! eccentricity of binary orbit
 hacc1   = 0.75 ! 0.35 rsun in code units
 hacc2   = 0.75
 mass1   = 0.   ! set BH mass as 0. So the metric becomes Minkowski
 t       = 0.
 iverbose = 0
 C_force = 0.25
 tol     = epsilon(0.)
 omega   = sqrt((m1+m2)/a**3)
 vphi    = a*omega
 ! set sinks around each other
 call set_units(mass=1.e6*solarm,c=1.d0,G=1.d0)
 call set_binary(m1,m2,a,ecc,hacc1,hacc2,xyzmh_ptmass,vxyz_ptmass,nptmass,ierr,verbose=.false.)
 dis = norm2(xyzmh_ptmass(1:3,1) - xyzmh_ptmass(1:3,2))

 if (ierr /= 0) nerr = nerr + 1

 ! check the setup is ok
 nfailed = 0
 call check_setup(nerr,nwarn)
 call checkval(nerr,0,0,nfailed(1),'no errors during setting sink binary orbit')
 call update_test_scores(ntests,nfailed,npass)
 !
 !--initialise forces and test that the curvature contribution is 0. when mass1 is 0.
 !
 call init_metric(nptmass,xyzmh_ptmass,metrics_ptmass,metricderivs_ptmass)
 call prim2consall(nptmass,xyzmh_ptmass,metrics_ptmass,&
                   vxyz_ptmass,pxyzu_ptmass,use_sink=.true.)
 ! sinks in GR, provide external force due to metric to determine the sink total force
 call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_sinksink,epot_sinksink,&
                          dtsinksink,0,0.,merge_ij,merge_n,dsdt_sinksink)
 call get_grforce_all(nptmass,xyzmh_ptmass,metrics_ptmass,metricderivs_ptmass,&
                      vxyz_ptmass,fxyz_ptmass,dtextforce,use_sink=.true.)

 do i = 1, nptmass
    fxyz_ptmass(:,i) = fxyz_ptmass(:,i) + fxyz_sinksink(:,i)
 enddo

 ! Test the force calculated is same as sink-sink because there is no curvature.
 call checkval(fxyz_sinksink(1,1),fxyz_ptmass(1,1),tol,nfailed(1),'x force term for sink 1')
 call checkval(fxyz_sinksink(2,1),fxyz_ptmass(2,1),tol,nfailed(2),'y force term for sink 1')
 call checkval(fxyz_sinksink(3,1),fxyz_ptmass(3,1),tol,nfailed(3),'z force term for sink 1')
 call checkval(fxyz_sinksink(1,2),fxyz_ptmass(1,2),tol,nfailed(4),'x force term for sink 2')
 call checkval(fxyz_sinksink(2,2),fxyz_ptmass(2,2),tol,nfailed(5),'y force term for sink 2')
 call checkval(fxyz_sinksink(3,2),fxyz_ptmass(3,2),tol,nfailed(6),'z force term for sink 2')

 call update_test_scores(ntests,nfailed(1:3),npass)
 call update_test_scores(ntests,nfailed(4:6),npass)
 !
 !--check energy and angular momentum of the system
 !
 dtextforce =  min(C_force*dtsinksink,dtextforce)
 dt    = dtextforce
 call compute_energies(t)
 etotin   = etot
 totmomin = totmom
 angmomin = angtot

 call checkval(epot,-m1*m2/a,epsilon(0.),nfailed(1),'potential energy')
 call update_test_scores(ntests,nfailed,npass)
 !
 !--check initial angular momentum on the two sinks is correct
 !
 call checkval(angtot,m1*m2*sqrt(a/(m1 + m2)),1e6*epsilon(0.),nfailed(2),'angular momentum')
 call update_test_scores(ntests,nfailed,npass)
 !
 !--check initial total energy of the two sinks is correct (using Virial Theorem)
 !
 call checkval(etot,epot*0.5,epsilon(0.),nfailed(3),'total energy')
 call update_test_scores(ntests,nfailed,npass)
 !
 !--determine number of steps per orbit for information
 !
 dtorb = 2.*pi/omega
 norbits = 100
 nsteps = norbits*nint(dtorb/dt)
 errmax = 0.
 dumpfile='test_00000'
 ntypes = 2
 do i=1,nsteps
    t = t + dt
    dtext = dt
    call step(npart,npart,t,dt,dtext,dtnew)
    call compute_energies(t)
    errmax = max(errmax,abs(etot - etotin))
    dis = norm2(xyzmh_ptmass(1:3,1) - xyzmh_ptmass(1:3,2))
 enddo
 !
 !--check the radius of the orbit does not change
 !
 call checkval(dis,a,7.e-4,nfailed(1),'radius of orbit')
 call update_test_scores(ntests,nfailed,npass)
 !
 !--check energy, linear and angular momentum conservation
 !
 tol_en = 1.e-13
 call compute_energies(t)
 call checkval(angtot,angmomin,tol_en,nfailed(1),'angular momentum')
 call checkval(totmom,totmomin,tol_en,nfailed(2),'linear momentum')
 call checkval(etotin+errmax,etotin,tol_en,nfailed(3),'total energy')
 do i=1,3
    call update_test_scores(ntests,nfailed(i:i),npass)
 enddo

end subroutine test_sink_binary_gr
!-----------------------------------------------------------------------
!+
!  Test softening between sink particles. Run a binary orbit
!  and check conservation, also check the potential energy is correct
!+
!-----------------------------------------------------------------------
subroutine test_softening(ntests,npass)
 use io,         only:id,master,iverbose
 use physcon,    only:pi,solarm
 use testutils,  only:checkval,checkvalf,update_test_scores
 use ptmass,     only:get_accel_sink_sink,h_soft_sinksink, &
                      get_accel_sink_gas
 use part,       only:npart,npartoftype,epot_sinksink,&
                      nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,dsdt_ptmass,&
                      shortsinktree,fxyz_ptmass_tree,poten,pxyzu_ptmass,metrics_ptmass,metricderivs_ptmass
 use energies,   only:angtot,etot,totmom,compute_energies,epot
 use timestep,   only:dtmax,C_force
 use setbinary,  only:set_binary
 use units,      only:umass
 use mpiutils,   only:bcast_mpi,reduce_in_place_mpi
 use step_lf_global, only:init_step,step
 use kernel,         only:kernel_softening
 use dim,            only:use_sinktree,maxpsph,maxp,gr
 use cons2prim,      only:prim2consall
 use metric_tools,   only:init_metric
 integer, intent(inout) :: ntests,npass
 integer :: i,ierr,nfailed(4),nsteps,norbits,merge_ij(2),merge_n
 real :: m1,m2,a,ecc,hacc1,hacc2,t,dt,dtext,dtnew,dtsinksink
 real :: q,phisoft,fsoft,mu,v_c1,v_c2,r1,r2,omega1,omega2,omega
 real :: etotin,totmomin,angmomin,errmax,pos_fac,vel_fac

 if (id==master) write(*,"(/,a)") '--> testing softening in sink particle binary'
 nptmass = 0
 npart = 0
 npartoftype = 0
 ! units are necessary so that the test works in both GR and Newtonian
 call set_units_for_tests(pos_fac,vel_fac)
 m1    = 1.*solarm/umass
 m2    = 1.*solarm/umass
 a     = 1.*pos_fac
 ecc   = 0.
 hacc1 = 0.
 hacc2 = 0.
 t     = 0.
 if (use_sinktree) then
    shortsinktree = 1
    fxyz_ptmass_tree = 0.
    poten(maxpsph+1:maxp) = 0.
 endif

 h_soft_sinksink = 0.8*a

 call set_binary(m1,m2,a,ecc,hacc1,hacc2,xyzmh_ptmass,vxyz_ptmass,nptmass,ierr,verbose=.false.)

 q   = a/h_soft_sinksink
 call kernel_softening(q*q,q,phisoft,fsoft)

 ! Test energy and momentum conservation
 mu = (m1*m2)/(m1+m2)
 r1 = sqrt(xyzmh_ptmass(1,1)**2+xyzmh_ptmass(2,1)**2+xyzmh_ptmass(3,1)**2)
 r2 = sqrt(xyzmh_ptmass(1,2)**2+xyzmh_ptmass(2,2)**2+xyzmh_ptmass(3,2)**2)
 omega1 = sqrt(m2*fsoft/(r1*h_soft_sinksink**2))
 omega2 = sqrt(m1*fsoft/(r2*h_soft_sinksink**2))
 v_c1 = omega1*r1
 v_c2 = omega2*r2
 vxyz_ptmass(1,1) = 0.
 vxyz_ptmass(2,1) = v_c1
 vxyz_ptmass(3,1) = 0.
 vxyz_ptmass(1,2) = 0.
 vxyz_ptmass(2,2) = -v_c2
 vxyz_ptmass(3,2) = 0.

 if (gr) then
    call init_metric(nptmass,xyzmh_ptmass,metrics_ptmass,metricderivs_ptmass)
    call prim2consall(nptmass,xyzmh_ptmass,metrics_ptmass,&
                     vxyz_ptmass,pxyzu_ptmass,use_sink=.true.)
 endif

 call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,epot_sinksink,&
                          dtsinksink,0,0.,merge_ij,merge_n,dsdt_ptmass)
 call compute_energies(t)
 etotin   = etot
 totmomin = totmom
 angmomin = angtot

 call checkval(epot,m1*m2*(phisoft)/h_soft_sinksink,1.e-15,nfailed(1),'potential energy')
 call update_test_scores(ntests,nfailed(1:1),npass)

 C_force = 0.25
 dt      = 0.3*C_force*dtsinksink
 !if (id==master) print*,' dt for sinks = ',dt
 dtmax   = dt
 omega   = omega1
 nsteps  = int(2.*pi/omega/dt) + 1
 norbits = 10
 if (id==master) print*,' nsteps per orbit = ',nsteps,' norbits = ',norbits
 nsteps = nsteps*norbits
 errmax = 0.
 iverbose = 0
 call init_step(npart,t,dtmax)
 do i=1,nsteps
    t = t + dt
    dtext = dt
    if (id==master .and. iverbose > 2) write(*,*) ' t = ',t,' dt = ',dt
    call step(npart,npart,t,dt,dtext,dtnew)
!    write(1,'(10(es10.3,1x))') xyzmh_ptmass(:,1)
!    write(1,'(10(es10.3,1x))') xyzmh_ptmass(:,2)
    call compute_energies(t)
    errmax = max(errmax,abs(etot - etotin))
 enddo
 call compute_energies(t)
 nfailed(:) = 0
 call checkval(angtot,angmomin,2.5e-14,nfailed(1),'angular momentum')
 call checkval(totmom,totmomin,tiny(0.),nfailed(2),'linear momentum')
 call checkval(etotin+errmax,etotin,2.e-9,nfailed(3),'total energy')
!  call checkval(      ,r_max,1.e-10,nfailed(4),'radius')

 call update_test_scores(ntests,nfailed(1:4),npass)

 ! Reset sink softening
 h_soft_sinksink = 0.0

end subroutine test_softening

!-----------------------------------------------------------------------
!+
!  Test Chinese Coin problem from Chin & Chen (2005)
!+
!-----------------------------------------------------------------------
subroutine test_chinese_coin(ntests,npass,string)
 use io,             only:id,master,iverbose
 use part,           only:xyzmh_ptmass,vxyz_ptmass,ihacc,nptmass,npart,npartoftype,fxyz_ptmass,dsdt_ptmass,&
                          shortsinktree,fxyz_ptmass_tree
 use dim,            only:use_sinktree,gr
 use extern_binary,  only:mass1,mass2
 use options,        only:iexternalforce
 use externalforces, only:iext_binary,update_externalforce
 use physcon,        only:pi
 use step_lf_global, only:step,init_step
 use ptmass,         only:use_fourthorder,get_accel_sink_sink
 integer,          intent(inout) :: ntests,npass
 character(len=*), intent(in)    :: string
 character(len=10) :: tag
 integer :: nfailed(3),merge_ij(1),merge_n,norbit
 real :: t,dtorb,dtnew,dtext,tmax,epot_sinksink,y0,v0
 real :: tol_per_orbit_y,tol_per_orbit_v

 if (gr) return
 if (id==master) write(*,"(/,a)") '--> testing Chinese coin problem'//trim(string)//' (coin)'

 ! no gas
 npart = 0
 npartoftype = 0
 if (use_sinktree) then
    shortsinktree = 1
    fxyz_ptmass_tree = 0.
 endif

 ! add  a single sink particle
 y0 = 0.0580752367; v0 = 0.489765446
 nptmass = 1
 xyzmh_ptmass = 0.
 xyzmh_ptmass(2,1) = y0
 xyzmh_ptmass(4,1) = 1.0
 xyzmh_ptmass(ihacc,1) = 0.1
 vxyz_ptmass = 0.
 vxyz_ptmass(1,1) = v0

 ! external binary
 iexternalforce = iext_binary
 mass1 = 0.5
 mass2 = mass1
 dtorb = 9.*pi
 tmax = 3.*dtorb

 t = 0.
 dtext = 1.e-15
 iverbose = 1
 call update_externalforce(iexternalforce,t,0.)
 call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,epot_sinksink,&
                          dtext,iexternalforce,t,merge_ij,merge_n,dsdt_ptmass)

 dtext = 1.e-15 ! take small first step
 norbit = 0
 nfailed(:) = 0
 tol_per_orbit_y = 2.5e-2
 tol_per_orbit_v = 1.15e-2
 if (use_fourthorder) then
    tol_per_orbit_y = 1.1e-3
    tol_per_orbit_v = 3.35e-4
 endif
 call init_step(npart,t,dtorb)
 do while (t < tmax)
    ! do a whole orbit but with the substepping handling how many steps per orbit
    call step(npart,npart,t,dtorb,dtext,dtnew)
    t = t + dtorb
    norbit = norbit + 1
    write(tag,"(a,i1,a)") '(orbit ',norbit,')'
    call checkval(xyzmh_ptmass(2,1),y0,norbit*tol_per_orbit_y,nfailed(1),'y pos of sink '//trim(tag))
    call checkval(vxyz_ptmass(1,1),v0,norbit*tol_per_orbit_v,nfailed(2),'x vel of sink '//trim(tag))
 enddo

 call update_test_scores(ntests,nfailed(1:2),npass)
 iverbose = 0  ! reset verbosity
 iexternalforce = 0

end subroutine test_chinese_coin

!-----------------------------------------------------------------------
!+
!  Test accretion of gas particles onto sink particles
!+
!-----------------------------------------------------------------------
subroutine test_accretion(ntests,npass,itest)
 use io,           only:id,master
 use part,         only:nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,massoftype, &
                        npart,npartoftype,xyzh,vxyzu,fxyzu,igas,ihacc,&
                        isdead_or_accreted,set_particle_type,ndptmass,hfact,&
                        metrics_ptmass,metricderivs_ptmass,pxyzu_ptmass,gr,&
                        metrics,metricderivs,pxyzu,apr_level,rho,eos_vars,&
                        igasP,ics,igamma,itemp,init_rho_from_h
 use ptmass,       only:ptmass_accrete,update_ptmass
 use ptmass_tree,  only:build_ptmass_tree,ptmasskdtree,get_ptmass_neigh
 use neighkdtree,  only:listneigh
 use energies,     only:compute_energies,angtot,etot,totmom
 use mpiutils,     only:bcast_mpi,reduce_in_place_mpi,reduceall_mpi
 use testutils,    only:checkval,update_test_scores
 use kernel,       only:hfact_default
 use eos,          only:polyk,gamma,ieos,init_eos,equationofstate
 use dim,          only:maxvxyzu
 use setdisc,      only:set_disc
 use metric_tools, only:init_metric
 use apr,          only:use_apr,init_apr,sync_aprmassoftype
 integer, intent(inout) :: ntests,npass
 integer, intent(in)    :: itest
 integer :: i,j,nfailed(11),np_disc,nneigh,ierr
 real :: xyz(3)
 real :: tempi,ponrhoi,spsoundi
 integer(kind=8) :: naccreted
 integer(kind=1) :: ibin_wakei
 character(len=20) :: string
 logical :: accreted
 real :: t,rsearch
 real :: dptmass(ndptmass,1)
 real :: dptmass_thread(ndptmass,1)
 real :: angmomin,etotin,totmomin,pos_fac,vel_fac,acc_fac

 xyzmh_ptmass(:,:) = 0.
 vxyz_ptmass(:,:)  = 0.

 rsearch = 0.

 string = 'of two particles'
 if (itest==2) string = 'of a whole disc'
 if (itest==3) string = 'using fast acc '
 if (id==master) write(*,"(/,a)") '--> testing accretion '//trim(string)//' onto sink particles'
 nptmass = 1
 ieos = 2
 gamma = 5./3.

 call set_units_for_tests(pos_fac,vel_fac,acc_fac)
 !--setup 1 point mass at (1,1,1)
 xyzmh_ptmass(1:3,1)   = 1.*pos_fac
 xyzmh_ptmass(4,1)     = 10. ! mass of sink
 xyzmh_ptmass(ihacc,1) = 20.*pos_fac ! accretion radius
 vxyz_ptmass(1:3,1)    = -40.*vel_fac
 fxyz_ptmass(1:3,1)    = 40.*acc_fac
 hfact = hfact_default

 if (itest==1) then
    !--setup 2 SPH particles at (5,5,5)
    if (id==master) then
       call set_particle_type(1,igas)
       call set_particle_type(2,igas)
       npartoftype(igas) = 2
       npart        = 2
       xyzh(1:3,1:2)  = 5.*pos_fac
       xyzh(4,1:2)    = 0.01
       vxyzu(1:3,1) = [40.*vel_fac,40.*vel_fac,-10.*vel_fac]
       vxyzu(1:3,2) = [120.*vel_fac,120.*vel_fac,-30.*vel_fac]
       fxyzu(1:3,1:2) = 20.*acc_fac
       massoftype(1)  = 5.
    else
       npartoftype(igas) = 0
       npart        = 0
    endif
 else
    ! eat a large portion of a disc
    np_disc = 1000
    call set_disc(id,master,nparttot=np_disc,npart=npart,rmin=1.,rmax=2.*xyzmh_ptmass(ihacc,1),p_index=1.0,q_index=0.75,&
                  HoverR=0.1,disc_mass=0.5*xyzmh_ptmass(4,1),star_mass=xyzmh_ptmass(4,1),gamma=1.,&
                  particle_type=igas,particle_mass=massoftype(igas),hfact=hfact,xyzh=xyzh,vxyzu=vxyzu,&
                  polyk=polyk,verbose=.false.)
    npartoftype(igas) = npart
 endif

 if (gr) then
    call init_metric(nptmass,xyzmh_ptmass,metrics_ptmass,metricderivs_ptmass)
    call init_metric(npart,xyzh,metrics,metricderivs)
    ! for GR we actually want to set the specific momenta, not the velocities
    pxyzu(:,1:npart) = vxyzu(:,1:npart)
    pxyzu_ptmass(1:3,1:nptmass) = vxyz_ptmass(1:3,1:nptmass)
 endif

 if (itest==3) then
    call build_ptmass_tree(xyzmh_ptmass,nptmass,ptmasskdtree)
    rsearch = maxval(xyzmh_ptmass(ihacc,1:nptmass))
 endif

 !--perform a test of the accretion of the SPH particle by the point mass
 nfailed(:)  = 0
 !--check energies before accretion event
 t=0.
 if (use_apr) then
    call init_apr(apr_level,ierr)
    call sync_aprmassoftype()
 endif
 ! initialise rho and EOS variables needed by compute_energies
 call init_eos(ieos,ierr)
 call init_rho_from_h()
 do i=1,npart
    if (xyzh(4,i) > 0.) then
       if (maxvxyzu >= 4) vxyzu(4,i) = polyk
       call equationofstate(ieos,ponrhoi,spsoundi,rho(i),xyzh(1,i),xyzh(2,i),xyzh(3,i),tempi,vxyzu(4,i))
       eos_vars(igasP,i)   = ponrhoi*rho(i)
       eos_vars(ics,i)     = spsoundi
       eos_vars(igamma,i)  = gamma
       eos_vars(itemp,i)   = tempi
    endif
 enddo
 call compute_energies(t)
 etotin   = etot
 totmomin = totmom
 angmomin = angtot
 ibin_wakei = 0
 naccreted  = 0
 dptmass(:,1:nptmass) = 0.
 !$omp parallel default(none) &
 !$omp shared(npart,nptmass,xyzh,itest,ptmasskdtree,pxyzu,fxyzu,massoftype) &
 !$omp shared(xyzmh_ptmass,pxyzu_ptmass,vxyzu,vxyz_ptmass,dptmass,t,ibin_wakei) &
 !$omp private(i,j,accreted,nneigh,xyz) &
 !$omp firstprivate(dptmass_thread,rsearch) &
 !$omp reduction(+:naccreted)
 dptmass_thread(:,1:nptmass) = 0.
 !$omp do
 do i=1,npart
    if (.not.isdead_or_accreted(xyzh(4,i))) then
       if (itest==3) then
          rsearch = max(rsearch,xyzh(4,i))
          xyz = [xyzh(1,i),xyzh(2,i),xyzh(3,i)]
          call get_ptmass_neigh(ptmasskdtree,xyz,rsearch,listneigh,nneigh)
       else
          listneigh(1:nptmass) = (/ (j, j=1,nptmass) /)
          nneigh = nptmass
       endif
       if (gr) then
          call ptmass_accrete(1,nptmass,xyzh(1,i),xyzh(2,i),xyzh(3,i),xyzh(4,i),&
                                 pxyzu(1,i),pxyzu(2,i),pxyzu(3,i),fxyzu(1,i),fxyzu(2,i),fxyzu(3,i), &
                                 igas,massoftype(igas),xyzmh_ptmass,pxyzu_ptmass, &
                                 accreted,dptmass_thread,t,1.0,ibin_wakei,ibin_wakei,&
                                 listneigh=listneigh,nneigh=nneigh)
       else
          call ptmass_accrete(1,nptmass,xyzh(1,i),xyzh(2,i),xyzh(3,i),xyzh(4,i),&
                                 vxyzu(1,i),vxyzu(2,i),vxyzu(3,i),fxyzu(1,i),fxyzu(2,i),fxyzu(3,i), &
                                 igas,massoftype(igas),xyzmh_ptmass,vxyz_ptmass, &
                                 accreted,dptmass_thread,t,1.0,ibin_wakei,ibin_wakei,&
                                 listneigh=listneigh,nneigh=nneigh)
       endif
       if (accreted) naccreted = naccreted + 1
    endif
 enddo
 !$omp enddo
 !$omp critical(dptmassadd)
 dptmass(:,1:nptmass) = dptmass(:,1:nptmass) + dptmass_thread(:,1:nptmass)
 !$omp end critical(dptmassadd)
 !$omp end parallel

 call reduce_in_place_mpi('+',dptmass(:,1:nptmass))
 naccreted = reduceall_mpi('+',naccreted)

 if (naccreted > 0) accreted = .true.

 if (gr) then
    if (id==master) call update_ptmass(dptmass,xyzmh_ptmass,pxyzu_ptmass,fxyz_ptmass,nptmass)
 else
    if (id==master) call update_ptmass(dptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,nptmass)
 endif

 call bcast_mpi(xyzmh_ptmass(:,1:nptmass))
 call bcast_mpi(vxyz_ptmass(:,1:nptmass))
 if (gr) call bcast_mpi(pxyzu_ptmass(:,1:nptmass))
 call bcast_mpi(fxyz_ptmass(:,1:nptmass))

 call checkval(accreted,.true.,nfailed(1),'accretion flag')

 if (itest==1) then
    call bcast_mpi(xyzh(4,1:2))
    !--check that h has been changed to indicate particle has been accreted
    call checkval(isdead_or_accreted(xyzh(4,1)),.true.,nfailed(2),'isdead_or_accreted flag(1)')
    call checkval(isdead_or_accreted(xyzh(4,2)),.true.,nfailed(2),'isdead_or_accreted flag(2)')
    call checkval(xyzmh_ptmass(1,1),3.*pos_fac,tiny(0.),nfailed(3),'x(ptmass) after accretion')
    call checkval(xyzmh_ptmass(2,1),3.*pos_fac,tiny(0.),nfailed(4),'y(ptmass) after accretion')
    call checkval(xyzmh_ptmass(3,1),3.*pos_fac,tiny(0.),nfailed(5),'z(ptmass) after accretion')
    if (gr) then
       call checkval(pxyzu_ptmass(1,1),20.*vel_fac,epsilon(0.),nfailed(6),'px(ptmass) after accretion')
       call checkval(pxyzu_ptmass(2,1),20.*vel_fac,epsilon(0.),nfailed(7),'py(ptmass) after accretion')
       call checkval(pxyzu_ptmass(3,1),-30.*vel_fac,epsilon(0.),nfailed(8),'pz(ptmass) after accretion')
    else
       call checkval(vxyz_ptmass(1,1),20.*vel_fac,tiny(0.),nfailed(6),'vx(ptmass) after accretion')
       call checkval(vxyz_ptmass(2,1),20.*vel_fac,tiny(0.),nfailed(7),'vy(ptmass) after accretion')
       call checkval(vxyz_ptmass(3,1),-30.*vel_fac,tiny(0.),nfailed(8),'vz(ptmass) after accretion')
    endif
    call checkval(fxyz_ptmass(1,1),30.*acc_fac,epsilon(0.),nfailed(9), 'fx(ptmass) after accretion')
    call checkval(fxyz_ptmass(2,1),30.*acc_fac,epsilon(0.),nfailed(10),'fy(ptmass) after accretion')
    call checkval(fxyz_ptmass(3,1),30.*acc_fac,epsilon(0.),nfailed(11),'fz(ptmass) after accretion')

    call update_test_scores(ntests,nfailed(1:2),npass)
    call update_test_scores(ntests,nfailed(3:5),npass)
    call update_test_scores(ntests,nfailed(6:8),npass)
    call update_test_scores(ntests,nfailed(9:11),npass)
 endif

 !--compute conserved quantities after accretion event
 nfailed(:) = 0
 call compute_energies(t)
 call checkval(angtot,angmomin,1.e-14,nfailed(3),'angular momentum')
 call checkval(totmom,totmomin,2.*epsilon(0.),nfailed(2),'linear momentum')
 !call checkval(etot,etotin,1.e-6,'total energy',nfailed(1))
 call update_test_scores(ntests,nfailed(3:3),npass)
 call update_test_scores(ntests,nfailed(2:2),npass)
 call update_test_scores(ntests,nfailed(1:1),npass)

end subroutine test_accretion

!-----------------------------------------------------------------------
!+
!  Test the neighbour search in the tree of sink particles used
!  for accretion when nptmass > nfastacc, against a direct search
!+
!-----------------------------------------------------------------------
subroutine test_ptmass_neigh(ntests,npass)
 use io,          only:id,master
 use part,        only:nptmass,xyzmh_ptmass,ihacc
 use ptmass_tree, only:build_ptmass_tree,ptmasskdtree,get_ptmass_neigh,nfastacc
 use neighkdtree, only:listneigh
 use dim,         only:maxptmass
 use testutils,   only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer, parameter :: nquery = 1000
 real,    parameter :: g = 1.2207440846057595 ! generates the R3 quasi-random sequence
 real,    parameter :: a(3) = (/1./g,1./g**2,1./g**3/)
 integer :: i,j,nneigh,nmissed,nstars,nfailed(2)
 real    :: xyz(3),rsearch

 if (id==master) write(*,"(/,a)") '--> testing neighbour search in the tree of sink particles'
 !--sinks and search positions from a quasi-random sequence, without using
 !  the state of the random number generator that other tests rely on
 nptmass = min(2*nfastacc,maxptmass)
 xyzmh_ptmass(:,1:nptmass) = 0.
 do i=1,nptmass
    xyzmh_ptmass(1:3,i) = mod(0.5 + i*a,1.) - 0.5
    xyzmh_ptmass(4,i)   = 1.
 enddo
 call build_ptmass_tree(xyzmh_ptmass,nptmass,ptmasskdtree)

 rsearch = 0.1
 nmissed = 0
 do j=1,nquery
    xyz = mod(0.123 + j*a,1.) - 0.5
    call get_ptmass_neigh(ptmasskdtree,xyz,rsearch,listneigh,nneigh)
    do i=1,nptmass
       if (sum((xyzmh_ptmass(1:3,i) - xyz)**2) < rsearch**2) then
          if (.not.any(listneigh(1:nneigh)==i)) nmissed = nmissed + 1
       endif
    enddo
 enddo
 nfailed = 0
 call checkval(nmissed,0,0,nfailed(1),'sinks missed by the tree search')
 call update_test_scores(ntests,nfailed(1:1),npass)

 !--every other sink is a star (small hacc), left out of the tree with hacc_min
 do i=1,nptmass
    xyzmh_ptmass(ihacc,i) = merge(1.,1.e-3,mod(i,2)==0)
 enddo
 call build_ptmass_tree(xyzmh_ptmass,nptmass,ptmasskdtree,hacc_min=0.5)
 nmissed = 0
 nstars  = 0
 do j=1,nquery
    xyz = mod(0.123 + j*a,1.) - 0.5
    call get_ptmass_neigh(ptmasskdtree,xyz,rsearch,listneigh,nneigh)
    nstars = nstars + count(xyzmh_ptmass(ihacc,listneigh(1:nneigh)) < 0.5)
    do i=2,nptmass,2
       if (sum((xyzmh_ptmass(1:3,i) - xyz)**2) < rsearch**2) then
          if (.not.any(listneigh(1:nneigh)==i)) nmissed = nmissed + 1
       endif
    enddo
 enddo
 nfailed = 0
 call checkval(nmissed,0,0,nfailed(1),'cores missed by the tree search')
 call checkval(nstars,0,0,nfailed(2),'stars found by the tree search')
 call update_test_scores(ntests,nfailed,npass)
 xyzmh_ptmass(:,1:nptmass) = 0.
 nptmass = 0

end subroutine test_ptmass_neigh

!-----------------------------------------------------------------------
!+
!  Test that the accretion through the tree of sink particles gives the
!  same result as the direct loop over the sinks: same sink accreting
!  (including when two sinks qualify) and same particles woken
!+
!-----------------------------------------------------------------------
subroutine test_fast_accretion(ntests,npass)
 use io,          only:id,master
 use dim,         only:maxptmass
 use part,        only:nptmass,xyzmh_ptmass,vxyz_ptmass,ihacc,ndptmass
 use ptmass,      only:ptmass_accrete,icreate_sinks
 use ptmass_tree, only:build_ptmass_tree,ptmasskdtree,get_ptmass_neigh,nfastacc
 use kernel,      only:radkern
 use testutils,   only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer, parameter :: ngas = 2000
 integer(kind=1), parameter :: nbinmax = 5
 real,    parameter :: g = 1.2207440846057595 ! generates the R3 quasi-random sequence
 real,    parameter :: a(3) = (/1./g,1./g**2,1./g**3/)
 real,    parameter :: hacc = 0.05, facc = 0.8
 integer :: i,j,npair,nneigh,nfaild,nfailf,ndiff(3),nfailed(3),icreate_sinks_old
 integer, allocatable :: listsink(:)
 integer(kind=1) :: ibin_waked,ibin_wakef
 real    :: xyz(3),hi,hid,hif
 real, allocatable :: dptmassd(:,:),dptmassf(:,:)
 logical :: accd,accf

 if (id==master) write(*,"(/,a)") '--> testing accretion through the tree of sink particles against the direct loop'
 icreate_sinks_old = icreate_sinks
 icreate_sinks = 1
 !--sinks in pairs (i,i+npair) whose accretion radii overlap, bound gas at rest
 npair   = min(nfastacc,maxptmass/2)
 nptmass = 2*npair
 xyzmh_ptmass(:,1:nptmass) = 0.
 vxyz_ptmass(:,1:nptmass)  = 0.
 do i=1,npair
    xyzmh_ptmass(1:3,i)       = mod(0.5 + i*a,1.) - 0.5
    xyzmh_ptmass(1:3,i+npair) = xyzmh_ptmass(1:3,i) + 0.5*hacc
 enddo
 xyzmh_ptmass(4,1:nptmass)     = 1.e-3
 xyzmh_ptmass(ihacc,1:nptmass) = hacc
 call build_ptmass_tree(xyzmh_ptmass,nptmass,ptmasskdtree)
 allocate(listsink(nptmass),dptmassd(ndptmass,nptmass),dptmassf(ndptmass,nptmass))

 ndiff = 0
 do j=1,ngas+npair
    if (j <= npair) then
       !--between the two sinks of a pair: both accrete it unconditionally
       xyz = 0.5*(xyzmh_ptmass(1:3,j) + xyzmh_ptmass(1:3,j+npair))
    else
       xyz = mod(0.123 + j*a,1.) - 0.5
    endif
    hi  = hacc*(0.1 + mod(j*0.6180339887,1.)) ! from 0.1 to 1.1 hacc
    !--direct loop over the sinks
    hid = hi
    ibin_waked = 0
    dptmassd(:,1:nptmass) = 0.
    call ptmass_accrete(1,nptmass,xyz(1),xyz(2),xyz(3),hid,0.,0.,0.,0.,0.,0.,1,1.e-8, &
                        xyzmh_ptmass,vxyz_ptmass,accd,dptmassd,0.,facc,nbinmax,ibin_waked,nfaild)
    !--sinks from the tree, with the search radius used in accretion
    hif = hi
    ibin_wakef = 0
    dptmassf(:,1:nptmass) = 0.
    call get_ptmass_neigh(ptmasskdtree,xyz,max(hacc,radkern*hi),listsink,nneigh)
    call ptmass_accrete(1,nptmass,xyz(1),xyz(2),xyz(3),hif,0.,0.,0.,0.,0.,0.,1,1.e-8, &
                        xyzmh_ptmass,vxyz_ptmass,accf,dptmassf,0.,facc,nbinmax,ibin_wakef,nfailf,&
                        listsink,nneigh)
    if (accd .neqv. accf) ndiff(1) = ndiff(1) + 1
    if (any(dptmassd(:,1:nptmass) /= dptmassf(:,1:nptmass))) ndiff(2) = ndiff(2) + 1
    if (ibin_waked /= ibin_wakef) ndiff(3) = ndiff(3) + 1
 enddo
 nfailed = 0
 call checkval(ndiff(1),0,0,nfailed(1),'same particles accreted')
 call checkval(ndiff(2),0,0,nfailed(2),'same sinks accreting')
 call checkval(ndiff(3),0,0,nfailed(3),'same particles woken')
 call update_test_scores(ntests,nfailed,npass)

 deallocate(listsink,dptmassd,dptmassf)
 xyzmh_ptmass(:,1:nptmass) = 0.
 nptmass = 0
 icreate_sinks = icreate_sinks_old

end subroutine test_fast_accretion

!-----------------------------------------------------------------------
!+
!  Test sink particle creation
!+
!-----------------------------------------------------------------------
subroutine test_createsink(ntests,npass)
 use dim,          only:gravity,maxp,maxphase,gr
 use boundary,     only:set_boundary
 use deriv,        only:get_derivs_global
 use eos,          only:ieos,polyk,gamma
 use kdtree,       only:tree_accuracy
 use io,           only:id,master,iverbose
 use part,         only:init_part,npart,npartoftype,igas,xyzh,massoftype,hfact,rho,&
                        iphase,isetphase,fext,divcurlv,vxyzu,fxyzu,poten, &
                        nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,ndptmass, &
                        dptmass,fxyz_ptmass_sinksink,pxyzu_ptmass,metrics_ptmass
 use ptmass,       only:ptmass_accrete,update_ptmass,icreate_sinks,&
                        ptmass_create,finish_ptmass,ipart_rhomax,h_acc,rho_crit,rho_crit_cgs, &
                        ptmass_create_stars,tmax_acc,tseeds,ipart_createseeds,ipart_createstars,&
                        ptmass_create_seeds,get_accel_sink_sink,n_max
 use energies,     only:compute_energies,angtot,etot,totmom
 use mpiutils,     only:bcast_mpi,reduce_in_place_mpi,reduceloc_mpi,reduceall_mpi
 use spherical,    only:set_sphere
 use stretchmap,   only:rho_func
 use units,        only:umass
 use physcon,      only:solarm
 use setup_params, only:npart_total
 use metric_tools, only:init_metric
 integer, intent(inout) :: ntests,npass
 integer :: i,j,itest,itestp,nfailed(6),imin(1)
 integer :: id_rhomax,ipart_rhomax_global
 real :: psep,totmass,r2min,r2,t,coremass,starsmass,rad
 real :: etotin,angmomin,totmomin,rhomax,rhomax_test
 real :: ke,pe,pei,d2,d1,rmax,ri(3)
 real :: pos_fac,vel_fac
 logical :: rtest,stest
 procedure(rho_func), pointer :: density_func

 density_func => gaussianr
 t        = 0.
 iverbose = 1
 rho_crit = rho_crit_cgs
 if (gr) then
    ieos  = 2
    gamma = 1.01
 else
    ieos = 1
 endif
 polyk = 0.

 do itest=1,3
    select case(itest)
    case(3)
       if (id==master) write(*,"(/,a)") '--> testing sink particle creation (cores and stars prescription)'
    case(2)
       if (id==master) write(*,"(/,a)") '--> testing sink particle creation (sin)'
    case default
       if (id==master) write(*,"(/,a)") '--> testing sink particle creation (uniform density)'
    end select
    !
    ! initialise arrays to zero
    !
    call init_part()
    call set_units_for_tests(pos_fac,vel_fac)
    if (gr) pos_fac = 1e4*pos_fac ! to avoid too small a density for GR
    gaussian_pos_fac = pos_fac

    vxyzu(:,:) = 0.
    fxyzu(:,:) = 0.
    fext(:,:)  = 0.
    xyzmh_ptmass(:,:) = 0.
    vxyz_ptmass(:,:) = 0.
    if (gr) then
       call init_metric(nptmass,xyzmh_ptmass,metrics_ptmass)
       pxyzu_ptmass(:,:) = 0.
    endif

    !
    ! set a boundary that is larger than the sphere size, so test still works with periodic boundaries
    !
    call set_boundary(-1.*pos_fac,1.*pos_fac,-1.*pos_fac,1.*pos_fac,-1.*pos_fac,1.*pos_fac)
    !
    ! set up gas particles in a uniform sphere with radius R=0.2
    !
    psep = 0.05*pos_fac ! required as a variable since this may change under conditions not requested here
    npart_total = 0
    rad = 0.2*pos_fac
    if (id == master) then
       if (itest==2) then
          ! use random so particle with maximum density is unique
          call set_sphere('cubic',id,master,0.,rad,psep,hfact,npartoftype(igas),xyzh,nptot=npart_total,rhofunc=density_func)
       else
          call set_sphere('cubic',id,master,0.,rad,psep,hfact,npartoftype(igas),xyzh,nptot=npart_total)
       endif
    else
       npartoftype(igas) = 0
    endif
    totmass = 1.0*solarm/umass
    massoftype(igas) = totmass/real(reduceall_mpi('+',npart_total))  ! reduceall because only setup particles on master thread
    npart = npartoftype(igas)

    if (maxphase==maxp) iphase(1:npart) = isetphase(igas,iactive=.true.)
    !
    ! set up tree for neighbour finding
    ! and make sure that gravitational potential energy has been computed
    !
    tree_accuracy = 0.
    if (itest==3) then
       icreate_sinks = 2
       tmax_acc = 0.
       tseeds = 0.
       ipart_createseeds = 1
       ipart_createstars = 1
    else
       icreate_sinks = 1
    endif

    call get_derivs_global()
    !
    ! calculate itest after calling derivs because particles will
    ! rebalance across tasks
    !
    r2min = huge(r2min)
    itestp = npart
    do i=1,npart
       r2 = dot_product(xyzh(1:3,i),xyzh(1:3,i))
       if (r2 < r2min) then
          itestp = i
          r2min = r2
       endif
    enddo

    !
    ! check that particle being tested is at the maximum density
    !
    if (itest==2 .and. gravity) then
       imin = minloc(xyzh(4,1:npart))
       itestp = imin(1)
       rhomax_test = rho(itestp)
       !
       ! only check on the thread that has rhomax
       !
       ipart_rhomax_global = ipart_rhomax
       call reduceloc_mpi('max',ipart_rhomax_global,id_rhomax)
       if (id == id_rhomax) then
          rhomax = rho(ipart_rhomax)
          call checkval(rhomax,rhomax_test,1.e-15,nfailed(1),'rhomax',thread_id=id)
       else
          itestp = -1 ! set itest = -1 on other threads
          call checkval(ipart_rhomax,-1,0,nfailed(1),'ipart_rhomax',thread_id=id)
       endif
       call update_test_scores(ntests,nfailed(1:1),npass)
    endif
    !
    ! check energies before insertion of sink
    !
    call compute_energies(t)
    etotin   = etot
    totmomin = totmom
    angmomin = angtot
    !
    ! now create point mass by accreting these particles
    !
    h_acc = 0.15*pos_fac

    !
    ! if gravity is not enabled, then need to choose a particle to create ptmass from
    !
    if (.not. gravity) then
       ipart_rhomax_global = itestp
       call reduceloc_mpi('max',ipart_rhomax_global,id_rhomax)
    endif
    call ptmass_create(nptmass,npart,itestp,xyzh,vxyzu,fxyzu,fext,divcurlv,poten,&
                       massoftype,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_sinksink,dptmass,0.)
    if (itest==3) then
       coremass = 0.
       starsmass = 0.
       ke = 0.
       pe = 0.
       rmax = epsilon(rmax)
       coremass = xyzmh_ptmass(4,1)
       ri(3)    = xyzmh_ptmass(3,1)
       ri(2)    = xyzmh_ptmass(2,1)
       ri(1)    = xyzmh_ptmass(1,1)
       call ptmass_create_seeds(nptmass,ipart_createseeds,xyzmh_ptmass,0.)
       call ptmass_create_stars(nptmass,ipart_createstars,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass, &
                                fxyz_ptmass_sinksink,0.)
       do i=1,nptmass
          pei = 0.
          do j=1,nptmass
             if (j/=i) then
                d2 = (xyzmh_ptmass(1,i)-xyzmh_ptmass(1,j))**2+&
                     (xyzmh_ptmass(2,i)-xyzmh_ptmass(2,j))**2+&
                     (xyzmh_ptmass(3,i)-xyzmh_ptmass(3,j))**2
                d1 = 1./sqrt(d2)
                pei = pei + xyzmh_ptmass(4,j)*d1
             endif
          enddo
          pe = pe + 0.5*pei*xyzmh_ptmass(4,i)
          starsmass = starsmass + xyzmh_ptmass(4,i)
          ke  = ke + 0.5*xyzmh_ptmass(4,i)*(vxyz_ptmass(1,i)**2 + vxyz_ptmass(2,i)**2 + vxyz_ptmass(3,i)**2)
          rmax = max(sqrt((xyzmh_ptmass(1,i)-ri(1))**2+(xyzmh_ptmass(2,i)-ri(2))**2+(xyzmh_ptmass(3,i)-ri(3))**2),rmax)
       enddo
    endif
    !
    ! check that creation succeeded
    !
    nfailed(:) = 0
    if (itest == 3) then
       rtest = rmax < h_acc
       stest = nptmass <= n_max
       call checkval(stest,.true.,nfailed(1),'nptmass < nseeds max')
       call checkval(starsmass-coremass,0.,6e-17,nfailed(4),'Mass conservation')
       call checkval(ke/pe,0.5,6.e-16,nfailed(5),'Virialised system')
       call checkval(rtest,.true.,nfailed(6),'rmax < h_acc')
    else
       call checkval(nptmass,1,0,nfailed(1),'nptmass=1')
    endif
    call update_test_scores(ntests,nfailed,npass)
    !
    ! check that linear and angular momentum and energy is conserved
    !
    nfailed(:) = 0
    call compute_energies(t)
    if (itest /= 3) call checkval(angtot,angmomin,1.e-10,nfailed(3),'angular momentum')
    call checkval(totmom,totmomin,epsilon(0.),nfailed(2),'linear momentum')
    !call checkval(etot,etotin,1.e-6,nfailed(1),'total energy')
    call update_test_scores(ntests,nfailed,npass)

    call finish_ptmass(nptmass)
 enddo

 ! reset options
 iverbose = 0
 icreate_sinks  = 0

end subroutine test_createsink

!-----------------------------------------------------------------------
!+
!  Gaussian density used by the sink particle creation test.
!+
!-----------------------------------------------------------------------
real function gaussianr(r)
 real, intent(in) :: r

 gaussianr = exp(-(r/(0.05*gaussian_pos_fac))**2)

end function gaussianr

!-----------------------------------------------------------------------
!+
!  Test sink particle mergers
!+
!-----------------------------------------------------------------------
subroutine test_merger(ntests,npass)
 use dim,            only:periodic,use_sinktree,gr
 use io,             only:id,master,iverbose
 use part,           only:nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass, &
                          npart,ihacc,itbirth,epot_sinksink,dsdt_ptmass,&
                          shortsinktree,fxyz_ptmass_tree,pxyzu_ptmass,&
                          metrics_ptmass,metricderivs_ptmass,isftype,inseed
 use ptmass,         only:h_acc,h_soft_sinksink,get_accel_sink_sink, &
                          r_merge_uncond,r_merge_cond,r_merge_uncond2,&
                          r_merge_cond2,r_merge2,icreate_sinks,n_max
 use random,         only:ran2
 use step_lf_global, only:init_step,step
 use timestep,       only:dtmax
 use mpiutils,       only:bcast_mpi,reduce_in_place_mpi
 use energies,       only:compute_energies,angtot,totmom,mtot
 use cons2prim,      only:prim2consall
 use metric_tools,   only:init_metric
 use externalforces, only:mass1
 integer, intent(inout) :: ntests,npass
 integer, parameter :: max_to_test = 100
 logical, parameter :: print_sink_paths = .false. ! print sink paths in the merger test
 integer :: i,j,iseed,itest,nfailed(80),merge_ij(max_to_test),merge_n
 integer :: nsink0,nsinkf,nsteps,iu
 logical :: merged,merged_expected
 real :: t,dt,dtext,dtnew,dtsinksink,r2,v2,pos_fac,vel_fac
 real :: angmom0,mtot0,mv0,dx(3),dv(3),x0(3)
 real :: fxyz_sinksink(4,max_to_test)

 ! units are necessary so that the test works in both GR and Newtonian
 call set_units_for_tests(pos_fac,vel_fac)

 iseed           = -74205
 nfailed(:)      = 0
 iverbose        = 0
 nptmass         = 2
 npart           = 0
 h_acc           = 0.1*pos_fac
 h_soft_sinksink = h_acc
 r_merge_uncond  = 2.*h_acc    ! sinks will unconditionally merge if they touch
 r_merge_cond    = 4.*h_acc    ! sinks will merge if bound within this radius
 r_merge_uncond2 = r_merge_uncond**2
 r_merge_cond2   = r_merge_cond**2
 r_merge2        = max(r_merge_uncond2,r_merge_cond2)
 if (use_sinktree) then
    shortsinktree = 1
    fxyz_ptmass_tree = 0.
 endif
 x0 = [100.,0.,0.] ! in GR we don't want the sinks to merge at the origin due to coordinate singularities
 do itest=1,10
    t                 = 0.
    xyzmh_ptmass(:,:) = 0.
    do i=1,nptmass
       xyzmh_ptmass(1:3,i) = x0
    enddo
    xyzmh_ptmass(4,:) = 1.
    xyzmh_ptmass(ihacc,:) = h_acc
    vxyz_ptmass(:,:)  = 0.
    icreate_sinks = 1
    select case(itest)
    case(1)
       if (id==master) write(*,"(/,a)") '--> testing fast flyby: no merger'
       ! fast flyby within r_merge_uncond < r < r_merge_cond
       xyzmh_ptmass(1,1) =  1.*pos_fac + x0(1)
       xyzmh_ptmass(2,1) =  1.5*h_acc + x0(2)
       vxyz_ptmass(1,1)  = -10.*vel_fac
       merged_expected   = .false.
    case(2)
       if (id==master) write(*,"(/,a)") '--> testing fast flyby: impact so merger'
       ! fast flyby within r < r_merge_uncond
       xyzmh_ptmass(1,1) =  1.*pos_fac + x0(1)
       xyzmh_ptmass(2,1) =  0.5*h_acc + x0(2)
       vxyz_ptmass(1,1)  = -10.*vel_fac
       merged_expected   = .true.
    case(3)
       if (id==master) write(*,"(/,a)") '--> testing slow flyby: capture and merger'
       ! slow flyby within r_merge_uncond < r < r_merge_cond
       xyzmh_ptmass(1,1) =  1.*pos_fac + x0(1)
       xyzmh_ptmass(2,1) =  1.5*h_acc + x0(2)
       vxyz_ptmass(1,1)  = -1.*vel_fac
       merged_expected   = .true.
    case(4)
       if (id==master) write(*,"(/,a)") '--> testing slow flyby: impact and merger'
       ! slow flyby within r < r_merge_cond
       xyzmh_ptmass(1,1) =  1.*pos_fac + x0(1)
       xyzmh_ptmass(2,1) =  0.5*h_acc + x0(2)
       vxyz_ptmass(1,1)  = -1.*vel_fac
       merged_expected   = .true.
    case(5)
       if (id==master) write(*,"(/,a)") '--> testing flyby: slingshot & no merger'
       ! flyby within r_merge_uncond < r < r_merge_cond
       xyzmh_ptmass(1,1) =  1.*pos_fac + x0(1)
       xyzmh_ptmass(2,1) =  1.5*h_acc + x0(2)
       vxyz_ptmass(1,1)  = -5.*vel_fac
       merged_expected   = .false.
    case(6)
       if (id==master) write(*,"(/,a)") '--> testing orbit: stable & no merger'
       ! stable orbit within r >  r_merge_cond
       xyzmh_ptmass(1,1) = 2.5*h_acc + x0(1)
       vxyz_ptmass(2,1)  = sqrt(0.25*xyzmh_ptmass(4,1)/(xyzmh_ptmass(1,1)-x0(1)))
       merged_expected   = .false.
    case(7)
       if (id==master) write(*,"(/,a)") '--> testing orbit: decaying & merger'
       ! decaying orbit within r >  r_merge_cond
       xyzmh_ptmass(1,1) = 2.5*h_acc + x0(1)
       vxyz_ptmass(2,1)  = 0.75*sqrt(0.25*xyzmh_ptmass(4,1)/(xyzmh_ptmass(1,1)-x0(1)))
       merged_expected   = .true.
    case(8)
       if (id==master) write(*,"(/,a)") '--> testing multiple sink interations'
       nptmass = max_to_test
       do i = 1,nptmass
          xyzmh_ptmass(1:3,i) = ( (/ran2(iseed),ran2(iseed),ran2(iseed)/) - 0.5) * 2. * pos_fac + x0 ! in range (-1,1)
          vxyz_ptmass(1:3,i)  = ( (/ran2(iseed),ran2(iseed),ran2(iseed)/) - 0.5) * 6. * vel_fac  ! in range (-3,3)
       enddo
       merged_expected   = .true. ! this logical does not have meaning here
    case(9)
       if (id==master) write(*,"(/,a)") '--> testing release during merging with icreate_sinks == 2'
       nptmass = 2
       xyzmh_ptmass(1,1) =  1.*pos_fac + x0(1)
       xyzmh_ptmass(2,1) =  0.5*h_acc + x0(2)
       vxyz_ptmass(1,1)  = -10.*vel_fac
       xyzmh_ptmass(1,itbirth) = 0.2*pos_fac + x0(1)
       xyzmh_ptmass(2,itbirth) = 0.4*pos_fac + x0(2)
       n_max = 5
       icreate_sinks   = 2
       xyzmh_ptmass(isftype,:)  = 1.
       xyzmh_ptmass(inseed,1)   = 4.
       xyzmh_ptmass(inseed,2)   = 3.
       merged_expected = .true.
    case(10)
       if (id==master) write(*,"(/,a)") '--> testing merging with icreate_sinks == 2 (one sink is only gas)'
       nptmass = 2
       xyzmh_ptmass(1,1) =  1.*pos_fac + x0(1)
       xyzmh_ptmass(2,1) =  0.5*h_acc + x0(2)
       vxyz_ptmass(1,1)  = -10.*vel_fac
       xyzmh_ptmass(1,itbirth) = 0.01*pos_fac + x0(1)
       xyzmh_ptmass(2,itbirth) = 0.4*pos_fac + x0(2)
       n_max = 5
       icreate_sinks   = 2
       xyzmh_ptmass(isftype,:)  = 1.
       xyzmh_ptmass(inseed,1)   = 0.
       xyzmh_ptmass(inseed,2)   = 3.
       merged_expected = .true.
    end select
    if (itest /= 8) then
       xyzmh_ptmass(1:3,2) = x0 - (xyzmh_ptmass(1:3,1) - x0)
       vxyz_ptmass(1:3,2)  = -vxyz_ptmass(1:3,1)
    endif
    !
    ! get initial values
    !
    if (gr) then
       mass1 = 0.
       call init_metric(nptmass,xyzmh_ptmass,metrics_ptmass,metricderivs_ptmass)
       call prim2consall(nptmass,xyzmh_ptmass,metrics_ptmass,&
                         vxyz_ptmass,pxyzu_ptmass,use_sink=.true.)
    endif
    call compute_energies(0.)
    nsink0 = nptmass; angmom0 = angtot; mv0 = totmom; mtot0 = mtot
    !
    ! initialise forces
    !
    if (id==master) then
       call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_sinksink,epot_sinksink,&
                                dtsinksink,0,0.,merge_ij,merge_n,dsdt_ptmass)
    endif
    fxyz_ptmass(:,:) = 0.
    call bcast_mpi(epot_sinksink)
    call bcast_mpi(dtsinksink)

    if (id==master) fxyz_ptmass(:,1:nptmass) = fxyz_ptmass(:,1:nptmass) + fxyz_sinksink(:,1:nptmass)
    call reduce_in_place_mpi('+',fxyz_ptmass)
    !
    ! integrate
    !
    nsteps = 1000
    dt     = huge(dt)
    do i = 1,nptmass-1
       do j = i+1,nptmass
          dx = xyzmh_ptmass(1:3,i)-xyzmh_ptmass(1:3,j)
          r2 = dot_product(dx,dx)
          dv = vxyz_ptmass(1:3,i)-vxyz_ptmass(1:3,j)
          v2 = dot_product(dv,dv)
          dt = min(dt,sqrt(r2/v2))
       enddo
    enddo
    dt     = 2.*dt/nsteps
    dtmax  = dt*nsteps
    t      = 0.
    call init_step(npart,t,dtmax)
    if (print_sink_paths) then
       open(newunit=iu,file='sink_paths.dat',status='replace')
       write(iu,"(a)") '# itest,step,x1,y1,z1,m1,x2,y2,z2,m2'
       write(iu,*) itest,0,(xyzmh_ptmass(1:3,1)-x0)/pos_fac,xyzmh_ptmass(4,1),&
                   (xyzmh_ptmass(1:3,2)-x0)/pos_fac,xyzmh_ptmass(4,2)
       if (itest==8) then
          do j = 1,nptmass
             if (xyzmh_ptmass(4,j) > 0.) write(334,*) t,j,xyzmh_ptmass(1:4,j)
          enddo
       endif
    endif
    do i=1,nsteps
       t = t + dt
       dtext = dt
       if (id==master .and. iverbose > 2) write(*,*) ' t = ',t,' dt = ',dt
       call step(npart,npart,t,dt,dtext,dtnew)
       if (print_sink_paths) then
          write(iu,*) itest,i,(xyzmh_ptmass(1:3,1)-x0)/pos_fac,xyzmh_ptmass(4,1),&
                      (xyzmh_ptmass(1:3,2)-x0)/pos_fac,xyzmh_ptmass(4,2)
          if (itest==8) then
             do j = 1,nptmass
                if (xyzmh_ptmass(4,j) > 0.) write(334,*) t,j,xyzmh_ptmass(1:4,j)
             enddo
          endif
       endif
    enddo
    if (print_sink_paths) close(iu)
    !
    ! check results
    !
    call compute_energies(t)
    nsinkF = count(xyzmh_ptmass(4,1:nptmass) > 0.) ! only count non-merged sinks
    !
    if (xyzmh_ptmass(4,2) < 0.) then
       merged = .true.
    else
       merged = .false.
    endif
    if (itest==8) then
       if (gr) then
          call checkval(nsinkF,54,0,nfailed(itest),'final number of sinks')
       else
          call checkval(nsinkF,54,0,nfailed(itest),'final number of sinks')
       endif
    else
       call checkval(merged,merged_expected,nfailed(itest),'merger')
       if (merged_expected .and. itest/=9) then
          call checkval(xyzmh_ptmass(1,1),x0(1),epsilon(0.)*pos_fac,nfailed(2*itest),'final x-position')
          call checkval(xyzmh_ptmass(2,1),x0(2),epsilon(0.)*pos_fac,nfailed(3*itest),'final y-position')
          v2 = dot_product(vxyz_ptmass(1:2,1),vxyz_ptmass(1:2,1))
          call checkval(sqrt(v2),0.,epsilon(0.),nfailed(4*itest),'final velocity')
       endif
    endif
    call checkval(totmom,mv0,1.e-13,nfailed(5*itest),'conservation of linear momentum')
    if (itest /= 9) then
       call checkval(angtot,angmom0,4.e-13,nfailed(6*itest),'conservation of angular momentum')
    endif
    call checkval(mtot,mtot0,1.e-13,nfailed(7*itest),'conservation of mass')
    if (itest==9) then
       call checkval(nint(xyzmh_ptmass(inseed,1))+nsinkF,8,0,nfailed(8*itest),'conservation of star seeds')
    elseif (itest==10) then
       call checkval(nint(xyzmh_ptmass(inseed,2))+nsinkF,4,0,nfailed(8*itest),'conservation of star seeds')
    endif
 enddo
 call update_test_scores(ntests,nfailed(1:80),npass)

 ! reset options
 r_merge_uncond = 0.
 r_merge_cond   = 0.
 icreate_sinks  = 0

end subroutine test_merger

subroutine test_HIIregion(ntests,npass)
 use dim, only:maxvxyzu
 use io,  only:iprint
 integer, intent(inout) :: ntests,npass

 if (maxvxyzu < 4) then
    write(iprint,*) '--> Skip HII tests: the HII region model needs the thermal energy'
    return
 endif
 call test_HII_eos(ntests,npass)

 call test_HII_exp(ntests,npass)

end subroutine test_HIIregion

!-----------------------------------------------------------------------
!+
!  Test the two phase model of the HII regions (ieos=21): isothermal phases,
!  adiabatic gas at the front, and its relaxation to the phases in the step
!+
!-----------------------------------------------------------------------
subroutine test_HII_eos(ntests,npass)
 use io,        only:id,master,iprint
 use eos,       only:gmw,gamma,polyk,init_eos,temperature_coef,X_in,Z_in
 use eos_HIIR,  only:get_eos_HIIR,init_eos_HIIR,Tion,Tcold,muion,polykion,uIon
 use HIIRegion, only:relax_u_HIIR,heated_u_HIIR,is_ionised,Crelax
 use units,     only:set_units,unit_velocity
 use physcon,   only:pc,solarm,kboltz,mass_proton_cgs
 use testutils, only:checkval,update_test_scores
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(22),ierr,k,nadiab
 real    :: tempi,ponrhoi,spsoundi,ucold,u0,h,dt,trelax,Crelax0,muhalf,uhalf
 real    :: gmw0,gamma0,polyk0,X0,Z0,polykk

 if (id==master) write(iprint,"(/,a)") '--> testing HII region two phase model'
 nfailed(:) = 0
 gmw0 = gmw; gamma0 = gamma; polyk0 = polyk; Crelax0 = Crelax; X0 = X_in; Z0 = Z_in
 call set_units(dist=pc,mass=solarm,G=1.d0)
 gmw   = 1.  ! neutral atomic hydrogen
 X_in  = 1.
 Z_in  = 0.
 gamma = 5./3.
 polyk = (kboltz*100.)/(gmw*mass_proton_cgs)/unit_velocity**2
 call init_eos(21,ierr)
 call checkval(muion,0.5,epsilon(0.),nfailed(20),'eos: mu of ionised hydrogen')
 ucold  = polyk/(gamma - 1.)
 muhalf = 0.5*(muion + gmw)
 uhalf  = 0.5*(Tion + Tcold)/(temperature_coef*muhalf*(gamma - 1.))
 h      = 1.e-2
 dt     = 1.e-6

 !-- eos: isothermal phases, adiabatic half ionised front particle, gas below Tcold
 call get_eos_HIIR(polyk,temperature_coef,gmw,gamma,ucold,tempi,ponrhoi,spsoundi)
 call checkval(spsoundi,sqrt(polyk),epsilon(0.),nfailed(1),'eos: isothermal cold phase')

 call get_eos_HIIR(polyk,temperature_coef,muion,gamma,uIon,tempi,ponrhoi,spsoundi)
 call checkval(ponrhoi,polykion,epsilon(0.),nfailed(2),'eos: isothermal ionised phase')

 call get_eos_HIIR(polyk,temperature_coef,muhalf,gamma,uhalf,tempi,ponrhoi,spsoundi)
 call checkval(spsoundi,sqrt(gamma*(gamma - 1.)*uhalf),1.e-14,nfailed(3),'eos: adiabatic front particle')

 call get_eos_HIIR(polyk,temperature_coef,gmw,gamma,0.5*ucold,tempi,ponrhoi,spsoundi)
 call checkval(tempi,Tcold,epsilon(0.),nfailed(4),'eos: gas below Tcold is cold')

 !-- ionised gas, counted as ionised neighbours to find the neutral gas of the front (force)
 call checkval(is_ionised(gmw),.false.,nfailed(5),'front: neutral gas is not ionised')
 call checkval(is_ionised(0.),.false.,nfailed(6),'front: unset mu is not ionised')
 call checkval(is_ionised(muhalf),.true.,nfailed(7),'front: partially ionised gas')
 call checkval(is_ionised(muion),.true.,nfailed(8),'front: fully ionised gas')

 !-- relaxation: the ionised gas at uIon, the front heated at once, the hot gas cools to its target
 call checkval(relax_u_HIIR(100.*ucold,h,muion,dt),uIon,epsilon(0.),nfailed(9),'relax: ionised gas held at uIon')
 call checkval(relax_u_HIIR(ucold,h,muhalf,dt),uhalf,1.e-14,nfailed(10),'relax: front particle heated at once')
 call checkval(relax_u_HIIR(0.5*ucold,h,gmw,dt),ucold,epsilon(0.),nfailed(11),'relax: gas below its target set to it')

 Crelax = 2.
 u0     = 3.*uhalf
 trelax = Crelax*h/sqrt(gamma*(gamma - 1.)*u0)  ! sound speed of the shocked gas
 call checkval((relax_u_HIIR(u0,h,muhalf,trelax) - uhalf)/(u0 - uhalf),exp(-1.),1.e-12,nfailed(12),&
               'relax: shocked front decays over Crelax*h/cs')

 u0     = 3.*ucold
 trelax = Crelax*h/sqrt(gamma*(gamma - 1.)*u0)
 call checkval((relax_u_HIIR(u0,h,gmw,trelax) - ucold)/(u0 - ucold),exp(-1.),1.e-12,nfailed(13),&
               'relax: hot neutral gas decays over Crelax*h/cs')
 call checkval(relax_u_HIIR(u0,h,gmw,0.),u0,epsilon(0.),nfailed(14),'relax: nothing over a zero interval')
 call checkval(relax_u_HIIR(ucold*(1. + 1.e-4),h,gmw,dt),ucold,epsilon(0.),nfailed(15),'relax: back in its phase')

 Crelax = 0.
 call checkval(relax_u_HIIR(u0,h,gmw,dt),ucold,epsilon(0.),nfailed(16),'relax: Crelax=0 gives two isothermal phases')

 !-- thermal energy given to the forces when a particle is ionised
 call checkval(heated_u_HIIR(ucold,muion),uIon,epsilon(0.),nfailed(17),'heat: ionised gas at uIon')
 call checkval(heated_u_HIIR(ucold,muhalf),uhalf,1.e-14,nfailed(18),'heat: front particle at its target')
 call checkval(heated_u_HIIR(2.*uhalf,muhalf),2.*uhalf,epsilon(0.),nfailed(19),'heat: shocked front kept')

 !-- neutral gas held at its target is cold whatever the rounding of the target
 nadiab = 0
 do k=1,1000
    polykk = polyk*(1. + 1.e-3*k)
    call init_eos_HIIR(gamma,polykk,gmw,temperature_coef,X_in,Z_in,ierr)
    call get_eos_HIIR(polykk,temperature_coef,gmw,gamma,heated_u_HIIR(0.,gmw),tempi,ponrhoi,spsoundi)
    if (spsoundi /= sqrt(polykk)) nadiab = nadiab + 1
 enddo
 call checkval(nadiab,0,0,nfailed(22),'eos: neutral gas at its target is isothermal')

 !-- H+ and He+ in a solar mix X = 0.7, Z = 0: 1/mu = 2X + Y/2
 gmw = 2.35
 call init_eos_HIIR(gamma,polyk,gmw,temperature_coef,0.7,0.,ierr)
 call checkval(muion,1./1.55,1.e-14,nfailed(21),'eos: mu of ionised H and He+')

 Crelax = Crelax0
 gmw = gmw0; gamma = gamma0; polyk = polyk0; X_in = X0; Z_in = Z0

 call update_test_scores(ntests,nfailed,npass)

end subroutine test_HII_eos

!-----------------------------------------------------------------------
!+
!  Test HII region expansion around sink particles
!+
!-----------------------------------------------------------------------
subroutine test_HII_exp(ntests,npass)
 use dim,            only:periodic,mpi
 use io,             only:id,master,iprint
 use part,           only:nptmass,xyzmh_ptmass,vxyz_ptmass,npart,xyzh,vxyzu,&
                          init_part,irstrom,irateion,rho,eos_vars
 use eos,            only:ieos,X_in,Z_in
 use units,          only:utime,umass
 use physcon,        only:pi,mass_proton_cgs
 use testutils,      only:checkval,update_test_scores
 use HIIRegion,      only:HII_feedback,ar,mH,iH2R,nside_H2R,rstrom_sec,initialize_H2R,sectors_on
 use mpiutils,       only:reduceall_mpi
 integer, intent(inout) :: ntests,npass
 integer          :: nfailed(15),itest,nion,ngas
 real             :: rstrommax,Rstrom,rho0,Rdense,rnorth,rsouth,psep,X0,Z0
 character(len=22) :: string

 if (periodic) then
    write(iprint,*) '--> Skip HII tests when periodic is on...'
    return
 else
    write(iprint,*) '--> testing HII feedback. Compute Stromgrën radius in homogeneous sphere'
 endif
 X0 = X_in; Z0 = Z_in
 call setup_HII_sphere(49.,rho0)

 psep = norm2(xyzh(1:3,1)-xyzh(1:3,2))

 nfailed(:) = 0
 !-- ionised hydrogen: n_e = n_p = rho/m_p
 call checkval(mH,real(mass_proton_cgs/umass),1.e-14,nfailed(15),'mass per recombining pair')
 do itest = 1,4
    !-- itest 3: bounded neighbours from scratch, itest 4: warm start from the radius of itest 3
    iH2R = min(itest,3)
    if (itest >= 3) iH2R = 4
    if (mpi .and. iH2R /= 4) cycle  ! only the bounded neighbours method runs with MPI
    if (itest < 4) xyzmh_ptmass(irstrom,1) = -1.

    string = "nearest neighbors"

    if (iH2R == 2) string = "inversed ray tracing"
    if (iH2R == 4) string = "bounded neighbours"
    if (itest == 4) string = "bounded (warm start)"

    if (id==master) write(iprint,"(/,a)") '--> testing HII region feedback with '//trim(string)//' method'

    call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)
    call measure_HII_region(rstrommax,nion)

    !-- with sectors each sector resolves its own front: compare their mean radius

    if (iH2R == 4) rstrommax = xyzmh_ptmass(irstrom,1)
    Rstrom = 10**((1./3)*(log10(((3*mH**2)/(4*pi*ar*rho0**2)))+xyzmh_ptmass(irateion,1)+log10(utime)))

    call checkval(rstrommax,Rstrom,1.4e-2,nfailed(itest),'Initial strömgren radius')

    !-- ~1200 hot particles resolve the 12 sectors: the source stays in sectors
    if (itest == 3) call checkval(sectors_on(1),.true.,nfailed(8),'sectors kept on')
 enddo

 !
 !-- sectors: 48 sectors (Nside=2) in the uniform sphere, the mean radius is unchanged
 !
 iH2R = 4
 nside_H2R = 2
 call initialize_H2R
 xyzmh_ptmass(irstrom,1) = -1.
 if (id==master) write(iprint,"(/,a)") '--> testing HII region feedback with 48 sectors'
 call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)
 call checkval(xyzmh_ptmass(irstrom,1),Rstrom,1.4e-2,nfailed(5),'mean sector radius')

 !
 !-- Nside=0: a single isotropic region, even with ~1200 hot particles that would
 !   resolve the sectors (the second call checks that sectors are not switched on)
 !
 nside_H2R = 0
 call initialize_H2R
 xyzmh_ptmass(irstrom,1) = -1.
 if (id==master) write(iprint,"(/,a)") '--> testing HII region feedback with Nside=0 (whole sphere)'
 call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)
 call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)
 call checkval(sectors_on(1),.false.,nfailed(13),'Nside=0 stays isotropic')
 call checkval(xyzmh_ptmass(irstrom,1),Rstrom,1.4e-2,nfailed(14),'Nside=0 radius')

 !
 !-- shadowing: rho doubled for z > 0, the particles staying where they are. The photons
 !   used per particle (alpha m rho/mH**2) double, so the photons used per unit volume
 !   double too and R_S shrinks by 2**(-1/3) there. With Nside=1 the 4 northern sectors
 !   (pixels 0-3) lie in z > 0, the 4 southern ones (pixels 8-11) in z < 0 keep the
 !   uniform radius
 !
 nside_H2R = 1
 call initialize_H2R
 xyzmh_ptmass(irateion,1) = 50.5
 xyzmh_ptmass(irstrom,1)  = -1.

 where (xyzh(3,1:npart) > 0.) rho(1:npart) = 2.*rho(1:npart)
 if (id==master) write(iprint,"(/,a)") '--> testing HII region feedback with sectors, density x2 for z > 0'

 call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)

 Rstrom = 10**((1./3)*(log10(((3*mH**2)/(4*pi*ar*rho0**2)))+xyzmh_ptmass(irateion,1)+log10(utime)))
 Rdense = Rstrom*2.**(-1./3.)
 rnorth = sum(rstrom_sec(1:4,1))/4.
 rsouth = sum(rstrom_sec(9:12,1))/4.

 call checkval(rnorth,Rdense,3.e-2,nfailed(6),'radius of the dense (northern) sectors')
 call checkval(rsouth,Rstrom,3.e-2,nfailed(7),'radius of the uniform (southern) sectors')
 where (xyzh(3,1:npart) > 0.) rho(1:npart) = 0.5*rho(1:npart)

 !
 !-- unresolved bubble (birth environment): ~12 hot particles, fewer than two
 !   per sector on average, so the source falls back to a single isotropic region, and
 !   stays there since the isotropic bubble is not resolved either
 !
 xyzmh_ptmass(irateion,1) = 47.
 xyzmh_ptmass(irstrom,1)  = -1.
 if (id==master) write(iprint,"(/,a)") '--> testing HII region feedback with an unresolved bubble'

 call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)

 call checkval(sectors_on(1),.false.,nfailed(9),'unresolved bubble switched to isotropic')

 call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)

 call checkval(sectors_on(1),.false.,nfailed(10),'isotropic bubble stays isotropic')
 Rstrom = 10**((1./3)*(log10(((3*mH**2)/(4*pi*ar*rho0**2)))+xyzmh_ptmass(irateion,1)+log10(utime)))
 call checkval(xyzmh_ptmass(irstrom,1),Rstrom,psep/Rstrom,nfailed(11),'isotropic radius of the unresolved bubble')

 !
 !-- escape: the Stromgren sphere is larger than the cloud, every sector reaches
 !   the edge of the gas and the whole cloud is ionised
 !
 xyzmh_ptmass(irateion,1) = 52.5
 xyzmh_ptmass(irstrom,1)  = -1.
 if (id==master) write(iprint,"(/,a)") '--> testing HII region feedback with escaping photons'

 call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)
 call measure_HII_region(rstrommax,nion)

 ngas = npart
 if (mpi) ngas = int(reduceall_mpi('+',npart))
 call checkval(nion,ngas,0,nfailed(12),'whole cloud ionised')
 xyzmh_ptmass(irateion,1) = 49.

 call update_test_scores(ntests,nfailed,npass)

 call init_part()
 iH2R = 0
 ieos = 2
 X_in = X0; Z_in = Z0

end subroutine test_HII_exp

!-----------------------------------------------------------------------
!+
!  Benchmark of the HII region methods: wall time of one call of each
!  method for increasing ionising rates, i.e. increasing numbers of
!  ionised particles in the same 10^6 particle sphere. Not part of the
!  test suite: run with "phantomtest ptmassHIIbench"
!+
!-----------------------------------------------------------------------
subroutine bench_HIIregion()
 use dim,            only:periodic,mpi
 use io,             only:id,master,iprint,nprocs
 use part,           only:nptmass,xyzmh_ptmass,vxyz_ptmass,npart,xyzh,vxyzu,&
                          init_part,irstrom,irateion,rho,eos_vars
 use eos,            only:ieos,X_in,Z_in
 use units,          only:utime
 use physcon,        only:pi
 use timing,         only:getused
 use mpiutils,       only:barrier_mpi,reduceall_mpi
 use omputils,       only:init_omp,omp_num_threads
 use HIIRegion,      only:HII_feedback,ar,mH,iH2R
 integer, parameter :: nq = 4, nmeth = 4
 real,    parameter :: logQ(nq) = (/49.,50.,51.,51.5/)
 character(len=12), parameter :: label(nmeth) = &
    (/'KNN         ','ray tracing ','bounded     ','bounded warm'/)
 integer :: iq,imeth,nion(nq,nmeth)
 real    :: rho0,Rstrom(nq),rmeas(nq,nmeth),tmeth(nq,nmeth),X0,Z0
 real(kind=4) :: t1,t2

 if (periodic) then
    write(iprint,*) '--> Skip HII benchmark when periodic is on...'
    return
 endif
 if (id==master) write(iprint,"(/,a)") '--> benchmarking HII region methods in a homogeneous sphere'
 X0 = X_in; Z0 = Z_in
 call setup_HII_sphere(logQ(1),rho0)

 nion  = 0
 rmeas = 0.
 tmeth = -1.     ! -1: not run
 do iq=1,nq
    xyzmh_ptmass(irateion,1) = logQ(iq)
    Rstrom(iq) = 10**((1./3)*(log10(((3*mH**2)/(4*pi*ar*rho0**2)))+logQ(iq)+log10(utime)))

    do imeth=1,nmeth
       select case(imeth)
       case(1)
          iH2R = 1
       case(2)
          iH2R = 2
       case default
          iH2R = 4
       end select
       if (mpi .and. iH2R /= 4) cycle  ! KNN and ray tracing are serial only

       if (imeth < 4) xyzmh_ptmass(irstrom,1) = -1.  ! method 4 starts from the radius of method 3
       if (id==master) write(iprint,"(a,f5.1,a)") ' log Q = ',logQ(iq),', method: '//trim(label(imeth))

       if (mpi) call barrier_mpi()

       call getused(t1)
       call HII_feedback(nptmass,npart,xyzh,xyzmh_ptmass,vxyz_ptmass,vxyzu,rho,eos_vars)
       call getused(t2)

       tmeth(iq,imeth) = real(t2 - t1)

       if (mpi) tmeth(iq,imeth) = reduceall_mpi('max',tmeth(iq,imeth))
       call measure_HII_region(rmeas(iq,imeth),nion(iq,imeth))
    enddo
 enddo

 call init_omp()
 if (id==master) then
    write(iprint,"(/,a,i0,a,i0,a)") ' HII region benchmark: wall time [s] of one call, ',&
                                    nprocs,' MPI task(s), ',omp_num_threads,' OpenMP thread(s)'
    write(iprint,"(1x,a5,a9,a9,4(1x,a12))") 'logQ','R_S [pc]','N_ion',label
    do iq=1,nq
       write(iprint,"(1x,f5.1,f9.3,i9,4(1x,a12))") logQ(iq),Rstrom(iq),maxval(nion(iq,:)),&
            (time_string(tmeth(iq,imeth)),imeth=1,nmeth)
    enddo
    write(iprint,"(/,a)") ' measured radius / analytic Stromgren radius'
    write(iprint,"(1x,a5,4(1x,a12))") 'logQ',label
    do iq=1,nq
       write(iprint,"(1x,f5.1,4(1x,a12))") logQ(iq),(ratio_string(rmeas(iq,imeth)/Rstrom(iq),&
            tmeth(iq,imeth)),imeth=1,nmeth)
    enddo
 endif

 call init_part()
 iH2R = 0
 ieos = 2
 X_in = X0; Z_in = Z0

end subroutine bench_HIIregion

!-----------------------------------------------------------------------
!+
!  format a time for the benchmark table, "-" when the method was not run
!+
!-----------------------------------------------------------------------
character(len=12) function time_string(t)
 real, intent(in) :: t

 if (t < 0.) then
    time_string = '           -'
 else
    write(time_string,"(es12.3)") t
 endif

end function time_string

character(len=12) function ratio_string(ratio,t)
 real, intent(in) :: ratio,t

 if (t < 0.) then
    ratio_string = '           -'
 else
    write(ratio_string,"(f12.4)") ratio
 endif

end function ratio_string

!-----------------------------------------------------------------------
!+
!  largest distance from the sink of an ionised particle, and the number
!  of ionised particles, over all MPI tasks
!+
!-----------------------------------------------------------------------
subroutine measure_HII_region(rstrommax,nion)
 use dim,      only:mpi
 use part,     only:xyzmh_ptmass,npart,xyzh,eos_vars,imu
 use eos,      only:gmw
 use mpiutils, only:reduceall_mpi
 real,    intent(out) :: rstrommax
 integer, intent(out) :: nion
 integer :: i
 real    :: r2

 rstrommax = epsilon(rstrommax)
 nion      = 0
 do i=1,npart
    if (eos_vars(imu,i) < gmw) then
       nion = nion + 1
       r2 = (xyzmh_ptmass(1,1)-xyzh(1,i))**2 + (xyzmh_ptmass(2,1)-xyzh(2,i))**2 &
          + (xyzmh_ptmass(3,1)-xyzh(3,i))**2
       rstrommax = max(rstrommax,sqrt(r2))
    endif
 enddo
 if (mpi) then
    rstrommax = reduceall_mpi('max',rstrommax)
    nion      = int(reduceall_mpi('+',nion))
 endif

end subroutine measure_HII_region

!-----------------------------------------------------------------------
!+
!  homogeneous sphere of 10^6 particles with one ionising sink at its
!  centre, densities computed, HII module initialised
!+
!-----------------------------------------------------------------------
subroutine setup_HII_sphere(logQ,rho0)
 use dim,            only:maxp,maxphase,maxvxyzu
 use io,             only:id,master,iverbose
 use eos,            only:gmw,ieos,polyk,gamma,init_eos,X_in,Z_in
 use part,           only:nptmass,xyzmh_ptmass,vxyz_ptmass,npart,irstrom,xyzh,vxyzu,&
                          hfact,igas,npartoftype,fxyzu,massoftype,init_part,&
                          iphase,isetphase,irateion
 use ptmass,         only:h_acc
 use spherical,      only:set_sphere
 use units,          only:set_units,unit_velocity,udist,umass
 use physcon,        only:pc,solarm,pi,kboltz,mass_proton_cgs
 use kdtree,         only:tree_accuracy
 use HIIRegion,      only:initialize_H2R,nHIIsources,iH2R
 use setup_params,   only:npart_total
 use deriv,          only:get_density_global
 use mpiutils,       only:reduceall_mpi
 real, intent(in)  :: logQ
 real, intent(out) :: rho0
 integer :: np,i,ierr
 real    :: totmass,psep,totvol,nx,rmin,rmax,temp

 call set_units(dist=pc,mass=solarm,G=1.d0)
 iverbose = 0
 !
 ! initialise arrays to zero
 !
 call init_part()
 gmw  = 1.0  ! neutral atomic hydrogen
 X_in = 1.
 Z_in = 0.

 xyzmh_ptmass(1,:) = 1.e-8 ! to avoid having superimposed particles
 xyzmh_ptmass(2,:) = 0.
 xyzmh_ptmass(3,:) = 0.
 vxyz_ptmass(:,:)  = 0.

 h_acc = 0.002

 xyzmh_ptmass(4,1) = -1.
 xyzmh_ptmass(irateion,1) = logQ ! log10 of the ionising rate [s^-1]
 nptmass = 1
 nHIIsources = 1

 hfact = 1.2
 gamma = 5./3.
 rmin  = 0.
 rmax  = 2.91*pc/udist
 ieos  = 21
 tree_accuracy = 0.5
 temp = 1000.
!
!--setup particles
!
 np       = 1000000
 totvol   = 4./3.*pi*rmax**3
 nx       = nint(np**(1./3.))
 psep     = totvol**(1./3.)/real(nx)
 npart    = 0
 npart_total = 0

 ! only set up particles on master, otherwise we will end up with n duplicates
 if (id==master) then
    call set_sphere('cubic',id,master,rmin,rmax,psep,hfact,npart,xyzh,nptot=npart_total,np_requested=np)
 endif
!
!--set particle properties
!
 totmass           = 8.e3*solarm/umass
 rho0              = totmass/totvol
 npartoftype(:)    = 0
 npartoftype(igas) = npart
 massoftype(:)     = 0.0
 massoftype(igas)  = totmass/reduceall_mpi('+',npart)
 if (maxphase==maxp) then
    do i=1,npart
       iphase(i) = isetphase(igas,iactive=.true.)
    enddo
 endif

 iH2R = 4  ! allocates the sectors, used by the bounded method
 call initialize_H2R

 xyzmh_ptmass(irstrom,1) = -1.

 polyk = (kboltz*temp)/(gmw*mass_proton_cgs)/unit_velocity**2
 call init_eos(ieos,ierr)
 vxyzu(:,:) = 0.
 fxyzu(:,:) = 0.
 if (maxvxyzu >= 4) vxyzu(4,:) = polyk/(gamma - 1.)  ! cold phase
 call get_density_global(2)

end subroutine setup_HII_sphere

!-----------------------------------------------------------------------
!+
!  Test SDAR integration method on a stable triple system
!+
!-----------------------------------------------------------------------
subroutine test_SDAR(ntests,npass)
 use dim,        only:periodic,gravity,ind_timesteps
 use io,         only:id,master,iverbose
 use physcon,    only:pi,deg_to_rad
 use ptmass,     only:get_accel_sink_sink,h_soft_sinksink, &
                        get_accel_sink_gas,f_acc,use_fourthorder,use_regnbody
 use part,       only:nptmass,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,dsdt_ptmass,fext,&
                        npart,npartoftype,xyzh,vxyzu,&
                        igas,epot_sinksink,init_part,iJ2,ispinx,ispiny,ispinz,iReff,istar
 use part,       only:group_info,bin_info,n_group,n_ingroup,n_sing,nmatrix
 use energies,   only:angtot,etot,totmom,compute_energies
 use timestep,   only:dtmax,C_force,tolv
 use kdtree,     only:tree_accuracy
 use eos,        only:ieos,ipdv_heating,ishock_heating
 use setbinary,  only:set_binary
 use units,      only:set_units
 use mpiutils,   only:bcast_mpi,reduce_in_place_mpi
 use step_lf_global, only:init_step,step
 use testutils,      only:checkvalf,checkvalbuf,checkvalbuf_end
 use checksetup,     only:check_setup
 use timing,         only:getused,printused
 use subgroup,       only:subgroup_search,r_neigh,update_kappa
 use utils_subgroup, only:get_subgroup,get_binary
 use centreofmass,   only:reset_centreofmass
 integer, intent(inout) :: ntests,npass
 integer :: i,ierr,nfailed(4),nerr,nwarn
 integer :: merge_ij(3),merge_n
 integer :: gsize,sid,eid,prim,sec
 real    :: kappa1,kappa,semi
 real    :: m1,m2,a,ecc,incl,hacc1,hacc2,dt,dtext,t,dtnew,tolen,tolmom,tolang,tolecc
 real    :: angmomin,etotin,totmomin,omega,errmax,dtsinksink,tmax,eccfin,decc
 real    :: fxyz_sinksink(4,3),dsdt_sinksink(3,3) ! we only use 3 sink particles in the tests here
 real    :: xsec(3),vsec(3)
 real(kind=4) :: t1
 if (id==master) write(*,"(/,a)") '--> testing SDAR module : Kozai-Lidov effect'
 !
 !--no gas particles
 !
 call init_part()
 iverbose = 0
 tree_accuracy = 0.
 h_soft_sinksink = 0.
 ipdv_heating = 0
 ishock_heating = 0
 use_regnbody = .true.
 r_neigh = 10.
 use_fourthorder = .true.

 tolv = 1e-2

 !
 !--setup triple system with Kozai-Lidov resonance
 !
 npart = 0
 npartoftype = 0
 nptmass = 0
 m1    = 2.0
 m2    = 1.0
 a     = 1.0000
 ecc = 0.990000
 incl = 0.10/deg_to_rad
 hacc1  = 1e-4
 hacc2  = 1e-4
 C_force = 0.25
 omega = sqrt((m1+m2)/a**3)
 t = 0.
 call set_units(mass=1.d0,dist=1.d0,G=1.d0)
 call set_binary(m1,m2,a,ecc,hacc1,hacc2,xyzmh_ptmass,vxyz_ptmass,nptmass,ierr,&
                 posang_ascnode=0.0,arg_peri=0.0,incl=incl,mean_anomaly=179.999999,verbose=.false.)

 xsec(1:3) = xyzmh_ptmass(1:3,2)
 vsec(1:3) = vxyz_ptmass(1:3,2)
 m1 = 0.90
 m2 = 0.10
 a  = 0.00099431556644
 ecc = 0.90000
 incl = 1.5/deg_to_rad

 nptmass = nptmass - 1
 xyzmh_ptmass(:,2) = 0.
 vxyz_ptmass(:,2)  = 0.

 call set_binary(m1,m2,a,ecc,hacc1,hacc2,xyzmh_ptmass,vxyz_ptmass,nptmass,ierr,&
                 posang_ascnode=0.0,arg_peri=0.0,incl=incl,mean_anomaly=179.999999,verbose=.false.)

 xyzmh_ptmass(1:3,2) = xyzmh_ptmass(1:3,2) + xsec(1:3)
 vxyz_ptmass(1:3,2)  = vxyz_ptmass(1:3,2) + vsec(1:3)
 xyzmh_ptmass(1:3,3) = xyzmh_ptmass(1:3,3) + xsec(1:3)
 vxyz_ptmass(1:3,3)  = vxyz_ptmass(1:3,3) + vsec(1:3)

 call reset_centreofmass(npart,xyzh,vxyzu,nptmass,xyzmh_ptmass,vxyz_ptmass)

 if (ierr /= 0) nerr = nerr + 1

 !
 ! check that no errors occurred when setting up initial conditions
 !
 nfailed = 0
 call check_setup(nerr,nwarn)
 call checkval(nerr,0,0,nfailed(1),'no errors during setup')
 call update_test_scores(ntests,nfailed,npass)

 tolv = 1.e-2
 iverbose = 0
 ieos = 1
 !
 ! initialise forces
 !
 if (id==master) then
    call subgroup_search(nptmass,n_group,n_ingroup,n_sing,xyzmh_ptmass,vxyz_ptmass,&
                         group_info,bin_info,nmatrix)
    call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_sinksink,epot_sinksink,&
                             dtsinksink,0,0.,merge_ij,merge_n,dsdt_sinksink,&
                             group_info=group_info,bin_info=bin_info)
 endif
 fxyz_ptmass(:,1:nptmass) = 0.
 dsdt_ptmass(:,1:nptmass) = 0.
 call bcast_mpi(epot_sinksink)
 call bcast_mpi(dtsinksink)
 call bcast_mpi(group_info)
 call bcast_mpi(bin_info)

 fext(:,:) = 0.
 if (id==master) then
    fxyz_ptmass(:,1:nptmass) = fxyz_ptmass(:,1:nptmass) + fxyz_sinksink(:,1:nptmass)
    dsdt_ptmass(:,1:nptmass) = dsdt_ptmass(:,1:nptmass) + dsdt_sinksink(:,1:nptmass)
 endif
 call reduce_in_place_mpi('+',fxyz_ptmass(:,1:nptmass))
 call reduce_in_place_mpi('+',dsdt_ptmass(:,1:nptmass))

 call get_subgroup(group_info,1,sid,eid,gsize)
 call update_kappa(xyzmh_ptmass,vxyz_ptmass,bin_info,group_info,sid,eid,gsize)
 call get_binary(group_info,bin_info,2,3,kappa1,prim,sec,semi,kappa)

 call checkval(gsize,3,0,nfailed(1),'group size')
 call checkval(kappa,52.594244930316250,1e-14,nfailed(2),'kappa slow-down')
 call checkval(semi,9.9431556643988345E-004,1e-14,nfailed(3),'inner semi-major axis')

 do i=1,3
    call update_test_scores(ntests,nfailed(i:i),npass)
 enddo

 dt = 0.01

 dtmax = dt  ! required prior to derivs call, as used to set ibin

 !
 !--evolve this for a number of orbits
 !
 call compute_energies(t)
 etotin   = etot
 totmomin = totmom
 angmomin = angtot
 call bcast_mpi(etotin)
 call bcast_mpi(totmomin)
 call bcast_mpi(angmomin)
 ecc      = bin_info(2,2)
 call bcast_mpi(ecc)
 decc     = 0.09618

 tmax = 7.*3.63 ! 7 out binary periods
 t    = 0.
 errmax = 0.
 f_acc = 1.
 !
 !--integration loop
 !
 if (id==master) call getused(t1)
 call init_step(npart,t,dtmax)
 do while (t < tmax)
    dtext = dt
    call step(npart,npart,t,dt,dtext,dtnew)
    call compute_energies(t)
    errmax = max(errmax,abs(etot - etotin))
    t = t + dt
 enddo

 call compute_energies(t)

 if (id==master) call printused(t1)
 nfailed(:) = 0
 eccfin = 0.99617740539553523
 tolecc = 3e-5
 tolmom = 5.e-11
 tolang = 5.e-11
 tolen  = 8.e-6
 !
 !--check energy conservation
 !
 call checkval(angtot,angmomin,tolang,nfailed(1),'angular momentum')
 call checkval(totmom,totmomin,tolmom,nfailed(2),'linear momentum')
 call checkval(etotin+errmax,etotin,tolen,nfailed(3),'total energy')
 call checkval(eccfin-ecc,decc,tolecc,nfailed(4),'eccentricity')
 do i=1,4
    call update_test_scores(ntests,nfailed(i:i),npass)
 enddo

 use_regnbody = .false.
 call init_part()

end subroutine test_SDAR

!-----------------------------------------------------------------------
!+
!  Test sink particle surface force, simply that the acceleration
!  is the gradient of the potential
!+
!-----------------------------------------------------------------------
subroutine test_sink_potential(ntests,npass)
 use io,         only:id,master
 use testutils,  only:checkval,update_test_scores
 use ptmass,     only:get_accel_sink_gas,isink_potential
 use part,       only:npart,npartoftype,nptmass,xyzmh_ptmass,ihacc,iReff
 use units,      only:set_units
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(1)
 real :: phi1,phi2,phi,eps,x0(3)
 real :: dphidx,hi,xi,yi,zi,dumxi,dumyi,dumzi,fxi,fyi,fzi,rp

 if (id==master) write(*,"(/,a)") '--> testing sink particle surface force'
 nptmass = 1
 npart = 0
 npartoftype = 0
 hi = 0.
 x0 = [100.,100.,100.]
 rp = 2.
 isink_potential = 1
 ! place a single point mass at a random location
 xyzmh_ptmass(:,:)     = 0.
 xyzmh_ptmass(1:3,1)   = x0
 xyzmh_ptmass(4,1)     = 3.14159
 xyzmh_ptmass(ihacc,1) = 0.
 xyzmh_ptmass(iReff,1) = rp  ! surface radius = 2

 call set_units(mass=1.d0,dist=1.d0,G=1.d0)

 ! evaluate sink-gas acceleration at some position
 xi = x0(1) + 1.00001*rp
 yi = x0(2) + 1.*rp
 zi = x0(3) + 1.*rp
 fxi = 0.; fyi = 0.; fzi = 0.; phi = 0.
 call get_accel_sink_gas(nptmass,xi,yi,zi,hi,xyzmh_ptmass,fxi,fyi,fzi,phi)
 ! evaluate sink-gas potential at position +/- epsilon: phi (~27) is much larger
 ! than phi1 - phi (~fx*eps), so a one-sided difference with eps=1e-6 loses ~8
 ! digits to roundoff; a centred difference with eps=1e-4 is accurate to ~1e-9
 eps = 1.e-4
 dumxi = 0.; dumyi = 0.; dumzi = 0.; phi1 = 0.
 call get_accel_sink_gas(nptmass,xi+eps,yi,zi,hi,xyzmh_ptmass,dumxi,dumyi,dumzi,phi1)
 dumxi = 0.; dumyi = 0.; dumzi = 0.; phi2 = 0.
 call get_accel_sink_gas(nptmass,xi-eps,yi,zi,hi,xyzmh_ptmass,dumxi,dumyi,dumzi,phi2)
 ! get the derivative of phi and check it equals the acceleration
 dphidx = -(phi1 - phi2)/(2.*eps)

 call checkval(dphidx,fxi,5.e-9,nfailed(1),'dphi/dx = acceleration')
 call update_test_scores(ntests,nfailed(1:1),npass)

 ! reset options
 isink_potential = 0

end subroutine test_sink_potential

!-----------------------------------------------------------------------
!+
!  Test the Orbit Reconstructor^TM functionality on a grid of dvx and dvy
!+
!-----------------------------------------------------------------------
subroutine test_orbit_reconstructor_grid(ntests,npass,string)
 use dim,         only:use_sinktree,gr
 use io,          only:id,master
 use table_utils, only:linspace
 integer,          intent(inout) :: ntests,npass
 character(len=*), intent(in)    :: string
 integer, parameter :: ngrid = 5
 real :: dvxgrid(ngrid),dvygrid(ngrid),dxobs(3),dvobs(3)
 integer :: i,j
 real, parameter :: dv_tol = 1.e-12

 if (gr .or. use_sinktree) return
 if (id==master) write(*,"(/,a)") '--> testing Orbit Reconstructor^TM '//trim(string)
 call linspace(dvxgrid,-0.3,0.3)
 call linspace(dvygrid,-0.3,0.3)
 do i=1,ngrid
    do j=1,ngrid
       dxobs = [346.,-247.,0.]
       dvobs = [dvxgrid(i),dvygrid(j),0.]
       ! skip dvx = 0 and dvy = 0: cannot have semi-major axis of zero
       if (abs(dvobs(1)) <= dv_tol .and. abs(dvobs(2)) <= dv_tol .and. abs(dvobs(3)) <= dv_tol) cycle
       call test_orbit_reconstructor(ntests,npass,string,dxobs,dvobs)
    enddo
 enddo

end subroutine test_orbit_reconstructor_grid

!-----------------------------------------------------------------------
!+
!  Test the Orbit Reconstructor^TM functionality in set_orbit
!+
!-----------------------------------------------------------------------
subroutine test_orbit_reconstructor(ntests,npass,string,dxobs,dvobs)
 use io,             only:id,master,iverbose
 use part,           only:xyzmh_ptmass,vxyz_ptmass,ihacc,nptmass,npart,npartoftype,&
                          fxyz_ptmass,dsdt_ptmass,epot_sinksink
 use physcon,        only:pi
 use step_lf_global, only:step
 use ptmass,         only:get_accel_sink_sink
 use setorbit,       only:set_defaults_orbit,set_orbit,orbit_t,write_trajectory_to_file
 use orbits,         only:get_time_between_true_anomalies,get_dx_dv_ptmass
 use units,          only:in_code_units
 integer,          intent(inout) :: ntests,npass
 character(len=*), intent(in)    :: string
 real,             intent(in)    :: dxobs(3),dvobs(3)
 integer :: nfailed(5),merge_ij(1),merge_n,ierr,i
 real, parameter :: tol = 1.e-12, tol_step = 6.e-4
 real :: t,dtnew,dtext,tmax,dt,m1,m2,hacc1,hacc2,dx(3),dv(3),dx0(3),dv0(3),ftmp
 character(len=40) :: tmpstr
 type(orbit_t) :: binary

 nfailed = 0
 if (id==master) write(*,"(/,a)") '--> testing Orbit Reconstructor^TM '//trim(string)

 ! no gas
 npart = 0
 npartoftype = 0

 ! set up a default orbit
 m1 = 0.8; m2 = 0.3; hacc1 = 1.0; hacc2 = 1.0
 call set_defaults_orbit(binary)

 ! set up for an orbit reconstruction
 binary%input_type = 2
 do i=1,3
    write(binary%obs%dx(i),"(es12.4)") dxobs(i)
    write(binary%obs%dv(i),"(es12.4)") dvobs(i)
 enddo
 binary%flyby%d = '1200.0'

 ! retrieve the input separation and velocity difference
 do i=1,3
    dx0(i) = in_code_units(binary%obs%dx(i),ierr,unit_type='length')
    dv0(i) = in_code_units(binary%obs%dv(i),ierr,unit_type='velocity')
 enddo

 ! first, set the orbit with the input separation and velocity difference
 ! and check that this is really what was set up
 nptmass = 0
 call set_orbit(binary,m1,m2,hacc1,hacc2,xyzmh_ptmass,vxyz_ptmass,nptmass,.false.,ierr)
 nptmass = 0
 binary%input_type = 0
 ftmp = binary%f
 binary%f = binary%obs%f
 write(tmpstr,"(g0)") binary%a
 binary%elems%a = trim(adjustl(tmpstr))
 call set_orbit(binary,m1,m2,hacc1,hacc2,xyzmh_ptmass,vxyz_ptmass,nptmass,.false.,ierr)
 call checkval(ierr,0,0,nfailed(1),'no errors when setting up orbit')

 ! check that the separation and velocity difference at observed true anomaly are as expected
 call get_dx_dv_ptmass(xyzmh_ptmass,vxyz_ptmass,dx,dv)
 call checkval(3,dx,dx0,tol,nfailed(2),'input separation')
 call checkval(3,dv,dv0,tol,nfailed(3),'input velocity difference')

 ! now set up the orbit to reach this separation at t=tmax
 binary%input_type = 2
 binary%f = ftmp
 tmax = get_time_between_true_anomalies(m1+m2,binary%a,binary%e,binary%f,binary%obs%f)
 nptmass = 0
 call set_orbit(binary,m1,m2,hacc1,hacc2,xyzmh_ptmass,vxyz_ptmass,nptmass,.false.,ierr)
 call checkval(ierr,0,0,nfailed(4),'no errors when setting up orbit')

 iverbose = 1
 call get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,epot_sinksink,&
                          dtext,0,t,merge_ij,merge_n,dsdt_ptmass)

 ! evolve to tmax but with the substepping handling how many steps per orbit
 t = 0.
 dtext = epsilon(0.)
 dt = tmax
 call step(npart,npart,t,dt,dtext,dtnew)

 ! check that the separation and velocity difference at the end time are as expected
 call get_dx_dv_ptmass(xyzmh_ptmass,vxyz_ptmass,dx,dv)
 call checkval(3,dx,dx0,tol_step,nfailed(4),'separation at end time')
 call checkval(3,dv,dv0,tol_step,nfailed(5),'delta v at end time')

 call update_test_scores(ntests,nfailed,npass)
 iverbose = 0  ! reset verbosity

end subroutine test_orbit_reconstructor

!-----------------------------------------------------------------------
!+
!  Set units for tests so they work in both Newtonian and GR
!+
!-----------------------------------------------------------------------
subroutine set_units_for_tests(pos_fac,vel_fac,acc_fac)
 use units,   only:set_units,unit_velocity,udist,utime
 use physcon, only:solarm,au
 use dim,     only:gr
 real, intent(out) :: pos_fac,vel_fac
 real, intent(out), optional :: acc_fac
 real :: unit_vel_newtonian,unit_acc_newtonian

 ! set units for Newtonian case
 call set_units(mass=solarm,dist=au,G=1.d0)
 unit_vel_newtonian = unit_velocity
 unit_acc_newtonian = unit_velocity/utime

 ! set units for GR case
 if (gr) call set_units(mass=solarm,G=1.d0,c=1.d0)

 ! set conversion factors
 pos_fac = au/udist
 vel_fac = unit_vel_newtonian/unit_velocity
 if (present(acc_fac)) acc_fac = unit_acc_newtonian/(unit_velocity/utime)

end subroutine set_units_for_tests

end module testptmass
