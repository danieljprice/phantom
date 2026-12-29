!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module test
!
! Instead of running a simulation this routine, when called,
!   initiates a series of internal tests on the code
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: dim, io, io_summary, memory, mpiutils, options, testapr,
!   testcoala, testcooling, testcorotate, testdamping, testdem, testderivs,
!   testdivbproj, testdust, testeos, testexternf, testgeometry,
!   testgnewton, testgr, testgravity, testgrowth, testindtstep, testinfile,
!   testiorig, testkdtree, testkernel, testlinalg, testlum, testmpi,
!   testneigh, testnimhd, testnuclear, testorbits, testpart, testpoly,
!   testptmass, testradiation, testrwdump, testsedov, testsetdisc,
!   testsethier, testsetshape, testsetstar, teststep, testunits,
!   testvelfieldturb, testwind, timing
!
 implicit none
 public :: testsuite

 private

contains

subroutine testsuite(string,first,last,ntests,npass,nfail)
 use io,           only:iprint,id,master,iverbose,error
 use io_summary,   only:summary_initialise
 use testderivs,   only:test_derivs
 use testdivbproj, only:test_divb_projection
 use teststep,     only:test_step
 use testneigh,    only:test_neigh
 use testkdtree,   only:test_kdtree
 use testsedov,    only:test_sedov
 use testgravity,  only:test_gravity
 use testdust,     only:test_dust
 use testgrowth,   only:test_growth
 use testcoala,    only:test_coala
 use testpart,     only:test_part
 use testnimhd,    only:test_nonidealmhd
 use testapr,      only:test_apr
 use testkernel,   only:test_kernel
 use testptmass,   only:test_ptmass
 use testgr,       only:test_gr
 use testgnewton,  only:test_gnewton
 use testcorotate, only:test_corotate
 use testexternf,  only:test_externf
 use testindtstep, only:test_indtstep
 use testrwdump,   only:test_rwdump
 use testsetdisc,  only:test_setdisc
 use testsetstar,  only:test_setstar
 use testsethier,  only:test_sethier
 use testeos,      only:test_eos
 use testcooling,  only:test_cooling
 use testnuclear,  only:test_nuclear
 use testgeometry, only:test_geometry
 use testvelfieldturb, only:test_velfield_turb
 use testwind,     only:test_wind
 use testiorig,    only:test_iorig
 use testpoly,     only:test_poly
 use testdamping,  only:test_damping
 use testdem,      only:test_dem
 use testsetshape, only:test_setshape
 use testradiation,only:test_radiation
 use testunits,    only:test_units
 use testinfile,   only:test_infile
 use testorbits,   only:test_orbits
 use testlum,      only:test_lum
 use testmpi,      only:test_mpi
 use testlinalg,   only:test_linalg
 use timing,       only:get_timings,print_time
 use mpiutils,     only:barrier_mpi
 use dim,          only:do_radiation,use_apr,gr,mpi,use_sinktree,maxp_requested,gravity
 use memory,       only:deallocate_memory,allocate_memory
 character(len=*), intent(in)    :: string
 logical,          intent(in)    :: first,last
 integer,          intent(inout) :: ntests,npass,nfail
 logical :: testall,doneigh,dokdtree,doderivs,dokernel,dostep,dorwdump,docoala
 logical :: doptmass,dognewton,dosedov,doexternf,doindtstep,dogravity,dogeom,doturb
 logical :: dosetdisc,dosetstar,doeos,docooling,dodust,donimhd,docorotate,doany,dogrowth
 logical :: dogr,doradiation,dopart,dopoly,dompi,dohier,dodamp,dowind,dodem,doshape
 logical :: doiorig,doapr,dounits,dolum,dosinktree,doorbits,dolinalg,dodivb,doinfile,donuclear
 real(kind=4) :: twall1,tcpu1,twall2,tcpu2

 call summary_initialise

 iprint = 6
 iverbose = max(iverbose,2)
 if (first) then
    if (id==master) then
       write(*,"(/,a,/)") '--> RUNNING PHANTOM TEST SUITE'
       write(*,"(2x,a)") '"Nobody cares how fast you can calculate the wrong answer."'
       write(*,"(14x,a,/)") '-- Richard West (former UKAFF manager)'
       write(*,"(2x,a)") '"Trace, test and treat"'
       write(*,"(14x,a,/)") '-- South Korea'
       write(*,"(2x,a)") '"Testing a program demonstrates that it contains errors, never that it is correct"'
       write(*,"(14x,a,/)") '-- E. W. Dijkstra'
    endif
    ntests = 0
    npass  = 0
    nfail  = 0
 endif
 call get_timings(twall1,tcpu1)
 testall     = .false.
 dokernel    = .false.
 doneigh     = .false.
 dopart      = .false.
 dokdtree    = .false.
 doderivs    = .false.
 dostep      = .false.
 doptmass    = .false.
 dognewton   = .false.
 docorotate  = .false.
 dosedov     = .false.
 doexternf   = .false.
 doindtstep  = .false.
 dogravity   = .false.
 dorwdump    = .false.
 dosetdisc   = .false.
 dosetstar   = .false.
 doeos       = .false.
 dodust      = .false.
 dogrowth    = .false.
 donimhd     = .false.
 docooling   = .false.
 donuclear   = .false.
 dogeom      = .false.
 doturb      = .false.
 dogr        = .false.
 docoala     = .false.
 doradiation = .false.
 dopoly      = .false.
 dompi       = .false.
 dohier      = .false.
 dodamp      = .false.
 dodem       = .false.
 doshape     = .false.
 dowind      = .false.
 doapr       = .false.
 doiorig     = .false.
 dounits     = .false.
 doinfile    = .false.
 dolum       = .false.
 dosinktree  = .false.
 doorbits    = .false.
 dolinalg    = .false.
 dodivb      = .false.

 if (index(string,'deriv')     /= 0) doderivs    = .true.
 if (index(string,'grav')      /= 0) dogravity   = .true.
 if (index(string,'part')      /= 0) dopart      = .true.
 if (index(string,'polytrope') /= 0) dogravity   = .true.
 if (index(string,'directsum') /= 0) dogravity   = .true.
 if (index(string,'dust')      /= 0) dodust      = .true.
 if (index(string,'growth')    /= 0) dogrowth    = .true.
 if (index(string,'nimhd')     /= 0) donimhd     = .true.
 if (index(string,'dump')      /= 0) dorwdump    = .true.
 if (index(string,'ptmass')    /= 0) doptmass    = .true.
 if (index(string,'cool')      /= 0) docooling   = .true.
 if (index(string,'nuclear')   /= 0) donuclear   = .true.
 if (index(string,'geom')      /= 0) dogeom      = .true.
 if (index(string,'turb')      /= 0) doturb      = .true.
 if (index(string,'gr')        /= 0) dogr        = .true.
 if (index(string,'coala')     /= 0) docoala      = .true.
 if (index(string,'rad')       /= 0) doradiation = .true.
 if (index(string,'poly')      /= 0) dopoly      = .true.
 if (index(string,'mpi')       /= 0) dompi       = .true.
 if (index(string,'hier')      /= 0) dohier      = .true.
 if (index(string,'damp')      /= 0) dodamp      = .true.
 if (index(string,'dem')       /= 0) dodem       = .true.
 if (index(string,'shape')     /= 0) doshape     = .true.
 if (index(string,'wind')      /= 0) dowind      = .true.
 if (index(string,'iorig')     /= 0) doiorig     = .true.
 if (index(string,'ptmass')    /= 0) doptmass    = .true.
 if (index(string,'apr')       /= 0) doapr       = .true.
 if (index(string,'units')     /= 0) dounits     = .true.
 if (index(string,'infile')    /= 0) doinfile    = .true.
 if (index(string,'sinktree')  /= 0) dosinktree  = .true.
 if (index(string,'orbits')    /= 0) doorbits    = .true.
 if (index(string,'divb')      /= 0) dodivb      = .true.

 doany = any((/doderivs,dogravity,dodust,dogrowth,donimhd,dorwdump,&
               doptmass,docooling,dogeom,dogr,docoala,doradiation,&
               dopart,dopoly,dohier,dodamp,dodem,doshape,dowind,doiorig,doapr,dounits,&
               dolum,doorbits,dodivb,doinfile,donuclear,doturb/))

 select case(trim(string))
 case('kernel','kern')
    dokernel = .true.
 case('neigh','tree')
    doneigh = .true.
 case('kdtree','revtree')
    dokdtree = .true.
 case('step')
    dostep = .true.
 case('ptmass','fsi','chinchen','coin')
    doptmass = .true.
 case('gnewton')
    dognewton = .true.
 case('corotate','corot','coriolis','centrifugal')
    docorotate = .true.
 case('externf','extern','extf')
    doexternf = .true.
 case('sedov','blast')
    dosedov = .true.
 case('indtstep','ind')
    doindtstep = .true.
 case('gravity','grav','plummer','hernquist','fmm','taylorseries','directsum','selfgrav_comp')
    dogravity = .true.
 case('dump','rwdump','dumprw')
    dorwdump = .true.
 case('setdisc','disc')
    dosetdisc = .true.
 case('setstar','star')
    dosetstar = .true.
 case('eos')
    doeos = .true.
 case('dust')
    dodust = .true.
 case('gr')
    dogr = .true.
 case('growth')
    dogrowth = .true.
 case('nimhd')
    donimhd = .true.
 case('wind')
    dowind = .true.
 case('iorig')
    doiorig = .true.
 case('mpi')
    dompi = .true.
 case('apr')
    doapr = .true.
 case('units')
    dounits = .true.
 case('infile','options')
    doinfile = .true.
 case('orbits')
    doorbits = .true.
 case('lum')
    dolum = .true.
 case('sinktree')
    dosinktree = .true.
 case('linalg')
    dolinalg = .true.
 case('divb')
    dodivb = .true.
 case default
    if (.not.doany) testall = .true.
 end select
 call set_default_options_testsuite(iverbose) ! set defaults

!
!--apr test
!
 if (use_apr .and. (doapr .or. testall)) call test_apr(ntests,npass)

!
!--test kernel module
!

 if (dokernel.or.testall) then
    call test_kernel(ntests,npass)
 endif
!
!--test of neighbour finding module
!
 if (doneigh.or.testall) then
    call test_neigh(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of part module
!
 if (dopart .or. testall) then
    call test_part(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of derivs module
!
 if (doderivs.or.testall) then
    call test_derivs(ntests,npass,string)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of equation of state module
!
 if (doeos.or.testall) then
    call test_eos(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of equation of state module
!
 if (docooling.or.testall) then
    call test_cooling(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of nuclear burning module
!
 if (donuclear.or.testall) then
    call test_nuclear(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of kdtree module
!
 if (dokdtree.or.testall) then
    call test_kdtree(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of self-gravity
!
 if (dogravity.or.testall) then
    call test_gravity(ntests,npass,string)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of dust module
!
 if (dodust.or.testall) then
    call test_dust(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of dust growth module
!
 if (dogrowth.or.testall) then
    call test_growth(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of COALA growth solver
!
 if (docoala.or.testall) then
    call test_coala(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of non-ideal MHD
!
 if (donimhd.or.testall) then
    call test_nonidealmhd(ntests,npass,string)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of readwrite_dumps module
!
 if (dorwdump.or.testall) then
    call test_rwdump(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of step module
!
 if (dostep.or.testall) then
    call test_step(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of ind tstep module
!
 if (doindtstep.or.testall) then
    call test_indtstep(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of units module
!
 if (dounits.or.testall) then
    call test_units(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of parameter file handling
!
 if (doinfile.or.testall) then
    call test_infile(ntests,npass)
 endif
!
!--test of orbits utilities
!
 if (doorbits.or.testall) then
    call test_orbits(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of external forces module
!
 if (doexternf.or.testall) then
    call test_externf(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of ptmass module
!
 if (doptmass.or.testall) then
    call test_ptmass(ntests,npass,string)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of mpi modules (if mpi is enabled)
!
 if ((dompi.or.testall) .and. mpi) then
    call test_mpi(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--gr unit tests (if gr is enabled)
!
 if ((dogr.or.testall) .and. gr) then
    call test_gr(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of gnewton module (skip if gr=yes)
!
 if ((dognewton.or.testall) .and. .not.gr) then
    call test_gnewton(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of corotate module (skip if gr=yes)
!
 if ((docorotate.or.testall) .and. .not.gr) then
    call test_corotate(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of set_disc module
!
 if (dosetdisc.or.testall) then
    call test_setdisc(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of set_star module
!
 if (dosetstar.or.testall) then
    call test_setstar(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of set_hier module
!
 if (dohier.or.testall) then
    call test_sethier(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of geometry module
!
 if (dogeom.or.testall) then
    call test_geometry(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of turbulent velocity field generator
!
 if (doturb.or.testall) then
    call test_velfield_turb(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of polynomial solvers
!
 if (dopoly.or.testall) then
    call test_poly(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of linear algebra module
!
 if (dolinalg.or.testall) then
    call test_linalg(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--adjoint div B projection
!
 if (dodivb.or.testall) then
    call test_divb_projection(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of damping module
!
 if (dodamp.or.testall) then
    call test_damping(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of dem contacts
!
 if (dodem.or.testall) then
    call test_dem(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of setting up bodies of non-spherical shape
!
 if (doshape.or.testall) then
    call test_setshape(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of radiation module
!
 if (doradiation.or.testall) then
    call test_radiation(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of wind module
!
 if (dowind.or.testall) then
    call test_wind(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of particle id
!
 if (doiorig .or. testall) then
    call test_iorig(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of luminosity output
!
 if (dolum.or.testall) then
    call test_lum(ntests,npass)
    call set_default_options_testsuite(iverbose) ! restore defaults
 endif
!
!--test of sink in tree (needs self-gravity)
!
 use_sinktree = dosinktree .and. gravity
 if ((dosinktree.or.testall) .and. use_sinktree) then
    call allocate_memory(int8(maxp_requested),reallocation=.true.)
    call test_gravity(ntests,npass,string)
    if (string /= 'sinktreegrav') call test_ptmass(ntests,npass,string)
    call set_default_options_testsuite(iverbose) ! restore defaults
    use_sinktree = .false.
 endif

!
!--now do a "real" calculation, putting it all together (Sedov blast wave)
!
 if (dosedov.or.testall) then
    call test_sedov(ntests,npass)
 endif

 if (last .and. id==master) then
    nfail = max(ntests - npass,0)
    write(*,"(/,a)") '<-- testing complete'
    call get_timings(twall2,tcpu2)
    call print_time(twall2-twall1,'total wall time = ')
    call print_time(tcpu2-tcpu1,  'total cpu time  = ')
    if (ntests > 0) then
       write(*,"(/,a,2(/,a,i3,a,i3,1x,2pf5.1,'%'),/)") &
        'SUMMARY OF ALL TESTS:', &
        'PASSED: ',npass,' of ',ntests,npass/real(ntests), &
        'FAILED: ',nfail,' of ',ntests,nfail/real(ntests)
    endif

    if (nfail==0) then
       write(*,"(5(a,/))") &
          " ____   _    ____ ____  ", &
          "|  _ \ / \  / ___/ ___| ", &
          "| |_) / _ \ \___ \___ \ ", &
          "|  __/ ___ \ ___) |__) |", &
          "|_| /_/   \_\____/____/ "

       write(*,"(a)") 'TEST SUITE PASSED'
       call system("say fantastic!")
    else
       write(*,"(5(a,/))") &
          " _____ _    ___ _     ", &
          "|  ___/ \  |_ _| |    ", &
          "| |_ / _ \  | || |    ", &
          "|  _/ ___ \ | || |___ ", &
          "|_|/_/   \_\___|_____|"
       write(*,"(a)") 'TEST SUITE FAILED'
       call system("say fail")
    endif
 endif

end subroutine testsuite

!--Short subroutine to reset default options & iverbose
!  (note: iverbose is not set in set_default_options)
subroutine set_default_options_testsuite(iverbose)
 use options, only:set_default_options,iopacity_type
 integer, intent(inout) :: iverbose

 iverbose = max(iverbose,2)
 call set_default_options ! restore defaults
 iopacity_type = 0 ! do not use opacity tables in test suite

end subroutine set_default_options_testsuite

end module test
