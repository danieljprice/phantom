!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testeos
!
! Unit tests of the equation of state module
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: dim, eos, eos_barotropic, eos_gasradrec, eos_helmholtz,
!   eos_idealplusrad, eos_potekhin, eos_tillotson, io, ionization_mod,
!   mpiutils, part, physcon, table_utils, test_eos_stam,
!   testeos_stratified, testutils, units
!
 implicit none
 public :: test_eos
 public :: test_helmholtz ! to avoid compiler warning for unused routine

 private
 logical :: use_rel_tol = .true.

contains
!----------------------------------------------------------
!+
!  unit tests of equation of state module
!+
!----------------------------------------------------------
subroutine test_eos(ntests,npass)
 use io,            only:id,master,stdout
 use physcon,       only:solarm
 use units,         only:set_units
 use eos_gasradrec, only:irecomb
 use testeos_stratified, only:test_eos_stratified
 use test_eos_stam, only:run_test_stam
 use dim,           only:gr,do_radiation
 use eos,           only:eos_works_with_gr
 integer, intent(inout) :: ntests,npass

 if (id==master) write(*,"(/,a,/)") '--> TESTING EQUATION OF STATE MODULE'

 call set_units(mass=solarm,dist=1.d16,G=1.d0)

 !
 ! perform tests that can be applied to most equations of state
 !
 if (.not.do_radiation .and. (.not.gr .or. eos_works_with_gr(17))) call test_potekhin(ntests, npass)
 call test_all(ntests,npass)

 !
 ! unit tests for particular equations of state below
 !
 !  call test_helmholtz(ntests, npass)
 call test_idealplusrad(ntests, npass)

 ! skip tests of equations of state that cannot be used with GR
 if (.not.gr .or. eos_works_with_gr(20)) then
    do irecomb = 0,3
       call test_hormone(ntests,npass)
       call test_cs_is_dpdrho(ntests,npass,20)
    enddo
 endif

 if (.not.gr .or. eos_works_with_gr(7)) call test_eos_stratified(ntests,npass)
 if (.not.gr .or. eos_works_with_gr(24)) call run_test_stam(ntests,npass)

 if (id==master) write(*,"(/,a)") '<-- EQUATION OF STATE TEST COMPLETE'

end subroutine test_eos

!----------------------------------------------------------
!+
!  test that the initialisation of all eos works correctly
!+
!----------------------------------------------------------
subroutine test_all(ntests, npass)
 use eos,       only:maxeos,init_eos,isink,polyk,polyk2,qfacdisc,&
                     ierr_file_not_found,ierr_option_conflict,&
                     eos_is_not_implemented,eos_works_with_radiation,eos_works_with_gr
 use io,        only:id,master
 use testutils, only:checkval,update_test_scores
 use dim,       only:do_radiation,gr
 use part,      only:xyzmh_ptmass,vxyz_ptmass,nptmass
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(1)
 integer :: ierr,ieos,correct_answer
 character(len=20) :: pdir
 logical :: got_phantom_dir
 integer, parameter :: eos_to_test_for_u_from_Prho(3)=(/2,5,12/)

 nfailed = 0

 ! ieos=6 is for an isothermal disc around a sink particle, use isink=1
 isink = 1
 nptmass = 1
 xyzmh_ptmass(:,1) = 0.
 xyzmh_ptmass(4,1) = 1.
 vxyz_ptmass(:,1) = 0.

 ! ieos=8, barotropic eos, requires polyk to be set to avoid undefined
 polyk = 0.1
 polyk2 = 0.1
 qfacdisc = 0.5

 ! ieos=10 and 15, MESA and Helmholtz eos, require table read from files
 call get_environment_variable('PHANTOM_DIR',pdir)
 got_phantom_dir = (len_trim(pdir) > 0)

 do ieos=1,maxeos
    ! skip equations of state that are not implemented
    if (eos_is_not_implemented(ieos)) cycle
    if (ieos==24) cycle ! skip Stamatellos/Lombardi -tested separately
    if (gr .and. .not.eos_works_with_gr(ieos)) cycle
    if (id==master) write(*,"(/,a,i2)") '--> testing equation of state ',ieos
    call init_eos(ieos,ierr)
    correct_answer = 0
    if (ieos==10 .and. ierr /= 0 .and. .not. got_phantom_dir) cycle ! skip mesa
    if (ieos==15 .and. ierr /= 0 .and. .not. got_phantom_dir) cycle ! skip helmholtz
    if (ieos==16 .and. ierr /= 0 .and. .not. got_phantom_dir) cycle ! skip Shen

    if (do_radiation .and. (.not. eos_works_with_radiation(ieos))) correct_answer = ierr_option_conflict
    call checkval(ierr,correct_answer,0,nfailed(1),'eos initialisation')
    call update_test_scores(ntests,nfailed,npass)
    !
    !--check u(P,rho) is inverse of P(u,rho) where implemented
    !
    if (any(eos_to_test_for_u_from_Prho==ieos)) then
       call test_u_from_Prho(ntests,npass,ieos)
    endif
    !
    !--check pressure is a continuous function
    !
    call test_p_is_continuous(ntests,npass,ieos)
    !
    !--check sound speed is consistent with the pressure
    !
    if (.not.gr) call test_cs_is_dpdrho(ntests,npass,ieos)
 enddo

end subroutine test_all

!----------------------------------------------------------------------------
!+
!  test that the routine to solve for u from pressure and density works
!+
!----------------------------------------------------------------------------
subroutine test_u_from_Prho(ntests,npass,ieos)
 use io,               only:id,master,stdout
 use eos,              only:equationofstate,calc_temp_and_ene,gamma
 use testutils,        only:checkval,checkvalbuf_start,checkvalbuf,checkvalbuf_end,update_test_scores
 use units,            only:unit_density,unit_ergg
 use table_utils,      only:logspace
 integer, intent(inout) :: ntests,npass
 integer, intent(in)    :: ieos
 integer                :: npts,ierr,i,j,nfail(1),ncheck(1)
 real                   :: rhoi,eni,pri,ponrhoi,spsoundi,dum,tempi,tol,en_back
 real                   :: errmax(1)
 real, allocatable      :: rhogrid(:),ugrid(:)

 gamma = 5./3.
 npts = 50
 allocate(rhogrid(npts),ugrid(npts))
 if (ieos == 24) then
    call logspace(rhogrid,1e-24,1e0) ! cgs
    call logspace(ugrid,53020000.0,1.877E+14)  ! cgs
 else
    call logspace(rhogrid,1e-30,1e1) ! cgs
    call logspace(ugrid,1e-20,1e-4)  ! cgs
 endif

 dum = 0.
 tol = 1.e-15
 nfail = 0; ncheck = 0; errmax = 0.

 over_grid: do i=1,npts
    do j=1,npts
       ! get u from P, rho
       rhoi  = rhogrid(i)/unit_density
       eni   = ugrid(i)/unit_ergg
       tempi = -1. ! no initial guess
       call equationofstate(ieos,ponrhoi,spsoundi,rhoi,dum,dum,dum,tempi,eni)
       pri = ponrhoi * rhoi

       call calc_temp_and_ene(ieos,rhoi,pri,en_back,tempi,ierr) ! out = energy and temp
       if (ierr /= 0) exit over_grid

       call checkvalbuf(ugrid(i),real(en_back*unit_ergg),tol,'recovery of u(rho,P)',nfail(1),ncheck(1),errmax(1),use_rel_tol)
    enddo
 enddo over_grid

 if (ierr == 0) then
    call checkvalbuf_end('recovery of u(rho,P)',ncheck(1),nfail(1),errmax(1),tol)
    call update_test_scores(ntests,nfail,npass)
 else
    if (id==master) write(*,"(a)") ' skipped: not implemented for this eos'
 endif

end subroutine test_u_from_Prho

!----------------------------------------------------------------------------
!+
!  test ideal gas plus radiation eos: Check that P, T calculated from rho, u gives back
!  rho, u (assume fixed composition)
!+
!----------------------------------------------------------------------------
subroutine test_idealplusrad(ntests, npass)
 use io,               only:id,master,stdout
 use eos,              only:init_eos,equationofstate,get_entropy,get_p_from_rho_s
 use eos_idealplusrad, only:get_idealplusrad_enfromtemp,get_idealplusrad_pres,&
                            get_idealgasplusrad_tempfrompres
 use testutils,        only:checkval,checkvalbuf_start,checkvalbuf,checkvalbuf_end,update_test_scores
 use units,            only:unit_density,unit_pressure,unit_ergg
 use physcon,          only:Rg
 integer, intent(inout) :: ntests,npass
 integer                :: npts,ieos,ierr,i,j,iwarm,niter
 integer                :: nfail(8),ncheck(8)
 real                   :: rhocodei,gamma,presi,dum,csound,eni,temp,ponrhoi,mu,tol
 real                   :: errmax(8),pres2,code_eni,pres_code,p_rec,temp_guess,s_code
 real                   :: tol_s
 real, allocatable      :: rhogrid(:),Tgrid(:)

 if (id==master) write(*,"(/,a)") '--> testing ideal gas + radiation equation of state'

 ieos = 12
 mu = 0.6

 call get_rhoT_grid(npts,rhogrid,Tgrid)
 dum = 0.
 tol = 2.e-15
 tol_s = 1.e-12
 nfail = 0; ncheck = 0; errmax = 0.
 call init_eos(ieos,ierr)
 do i=1,npts
    do j=1,npts
       call get_idealplusrad_enfromtemp(rhogrid(i),Tgrid(j),mu,eni)
       call get_idealplusrad_pres(rhogrid(i),Tgrid(j),mu,presi)

       rhocodei  = rhogrid(i)/unit_density
       pres_code = presi/unit_pressure

       code_eni = eni/unit_ergg
       temp = eni*mu/Rg
       call equationofstate(ieos,ponrhoi,csound,rhocodei,dum,dum,dum,temp,code_eni,mu_local=mu,gamma_local=gamma)
       pres2 = ponrhoi * rhocodei * unit_pressure

       call checkvalbuf(temp,Tgrid(j),tol,'T from rho, u',nfail(1),ncheck(1),errmax(1),use_rel_tol)
       call checkvalbuf(pres2,presi,tol,'P from rho, u',nfail(2),ncheck(2),errmax(2),use_rel_tol)

       do iwarm=0,1
          temp_guess = 1.
          if (iwarm==1) temp_guess = Tgrid(j)
          call get_idealgasplusrad_tempfrompres(presi,rhogrid(i),mu,temp_guess)
          call checkvalbuf(temp_guess,Tgrid(j),tol,'T from rho, P',nfail(3+iwarm),ncheck(3+iwarm),errmax(3+iwarm),use_rel_tol)
       enddo

       s_code = get_entropy(rhocodei,pres_code,mu,ieos)
       do iwarm=0,1
          temp_guess = 1.
          if (iwarm==1) temp_guess = Tgrid(j)
          call get_p_from_rho_s(ieos,s_code,rhocodei,mu,p_rec,temp_guess,niter_out=niter)
          call checkvalbuf(temp_guess,Tgrid(j),tol_s,'T from rho, S',nfail(5+iwarm),ncheck(5+iwarm),errmax(5+iwarm),use_rel_tol)
          call checkvalbuf(p_rec,pres_code,tol_s,'P from rho, S',nfail(7+iwarm),ncheck(7+iwarm),errmax(7+iwarm),use_rel_tol)
       enddo
    enddo
 enddo
 call checkvalbuf_end('T from rho, u',ncheck(1),nfail(1),errmax(1),tol)
 call checkvalbuf_end('P from rho, u',ncheck(2),nfail(2),errmax(2),tol)
 call checkvalbuf_end('T from rho, P (cold)',ncheck(3),nfail(3),errmax(3),tol)
 call checkvalbuf_end('T from rho, P (warm)',ncheck(4),nfail(4),errmax(4),tol)
 call checkvalbuf_end('T from rho, S (cold)',ncheck(5),nfail(5),errmax(5),tol_s)
 call checkvalbuf_end('T from rho, S (warm)',ncheck(6),nfail(6),errmax(6),tol_s)
 call checkvalbuf_end('P from rho, S (cold)',ncheck(7),nfail(7),errmax(7),tol_s)
 call checkvalbuf_end('P from rho, S (warm)',ncheck(8),nfail(8),errmax(8),tol_s)
 call update_test_scores(ntests,nfail,npass)

 if (id==master) then
    call benchmark_idealplusrad_kernel(npts,rhogrid,Tgrid,mu,ieos,.true.,.false.,'get_idealgasplusrad_tempfrompres (cold)')
    call benchmark_idealplusrad_kernel(npts,rhogrid,Tgrid,mu,ieos,.false.,.false.,'get_idealgasplusrad_tempfrompres (warm)')
    call benchmark_idealplusrad_kernel(npts,rhogrid,Tgrid,mu,ieos,.true.,.true.,'get_p_from_rho_s (cold)')
    call benchmark_idealplusrad_kernel(npts,rhogrid,Tgrid,mu,ieos,.false.,.true.,'get_p_from_rho_s (warm)')
 endif

 deallocate(rhogrid,Tgrid)

end subroutine test_idealplusrad

!----------------------------------------------------------------------------
!+
!  Benchmark one ideal gas + radiation kernel over the rho-T grid
!+
!----------------------------------------------------------------------------
subroutine benchmark_idealplusrad_kernel(npts,rhogrid,Tgrid,mu,ieos,warm,entropy,label)
 use io,               only:id,master
 use eos,              only:get_entropy,get_p_from_rho_s
 use eos_idealplusrad, only:get_idealplusrad_pres,get_idealgasplusrad_tempfrompres
 use units,            only:unit_density,unit_pressure
 integer,          intent(in) :: npts,ieos
 real,             intent(in) :: rhogrid(npts),Tgrid(npts),mu
 logical,          intent(in) :: warm,entropy
 character(len=*), intent(in) :: label
 integer, parameter            :: nrepeat = 10
 integer                       :: i,j,irep,ncall,niter,niter_sum,niter_max
 integer                       :: n_zero
 real                          :: t1,t2,temp_guess,p_rec,us_per_call,p_code
 real, allocatable             :: pres_cgs(:,:),rhocode(:,:),s_code(:,:)

 if (id /= master) return

 allocate(pres_cgs(npts,npts),rhocode(npts,npts),s_code(npts,npts))
 do i=1,npts
    do j=1,npts
       rhocode(i,j) = rhogrid(i)/unit_density
       call get_idealplusrad_pres(rhogrid(i),Tgrid(j),mu,pres_cgs(i,j))
       p_code = pres_cgs(i,j)/unit_pressure
       if (entropy) s_code(i,j) = get_entropy(rhocode(i,j),p_code,mu,ieos)
    enddo
 enddo

 ncall = npts*npts*nrepeat
 niter_sum = 0
 niter_max = 0
 n_zero = 0
 call cpu_time(t1)
 do irep=1,nrepeat
    do i=1,npts
       do j=1,npts
          niter = 0
          temp_guess = 1.
          if (warm) temp_guess = Tgrid(j)
          if (entropy) then
             call get_p_from_rho_s(ieos,s_code(i,j),rhocode(i,j),mu,p_rec,temp_guess,niter_out=niter)
             if (niter==0) n_zero = n_zero + 1
          else
             call get_idealgasplusrad_tempfrompres(pres_cgs(i,j),rhogrid(i),mu,temp_guess)
          endif
          niter_sum = niter_sum + niter
          niter_max = max(niter_max,niter)
       enddo
    enddo
 enddo
 call cpu_time(t2)

 us_per_call = (t2-t1)/real(ncall)*1.e6
 if (entropy) then
    write(*,'(a,f12.6,a,i0,a,i0,a,i0)') '   mean niter = ',real(niter_sum)/real(ncall),'  max niter = ',niter_max,&
         '  niter=0 on ',n_zero,'/',ncall
 endif
 write(*,'(1x,a,1x,f10.2,a)') trim(label),us_per_call,' us/call'

 deallocate(pres_cgs,rhocode,s_code)

end subroutine benchmark_idealplusrad_kernel

!----------------------------------------------------------------------------
!+
!  test HORMONE eos's: Check that P, T calculated from rho, u gives back
!  rho, u
!+
!----------------------------------------------------------------------------
subroutine test_hormone(ntests, npass)
 use io,             only:id,master,stdout
 use eos,            only:init_eos,equationofstate,get_cv
 use eos_gasradrec,  only:calc_uT_from_rhoP_gasradrec,calc_uP_from_rhoT_gasradrec
 use ionization_mod, only:get_erec_cveff
 use testutils,      only:checkval,checkvalbuf_start,checkvalbuf,checkvalbuf_end,update_test_scores
 use units,          only:unit_density,unit_pressure,unit_ergg
 use dim,            only:do_radiation
 use physcon,        only:Rg
 integer, intent(inout) :: ntests,npass
 integer                :: npts,ieos,ierr,i,j,nfail(8),ncheck(8)
 real                   :: imu,mu,eni_code,presi,pres2,dum,csound,eni,tempi,gamma_eff
 real                   :: ponrhoi,X,Z,tol,errmax(8),eni2,rhocodei,gamma,mu2,cv1,cv2,cv3,cveff,erec
 real, allocatable      :: rhogrid(:),Tgrid(:)

 if (id==master) write(*,"(/,a)") '--> testing HORMONE equation of states'

 ieos = 20
 X = 0.69843
 Z = 0.01426

 call get_rhoT_grid(npts,rhogrid,Tgrid)

 ! Testing
 dum = 0.
 tol = 3.e-14
 tempi = -1.
 mu2 = 0.
 gamma_eff = 0.
 nfail = 0; ncheck = 0; errmax = 0.
 call init_eos(ieos,ierr)
 do i=1,npts
    do j=1,npts
       gamma = 5./3.
       ! Get mu, u, P from rho, T
       call calc_uP_from_rhoT_gasradrec(rhogrid(i),Tgrid(j),X,1.-X-Z,eni,presi,imu,do_radiation=do_radiation)
       mu = 1./imu
       call get_erec_cveff(log10(rhogrid(i)),Tgrid(j),X,1.-X-Z,erec,cveff)
       cv1 = (cveff*Rg + erec/Tgrid(j)) /unit_ergg

       ! Recalculate P, T from rho, u
       tempi = 1.
       eni_code = eni/unit_ergg
       rhocodei = rhogrid(i)/unit_density
       call equationofstate(ieos,ponrhoi,csound,rhocodei,0.,0.,0.,tempi,eni_code,&
                            mu_local=mu2,Xlocal=X,Zlocal=Z,gamma_local=gamma_eff)  ! mu and gamma_eff are outputs
       pres2 = ponrhoi * rhocodei * unit_pressure
       cv2 = get_cv(20,rhocodei,eni_code,mu,X,Z)
       cv3 = eni_code/tempi
       call checkvalbuf(mu2,mu,tol,'mu from rho, u',nfail(1),ncheck(1),errmax(1),use_rel_tol)
       call checkvalbuf(tempi,Tgrid(j),tol,'T from rho, u',nfail(2),ncheck(2),errmax(2),use_rel_tol)
       call checkvalbuf(pres2,presi,tol,'P from rho, u',nfail(3),ncheck(3),errmax(3),use_rel_tol)
       call checkvalbuf(cv2,cv1,tol,'cv from rho, u',nfail(7),ncheck(7),errmax(7),use_rel_tol)
       if (do_radiation) call checkvalbuf(cv3,cv1,tol,'cv = u/T',nfail(8),ncheck(8),errmax(8),use_rel_tol)

       ! Recalculate u, T, mu from rho, P
       call calc_uT_from_rhoP_gasradrec(rhogrid(i),presi,X,1.-X-Z,tempi,eni2,mu2,ierr,do_radiation=do_radiation)
       call checkvalbuf(mu2,mu,tol,'mu from rho, P',nfail(4),ncheck(4),errmax(4),use_rel_tol)
       call checkvalbuf(tempi,Tgrid(j),tol,'T from rho, P',nfail(5),ncheck(5),errmax(5),use_rel_tol)
       call checkvalbuf(eni2,eni,tol,'u from rho, P',nfail(6),ncheck(6),errmax(6),use_rel_tol)
    enddo
 enddo
 call checkvalbuf_end('mu from rho, u',ncheck(1),nfail(1),errmax(1),tol)
 call checkvalbuf_end('T from rho, u',ncheck(2),nfail(2),errmax(2),tol)
 call checkvalbuf_end('P from rho, u',ncheck(3),nfail(3),errmax(3),tol)
 call checkvalbuf_end('mu from rho, P',ncheck(4),nfail(4),errmax(4),tol)
 call checkvalbuf_end('T from rho, P',ncheck(5),nfail(5),errmax(5),tol)
 call checkvalbuf_end('u from rho, P',ncheck(6),nfail(6),errmax(6),tol)
 call checkvalbuf_end('cv from rho, u',ncheck(7),nfail(7),errmax(7),tol)
 if (do_radiation) call checkvalbuf_end('cv = u/T',ncheck(8),nfail(8),errmax(8),tol)
 call update_test_scores(ntests,nfail,npass)

end subroutine test_hormone

!----------------------------------------------------------------------------
!+
!  Helper routine to allocate density and temperature grids
!+
!----------------------------------------------------------------------------
subroutine get_rhoT_grid(npts,rhogrid,Tgrid)
 integer,           intent(out) :: npts
 real, allocatable, intent(out) :: rhogrid(:),Tgrid(:)
 integer :: i
 real :: logQmin,logQmax,logTmin,logTmax
 real :: delta_logQ,delta_logT,logQi,logTi

 ! Initialise grids in Q and T (cgs units)
 npts = 100
 logQmin = -10.
 logQmax = 2.
 logTmin = 2.
 logTmax = 8.

 ! Note: logQ = logrho - 2logT + 12 in cgs units
 delta_logQ = (logQmax-logQmin)/real(npts-1)
 delta_logT = (logTmax-logTmin)/real(npts-1)

 allocate(rhogrid(npts),Tgrid(npts))
 do i=1,npts
    logQi = logQmin + (i-1)*delta_logQ
    logTi = logTmin + (i-1)*delta_logT
    rhogrid(i) = 10.**( logQi + 2.*logTi - 12. )
    Tgrid(i) = 10.**logTi
 enddo

end subroutine get_rhoT_grid

!----------------------------------------------------------------------------
!+
!  test that the sound speed returned by the equation of state is the
!  adiabatic sound speed implied by the pressure, using central differences.
!  For an equation of state P(rho,u), along an adiabat du = P/rho^2 drho, so
!
!    cs^2 = (dP/drho)_u + P/rho^2 (dP/du)_rho
!
!  which holds whether or not the equation of state is thermodynamically
!  consistent. For isothermal or barotropic equations of state cs^2 = dP/drho
!+
!----------------------------------------------------------------------------
subroutine test_cs_is_dpdrho(ntests,npass,ieos)
 use eos,       only:eos_requires_isothermal,get_u_from_rhoT,gmw
 use testutils, only:checkvalbuf,checkvalbuf_end,update_test_scores
 use units,     only:unit_density
 integer, intent(inout) :: ntests,npass
 integer, intent(in)    :: ieos
 real,    parameter :: rho_cgs(3) = (/1.e-12,1.e-9,1.e-6/), temp(4) = (/1.e3,1.e4,1.e5,1.e6/)
 real,    parameter :: eps = 1.e-4
 integer :: i,j,nfailed(1),ncheck
 real    :: rhoi,ui,p0,cs,pp,pm,cs_dummy,dpdrho,dpdu,cs2_fd,errmax,tol,tmin
 logical :: isothermal

 tol  = 1.e-6
 tmin = 0.
 select case(ieos)
 case(4)
    return  ! isothermal eos for GR, where cs is defined relativistically
 case(11)
    return  ! P = 0, with cs set to sqrt(polyk)
 case(15,16,17)
    return  ! Helmholtz and Shen tables do not cover these densities
    ! Potekhin is not implemented for these densities/temperature range
 case(10)
    tol  = 1.e-2  ! Gamma_1 is tabulated, so only approximately consistent with P
    tmin = 1.e4   ! below the MESA tables at these densities
 case(20)
    tol  = 1.e-5  ! sound speed is itself computed by one-sided differences
 case(23)
    tmin = 1.e4   ! Tillotson imposes a minimum sound speed in cold, expanded states
 end select

 isothermal = eos_requires_isothermal(ieos)
 nfailed = 0
 ncheck  = 0
 errmax  = 0.
 do i=1,size(rho_cgs)
    do j=1,size(temp)
       if (temp(j) < tmin) cycle
       rhoi = rho_cgs(i)/unit_density
       ui   = get_u_from_rhoT(rhoi,temp(j),gmw,ieos)
       call get_p_and_cs(ieos,isothermal,rhoi,ui,temp(j),p0,cs)
       call get_p_and_cs(ieos,isothermal,rhoi*(1.+eps),ui,temp(j),pp,cs_dummy)
       call get_p_and_cs(ieos,isothermal,rhoi*(1.-eps),ui,temp(j),pm,cs_dummy)
       dpdrho = (pp - pm)/(2.*eps*rhoi)
       cs2_fd = dpdrho
       if (.not.isothermal) then
          call get_p_and_cs(ieos,isothermal,rhoi,ui*(1.+eps),temp(j),pp,cs_dummy)
          call get_p_and_cs(ieos,isothermal,rhoi,ui*(1.-eps),temp(j),pm,cs_dummy)
          dpdu   = (pp - pm)/(2.*eps*ui)
          cs2_fd = cs2_fd + p0/rhoi**2*dpdu
       endif
       call checkvalbuf(cs**2,cs2_fd,tol,'cs^2 = dP/drho',nfailed(1),ncheck,errmax)
    enddo
 enddo
 call checkvalbuf_end('cs^2 = dP/drho',ncheck,nfailed(1),errmax,tol)
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_cs_is_dpdrho

!----------------------------------------------------------------------------
!+
!  pressure and sound speed from density and specific internal energy,
!  at a fixed position, starting the temperature iteration (if any) at tguess
!+
!----------------------------------------------------------------------------
subroutine get_p_and_cs(ieos,isothermal,rhoi,ui,tguess,presi,spsoundi)
 use eos, only:equationofstate
 integer, intent(in)  :: ieos
 logical, intent(in)  :: isothermal
 real,    intent(in)  :: rhoi,ui,tguess
 real,    intent(out) :: presi,spsoundi
 real :: ponrhoi,tempi

 tempi = tguess
 if (isothermal) then
    call equationofstate(ieos,ponrhoi,spsoundi,rhoi,3.,2.,1.,tempi)
 else
    call equationofstate(ieos,ponrhoi,spsoundi,rhoi,3.,2.,1.,tempi,ui)
 endif
 presi = ponrhoi*rhoi

end subroutine get_p_and_cs

!----------------------------------------------------------------------------
!+
!  test piecewise barotropic eos has continuous pressure over density range
!+
!----------------------------------------------------------------------------
subroutine test_p_is_continuous(ntests, npass,ieos)
 use eos,            only:equationofstate,eos_requires_isothermal,rho_branch_cgs
 use eos_barotropic, only:rhocrit1cgs
 use eos_helmholtz,  only:eos_helmholtz_get_minrho
 use eos_potekhin,   only:eos_potekhin_energy_from_rhoT
 use eos_tillotson,  only:rho_0,u_iv
 use testutils,      only:checkvalbuf,checkvalbuf_start,checkvalbuf_end,update_test_scores
 use units,          only:unit_density,unit_ergg!,unit_pressure,unit_velocity
 use mpiutils,       only:barrier_mpi
 integer, intent(inout) :: ntests,npass
 integer, intent(in)    :: ieos
 integer :: nfailed(2),ncheck(2)
 integer :: i,maxpts,ierrmax,itest,nskipped
 real    :: rhoi,eni,xi,yi,zi,tempi,ponrhoi,spsoundi,ponrhoprev,spsoundprev
 real    :: errmax,rho_test,rhoprev
 logical :: same_phase
 character(len=3) :: var

 call barrier_mpi
 maxpts = 5001
 errmax = 0.
 select case(ieos)
 case(23)
    rhoi = 0.01*rho_0/unit_density
    eni = 0.01*u_iv/unit_ergg
    print*,' rho_0 = ',rho_0,' g/cm^3'
    rho_test = 0.5*rho_0/unit_density
 case(16,21,22,24)
    return
 case(15)
    rhoi = eos_helmholtz_get_minrho()
    eni = 1.e20/unit_ergg
    tempi = 1e4
    rho_test = 1000.*rhoi
 case(17)
    rhoi = 1.0/unit_density
    tempi = 1.e6
    call eos_potekhin_energy_from_rhoT(rhoi*unit_density,tempi,eni)
    eni = eni/unit_ergg
    rho_test = 1.e5/unit_density
 case default
    rhoi = 1.e-6*rhocrit1cgs/unit_density
    eni  = 1.e-2/unit_ergg
    tempi  = -1.
    rho_test = rhoi ! initial guess to avoid compiler warning
 end select
 xi = 3.
 yi = 2.
 zi = 1.

 over_tests: do itest=1,2
    nfailed = 0
    ncheck  = 0
    nskipped = 0
    ! first test, fix u and vary rho
    var = 'rho'
    ! second test, fix rho and vary u
    if (itest==2) then
       var = 'u'
       rhoi = rho_test
       if (eos_requires_isothermal(ieos) .or. ieos==20) cycle over_tests
    endif
    !if (ieos==23 .and. itest==2) write(1,"(a)") '# rho,u,pressure,spsound'
    do i=1,maxpts
       if (itest==2) then
          eni = 1.002*eni
          tempi = 1.002*tempi
       else
          rhoi = 1.001*rhoi
       endif
       if (eos_requires_isothermal(ieos)) then
          call equationofstate(ieos,ponrhoi,spsoundi,rhoi,xi,yi,zi,tempi)
       else
          call equationofstate(ieos,ponrhoi,spsoundi,rhoi,xi,yi,zi,tempi,eni)
       endif
       !if (ieos==23 .and. itest==2) write(1,*) rhoi*unit_density,eni*unit_ergg,ponrhoi*rhoi*unit_pressure,spsoundi*unit_velocity
       if (i > 1) then
          same_phase = .true.
          ! The two-phase EOS has an intentional jump at rho_branch_cgs.
          ! Check continuity within each phase, not across that switch.
          if (ieos==26) same_phase = (rhoi*unit_density < rho_branch_cgs) .eqv. &
                                    (rhoprev*unit_density < rho_branch_cgs)
          if (same_phase) then
             call checkvalbuf(ponrhoi,ponrhoprev,1.e-2,'p/rho continuous with '//trim(var),nfailed(1),ncheck(1),errmax)
          else
             nskipped = nskipped + 1
          endif
       endif
       !if (i > 1) call checkvalbuf(spsoundi,spsoundprev,1.e-2,'cs is continuous',nfailed(2),ncheck(2),errmax)
       ponrhoprev = ponrhoi
       spsoundprev = spsoundi
       rhoprev = rhoi
    enddo
    ierrmax = 0
    call checkvalbuf_end('p/rho continuous with '//trim(var),ncheck(1),nfailed(1),ierrmax,0,maxpts-1-nskipped)
    ! score each sub-test here, as nfailed is reset at the start of each pass
    call update_test_scores(ntests,nfailed(1:1),npass)
 enddo over_tests

!call checkvalbuf_end('cs is continuous',ncheck(2),nfailed(2),0,0,maxpts)

end subroutine test_p_is_continuous

!----------------------------------------------------------------------------
!+
!  test helmholtz eos has continuous pressure
!+
!----------------------------------------------------------------------------
subroutine test_helmholtz(ntests, npass)
 use eos,           only:maxeos,equationofstate,eosinfo,init_eos
 use eos_helmholtz, only:eos_helmholtz_get_minrho, eos_helmholtz_get_maxrho, &
                         eos_helmholtz_get_mintemp, eos_helmholtz_get_maxtemp
 use io,            only:id,master,stdout
 use testutils,     only:checkval,checkvalbuf,checkvalbuf_start,checkvalbuf_end
 use units,         only:unit_density
 integer, intent(inout) :: ntests,npass
 integer :: nfailed(2),ncheck(2)
 integer :: i,j,ierr,maxpts,ierrmax,ieos
 real    :: rhoi,eni,tempi,xi,yi,zi,ponrhoi,spsoundi,ponrhoprev,spsoundprev
 real    :: errmax
 real    :: rhomin, rhomax, tempmin, tempmax, logdtemp, logdrho, logrhomin

 if (id==master) write(*,"(/,a)") '--> testing Helmholtz free energy equation of state'

 ieos = 15

 call init_eos(ieos, ierr)
 if (ierr /= 0) then
    write(*,"(/,a)") '--> skipping Helmholtz eos test due to init_eos() fail'
    return
 endif

 ntests  = ntests + 1
 nfailed = 0
 ncheck  = 0

 call eosinfo(ieos,stdout)
 call checkvalbuf_start('equation of state is continuous')

 rhomin  = eos_helmholtz_get_minrho()
 rhomax  = eos_helmholtz_get_maxrho()
 tempmin = eos_helmholtz_get_mintemp()
 tempmax = eos_helmholtz_get_maxtemp()

 maxpts = 7500
 errmax = 0.
 rhoi   = rhomin
 tempi  = tempmin

 logdtemp = log10(tempmax - tempmin) / (maxpts)
 logdrho  = (log10(rhomax) - log10(rhomin)) / (maxpts)
 logrhomin = log10(rhomin)

 ! run through temperature from 10^n with n=[5,13]
 do i=3,13
    tempi = 10.0**(i)
    ! run through density in log space
    do j=1,maxpts
       rhoi = 10**(logrhomin + j * logdrho)
       call equationofstate(ieos,ponrhoi,spsoundi,rhoi,xi,yi,zi,tempi,eni)
       write(1,*) rhoi*unit_density,ponrhoi,ponrhoi*rhoi,spsoundi
       if (j > 1) call checkvalbuf(ponrhoi, ponrhoprev, 5.e-2,'p/rho is continuous',nfailed(1),ncheck(1),errmax)
       !if (j > 1) call checkvalbuf(spsoundi,spsoundprev,1.e-2,'cs is continuous',   nfailed(2),ncheck(2),errmax)
       ponrhoprev  = ponrhoi
       spsoundprev = spsoundi
    enddo
 enddo

 ierrmax = 0
 call checkvalbuf_end('p/rho is continuous',ncheck(1),nfailed(1),ierrmax,0,maxpts)
 !call checkvalbuf_end('cs is continuous',   ncheck(2),nfailed(2),ierrmax,0,maxpts)

 if (nfailed(1)==0) npass = npass + 1

end subroutine test_helmholtz

!----------------------------------------------------------------------------
!+
!  unit test of Potekhin-Chabrier EOS (ieos=17):
!  1) recovery of T(rho, u) across ideal-gas blend, liquid, and crystal regimes
!  2) thermodynamic consistency of sound speed cs^2 = (dP/drho)_u + P/rho^2 (dP/du)_rho
!+
!----------------------------------------------------------------------------
subroutine test_potekhin(ntests, npass)
 use eos,          only:init_eos,equationofstate
 use eos_potekhin, only:eos_potekhin_energy_from_rhoT
 use io,           only:id,master
 use physcon,      only:c
 use testutils,    only:checkval,checkvalbuf,checkvalbuf_end,update_test_scores
 use units,        only:unit_density,unit_ergg,unit_pressure
 integer, intent(inout) :: ntests,npass
 integer, parameter     :: ieos = 17
 real,    parameter     :: rho_grid(5) = (/1.e-2, 5.e1, 1.e4, 1.e5, 3.7e6/)
 real,    parameter     :: T_grid(4)   = (/1.e5, 1.e6, 1.e7, 5.e7/)
 real,    parameter     :: eps = 1.e-3, tol_T = 1.e-3, tol_cs = 3.e-2
 integer :: i,j,ierr,nfailed(2),ncheck(2)
 real    :: rho_cgs,T_true,u_cgs,rhoi,ui,tempi,ponrhoi,spsoundi,dum
 real    :: p0,pp,pm,cs_dummy,dpdrho,dpdu,cs2_fd,cs_rel_corr,errmax(2)

 if (id==master) write(*,"(/,a)") '--> testing Potekhin-Chabrier equation of state'

 call init_eos(ieos,ierr)
 nfailed = 0
 call checkval(ierr,0,0,nfailed(1),'potekhin eos initialisation')
 call update_test_scores(ntests,nfailed(1:1),npass)
 if (ierr /= 0) return

 dum     = 0.
 nfailed = 0
 ncheck  = 0
 errmax  = 0.

 do i=1,size(rho_grid)
    rho_cgs = rho_grid(i)
    rhoi    = rho_cgs/unit_density
    do j=1,size(T_grid)
       T_true = T_grid(j)
       call eos_potekhin_energy_from_rhoT(rho_cgs,T_true,u_cgs)
       ui    = u_cgs/unit_ergg
       tempi = 0.3*T_true
       call equationofstate(ieos,ponrhoi,spsoundi,rhoi,dum,dum,dum,tempi,ui)
       call checkvalbuf(tempi,T_true,tol_T,'T(rho,u) recovery',nfailed(1),ncheck(1),errmax(1),use_rel_tol)

       if (rho_cgs >= 1.e4 .and. T_true >= 1.e6) then
          call get_p_and_cs(ieos,.false.,rhoi,ui,T_true,p0,spsoundi)
          call get_p_and_cs(ieos,.false.,rhoi*(1.+eps),ui,T_true,pp,cs_dummy)
          call get_p_and_cs(ieos,.false.,rhoi*(1.-eps),ui,T_true,pm,cs_dummy)
          dpdrho = (pp - pm)/(2.*eps*rhoi)

          call get_p_and_cs(ieos,.false.,rhoi,ui*(1.+eps),T_true,pp,cs_dummy)
          call get_p_and_cs(ieos,.false.,rhoi,ui*(1.-eps),T_true,pm,cs_dummy)
          dpdu   = (pp - pm)/(2.*eps*ui)

          cs2_fd      = dpdrho + p0/rhoi**2*dpdu
          cs_rel_corr = 1.0 + (ui*unit_ergg + p0*unit_pressure/rho_cgs)/(c*c)
          call checkvalbuf(spsoundi**2*cs_rel_corr,cs2_fd,tol_cs,&
                           'cs^2 = dP/drho (MELANGE9)',nfailed(2),ncheck(2),errmax(2),use_rel_tol)
       endif
    enddo
 enddo

 call checkvalbuf_end('T(rho,u) recovery',ncheck(1),nfailed(1),errmax(1),tol_T)
 call update_test_scores(ntests,nfailed(1:1),npass)
 call checkvalbuf_end('cs^2 = dP/drho (MELANGE9)',ncheck(2),nfailed(2),errmax(2),tol_cs)
 call update_test_scores(ntests,nfailed(2:2),npass)

end subroutine test_potekhin

end module testeos
