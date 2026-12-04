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
!   eos_idealplusrad, eos_tillotson, io, ionization_mod, mpiutils, part,
!   physcon, table_utils, test_eos_stam, testeos_stratified, testutils,
!   units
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
 use dim,           only:gr
 use eos,           only:eos_works_with_gr
 integer, intent(inout) :: ntests,npass

 if (id==master) write(*,"(/,a,/)") '--> TESTING EQUATION OF STATE MODULE'

 call set_units(mass=solarm,dist=1.d16,G=1.d0)

 !
 ! perform tests that can be applied to most equations of state
 !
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
    irecomb = 3
    call test_degeneracy(ntests,npass)
    call test_degeneracy_inversion(ntests,npass)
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
    call test_cs_is_dpdrho(ntests,npass,ieos)
    !
    !--check pressure, temperature and internal energy are thermodynamically consistent
    !
    call test_thermodynamic_consistency(ntests,npass,ieos)
    !
    !--check the entropy used as the energy variable in GR is consistent with P and u
    !
    call test_entropy(ntests,npass,ieos)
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
!  test electron degeneracy in the gas+rad+rec equation of state:
!  limits of cold degenerate electrons (Chandrasekhar 1939),
!  P = 1.0036e13 (rho/mu_e)^(5/3) and 1.2435e15 (rho/mu_e)^(4/3) in cgs,
!  pressure and energy for partial degeneracy against direct numerical
!  integration of the Fermi-Dirac integrals, derivatives against finite
!  differences, consistency of the inverse routines, and the pressure at
!  the centre of the degenerate core of a 0.9 Msun AGB star from a MESA model
!+
!----------------------------------------------------------------------------
subroutine test_degeneracy(ntests, npass)
 use io,            only:id,master
 use eos,           only:init_eos
 use eos_gasradrec, only:calc_uP_from_rhoT_gasradrec,&
                         get_degeneracy_terms,get_coulomb_terms,get_dense_matter_terms,degeneracy,&
                         equationofstate_gasradrec,get_electron_entropy
 use testutils,     only:checkval,update_test_scores
 use physcon,       only:kboltz,avogadro,qe,pi,mass_electron_cgs,planckh
 use units,         only:unit_density
 integer, intent(inout) :: ntests,npass
 integer :: nfail(6),nfailfd(11),nfailc(5),nfails(5),ierr,i
 real :: s1,s2,errs(3)
 integer :: nfailse(3)
 ! (the last is just below the temperature where the degeneracy and Coulomb terms are held fixed)
 real, parameter :: rhos(11)  = (/2.113e6,1.e5,1.4e4,1.e2,3.,1.e-6,1.e-9,1.e-9,1.e-6,1.e-12,1.e-2/)
 real, parameter :: temps(11) = (/8.493e7,1.e8,1.43e8,1.e7,1.e7,1.e6,1.e6,1.e3,1.e3,3.e2,2.5e5/)
 real :: pc,ec,dpcdT,decdT,dpcdlnd,pc2,ec2,kappa,nion,gamc
 real :: pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd,rho,temp,X,Y,p_nd,pres,eni,imu,temp2,p2,cs,gam,p_ideal
 real :: pdeg2,edeg2,dum(3),pplus,pminus
 integer :: nfailcs(4)
 real, parameter :: epscs = 1.e-4
 ! densities and temperatures at which to compare with numerical integration of the
 ! Fermi-Dirac integrals (degeneracy parameter 30, 3.7, -0.55, -1.6 for mu_e = 2)
 real, parameter :: rhoref(4)  = (/2.113e6,1.e5,1.4e4,1.e2/)
 real, parameter :: tempref(4) = (/8.493e7,1.e8,1.43e8,1.e7/)
 real :: peref(4),ueref(4),seref(4),sref
 real, parameter :: eps = 1.e-6
 real, parameter :: mue = 2.

 if (id==master) write(*,"(/,a)") '--> testing electron degeneracy in gas+rad+rec equation of state'
 call init_eos(20,ierr)
 nfail = 0
 X = 0.
 Y = 1.

 ! no change when switched off
 degeneracy = .false.
 call get_degeneracy_terms(1.e6,1.e7,X,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
 call checkval(pdeg,0.,tiny(0.),nfail(1),'no degeneracy pressure when switched off')
 call calc_uP_from_rhoT_gasradrec(2.113e6,8.493e7,X,0.292,eni,p_ideal,imu,do_radiation=.false.)

 degeneracy = .true.
 ! negligible at low density
 rho = 1.e-6; temp = 1.e6
 call get_degeneracy_terms(rho,temp,X,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
 p_nd = rho/mue*real(avogadro*kboltz)*temp
 call checkval(pdeg/p_nd,0.,1.e-7,nfail(2),'degeneracy negligible at low density')

 ! cold, non-relativistic
 rho = 1.; temp = 1.
 call get_degeneracy_terms(rho,temp,X,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
 p_nd = rho/mue*real(avogadro*kboltz)*temp
 call checkval(pdeg + p_nd,1.0036e13*(rho/mue)**(5./3.),2.e-3,nfail(3),'P of cold non-relativistic electrons')
 call checkval(edeg*rho/(pdeg + p_nd),1.5,2.e-3,nfail(4),'u = 3/2 P/rho for non-relativistic electrons')

 ! cold, relativistic
 rho = 1.e12
 call get_degeneracy_terms(rho,temp,X,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
 call checkval(pdeg,1.2435e15*(rho/mue)**(4./3.),2.e-3,nfail(5),'P of cold relativistic electrons')

 ! arbitrary degeneracy: compare with numerical integration and check the derivatives
 nfailfd = 0
 do i=1,4
    rho = rhoref(i); temp = tempref(i)
    call get_electron_gas_from_integrals(rho,temp,mue,peref(i),ueref(i),seref(i))
    p_nd = rho/mue*real(avogadro*kboltz)*temp
    call get_degeneracy_terms(rho,temp,X,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
    call checkval(pdeg + p_nd,peref(i),2.e-3,nfailfd(1),'electron pressure for partial degeneracy')
    call checkval(edeg + 1.5*p_nd/rho,ueref(i),2.e-3,nfailfd(2),'electron energy for partial degeneracy')
    call get_degeneracy_terms(rho,temp*(1. + eps),X,pdeg2,edeg2,dum(1),dum(2),dum(3))
    call checkval(dpdegdT,(pdeg2 - pdeg)/(eps*temp),1.e-4,nfailfd(3),'dP/dT')
    call checkval(dedegdT,(edeg2 - edeg)/(eps*temp),1.e-4,nfailfd(4),'du/dT')
    call get_degeneracy_terms(rho*(1. + eps),temp,X,pdeg2,edeg2,dum(1),dum(2),dum(3))
    call checkval(dpdegdlnd,(pdeg2 - pdeg)/eps,1.e-4,nfailfd(5),'dP/dlnrho')
 enddo
 call update_test_scores(ntests,nfailfd,npass)

 ! electron entropy: compare with numerical integration, and check T ds = du at constant density
 nfails = 0
 nfailse = 0
 do i=1,4
    rho = rhoref(i); temp = tempref(i)
    s1 = get_electron_entropy(rho,temp,X)
    call checkval(s1,seref(i),1.e-2,nfails(1),'electron entropy for partial degeneracy')
 enddo
 rho = 1.e9; temp = 1.e7  ! strongly degenerate (degeneracy parameter 4190)
 call get_degeneracy_terms(rho,temp,X,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
 s1 = get_electron_entropy(rho,temp,X)
 s2 = get_electron_entropy(rho,temp*(1. + eps),X)
 call checkval((s2 - s1)/eps,dedegdT + 1.5*rho/mue*real(avogadro*kboltz)/rho,1.e-4,nfails(2),&
               'T ds/dT = du/dT for degenerate electrons')
 call get_electron_gas_from_integrals(rho,temp,mue,dum(1),dum(2),sref)
 call checkval(s1,sref,2.e-2,nfails(3),'entropy of degenerate electrons')
 ! pressure and energy with degeneracy and Coulomb terms should satisfy the Maxwell relation,
 ! including where the Coulomb terms are being switched on (3 g/cm^3)
 do i=1,5
    if (i <= 4) then
       rho = rhoref(i); temp = tempref(i)
    else
       rho = 3.; temp = 1.e7
    endif
    call checkval(thermodynamic_residual(20,rho/real(unit_density),temp),0.,1.e-5,nfails(5),&
                  'thermodynamic consistency with degeneracy')
 enddo
 ! the terms are continued to low temperature, where the gas is not fully ionised, by holding
 ! the energy fixed: check that P = rho^2 du/drho + T dP/dT still holds for cold degenerate matter
 do i=1,2
    rho = 1.e4; temp = 1.e3
    if (i==2) then
       rho = 4.; temp = 1.e5
    endif
    call get_dense_matter_terms(rho,temp,X,Y,pdeg,edeg,dpdegdT,dedegdT,dpdegdlnd)
    call get_dense_matter_terms(rho*(1. + epscs),temp,X,Y,pdeg2,edeg2,dum(1),dum(2),dum(3))
    call get_dense_matter_terms(rho*(1. - epscs),temp,X,Y,pplus,pminus,dum(1),dum(2),dum(3))
    call checkval(rho*(edeg2 - pminus)/(2.*epscs) + temp*dpdegdT,pdeg,1.e-5,nfails(5),&
                  'thermodynamic consistency of cold degenerate matter')
    call checkval(dedegdT,0.,tiny(0.),nfails(5),'energy of dense matter terms fixed at low temperature')
    call checkval(dpdegdlnd,(pdeg2 - pplus)/(2.*epscs),1.e-4,nfails(5),'dP/dlnrho of cold degenerate matter')
 enddo
 ! the entropy should be consistent with the pressure and energy where the gas is fully ionised,
 ! including with degenerate electrons and Coulomb interactions, and where it is molecular or neutral
 ! (this also checks that the temperature of cold gas is recovered with degeneracy switched on)
 do i=1,size(rhos)
    call get_entropy_errors(20,rhos(i)/real(unit_density),temps(i),errs)
    call checkval(errs(1),0.,1.e-8,nfailse(1),'P recovered from density and entropy')
    call checkval(errs(2),0.,1.e-5,nfailse(2),'T ds/dT = du/dT')
    call checkval(errs(3),0.,1.e-5,nfailse(3),'T ds/drho = du/drho - P/rho^2')
 enddo
 call update_test_scores(ntests,nfailse,npass)

 ! Sackur-Tetrode entropy of non-degenerate, non-relativistic electrons
 rho = 1.e-6; temp = 1.e4
 s1 = get_electron_entropy(rho,temp,X)
 nion = rho/mue*real(avogadro)
 s2 = nion*real(kboltz)/rho*(2.5 + log(2.*real(2.*pi*mass_electron_cgs*kboltz*temp/planckh**2)**1.5/nion))
 call checkval(s1,s2,1.e-3,nfails(4),'Sackur-Tetrode entropy for non-degenerate electrons')
 call update_test_scores(ntests,nfails,npass)

 ! Coulomb interactions: Debye-Huckel limit for weakly coupled hydrogen plasma, P = -kT kappa^3/(24 pi)
 ! where kappa is the inverse Debye length, with ions and (non-degenerate) electrons both screening
 nfailc = 0
 rho = 1.e1; temp = 1.e9
 nion = rho*real(avogadro)
 kappa = sqrt(4.*pi*real(qe**2/kboltz)/temp*2.*nion)
 call get_coulomb_terms(rho,temp,1.,0.,1.,0.,0.,pc,ec,dpcdT,decdT,dpcdlnd)
 call checkval(pc,-real(kboltz)*temp*kappa**3/(24.*pi),1.e-2,nfailc(1),'Coulomb pressure in Debye-Huckel limit')
 call checkval(ec*rho/pc,3.,1.e-10,nfailc(2),'Coulomb energy u = 3P/rho')

 ! ion sphere limit for strongly coupled helium with degenerate electrons (theta = 0):
 ! energy per ion is -0.9 Gamma kT to leading order (the next term is a few per cent at Gamma ~ 100),
 ! with Gamma = Z^2 e^2/(a kT) and a the radius of the ion sphere
 rho = 1.e7; temp = 1.e6
 nion = rho*real(avogadro)/4.
 gamc = 4.*real(qe**2/kboltz)/temp*(4.*pi*nion/3.)**(1./3.)
 call get_coulomb_terms(rho,temp,0.,1.,0.,0.,0.,pc,ec,dpcdT,decdT,dpcdlnd)
 call checkval(ec*rho/(nion*real(kboltz)*temp),-0.9*gamc,3.e-2,nfailc(3),'Coulomb energy in ion sphere limit')

 ! derivatives of the Coulomb terms, for intermediate coupling
 rho = 1.4e4; temp = 1.43e8
 call get_coulomb_terms(rho,temp,0.,1.,0.5,0.,0.,pc,ec,dpcdT,decdT,dpcdlnd)
 call get_coulomb_terms(rho,temp*(1. + eps),0.,1.,0.5,0.,0.,pc2,ec2,dum(1),dum(2),dum(3))
 call checkval(dpcdT,(pc2 - pc)/(eps*temp),1.e-4,nfailc(4),'dP/dT for Coulomb terms')
 call get_coulomb_terms(rho*(1. + eps),temp,0.,1.,0.5,0.,0.,pc2,ec2,dum(1),dum(2),dum(3))
 call checkval(dpcdlnd,(pc2 - pc)/eps,1.e-4,nfailc(5),'dP/dlnrho for Coulomb terms')
 call update_test_scores(ntests,nfailc,npass)

 ! sound speed should be the derivative of pressure with density along du = P/rho^2 drho,
 ! found here by compressing and expanding the gas by a small amount
 nfailcs = 0
 do i=1,4
    rho = rhoref(i); temp = tempref(i)
    call calc_uP_from_rhoT_gasradrec(rho,temp,X,Y,eni,pres,imu,do_radiation=.false.)
    temp2 = temp
    call equationofstate_gasradrec(rho,eni*rho,temp2,imu,X,Y,p2,cs,gam,do_radiation=.false.)
    temp2 = temp
    call equationofstate_gasradrec(rho*(1. + epscs),(eni + pres/rho*epscs)*rho*(1. + epscs),temp2,imu,X,Y,&
                                   pplus,dum(1),dum(2),do_radiation=.false.)
    temp2 = temp
    call equationofstate_gasradrec(rho*(1. - epscs),(eni - pres/rho*epscs)*rho*(1. - epscs),temp2,imu,X,Y,&
                                   pminus,dum(1),dum(2),do_radiation=.false.)
    call checkval(cs**2,(pplus - pminus)/(2.*epscs*rho),1.e-5,nfailcs(i),'sound speed along adiabat')
 enddo
 call update_test_scores(ntests,nfailcs,npass)

 ! centre of the C/O core of an AGB star: rho = 2.113e6 g/cm^3, T = 8.493e7 K, P = 8.262e22 erg/cm^3
 ! in MESA, where the pressure without degeneracy is a factor of 10 too small
 ! (Y = 0.292 gives the mean molecular weight of the ions in the C/O mixture)
 call calc_uP_from_rhoT_gasradrec(2.113e6,8.493e7,X,0.292,eni,pres,imu,do_radiation=.false.)
 call checkval(pres,8.262e22,2.e-2,nfail(6),'pressure in degenerate core of AGB star')
 if (id==master) print "(a,f6.3,a,f6.3)",' P/P_mesa with degeneracy = ',pres/8.262e22,', without = ',p_ideal/8.262e22
 call update_test_scores(ntests,nfail,npass)
 degeneracy = .false.

end subroutine test_degeneracy

!----------------------------------------------------------------------------
!+
!  pressure, energy per unit mass and entropy per unit mass of an ideal
!  gas of electrons of arbitrary degeneracy and relativity, by numerical
!  integration of the Fermi-Dirac integrals (cgs units). The degeneracy
!  parameter psi = (chemical potential - m_e c^2)/kT is found by bisection
!  to give the electron density rho/(mu_e m_u)
!+
!----------------------------------------------------------------------------
subroutine get_electron_gas_from_integrals(rho,temp,mue,pe,ue,se)
 use physcon, only:kboltz,avogadro,pi,mass_electron_cgs,planckh,c
 real, intent(in)  :: rho,temp,mue
 real, intent(out) :: pe,ue,se
 real    :: ne,beta,coef,mc2,psi,psilo,psihi,xf,fn,fp,fu
 integer :: its

 ne   = rho/mue*real(avogadro)
 mc2  = real(mass_electron_cgs*c**2)
 beta = real(kboltz)*temp/mc2
 coef = 8.*pi*real(mass_electron_cgs*c/planckh)**3

 ! bracket psi using the Fermi energy of cold electrons
 xf    = (3.*ne/coef)**(1./3.)
 psilo = -100.
 psihi = (sqrt(1. + xf**2) - 1.)/beta + 100.
 do its=1,100
    psi = 0.5*(psilo + psihi)
    call fermi_dirac_integrals(psi,beta,fn,fp,fu)
    if (coef*fn > ne) then
       psihi = psi
    else
       psilo = psi
    endif
 enddo
 pe = coef*mc2*fp/3.
 ue = coef*mc2*fu/rho
 se = (ue*rho + pe - psi*real(kboltz)*temp*ne)/(rho*temp)

end subroutine get_electron_gas_from_integrals

!----------------------------------------------------------------------------
!+
!  integrals over x = p/(m_e c) of the Fermi-Dirac distribution for the
!  number density (x^2), pressure (x^4/sqrt(1+x^2)) and kinetic energy
!  density (x^2 (sqrt(1+x^2) - 1)), by Simpson's rule. Here psi is the
!  degeneracy parameter and beta = kT/(m_e c^2)
!+
!----------------------------------------------------------------------------
pure subroutine fermi_dirac_integrals(psi,beta,fn,fp,fu)
 real, intent(in)  :: psi,beta
 real, intent(out) :: fn,fp,fu
 integer, parameter :: n = 200000
 real    :: xmax,dx,x,e,occ,w
 integer :: i

 ! integrate to where the occupation is negligible, 60 kT above the chemical potential
 xmax = sqrt((1. + beta*(max(psi,0.) + 60.))**2 - 1.)
 dx   = xmax/n
 fn = 0.; fp = 0.; fu = 0.
 do i=1,n
    x = i*dx
    e = sqrt(1. + x**2) - 1.   ! kinetic energy in units of m_e c^2
    occ = 1./(exp(min(e/beta - psi,700.)) + 1.)
    w = 2.*(1 + mod(i,2))
    if (i==n) w = 1.
    fn = fn + w*x**2*occ
    fp = fp + w*x**4/(1. + e)*occ
    fu = fu + w*x**2*e*occ
 enddo
 fn = fn*dx/3.
 fp = fp*dx/3.
 fu = fu*dx/3.

end subroutine fermi_dirac_integrals

!----------------------------------------------------------------------------
!+
!  test that the temperature and degeneracy parameter are solved for
!  self-consistently from density and energy. The equation of state finds
!  ln f from the electron density at each trial temperature, so check
!  i) that this inner solve converges, from non-degenerate to extremely
!  degenerate and from non-relativistic to relativistic electrons
!  ii) that rho,T -> u,P -> rho,u -> T,P and rho,P -> T are round trips
!  over a grid in density and temperature, starting from a poor guess for T
!+
!----------------------------------------------------------------------------
subroutine test_degeneracy_inversion(ntests,npass)
 use io,            only:id,master
 use eos,           only:init_eos
 use eos_gasradrec, only:calc_uP_from_rhoT_gasradrec,calc_uT_from_rhoP_gasradrec,equationofstate_gasradrec,&
                         degeneracy,solve_for_lnf,fermi_dirac_fit
 use physcon,       only:kboltz,mass_electron_cgs,c,planckh,pi,avogadro
 use testutils,     only:checkvalbuf,checkvalbuf_end,update_test_scores
 integer, intent(inout) :: ntests,npass
 real,    parameter :: tol_lnf = 1.e-12, tol_p = 1.e-8, tol_t = 1.e-8
 integer :: i,j,ierr,npts,nfail(5),ncheck(5)
 real    :: errmax(5),rhostar,tkt,lnf,dfit(3,3),rho,temp,temp2,eni,eni2,pres,p2,imu,mu,cs,gam,X,Y
 real, allocatable :: rhogrid(:),Tgrid(:)

 if (id==master) write(*,"(/,a)") '--> testing solve for temperature and degeneracy parameter from density and energy'
 call init_eos(20,ierr)
 degeneracy = .true.
 nfail = 0; ncheck = 0; errmax = 0.
 !
 ! grid in density and temperature extended to where electrons are degenerate and relativistic
 !
 call get_rhoT_grid(npts,rhogrid,Tgrid,n=30,logT_min=4.,logT_max=10.,logQ_max=2.)
 !
 ! inner solve: rho*(f,T) = n_e/crho for mu_e = 2, starting from the non-degenerate guess as in the
 ! equation of state (rho* is proportional to f in this limit, with the constant from the fit itself)
 !
 do j=1,npts
    tkt = real(kboltz/(mass_electron_cgs*c**2))*Tgrid(j)
    call fermi_dirac_fit(1.e-30,tkt,dfit)
    do i=1,npts
       rhostar = 0.5*rhogrid(i)*real(avogadro)/(8.*pi*real(mass_electron_cgs*c/planckh)**3)
       lnf = log(rhostar/(dfit(1,1)*1.e30))
       call solve_for_lnf(rhostar,tkt,lnf)
       if (lnf >= 80.) cycle  ! limit on ln f in the solver
       call fermi_dirac_fit(exp(lnf),tkt,dfit)
       call checkvalbuf(log(dfit(1,1)/rhostar),0.,tol_lnf,'electron density from ln f',nfail(1),ncheck(1),errmax(1))
    enddo
 enddo
 call checkvalbuf_end('electron density recovered from ln f',ncheck(1),nfail(1),errmax(1),tol_lnf)
 call update_test_scores(ntests,nfail(1:1),npass)
 !
 ! round trip over a grid in density and temperature for a C/O mixture
 !
 X = 0.; Y = 0.292
 do j=1,npts
    temp = Tgrid(j)
    do i=1,npts
       rho = rhogrid(i)
       ! keep to Q = rho/(T/1e6 K)^2 > 1e-10: at lower Q the fits to the ionisation
       ! state fail above 1e9 K, with or without degeneracy
       if (rho*1.e12/temp**2 < 1.e-10) cycle
       call calc_uP_from_rhoT_gasradrec(rho,temp,X,Y,eni,pres,imu,do_radiation=.true.)
       temp2 = 1.e7  ! poor guess
       call equationofstate_gasradrec(rho,eni*rho,temp2,imu,X,Y,p2,cs,gam,do_radiation=.true.)
       call checkvalbuf(p2,pres,tol_p,'P from rho, u',nfail(2),ncheck(2),errmax(2),use_rel_tol=.true.)
       call calc_uP_from_rhoT_gasradrec(rho,temp2,X,Y,eni2,p2,imu,do_radiation=.true.)
       call checkvalbuf(eni2,eni,tol_p,'u at T from rho, u',nfail(3),ncheck(3),errmax(3),use_rel_tol=.true.)
       ! the temperature is only determined by the energy or pressure where these depend on it
       call calc_uP_from_rhoT_gasradrec(rho,temp*1.001,X,Y,eni2,p2,imu,do_radiation=.true.)
       if (eni2 - eni > 1.e-5*eni) call checkvalbuf(temp2,temp,tol_t,'T from rho, u',nfail(4),ncheck(4),errmax(4),&
                                                    use_rel_tol=.true.)
       if (p2 - pres > 1.e-5*pres) then
          temp2 = 1.e7
          call calc_uT_from_rhoP_gasradrec(rho,pres,X,Y,temp2,eni2,mu,ierr,do_radiation=.true.)
          call checkvalbuf(temp2,temp,tol_t,'T from rho, P',nfail(5),ncheck(5),errmax(5),use_rel_tol=.true.)
       endif
    enddo
 enddo
 call checkvalbuf_end('P recovered from rho, u on grid',ncheck(2),nfail(2),errmax(2),tol_p)
 call checkvalbuf_end('u recovered at T from rho, u on grid',ncheck(3),nfail(3),errmax(3),tol_p)
 call checkvalbuf_end('T recovered from rho, u where u depends on T',ncheck(4),nfail(4),errmax(4),tol_t)
 call checkvalbuf_end('T recovered from rho, P where P depends on T',ncheck(5),nfail(5),errmax(5),tol_t)
 call update_test_scores(ntests,nfail(2:5),npass)
 degeneracy = .false.

end subroutine test_degeneracy_inversion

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
subroutine get_rhoT_grid(npts,rhogrid,Tgrid,n,logT_min,logT_max,logQ_max)
 integer,           intent(out) :: npts
 real, allocatable, intent(out) :: rhogrid(:),Tgrid(:)
 integer, intent(in), optional  :: n                           ! number of points
 real,    intent(in), optional  :: logT_min,logT_max,logQ_max  ! to change the range of the grid
 integer :: i
 real :: logQmin,logQmax,logTmin,logTmax
 real :: delta_logQ,delta_logT,logQi,logTi

 ! Initialise grids in Q and T (cgs units)
 npts = 100
 logQmin = -10.
 logQmax = 2.
 logTmin = 2.
 logTmax = 8.
 if (present(n)) npts = n
 if (present(logT_min)) logTmin = logT_min
 if (present(logT_max)) logTmax = logT_max
 if (present(logQ_max)) logQmax = logQ_max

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
 use dim,       only:gr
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
 case(15,16)
    return  ! Helmholtz and Shen tables do not cover these densities
 case(10)
    tol  = 5.e-3  ! Gamma_1 is tabulated, so only approximately consistent with P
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
       ! in GR the sound speed is divided by the specific enthalpy
       if (gr) cs2_fd = cs2_fd/(1. + ui + p0/rhoi)
       call checkvalbuf(cs**2,cs2_fd,tol,'cs^2 = dP/drho',nfailed(1),ncheck,errmax)
    enddo
 enddo
 call checkvalbuf_end('cs^2 = dP/drho',ncheck,nfailed(1),errmax,tol)
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_cs_is_dpdrho

!----------------------------------------------------------------------------
!+
!  test that the pressure and internal energy are thermodynamically
!  consistent as functions of density and temperature, i.e. that
!  ds = (du - P/rho^2 drho)/T is an exact differential, so an entropy exists
!+
!----------------------------------------------------------------------------
subroutine test_thermodynamic_consistency(ntests,npass,ieos)
 use eos,       only:eos_requires_isothermal
 use testutils, only:checkvalbuf,checkvalbuf_end,update_test_scores
 use units,     only:unit_density
 integer, intent(inout) :: ntests,npass
 integer, intent(in)    :: ieos
 real,    parameter :: rho_cgs(3) = (/1.e-12,1.e-9,1.e-6/), temp(4) = (/1.e3,1.e4,1.e5,1.e6/)
 integer :: i,j,nfailed(1),ncheck
 real    :: errmax,tol,tmin

 if (eos_requires_isothermal(ieos)) return
 tol  = 1.e-6
 tmin = 0.
 select case(ieos)
 case(4,9,11,23,25)
    return  ! temperature is not defined, or not a thermodynamic temperature
 case(15,16)
    return  ! Helmholtz and Shen tables do not cover these densities
 case(10)
    tol  = 5.e-3  ! interpolated from tables
    tmin = 1.e4   ! below the MESA tables at these densities
 case(20)
    tol  = 0.3  ! ionisation fractions are fits, not solutions of the Saha equation, so the
                ! eos is only consistent where the gas is neutral or fully ionised
 end select

 nfailed = 0
 ncheck  = 0
 errmax  = 0.
 do i=1,size(rho_cgs)
    do j=1,size(temp)
       if (temp(j) < tmin) cycle
       call checkvalbuf(thermodynamic_residual(ieos,rho_cgs(i)/unit_density,temp(j)),0.,tol,&
                        'thermodynamic consistency',nfailed(1),ncheck,errmax)
    enddo
 enddo
 call checkvalbuf_end('thermodynamic consistency of P and u',ncheck,nfailed(1),errmax,tol)
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_thermodynamic_consistency

!----------------------------------------------------------------------------
!+
!  test the entropy s used as the energy variable in GR: that the pressure
!  can be recovered from the density and entropy, and that the entropy is
!  consistent with the pressure and internal energy, T ds = du - P/rho^2 drho
!+
!----------------------------------------------------------------------------
subroutine test_entropy(ntests,npass,ieos)
 use testutils, only:checkvalbuf,checkvalbuf_end,update_test_scores
 use eos_mesa,  only:mesa_tables_initialised
 use units,     only:unit_density
 integer, intent(inout) :: ntests,npass
 integer, intent(in)    :: ieos
 real,    parameter :: rho_cgs(3) = (/1.e-12,1.e-9,1.e-6/), temp(4) = (/1.e3,1.e4,1.e5,1.e6/)
 integer :: i,j,nfailed(3),ncheck(3)
 real    :: errmax(3),tol,tolrho,tolp,tmin,err(3)

 tol  = 1.e-6
 tolrho = -1.
 tolp = 1.e-8
 tmin = 0.
 select case(ieos)
 case(2,5,12)
 case(10)
    if (.not.mesa_tables_initialised()) return
    tol    = 1.e-2  ! interpolated from tables
    tolrho = 3.e-2
    tmin   = 1.e4   ! below the MESA tables at these densities
 case(20)
    tol = 0.3  ! only consistent where the gas is neutral or fully ionised, see above
 case default
    return     ! s entropy is not implemented
 end select
 if (tolrho < 0.) tolrho = tol

 nfailed = 0
 ncheck  = 0
 errmax  = 0.
 do i=1,size(rho_cgs)
    do j=1,size(temp)
       if (temp(j) < tmin) cycle
       call get_entropy_errors(ieos,rho_cgs(i)/unit_density,temp(j),err)
       call checkvalbuf(err(1),0.,tolp,'P(rho,s)',nfailed(1),ncheck(1),errmax(1))
       call checkvalbuf(err(2),0.,tol,'T ds/dT = du/dT',nfailed(2),ncheck(2),errmax(2))
       call checkvalbuf(err(3),0.,tolrho,'T ds/drho = du/drho - P/rho^2',nfailed(3),ncheck(3),errmax(3))
    enddo
 enddo
 call checkvalbuf_end('P recovered from density and entropy',ncheck(1),nfailed(1),errmax(1),tolp)
 call checkvalbuf_end('T ds/dT = du/dT',ncheck(2),nfailed(2),errmax(2),tol)
 call checkvalbuf_end('T ds/drho = du/drho - P/rho^2',ncheck(3),nfailed(3),errmax(3),tolrho)
 call update_test_scores(ntests,nfailed,npass)

end subroutine test_entropy

!----------------------------------------------------------------------------
!+
!  errors in the entropy at a given density (code units) and temperature:
!  err(1) relative error in the pressure recovered from density and entropy
!  err(2) error in T ds = du at constant density, relative to du
!  err(3) error in T ds = du - P/rho^2 drho at constant temperature,
!         relative to P/rho^2 drho
!+
!----------------------------------------------------------------------------
subroutine get_entropy_errors(ieos,rhoi,temp,err)
 use eos,     only:get_entropy,get_p_from_rho_s,gmw
 use physcon, only:kboltz
 integer, intent(in)  :: ieos
 real,    intent(in)  :: rhoi,temp
 real,    intent(out) :: err(3)
 real, parameter :: eps = 1.e-4
 real :: p0,u0,pp,pm,up,um,s0,sp,sm,p1,tempi

 call get_p_and_u_from_rhoT(ieos,rhoi,temp,p0,u0)
 s0 = get_entropy(rhoi,p0,gmw,ieos)
 err(1) = 0.
 ! for MESA, P(rho,s) is from separate tables only read in GR, see test_mesa_forward_backward in test_gr
 if (ieos /= 10) then
    tempi = temp*1.1  ! initial guess
    call get_p_from_rho_s(ieos,s0,rhoi,gmw,p1,tempi)
    err(1) = p1/p0 - 1.
 endif

 call get_p_and_u_from_rhoT(ieos,rhoi,temp*(1. + eps),pp,up)
 call get_p_and_u_from_rhoT(ieos,rhoi,temp*(1. - eps),pm,um)
 sp = get_entropy(rhoi,pp,gmw,ieos)
 sm = get_entropy(rhoi,pm,gmw,ieos)
 err(2) = real(kboltz)*temp*(sp - sm)/(up - um) - 1.

 call get_p_and_u_from_rhoT(ieos,rhoi*(1. + eps),temp,pp,up)
 call get_p_and_u_from_rhoT(ieos,rhoi*(1. - eps),temp,pm,um)
 sp = get_entropy(rhoi*(1. + eps),pp,gmw,ieos)
 sm = get_entropy(rhoi*(1. - eps),pm,gmw,ieos)
 err(3) = (real(kboltz)*temp*(sp - sm) - (up - um))/(2.*eps*p0/rhoi) + 1.

end subroutine get_entropy_errors

!----------------------------------------------------------------------------
!+
!  Relative error in the Maxwell relation
!
!   P = rho^2 du/drho|_T + T dP/dT|_rho
!
!  which follows from equality of the mixed second derivatives of the
!  entropy, with ds = du/T - P/(rho^2 T) drho. Density is in code units.
!  Derivatives are by central differences
!+
!----------------------------------------------------------------------------
real function thermodynamic_residual(ieos,rhoi,temp) result(resid)
 integer, intent(in) :: ieos
 real,    intent(in) :: rhoi,temp
 real, parameter :: eps = 1.e-4
 real :: p0,u0,pp,pm,up,um,dudlnrho,dpdlnT

 call get_p_and_u_from_rhoT(ieos,rhoi,temp,p0,u0)
 call get_p_and_u_from_rhoT(ieos,rhoi*(1. + eps),temp,pp,up)
 call get_p_and_u_from_rhoT(ieos,rhoi*(1. - eps),temp,pm,um)
 dudlnrho = (up - um)/(2.*eps)
 call get_p_and_u_from_rhoT(ieos,rhoi,temp*(1. + eps),pp,up)
 call get_p_and_u_from_rhoT(ieos,rhoi,temp*(1. - eps),pm,um)
 dpdlnT = (pp - pm)/(2.*eps)

 resid = (rhoi*dudlnrho + dpdlnT)/p0 - 1.

end function thermodynamic_residual

!----------------------------------------------------------------------------
!+
!  pressure and specific internal energy from density and temperature
!+
!----------------------------------------------------------------------------
subroutine get_p_and_u_from_rhoT(ieos,rhoi,temp,presi,ui)
 use eos, only:equationofstate,get_u_from_rhoT,gmw
 integer, intent(in)  :: ieos
 real,    intent(in)  :: rhoi,temp
 real,    intent(out) :: presi,ui
 real :: ponrhoi,spsoundi,tempi

 ui    = get_u_from_rhoT(rhoi,temp,gmw,ieos)
 tempi = temp
 call equationofstate(ieos,ponrhoi,spsoundi,rhoi,3.,2.,1.,tempi,ui)
 presi = ponrhoi*rhoi

end subroutine get_p_and_u_from_rhoT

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

end module testeos
