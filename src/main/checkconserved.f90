!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module checkconserved
!
! Utility routines to perform runtime checks that
! conservation laws are appropriately satisfied
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: boundary_dyn, dim, eos, externalforces, io, options, part
!
 use dim,            only:maxdusttypes,use_apr,mhd,periodic,inject_parts,driving,gr
 use eos,            only:eos_conserves_energy
 use options,        only:use_dustfrac,iexternalforce
 use part,           only:iboundary,npartoftype,ndustsmall,massoftype,igas,use_winds
 use boundary_dyn,   only:dynamic_bdy
 use externalforces, only:iext_corot_binary
 use io,             only:id,master,iverbose,warning,error,fatal
 implicit none
 real, public :: get_conserv = 1.0 ! to track when we have initial values for conservation laws
 real, public :: etot_in,angtot_in,totmom_in,mdust_in(maxdusttypes),mtot_in

 public :: init_conservation_checks, check_conservation_errors

 logical :: should_conserve_energy,should_conserve_momentum,should_conserve_angmom
 logical :: should_conserve_dustmass,should_conserve_aprmass

 private

contains

!----------------------------------------------------------------
!+
!  check if conservation of various properties *should* be
!  possible given the range of physics selected
!+
!----------------------------------------------------------------
subroutine init_conservation_checks()
 !
 ! should conserve energy if using adiabatic equation of state with no cooling
 ! as long as all heating terms are included
 !
 should_conserve_energy = eos_conserves_energy()
 !
 ! code should conserve momentum unless boundary particles are employed,
 ! or momentum is put in from outside (external forces, turbulent driving)
 !
 if (iexternalforce/=0) then
    should_conserve_momentum = .false.
 else
    should_conserve_momentum = (npartoftype(iboundary)==0)
 endif
 !
 ! code should conserve angular momentum as long as no boundaries (fixed or periodic)
 ! and as long as there are no non-radial forces (iexternalforce > 1) or driving
 !
 should_conserve_angmom = (npartoftype(iboundary)==0 .and. .not.periodic &
                          .and. iexternalforce <= 1)
 !
 ! should always conserve dust mass
 !
 should_conserve_dustmass = use_dustfrac
 !
 ! Each injection routine will need to bookeep conserved quantities, but until then...
 !
 if (inject_parts .or. use_winds .or. dynamic_bdy .or. use_apr .or. driving) then
    should_conserve_energy   = .false.
    should_conserve_momentum = .false.
    should_conserve_angmom   = .false.
 endif

 ! This is to check that total mass is conserved when we use apr
 ! It can't be used if mass is accreted or injected
 should_conserve_aprmass = (iexternalforce==0 .and. use_apr .and. .not.(inject_parts .or. use_winds))

end subroutine init_conservation_checks

!----------------------------------------------------------------
!+
!  routine to check conservation errors during the calculation
!  and stop if it is too large
!+
!----------------------------------------------------------------
subroutine check_conservation_error(val,ref,tol,label,decrease,scale)
 real,             intent(in) :: val,ref,tol
 character(len=*), intent(in) :: label
 logical,          intent(in), optional :: decrease
 real,             intent(in), optional :: scale  ! natural size of the quantity
 real :: err,refscale

 refscale = abs(ref)
 if (present(scale)) refscale = max(refscale,scale)
 if (refscale > 1.e-3) then
    err = (val - ref)/refscale
 else
    err = (val - ref)
 endif
 if (present(decrease)) then
    err = max(err,0.) ! allow decrease but not increase
 else
    err = abs(err)
 endif
 if (err > tol) then
    if ((trim(label) == 'angular momentum' .or. trim(label) == 'energy') &
        .and. iexternalforce == iext_corot_binary) then
       call error('evolve',trim(label)//' is not being conserved due to corotating frame',var='err',val=err)
    else
       call error('evolve','Large error in '//trim(label)//' conservation ',var='err',val=err)
       call do_not_publish_crap('evolve','Conservation errors too large to continue simulation')
    endif
 else
    if (iverbose >= 2) print "(a,es10.3)",trim(label)//' error is ',err
 endif

end subroutine check_conservation_error

!----------------------------------------------------------------
!+
!  routine to check conservation errors during the calculation
!  and stop if it is too large
!+
!----------------------------------------------------------------
subroutine check_conservation_errors(totmom,angtot,etot,ekin,mdust,mtot,hdivBonB_ave,hdivBonB_max,np_e_eq_0,np_cs_eq_0)
 real,            intent(in) :: totmom,angtot,etot,ekin,mdust(:),mtot,hdivBonB_ave,hdivBonB_max
 integer(kind=8), intent(in) :: np_e_eq_0,np_cs_eq_0
 integer :: j
 real    :: momscale

 ! momentum error relative to M*v_rms, not to the initial momentum alone. scale not used in GR
 momscale = 0
 if (.not.gr) momscale = sqrt(2.*mtot*max(ekin,0.))
 if (should_conserve_momentum) then
    call check_conservation_error(totmom,totmom_in,1.e-1,'linear momentum',scale=momscale)
 endif
 if (should_conserve_angmom)   call check_conservation_error(angtot,angtot_in,1.e-1,'angular momentum')
 if (should_conserve_energy)   call check_conservation_error(etot,etot_in,1.e-1,'energy')
 if (should_conserve_dustmass) then
    do j = 1,ndustsmall
       call check_conservation_error(mdust(j),mdust_in(j),1.e-1,'dust mass',decrease=.true.)
    enddo
 endif
 if (mhd) call check_magnetic_stability(hdivBonB_ave,hdivBonB_max)
 if (should_conserve_aprmass) call check_conservation_error(mtot,mtot_in,massoftype(igas),'total mass')

 if (id==master .and. iverbose >= 2) then
    if (np_e_eq_0  > 0) call warning('evolve','N gas particles with energy = 0',var='N',ival=int(np_e_eq_0,kind=4))
    if (np_cs_eq_0 > 0) call warning('evolve','N gas particles with sound speed = 0',var='N',ival=int(np_cs_eq_0,kind=4))
 endif

end subroutine check_conservation_errors

!----------------------------------------------------------------
!+
!  routine to check the stability of the magnetic field based upon
!  the values of h |divB|/B
!  Although not at true conservation check, this is a stability check
!  so is related to the checks performed here
!+
!----------------------------------------------------------------
subroutine check_magnetic_stability(hdivBonB_ave,hdivBonB_max)
 real, intent(in) :: hdivBonB_ave,hdivBonB_max

 if (hdivBonB_max > 100 .or. hdivBonB_ave > 0.1) then
    ! Tricco, Price & Bate (2016) suggest the average should remain lower than 0.01,
    ! but we will increase it here due to the nature of the exiting the code
    ! The suggestion of 512 was empirically determined in Dobbs & Wurster (2021)
    call do_not_publish_crap('evolve','h|divb|/b is too large; recommend to increase the overcleanfac')
 endif

end subroutine check_magnetic_stability

!----------------------------------------------------------------
!+
!  end the simulation if something appears to be going wrong
!+
!----------------------------------------------------------------
subroutine do_not_publish_crap(subr,msg)
 character(len=*), intent(in) :: subr,msg
 character(len=20) :: string

 call get_environment_variable('I_WILL_NOT_PUBLISH_CRAP',string)
 if (.not. (trim(string)=='yes')) then
    print "(2(/,a))",' You can ignore this error and continue by setting the ',&
                     ' environment variable I_WILL_NOT_PUBLISH_CRAP=yes to continue'
    call fatal(subr,msg)
 endif

end subroutine do_not_publish_crap

end module checkconserved
