!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module relaxstar
!
! Automated relaxation of stellar density profile,
!   iterating towards hydrostatic equilibrium
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - maxits   : *maximum number of relaxation iterations*
!   - tol_ekin : *tolerance on ekin/epot to stop relaxation*
!
! :Dependencies: apr, checksetup, damping, dem, deriv, dim, dump_utils,
!   energies, eos, externalforces, fileutils, infile_utils, initial, io,
!   io_summary, memory, neighkdtree, options, part, physcon, ptmass,
!   readwrite_dumps, setstar_utils, table_utils, units
!
 implicit none
 public :: relax_star,relax_dem,write_options_relax,read_options_relax

 real,    public  :: tol_ekin = 1.e-7 ! criteria for being converged
 integer, public  :: maxits = 1000

 real,    private :: gammaprev,hfactprev,mass1prev,demprev(4)
 integer, private :: ieos_prev

 integer, public :: ierr_setup_errors = 1, &
                    ierr_no_pressure  = 2, &
                    ierr_unbound = 3, &
                    ierr_notconverged = 4

 private

contains

!----------------------------------------------------------------
!+
!  relax a star to hydrostatic equilibrium. We run the main
!  code but with a fake equation of state, low neighbour number
!  and fixing the entropy as a function of r
!
!  IN:
!    rhotab(nt) - tabulated density as function of r (in code units)
!    pr(nt)     - tabulated pressure as function of r (in code units)
!    r(nt)      - radius for each point in the table
!    omega      - optional angular speed about z, in code units
!
!  IN/OUT:
!    xyzh(:,:) - positions and smoothing lengths of all particles
!+
!----------------------------------------------------------------
subroutine relax_star(nt,rhotab,pr,temp,r,npart,xyzh,use_var_comp,Xfrac,Yfrac,mu,&
                      iptmass_core,xyzmh_ptmass,ierr,npin,label,write_dumps,density_error,energy_error,mtab,omega)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_finite
 use table_utils,     only:yinterp
 use deriv,           only:get_derivs_global
 use dim,             only:maxp,maxvxyzu,gr,gravity,use_apr
 use part,            only:vxyzu,rad,eos_vars,massoftype,igas,apr_level,fxyzu,init_rho_from_h
 use initial,         only:initialise
 use memory,          only:allocate_memory
 use energies,        only:compute_energies,ekin,epot,etherm
 use checksetup,      only:check_setup
 use io,              only:error,warning,fatal,id,master
 use fileutils,       only:getnextfilename
 use eos,             only:gamma,eos_outputs_mu,ieos,eos_has_pressure_without_u,polyk
 use physcon,         only:pi
 use options,         only:iexternalforce
 use io_summary,      only:summary_initialise
 use setstar_utils,   only:set_star_thermalenergy,set_star_composition
 use apr,             only:init_apr,update_apr
 use neighkdtree,     only:allocate_neigh,leaf_is_active
 integer,           intent(in)    :: nt,iptmass_core
 integer,           intent(inout) :: npart
 real,              intent(in)    :: rhotab(nt),pr(nt),temp(nt),r(nt)
 logical,           intent(in)    :: use_var_comp
 real, allocatable, intent(in)    :: Xfrac(:),Yfrac(:),mu(:)
 real,              intent(inout) :: xyzh(:,:),xyzmh_ptmass(:,:)
 integer,           intent(out)   :: ierr
 integer,           intent(in),  optional :: npin
 character(len=*),  intent(in),  optional :: label
 logical,           intent(in),  optional :: write_dumps
 real,              intent(out), optional :: density_error,energy_error
 real,              intent(in),  optional :: mtab(nt)
 real,              intent(in),  optional :: omega ! signed angular speed about z, in code units
 integer :: nits,nerr,nwarn,iunit,i1
 real    :: t,dt,rmserr,rstar,mstar,tdyn,x0(3),mtot
 real    :: entrop(nt),utherm(nt),mr(nt),rmax,omega_star
 logical :: converged,restart
 logical, parameter :: fix_entrop = .true. ! fix entropy instead of thermal energy
 logical :: write_files
 character(len=20) :: filename,mylabel

 i1 = 0
 if (present(npin)) i1 = npin  ! starting position in particle array
 !
 ! optional argument to not write files to disk
 !
 write_files = .true.
 if (present(write_dumps)) write_files = write_dumps
 !
 ! label for relax_star snapshots
 !
 mylabel = ''
 if (present(label)) mylabel = label
 !
 ! save settings and set a bunch of options
 !
 ierr = 0
 omega_star = 0.
 if (present(omega)) omega_star = omega
 if (.not.ieee_is_finite(omega_star)) then
    call error('relax_star','angular speed must be finite')
    ierr = ierr_setup_errors
    return
 endif
 if (omega_star /= 0. .and. (gr .or. .not.gravity .or. iexternalforce > 0)) then
    call error('relax_star','rotating relaxation requires Newtonian gravity without external forces')
    ierr = ierr_setup_errors
    return
 endif
 x0 = 0.
 if (gr) x0 = [1000.,0.,0.]   ! for GR need to shift star away from origin to avoid singularities
 rstar = maxval(r)

 !The mass profile is constructed from the density profile unless mtab is present.
 !If mtab is present, it is used as the mass profile.
 if (present(mtab)) then
    mr=mtab
 else
    mr = get_mr(rhotab,r)
 endif

 mstar = mr(nt)   ! mstar is the mass of the star excluding the core
 mtot = mstar
 if (iptmass_core > 0) mtot = mtot + xyzmh_ptmass(4,iptmass_core) ! mtot is the total mass of the star
 tdyn  = 2.*pi*sqrt(rstar**3/(32.*mtot))
 if (id==master) print*,'rstar = ',rstar,' mstar = ',mtot, ' tdyn = ',tdyn
 !
 ! see if we can restart or skip the relaxation process
 ! based on a previous run
 !
 filename = 'relax'//trim(mylabel)//'_00000'
 call check_for_existing_file(filename,npart,massoftype(igas),&
                              xyzh,vxyzu,restart,ierr)
 !
 ! quit with fatal error if non-matching file found, otherwise
 ! this will be overwritten
 !
 if (write_files .and. ierr /= 0) then
    if (id==master) print "(a)",' ERROR: pre-existing relaxed star dump(s) do not match'
    call fatal('relax_star','please delete relax'//trim(mylabel)//'_* and restart...')
 endif

 call set_options_for_relaxation(tdyn)
 call summary_initialise()
 if (gr) call shift_star_origin(x0,i1,npart,xyzh,iptmass_core,xyzmh_ptmass)
 !
 ! check particle setup is sensible
 !
 call check_setup(nerr,nwarn,restart=.true.) ! restart=T allows accreted/masked particles
 if (nerr > 0) then
    call error('relax_star','cannot relax star because particle setup contains errors')
    call restore_original_options(i1,npart)
    ierr = ierr_setup_errors
    return
 endif

 ! if using apr, options set in setup file but needs to be initialised here
 if (use_apr) then
    if (.not.allocated(leaf_is_active)) call allocate_neigh
    call init_apr(apr_level,ierr)
    call update_apr(npart,xyzh,vxyzu,fxyzu,apr_level)
 endif

 !
 ! define utherm(r) based on P(r) and rho(r)
 ! and use this to set the thermal energy of all particles
 !
 where (rhotab > epsilon(0.) .and. gamma > 1.)
    entrop = pr/rhotab**gamma
    utherm = pr/(rhotab*(gamma-1.))
 elsewhere
    entrop = 0.
    utherm = 0.
 end where

 if (any(utherm(1:nt-1) <= 0.) .and. .not.eos_has_pressure_without_u(ieos)) then
    call error('relax_star','relax-o-matic needs non-zero pressure array set in order to work')
    call restore_original_options(i1,npart)
    ierr = ierr_no_pressure
    return
 endif
 call init_rho_from_h(i1+1,npart)
 call reset_u_and_get_errors(i1,npart,xyzh,vxyzu,x0,rad,nt,mr,rhotab,&
                             utherm,entrop,fix_entrop,rmax,rmserr)
 !
 ! compute derivatives the first time around
 !
 t = 0.
 call allocate_memory(int(min(2*npart,maxp),kind=8))
 call get_derivs_global()
 ! particles just split by APR are clumped, so their density is too high to
 ! set u from the entropy: use the u(m) profile until the star has relaxed
 call reset_u_and_get_errors(i1,npart,xyzh,vxyzu,x0,rad,nt,mr,rhotab,&
                             utherm,entrop,(fix_entrop .and. .not.use_apr),rmax,rmserr)
 call compute_energies(t)
 !
 ! perform sanity checks
 !
 if (etherm > abs(epot) .and. ieos /= 9) then
    call error('relax_star','cannot relax star because it is unbound (etherm > epot)')
    if (id==master) print*,' Etherm = ',etherm,' Epot = ',Epot
    if (maxvxyzu < 4) print "(/,a,/)",' *** Try compiling with ISOTHERMAL=no instead... ***'
    call restore_original_options(i1,npart)
    ierr = ierr_unbound
    return
 endif
 if (id==master) print "(/,3(a,1pg11.3),/,a,1pg11.3,a,i0)",&
   ' RELAX-A-STAR-O-MATIC: Etherm:',etherm,' Epot:',Epot, ' R*:',maxval(r), &
   '       WILL stop when Ekin/Epot < ',tol_ekin,' OR Iter=',maxits

 if (write_files) then
    if (gr) call shift_star_origin(-x0,i1,npart,xyzh,iptmass_core,xyzmh_ptmass)
    if (.not.restart) call write_relaxed_dump(t,filename,i1,npart,xyzh,vxyzu,x0,omega_star)
    ! move star back to 100,0,0
    if (gr) call shift_star_origin(x0,i1,npart,xyzh,iptmass_core,xyzmh_ptmass)
    open(newunit=iunit,file='relax'//trim(mylabel)//'.ev',status='replace')
    write(iunit,"(a)") '# nits,rmax,etherm,epot,ekin/epot,L2_{err}'
 endif
 converged = .false.
 dt = 0.
 nits = 0
 rmserr = 0.
 ekin = 0.
 epot = 1. ! to avoid compiler warning
 do while (.not. converged .and. nits < maxits)
    nits = nits + 1
    !
    ! shift particles by one "timestep"
    !
    t = t + dt
    call shift_particles(i1,npart,xyzh,vxyzu,t,dt,x0,omega_star)
    ! if using apr, update here
    if (use_apr) call update_apr(npart,xyzh,vxyzu,fxyzu,apr_level)
    !
    ! reset thermal energy and calculate information
    !
    call reset_u_and_get_errors(i1,npart,xyzh,vxyzu,x0,rad,nt,mr,&
         rhotab,utherm,entrop,fix_entrop,rmax,rmserr)
    !
    ! compute energies and check for convergence
    !
    call compute_energies(t)
    converged = (ekin > 0. .and. ekin/abs(epot) < tol_ekin) !.and. rmserr < 0.01*tol_dens)
    !
    ! print information to screen
    !
    if (id==master .and. mod(nits,10)==0 .or. nits==1) then
       print "(a,i0,a,i0,a,2pf6.2,2(a,1pg11.3))",&
             ' Relaxing star: Iter ',nits,'/',maxits, &
             ', dens error:',rmserr,'%, R*:',rmax,' Ekin/Epot:',ekin/abs(epot)
    endif
    !
    ! additional diagnostic output, mainly for debugging/checking
    !
    if (write_files) then
       !
       ! write information to the relax.ev file
       !
       write(iunit,*) nits,rmax,etherm,epot,ekin/abs(epot),rmserr
       !
       ! write dump files
       !
       if (mod(nits,100)==0 .or. ((nits==maxits .or. converged).and.nits > 1)) then
          filename = getnextfilename(filename)

          !
          ! before writing a file, set the real thermal energy profile
          ! so the file is useable as a starting file for the main calculation
          !
          if (use_var_comp) call set_star_composition(eos_outputs_mu(ieos_prev),&
                                 npart,xyzh,Xfrac,Yfrac,mu,mr,eos_vars,npin=i1,x0=x0)

          if (maxvxyzu==4) call set_star_thermalenergy(ieos_prev,rhotab,pr,temp,&
                                r,nt,npart,xyzh,vxyzu,rad,eos_vars,.true.,&
                                use_var_comp=.false.,initialtemp=1.e3,polyk_in=polyk,npin=i1,x0=x0)

          ! write relaxation snapshots
          if (write_files) then
             ! move star back to 0,0,0
             if (gr) call shift_star_origin(-x0,i1,npart,xyzh,iptmass_core,xyzmh_ptmass)
             ! write snapshot
             call write_relaxed_dump(t,filename,i1,npart,xyzh,vxyzu,x0,omega_star)
             ! move star back to 100,0,0
             if (gr) call shift_star_origin(x0,i1,npart,xyzh,iptmass_core,xyzmh_ptmass)
          endif

          ! flush the relax.ev file
          call flush(iunit)

          ! restore the fake thermal energy profile
          call reset_u_and_get_errors(i1,npart,xyzh,vxyzu,x0,rad,nt,mr,rhotab,&
               utherm,entrop,fix_entrop,rmax,rmserr)
       endif
    endif
 enddo
 if (write_files) close(iunit)
 !
 ! optional diagnostics
 !
 if (present(density_error)) density_error = rmserr
 if (present(energy_error))  energy_error = ekin/abs(epot)
 !
 ! warn if relaxation finished due to hitting nits=nitsmax
 !
 if (.not.converged) then
    call warning('relax_star','relaxation did not converge, just reached max iterations')
    ierr = ierr_notconverged
 else
    if (id==master) print "(5(a,/),/,a,/,/,a,/)",&
    "                             _                    _ ",&
    "                    _ __ ___| | __ ___  _____  __| |",&
    "                   | '__/ _ \ |/ _` \ \/ / _ \/ _` |",&
    "                   | | |  __/ | (_| |>  <  __/ (_| |",&
    "          o  o  o  |_|  \___|_|\__,_/_/\_\___|\__,_|  o  o  o",&
    "          ************  Check the profile using: ************", &
    "                  splash "//trim(filename)//" -y density -x r",&
    "          ***************************************************"
 endif
 !
 ! unfake some things
 !
 call restore_original_options(i1,npart)

 if (omega_star /= 0.) call set_spin_velocity(i1,npart,xyzh,vxyzu,x0,omega_star)

 ! move star back to 0,0,0
 if (gr) call shift_star_origin(-x0,i1,npart,xyzh,iptmass_core,xyzmh_ptmass)

end subroutine relax_star

!----------------------------------------------------------------
!+
!  relax dem grains i1+1..npart under self-gravity and frictionless
!  contacts by asynchronous shifting, in a frame rotating at omega
!  about z. Grains first shift by a shrinking fraction of h along a,
!  so that grains out of contact fall in, then by 0.5*dt^2*a with
!  the contact timestep. Grains are left at rest with no spin
!+
!----------------------------------------------------------------
subroutine relax_dem(i1,npart,xyzh,vxyzu,ierr,omega)
 use deriv,    only:get_derivs_global
 use dim,      only:gravity,maxp
 use part,     only:spinxyz
 use memory,   only:allocate_memory
 use options,  only:idamp
 use energies, only:compute_energies,ekin,epot
 use io,       only:error,warning,id,master
 integer, intent(in)    :: i1,npart
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 integer, intent(out)   :: ierr
 real,    intent(in), optional :: omega
 real    :: t,dt,omega_body,fshift
 real, parameter :: x0(3) = 0.
 integer, parameter :: nanneal = 600
 integer :: nits
 logical :: converged

 ierr = 0
 if (.not.gravity) then
    call error('relax_dem','relaxing dem grains needs self-gravity')
    ierr = ierr_setup_errors
    return
 endif
 omega_body = 0.
 if (present(omega)) omega_body = omega
 !
 ! frictionless, cohesionless contacts and no damping, which would
 ! depend on the units; grains start at rest with no spin
 !
 call set_options_for_relaxation(0.)
 idamp = 0
 vxyzu(1:3,i1+1:npart) = 0.
 spinxyz(:,i1+1:npart) = 0.
 call allocate_memory(int(min(2*npart,maxp),kind=8))
 call get_derivs_global()
 !
 ! settle: shift by a shrinking fraction of h along the acceleration,
 ! so that grains out of contact fall onto the pile
 !
 t = 0.
 fshift = 0.2
 do nits=1,nanneal
    call shift_particles(i1,npart,xyzh,vxyzu,t,dt,x0,omega_body,fshift=fshift)
    fshift = 0.99*fshift
 enddo
 !
 ! relax: shift with the contact timestep until the kinetic energy of
 ! the shifts is small compared to the gravitational energy
 !
 nits = 0
 converged = .false.
 do while (.not.converged .and. nits < maxits)
    nits = nits + 1
    call shift_particles(i1,npart,xyzh,vxyzu,t,dt,x0,omega_body)
    t = t + dt
    call compute_energies(t)
    converged = (ekin > 0. .and. ekin/abs(epot) < tol_ekin)
    if (id==master .and. (mod(nits,10)==0 .or. nits==1)) &
       print "(a,i0,a,i0,a,1pg11.3)",' Relaxing dem particles: Iter ',nits,'/',maxits,' Ekin/Epot:',ekin/abs(epot)
 enddo
 if (.not.converged) then
    call warning('relax_dem','relaxation did not converge, just reached max iterations')
    ierr = ierr_notconverged
 endif
 !
 ! leave the grains at rest with no spin, and restore the options
 !
 spinxyz(:,i1+1:npart) = 0.
 call restore_original_options(i1,npart)

end subroutine relax_dem

!----------------------------------------------------------------
!+
!  shift particles: this is like timestepping but done
!  asynchronously. Each particle shifts by dx = 0.5*dt^2*a
!  where dt is the local courant timestep, i.e. h/c_s, and a
!  includes the forces from sink particles and external potentials
!+
!----------------------------------------------------------------
subroutine shift_particles(i1,npart,xyzh,vxyzu,t,dtmin,x0,omega,fshift)
 use deriv,          only:get_derivs_global
 use part,           only:fxyzu,fext,rho,xyzmh_ptmass,nptmass,iphase,iamtype,idem,&
                           massoftype,maxphase,maxp,use_dem
 use ptmass,         only:get_accel_sink_gas
 use eos,            only:get_spsound
 use options,        only:ieos,iexternalforce
 use externalforces, only:externalforce
 use dim,            only:gr
 use dem,            only:get_dem_dt
 integer, intent(in)    :: i1,npart
 real,    intent(inout) :: xyzh(:,:), vxyzu(:,:)
 real,    intent(in)    :: t
 real,    intent(out)   :: dtmin
 real,    intent(in)    :: x0(3),omega
 real,    intent(in), optional :: fshift  ! if given, dem grains shift by fshift*h along a
 real :: dx(3),dti,phi,rhoi,cs,hi,centrifugal(3),fexti(3),dtdem,fsh,ai
 integer :: i,nlargeshift
 logical :: isdem,use_phase
!
! shift particles asynchronously
!
 dtmin = huge(dtmin)
 nlargeshift = 0
 ! dem grains shift with a multiple of the contact timestep
 dtdem = 0.
 if (use_dem) dtdem = 5.*get_dem_dt(massoftype(idem))
 fsh = 0.
 if (present(fshift)) fsh = fshift
 use_phase = (use_dem .and. maxphase==maxp)
 !$omp parallel do schedule(guided) default(none) &
 !$omp shared(i1,npart,xyzh,vxyzu,fxyzu,fext,xyzmh_ptmass,nptmass,ieos,rho,x0,omega,iexternalforce,t) &
 !$omp shared(iphase,dtdem,use_phase,fsh) &
 !$omp private(i,dx,dti,phi,cs,rhoi,hi,centrifugal,fexti,isdem,ai) &
 !$omp reduction(min:dtmin) &
 !$omp reduction(+:nlargeshift)
 do i=i1+1,npart
    fext(1:3,i) = 0.
    if (nptmass > 0) then
       call get_accel_sink_gas(nptmass,xyzh(1,i),xyzh(2,i),xyzh(3,i),xyzh(4,i),&
                               xyzmh_ptmass,fext(1,i),fext(2,i),fext(3,i),phi)
    endif
    if (iexternalforce > 0 .and. .not.gr) then
       call externalforce(iexternalforce,xyzh(1,i),xyzh(2,i),xyzh(3,i),xyzh(4,i),t,&
                          fexti(1),fexti(2),fexti(3),phi,ii=i,rhoi=rho(i))
       fext(1:3,i) = fext(1:3,i) + fexti
    endif
    hi = xyzh(4,i)
    isdem = .false.
    if (use_phase) isdem = (iamtype(iphase(i))==idem)
    centrifugal = omega**2*[xyzh(1,i)-x0(1),xyzh(2,i)-x0(2),0.]
    if (isdem) then
       dti = dtdem
       if (fsh > 0.) then
          ai = norm2(fxyzu(1:3,i) + fext(1:3,i) + centrifugal)
          if (ai > 0.) dti = sqrt(2.*fsh*hi/ai)
       endif
    else
       rhoi = rho(i)
       cs = get_spsound(ieos,xyzh(:,i),rhoi,vxyzu(:,i))
       dti = 0.3*hi/cs   ! h/cs
    endif
    ! Find force balance in the rotating frame, without integrating an orbit.
    dx  = 0.5*dti**2*(fxyzu(1:3,i) + fext(1:3,i) + centrifugal)
    if (dot_product(dx,dx) > hi**2) then
       dx = dx / sqrt(dot_product(dx,dx)) * hi  ! Avoid large shift in particle position
       nlargeshift = nlargeshift + 1
    endif
    xyzh(1:3,i) = xyzh(1:3,i) + dx(:)
    vxyzu(1:3,i) = dx(:)/dti ! fake velocities, so we can measure kinetic energy
    dtmin = min(dtmin,dti)   ! used to print a "time" in the output (but it is fake)
 enddo
 !$omp end parallel do
 if (nlargeshift > 0) print*,'Warning: Restricted dx for ', nlargeshift, 'particles'
 !
 ! get forces on particles
 !
 call get_derivs_global()

end subroutine shift_particles

!----------------------------------------------------------------
!+
!  assign the physical rigid-spin velocity after relaxation
!+
!----------------------------------------------------------------
subroutine set_spin_velocity(i1,npart,xyzh,vxyzu,x0,omega)
 integer, intent(in) :: i1,npart
 real, intent(in) :: xyzh(:,:),x0(3),omega
 real, intent(inout) :: vxyzu(:,:)

 vxyzu(1,i1+1:npart) = -omega*(xyzh(2,i1+1:npart)-x0(2))
 vxyzu(2,i1+1:npart) =  omega*(xyzh(1,i1+1:npart)-x0(1))
 vxyzu(3,i1+1:npart) = 0.

end subroutine set_spin_velocity

!----------------------------------------------------------------
!+
!  save physical spin velocities, retaining residual velocities for
!  the convergence criterion and subsequent asynchronous shifts
!+
!----------------------------------------------------------------
subroutine write_relaxed_dump(t,filename,i1,npart,xyzh,vxyzu,x0,omega)
 use readwrite_dumps, only:write_fulldump
 real, intent(in) :: t,xyzh(:,:),x0(3),omega
 character(len=*), intent(in) :: filename
 integer, intent(in) :: i1,npart
 real, intent(inout) :: vxyzu(:,:)
 real, allocatable :: residual_velocity(:,:)

 if (omega /= 0.) then
    residual_velocity = vxyzu(1:3,i1+1:npart)
    call set_spin_velocity(i1,npart,xyzh,vxyzu,x0,omega)
 endif
 call write_fulldump(t,filename)
 if (omega /= 0.) vxyzu(1:3,i1+1:npart) = residual_velocity

end subroutine write_relaxed_dump

!----------------------------------------------------------------
!+
!  shift the origin of the star, mainly to avoid coordinate
!  singularities in GR code
!+
!----------------------------------------------------------------
subroutine shift_star_origin(x0,i1,npart,xyzh,iptmass_core,xyzmh_ptmass)
 integer, intent(in)    :: i1,npart,iptmass_core
 real,    intent(inout) :: xyzh(:,:)
 real,    intent(in)    :: x0(3)
 real,    intent(inout) :: xyzmh_ptmass(:,:)
 integer :: i

 !$omp parallel do schedule(guided) default(none) &
 !$omp shared(xyzh,x0,i1,npart) &
 !$omp private(i)
 do i=i1+1,npart
    xyzh(1:3,i) = xyzh(1:3,i) + x0
 enddo
 !$omp end parallel do

 if (iptmass_core > 0 .and. iptmass_core <= size(xyzmh_ptmass,2)) then
    xyzmh_ptmass(1:3,iptmass_core) = xyzmh_ptmass(1:3,iptmass_core) + x0
 endif

end subroutine shift_star_origin

!----------------------------------------------------------------
!+
!  reset the thermal energy to be exactly p(r)/((gam-1)*rho(r))
!  according to the desired p(r) and rho(r)
!  also compute error between true rho(r) and desired rho(r)
!+
!----------------------------------------------------------------
subroutine reset_u_and_get_errors(i1,npart,xyzh,vxyzu,x0,rad,nt,mr,rhotab,&
                                  utherm,entrop,fix_entrop,rmax,rmserr)
 use table_utils,   only:yinterp
 use part,          only:rho,maxvxyzu
 use dim,           only:do_radiation
 use eos,           only:gamma
 use setstar_utils, only:get_mass_coord
 integer, intent(in)    :: i1,npart,nt
 real,    intent(in)    :: xyzh(:,:),x0(3),mr(nt),rhotab(nt),utherm(nt),entrop(nt)
 real,    intent(inout) :: vxyzu(:,:),rad(:,:)
 real,    intent(out)   :: rmax,rmserr
 logical, intent(in)    :: fix_entrop
 real :: ri,rhor,rhoi,rho1,mstar,massri
 real, allocatable :: mass_enclosed_r(:)
 integer :: i

 rho1 = yinterp(rhotab,mr,0.)
 rmax = 0.
 rmserr = 0.

 call get_mass_coord(i1,npart,xyzh,mass_enclosed_r,x0)
 mstar = mr(nt)

 !$omp parallel do schedule(guided) default(none) &
 !$omp shared(i1,npart,xyzh,vxyzu,x0,mass_enclosed_r,mr,rhotab,utherm,entrop) &
 !$omp shared(fix_entrop,gamma,rho) &
 !$omp private(i,ri,rhor,rhoi,massri) &
 !$omp reduction(+:rmserr) &
 !$omp reduction(max:rmax)
 do i = i1+1,npart
    ri = sqrt(dot_product(xyzh(1:3,i)-x0,xyzh(1:3,i)-x0))
    massri = mass_enclosed_r(i-i1)
    rhor = yinterp(rhotab,mr,massri) ! analytic rho(r)

    rhoi = rho(i) ! actual rho
    if (maxvxyzu >= 4) then
       if (fix_entrop .and. gamma > 1.) then
          vxyzu(4,i) = (yinterp(entrop,mr,massri)*rhoi**(gamma-1.))/(gamma-1.)
       else
          vxyzu(4,i) = yinterp(utherm,mr,massri)
       endif
    endif
    rmserr = rmserr + (rhor - rhoi)**2
    rmax   = max(rmax,ri)
 enddo
 !$omp end parallel do
 if (do_radiation) rad = 0.
 rmserr = sqrt(rmserr/npart)/rho1

 deallocate(mass_enclosed_r)

end subroutine reset_u_and_get_errors

!----------------------------------------------------------------
!+
!  set code options specific to relaxation calculations
!+
!----------------------------------------------------------------
subroutine set_options_for_relaxation(tdyn)
 use eos,  only:ieos,gamma,eos_has_pressure_without_u
 use part, only:hfact,maxvxyzu,gr,use_dem
 use damping, only:damp,tdyn_s
 use options, only:idamp
 use units,          only:utime
 use externalforces, only:mass1
 use dem,            only:init_dem,mu_s,mu_r,mu_t,cohesion_pa
 real, intent(in) :: tdyn

 gammaprev = gamma
 hfactprev = hfact
 ieos_prev = ieos
 mass1prev = mass1
 demprev   = (/mu_s,mu_r,mu_t,cohesion_pa/)
 !
 ! turn on settings appropriate to relaxation
 !
 if (maxvxyzu >= 4 .and. .not.eos_has_pressure_without_u(ieos)) ieos = 2
 if (tdyn > 0.) then
    idamp = 2
    tdyn_s = tdyn*utime
 else
    idamp = 1
    damp = 0.05
 endif
 if (gr) mass1 = 0. ! use Minkowski metric during relaxation
 ! frictionless, cohesionless dem contacts
 if (use_dem) then
    mu_s = 0.
    mu_r = 0.
    mu_t = 0.
    cohesion_pa = 0.
    call init_dem()
 endif

end subroutine set_options_for_relaxation
!----------------------------------------------------------------
!+
!  check if a previous snapshot exists of the relaxed star
!+
!----------------------------------------------------------------
subroutine check_for_existing_file(filename,npart,mgas,xyzh,vxyzu,restart,ierr)
 use dump_utils, only:open_dumpfile_r,read_header,dump_h,lenid,extract
 use fileutils,  only:getnextfilename
 use io,         only:idump,idisk1,id,nprocs,iprint,iverbose
 use readwrite_dumps, only:read_dump
 character(len=*), intent(inout) :: filename
 integer,          intent(in)    :: npart
 real,             intent(in)    :: mgas
 real,             intent(inout) :: xyzh(:,:),vxyzu(:,:)
 logical,          intent(out)   :: restart
 integer,          intent(out)   :: ierr
 logical :: iexist
 character(len=len(filename)) :: restart_file,filetmp
 character(len=lenid) :: fileid
 type(dump_h) :: hdr
 integer :: npartfile,iverboseprev
 real :: hfactfile,tfile,mfile
 !
 ! check for the last file in the list relax_00000, relax_00001 etc
 !
 ierr = 0
 iexist = .true.
 filetmp = filename
 restart_file = ''
 restart = .false.
 do while (iexist)
    inquire(file=filetmp,exist=iexist)
    if (iexist) then
       restart_file = filetmp
       filetmp = getnextfilename(filetmp)
    endif
 enddo
 if (len_trim(restart_file) <= 0) return

 print "(/,1x,a,/)",'>> RESTARTING relaxation from '//trim(restart_file)
 iverboseprev = iverbose
 call open_dumpfile_r(idump,restart_file,fileid,ierr)
 call read_header(idump,hdr,ierr)
 close(idump)
 if (ierr /= 0) then
    print "(a)",' ERROR: could not read file header'
    return
 else
    call extract('nparttot',npartfile,hdr,ierr,default=0)
    if (npartfile /= npart) then
       print "(a,i0,a,i0)",' ERROR: np=',npartfile,' in '//&
         trim(restart_file)//' differs from current np=',npart
       ierr = 2
       return
    else
       call extract('massoftype',mfile,hdr,ierr,default=0.)
       if (abs(mfile-mgas) > epsilon(0.)) then
          print "(a,es10.3,a,es10.3)",' ERROR: M=',npart*mfile,' in '//&
            trim(restart_file)//' differs from current M=',npart*mgas
          ierr = 3
          return
       else
          iverbose = -1
          restart = .true.
          call read_dump(restart_file,tfile,hfactfile,&
                         idisk1,iprint,id,nprocs,ierr)
          filename = restart_file
       endif
    endif
 endif
 iverbose = iverboseprev

end subroutine check_for_existing_file

!--------------------------------------------------
!+
!  get mass coordinate m(r) = \int 4.*pi*rho*r^2 dr
!+
!--------------------------------------------------
function get_mr(rho,r) result(mr)
 use physcon, only:pi
 real, intent(in) :: rho(:),r(:)
 real :: mr(size(r))
 integer :: i

 mr(1) = 0.
 do i=2,size(rho)
    mr(i) = mr(i-1) + 4./3.*pi*rho(i) * (r(i) - r(i-1)) * (r(i)**2 + r(i)*r(i-1) + r(i-1)**2)
 enddo

end function get_mr

!----------------------------------------------------------------
!+
!  restore previous settings
!+
!----------------------------------------------------------------
subroutine restore_original_options(i1,npart)
 use eos,     only:ieos,gamma
 use damping, only:damp
 use options, only:idamp
 use part,    only:hfact,vxyzu,gr,use_dem
 use externalforces, only:mass1
 use dem,            only:init_dem,mu_s,mu_r,mu_t,cohesion_pa
 integer, intent(in) :: i1,npart

 gamma = gammaprev
 hfact = hfactprev
 ieos  = ieos_prev
 idamp = 0
 damp = 0.
 vxyzu(1:3,i1+1:npart) = 0.
 if (gr) mass1 = mass1prev
 if (use_dem) then
    mu_s = demprev(1)
    mu_r = demprev(2)
    mu_t = demprev(3)
    cohesion_pa = demprev(4)
    call init_dem()
 endif

end subroutine restore_original_options

!----------------------------------------------------------------
!+
!  write relaxation options to .setup file
!+
!----------------------------------------------------------------
subroutine write_options_relax(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 call write_inopt(tol_ekin,'tol_ekin','tolerance on ekin/epot to stop relaxation',iunit)
 call write_inopt(maxits,'maxits','maximum number of relaxation iterations',iunit)

end subroutine write_options_relax

!----------------------------------------------------------------
!+
!  read relaxation options from .setup file
!+
!----------------------------------------------------------------
subroutine read_options_relax(db,nerr)
 use infile_utils, only:inopts,read_inopt
 type(inopts),              intent(inout) :: db(:)
 integer,                   intent(inout) :: nerr

 call read_inopt(tol_ekin,'tol_ekin',db,errcount=nerr)
 call read_inopt(maxits,'maxits',db,errcount=nerr)

end subroutine read_options_relax

end module relaxstar
