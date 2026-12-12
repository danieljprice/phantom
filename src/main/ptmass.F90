!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module ptmass
!
! This module contains everything to do with
!  sink / point mass particles
!
!  These are treated quite differently to SPH particles,
!  are not included in the neighbour lists and in principle
!  should be stored (as identical copies) on every MPI processor
!  NOTE: only certain types of particles are allowed to be accreted onto
!        sink particles (during creation or normal accretion).  The list
!        of 'accretable' particles is given in (and can be modified in)
!        in function 'is_accretable' in the 'part' module.
!
! :References: Bate, Bonnell & Price (1995), MNRAS 277, 362-376 [BBP95]
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - f_acc           : *particles < f_acc*h_acc accreted without checks*
!   - f_crit_override : *unconditional sink formation if rho > f_crit_override*rho_crit*
!   - h_acc           : *accretion radius for new sink particles*
!   - h_soft_sinkgas  : *softening length for new sink particles*
!   - h_soft_sinksink : *softening length between sink particles*
!   - icreate_sinks   : *allow automatic sink particle creation*
!   - isink_potential : *sink potential (0=1/r,1=surf)*
!   - r_crit          : *critical radius for point mass creation (no new sinks < r_crit from existing sink)*
!   - r_merge_cond    : *sinks will merge if bound within this radius*
!   - r_merge_uncond  : *sinks will unconditionally merge within this separation*
!   - r_neigh         : *searching radius to detect subgroups*
!   - rho_crit_cgs    : *density above which sink particles are created (g/cm^3)*
!   - use_regnbody    : *allow subgroup integration method*
!   - use_sinktree    : *allow ptmasses to be pushed in the kd-tree*
!
! :Dependencies: HIIRegion, boundary, densityforce, dim, eos,
!   eos_barotropic, eos_piecewise, extern_geopot, extern_gr,
!   externalforces, infile_utils, io, io_summary, kernel, metric_tools,
!   mpidomain, mpiutils, neighkdtree, options, orbits, part, physcon,
!   ptmass_heating, random, subgroup, timestep, timestep_ind, units,
!   vectorutils
!
 use part,    only:nsinkproperties,gravity,is_accretable,&
                   ihsoft,ihacc,ispinx,ispiny,ispinz,imacc,iJ2,iReff
 use io,      only:iscfile,iskfile,id,master
 use options, only:write_files
 implicit none

 public :: init_ptmass, finish_ptmass
 public :: pt_write_sinkev, pt_close_sinkev
 public :: get_accel_sink_gas, get_accel_sink_gas_all, get_accel_sink_sink
 public :: merge_sinks,ptmass_merge_release
 public :: ptmass_kick,ptmass_drift,ptmass_vdependent_correction
 public :: ptmass_accrete, ptmass_create
 public :: ptmass_create_stars,ptmass_create_seeds,ptmass_check_stars
 public :: write_options_ptmass,read_options_ptmass
 public :: update_ptmass
 public :: calculate_mdot
 public :: ptmass_calc_enclosed_mass
 public :: ptmass_boundary_crossing
 public :: set_integration_precision
 public :: get_pressure_on_sinks
 public :: ptmass_check_acc
 public :: ptmass_create_all

 ! settings affecting routines in module (read from/written to input file)
 integer, public :: icreate_sinks = 0 ! 1-standard sink creation scheme 2-Star formation scheme using core prescription
 integer, public :: iseed_sf = 313    ! seed used to sample random value for icreate == 2 prescription...
 integer, public :: ipart_createstars = 0 ! particle id that needs to create stars after reaching tmax_acc
 integer, public :: ipart_createseeds = 0 ! particle id that needs to create seeds after reaching tseeds
 integer, public :: isink_potential = 0
 real,    public :: rho_crit_cgs  = 1.e-10
 real,    public :: r_crit = 5.e-3
 real,    public :: h_acc  = 1.e-3
 real,    public :: f_acc  = 0.8
 real,    public :: h_soft_sinkgas  = 0.0
 real,    public :: h_soft_sinksink = 0.0
 real,    public :: r_merge_uncond  = 0.0     ! sinks will unconditionally merge if they touch
 real,    public :: r_merge_cond    = 0.0     ! sinks will merge if bound within this radius
 real,    public :: f_crit_override = 0.0     ! 1000.
! settings controlling star formation prescription (icreate_sink == 2)
 real,    public :: tmax_acc = huge(f_acc)
 real,    public :: tseeds   = huge(f_acc)
 integer, public :: n_max    = 5

 logical, public :: merge_release_sort = .true.
 logical, public :: use_regnbody       = .false. ! subsystems switch
 logical, public :: use_fourthorder    = .true.
 integer, public :: n_force_order      = 3

 real, public, parameter :: dk2(3) = (/0.5,0.5,0.0/)
 real, public, parameter :: ck2(2) = (/1.,0.0/)
 real, public, parameter :: dk4(3) = (/1./6.,2./3.,1./6./)
 real, public, parameter :: ck4(2) = (/0.5,0.5/)

 real, public :: dk(3)
 real, public :: ck(2)

 ! Note for above: if f_crit_override > 0, then will unconditionally make a sink when rho > f_crit_override*rho_crit_cgs
 ! This is a dangerous parameter since failure to form a sink might be indicative of another problem.
 ! This is a hard-coded parameter due to this danger, but will appear in the .in file if set > 0.

 ! additional public variables
 integer, public :: ipart_rhomax
 real,    public :: r_crit2,rho_crit
 real,    public :: r_merge2        = 0.0 ! initialise to prevent test failure
 real,    public :: r_merge_uncond2 = 0.0 ! initialise to prevent test failure
 real,    public :: r_merge_cond2   = 0.0 ! initialise to prevent test failure

 ! calibration of timestep control on sink-sink and sink-gas orbital integration
 ! this is hardwired because can be adjusted by changing C_force
 ! just means that with the default setting of C_force the orbits are accurate
 real, parameter :: dtfacphilf  = 0.05
 real, parameter :: dtfacphi2lf = dtfacphilf**2
 real, parameter :: dtfacphifsi = 0.15
 real, parameter :: dtfacphi2fsi = dtfacphifsi**2

 real :: dtfacphi = dtfacphifsi
 real :: dtfacphi2 = dtfacphi2fsi

 ! parameters to control output regarding sink particles
 logical, private, parameter :: record_created   = .false. ! verbose tracking of why sinks are not created
 logical, private            :: write_one_ptfile = .true.  ! default logical to determine if we are writing one or nptmass data files
 logical, private            :: l_crit_override  = .false. ! logical to determine the printing of f_crit_override to the .in file
 character(len=50), private  :: pt_prefix = 'Sink'
 character(len=50), private  :: pt_suffix = '00.sink'      ! will be overwritten to .ev for write_one_ptfile = .false.

 integer, public, parameter :: &
       idxmsi           =  1, &
       idymsi           =  2, &
       idzmsi           =  3, &
       idmsi            =  4, &
       idspinxsi        =  5, &
       idspinysi        =  6, &
       idspinzsi        =  7, &
       idvxmsi          =  8, &
       idvymsi          =  9, &
       idvzmsi          = 10, &
       idfxmsi          = 11, &
       idfymsi          = 12, &
       idfzmsi          = 13

 private

contains
!----------------------------------------------------------------
!+
!  if (tofrom==.true.)  Acceleration from/to gas particles due to sink particles;
!                       required in initial.F90 & step_leapfrog.F90 to update all accelerations
!  if (tofrom==.false.) Acceleration on gas due to sink particles (but not vice-versa);
!                       this is typically used to calculate phi (in compute_energies in
!                       energies.F90); in this case, fxi,fyi,fzi should be dummy input
!                       variables that do not affect the sink's motion.
!+
!----------------------------------------------------------------
subroutine get_accel_sink_gas(nptmass,xi,yi,zi,hi,xyzmh_ptmass,fxi,fyi,fzi,phi, &
                              pmassi,fxyz_ptmass,dsdt_ptmass,fonrmax,dtphi2,bin_info,&
                              ponsubg,extrapfac,fsink_old)
 use kernel,        only:kernel_softening,radkern
 use vectorutils,   only:unitvec
 use extern_geopot, only:get_geopot_force
 use part,          only:isemi
 integer, intent(in)    :: nptmass
 real,    intent(in)    :: xi,yi,zi,hi
 real,    intent(inout) :: fxi,fyi,fzi,phi
 real,    intent(in)    :: xyzmh_ptmass(nsinkproperties,nptmass)
 real,    intent(in),    optional :: pmassi,extrapfac
 real,    intent(inout), optional :: fxyz_ptmass(4,nptmass),dsdt_ptmass(3,nptmass)
 real,    intent(in),    optional :: fsink_old(4,nptmass)
 real,    intent(out),   optional :: fonrmax,dtphi2
 real,    intent(inout), optional :: bin_info(7,nptmass)
 real,    intent(out),   optional :: ponsubg(nptmass)
 real                             :: ftmpxi,ftmpyi,ftmpzi
 real                             :: dx,dy,dz,rr2,ddr,dr3,f1,f2,pmassj,J2,shat(3),Rsink
 real                             :: hsoft,hsoft1,hsoft21,q2i,qi,psoft,fsoft
 real                             :: fxj,fyj,fzj,dsx,dsy,dsz,fac,r
 integer                          :: j
 logical                          :: tofrom,extrap,pert_on_subg
 !
 ! Determine if acceleration is from/to gas, or to gas
 !
 if (present(pmassi) .and. present(fxyz_ptmass) .and. present(fonrmax)) then
    tofrom  = .true.
    fonrmax = 0.
 else
    tofrom  = .false.
 endif

 ! check if it is a force computed using Omelyan extrapolation method for FSI
 if (present(extrapfac)) then
    extrap = .true.
 else
    extrap = .false.
 endif

 if (present(bin_info) .and. present(ponsubg) .and. use_regnbody) then
    pert_on_subg = .true.
 else
    pert_on_subg = .false.
 endif

 ftmpxi = 0.  ! use temporary summation variable
 ftmpyi = 0.  ! (better for round-off, plus we need this bit of
 ftmpzi = 0.  ! the force to calculate the dtphi timestep)
 phi    = 0.
 f2     = 0.

 do j=1,nptmass
    if (extrap) then
       dx     = xi - (xyzmh_ptmass(1,j) + extrapfac*fsink_old(1,j))
       dy     = yi - (xyzmh_ptmass(2,j) + extrapfac*fsink_old(2,j))
       dz     = zi - (xyzmh_ptmass(3,j) + extrapfac*fsink_old(3,j))
    else
       dx     = xi - xyzmh_ptmass(1,j)
       dy     = yi - xyzmh_ptmass(2,j)
       dz     = zi - xyzmh_ptmass(3,j)
    endif
    pmassj = xyzmh_ptmass(4,j)
    hsoft  = xyzmh_ptmass(ihsoft,j)
    J2     = xyzmh_ptmass(iJ2,j)
    if (hsoft > 0.0) hsoft = max(hsoft,hi)
    if (pmassj < 0.0) cycle

    rr2    = dx*dx + dy*dy + dz*dz + epsilon(rr2)
    ddr    = 1./sqrt(rr2)
    dsx = 0.
    dsy = 0.
    dsz = 0.
    fxj = 0.
    fyj = 0.
    fzj = 0.
    if (rr2 < (radkern*hsoft)**2) then
       !
       ! if the sink particle is given a softening length, soften the
       ! force and potential if r < radkern*hsoft
       !
       hsoft1 = 1.0/hsoft
       hsoft21= hsoft1**2
       q2i    = rr2*hsoft21
       qi     = sqrt(q2i)
       call kernel_softening(q2i,qi,psoft,fsoft)  ! Note: psoft < 0

       ! acceleration of gas due to point mass particle
       f1     = pmassj*fsoft*hsoft21*ddr
       ftmpxi = ftmpxi - dx*f1
       ftmpyi = ftmpyi - dy*f1
       ftmpzi = ftmpzi - dz*f1
       phi    = phi + pmassj*psoft*hsoft1  ! potential (spline-softened)

       ! acceleration of sink from gas
       if (tofrom) f2 = pmassi*fsoft*hsoft21*ddr
    else
       ! no softening on the sink-gas interaction
       dr3  = ddr*ddr*ddr

       ! acceleration of gas due to point mass particle
       f1     = pmassj*dr3

       ! acceleration of sink from gas
       if (tofrom) f2 = pmassi*dr3

       ! modified potential
       select case (isink_potential)
       case(1)
          ! Ayliffe & Bate (2010) equation 2 (prevent accretion on to sink)
          Rsink = xyzmh_ptmass(iReff,j)
          r=1./ddr
          if (Rsink > 0. .and. r < 2*Rsink) then
             fac = (1. - (2. - r/Rsink)**4)
             f1 = f1*fac
             f2 = f2*fac
             phi = phi - pmassj*(r**3/3.-4.*r**2*Rsink+24.*r*Rsink**2 &
                  -16.*Rsink**4/r-32.*Rsink**3*log(r))/Rsink**4
          endif
       end select

       ftmpxi = ftmpxi - dx*f1
       ftmpyi = ftmpyi - dy*f1
       ftmpzi = ftmpzi - dz*f1
       phi    = phi    - pmassj*ddr      ! potential (GM/r)

       ! additional accelerations due to oblateness
       if (abs(J2) > 0.) then
          shat = unitvec(xyzmh_ptmass(ispinx:ispinz,j))
          Rsink = xyzmh_ptmass(iReff,j)
          call get_geopot_force(dx,dy,dz,ddr,f1,Rsink,J2,shat,ftmpxi,ftmpyi,ftmpzi,phi,dsx,dsy,dsz,fxj,fyj,fzj)
       endif
    endif

    if (tofrom) then
       ! backreaction of gas onto sink
       fxyz_ptmass(1,j) = fxyz_ptmass(1,j) + dx*f2
       fxyz_ptmass(2,j) = fxyz_ptmass(2,j) + dy*f2
       fxyz_ptmass(3,j) = fxyz_ptmass(3,j) + dz*f2
       if (pmassj > 0. .and. (abs(fxj) > tiny(0.) .or. abs(fyj) > tiny(0.) .or. abs(fzj) > tiny(0.))) then
          fxyz_ptmass(1,j) = fxyz_ptmass(1,j) + fxj*pmassi/pmassj
          fxyz_ptmass(2,j) = fxyz_ptmass(2,j) + fyj*pmassi/pmassj
          fxyz_ptmass(3,j) = fxyz_ptmass(3,j) + fzj*pmassi/pmassj
       endif
       ! backreaction torque of gas onto oblate sink
       if (abs(dsx) > tiny(0.) .or. abs(dsy) > tiny(0.) .or. abs(dsz) > tiny(0.)) then
          dsdt_ptmass(1,j) = dsdt_ptmass(1,j) + pmassi*dsx
          dsdt_ptmass(2,j) = dsdt_ptmass(2,j) + pmassi*dsy
          dsdt_ptmass(3,j) = dsdt_ptmass(3,j) + pmassi*dsz
       endif

       ! timestep is sqrt(separation/force)
       fonrmax = max(f1,f2,fonrmax)
       if (pert_on_subg) then
          if (abs(bin_info(isemi,j))>tiny(f2)) then
             ponsubg(j) = ponsubg(j) + f2
          endif
       endif
    endif
 enddo
 !
 ! external force timestep based on sqrt(phi)/accel
 !
 if (present(dtphi2)) then
    if (abs(phi) > epsilon(phi)) then
       f2     = ftmpxi*ftmpxi + ftmpyi*ftmpyi + ftmpzi*ftmpzi
       !dtphi is sqrt of this, but for optimisation we take the sqrt outside of the loop
       dtphi2 = dtfacphi2*abs(phi)/f2
    else
       dtphi2 = huge(dtphi2)
    endif
 endif
 !
 ! add temporary sums to existing force on gas particle
 !
 fxi = fxi + ftmpxi
 fyi = fyi + ftmpyi
 fzi = fzi + ftmpzi

end subroutine get_accel_sink_gas

!----------------------------------------------------------------
!+
!  Batched fast path for Newtonian sink-gas accelerations across
!  all SPH particles when no sink uses softening, oblateness,
!  surface potential, or regularised N-body subgroups.
!  Sets done_fast = .false. so the caller falls back to the
!  per-particle get_accel_sink_gas loop for specialised sinks.
!+
!----------------------------------------------------------------
subroutine get_accel_sink_gas_all(nptmass,npart,ntypes,xyzh,fext,iphase,apr_level, &
                                  xyzmh_ptmass,fxyz_ptmass,fonrmax,dtphi2, &
                                  need_dt,extrapfac,done_fast,fsink_old)
 use dim,  only:maxp,maxphase,use_apr
 use part, only:igas,massoftype,aprmassoftype
 integer,         intent(in)    :: nptmass,npart,ntypes
 real,            intent(in)    :: xyzh(:,:)
 real,            intent(inout) :: fext(:,:)
 integer(kind=1), intent(in)    :: iphase(:)
 integer(kind=1), intent(in)    :: apr_level(:)
 real,            intent(in)    :: xyzmh_ptmass(nsinkproperties,nptmass)
 real,            intent(inout) :: fxyz_ptmass(4,nptmass)
 real,            intent(inout) :: fonrmax,dtphi2
 logical,         intent(in)    :: need_dt
 real,            intent(in)    :: extrapfac
 logical,         intent(out)   :: done_fast
 real,            intent(in), optional :: fsink_old(4,nptmass)
 integer :: i,j,k,itype,nact,isink_idx(nptmass)
 real    :: xsink(3,nptmass),msink(nptmass),fxyz_pt(3,nptmass)
 real    :: xs,ys,zs,ms,fsx,fsy,fsz
 real    :: xi,yi,zi,hi,pmassi,dx,dy,dz,rr2,ddr,dr3,f1,f2
 real    :: ftmpxi,ftmpyi,ftmpzi,phi,fmag2,tiny_h
 logical :: var_mass,extrap

 done_fast = .false.
 if (isink_potential /= 0 .or. use_regnbody) return
 extrap = present(fsink_old)

 ! collect active sinks and verify none require softening or oblateness
 nact = 0
 do j = 1,nptmass
    if (xyzmh_ptmass(4,j) < 0.) cycle
    if (abs(xyzmh_ptmass(ihsoft,j)) > 0. .or. abs(xyzmh_ptmass(iJ2,j)) > 0.) return
    nact = nact + 1
    isink_idx(nact) = j
    if (extrap) then
       xsink(1,nact) = xyzmh_ptmass(1,j) + extrapfac*fsink_old(1,j)
       xsink(2,nact) = xyzmh_ptmass(2,j) + extrapfac*fsink_old(2,j)
       xsink(3,nact) = xyzmh_ptmass(3,j) + extrapfac*fsink_old(3,j)
    else
       xsink(1,nact) = xyzmh_ptmass(1,j)
       xsink(2,nact) = xyzmh_ptmass(2,j)
       xsink(3,nact) = xyzmh_ptmass(3,j)
    endif
    msink(nact) = xyzmh_ptmass(4,j)
 enddo

 done_fast = .true.
 if (npart <= 0) return

 tiny_h = tiny(tiny_h)

 if (nact == 0) then
    !$omp parallel do default(none) schedule(static) &
    !$omp shared(npart,xyzh,fext,tiny_h) private(i)
    do i = 1,npart
       if (xyzh(4,i) >= tiny_h) then
          fext(1,i) = 0.
          fext(2,i) = 0.
          fext(3,i) = 0.
       endif
    enddo
    !$omp end parallel do
    return
 endif

 var_mass = (ntypes > 1 .and. maxphase==maxp) .or. use_apr
 pmassi   = massoftype(igas)

 if (nact == 1) then
    xs = xsink(1,1)
    ys = xsink(2,1)
    zs = xsink(3,1)
    ms = msink(1)
    fsx = 0.
    fsy = 0.
    fsz = 0.
    if (.not. var_mass) then
       !$omp parallel do default(none) schedule(static) &
       !$omp shared(npart,xyzh,fext,xs,ys,zs,ms,pmassi,extrap,extrapfac,need_dt,dtfacphi2,tiny_h) &
       !$omp private(i,xi,yi,zi,hi,dx,dy,dz,rr2,ddr,dr3,f1,f2,ftmpxi,ftmpyi,ftmpzi,phi,fmag2) &
       !$omp reduction(+:fsx,fsy,fsz) &
       !$omp reduction(max:fonrmax) &
       !$omp reduction(min:dtphi2)
       do i = 1,npart
          hi = xyzh(4,i)
          if (hi >= tiny_h) then
             if (extrap) then
                xi = xyzh(1,i) + extrapfac*fext(1,i)
                yi = xyzh(2,i) + extrapfac*fext(2,i)
                zi = xyzh(3,i) + extrapfac*fext(3,i)
             else
                xi = xyzh(1,i)
                yi = xyzh(2,i)
                zi = xyzh(3,i)
             endif
             dx     = xi - xs
             dy     = yi - ys
             dz     = zi - zs
             rr2    = dx*dx + dy*dy + dz*dz + epsilon(rr2)
             ddr    = 1./sqrt(rr2)
             dr3    = ddr*ddr*ddr
             f1     = ms*dr3
             f2     = pmassi*dr3
             ftmpxi = -dx*f1
             ftmpyi = -dy*f1
             ftmpzi = -dz*f1
             fext(1,i) = ftmpxi
             fext(2,i) = ftmpyi
             fext(3,i) = ftmpzi
             fsx = fsx + dx*f2
             fsy = fsy + dy*f2
             fsz = fsz + dz*f2
             if (need_dt) then
                fonrmax = max(fonrmax,f1,f2)
                phi = ms*ddr
                if (phi > epsilon(phi)) then
                   fmag2  = ftmpxi*ftmpxi + ftmpyi*ftmpyi + ftmpzi*ftmpzi
                   dtphi2 = min(dtphi2,dtfacphi2*phi/fmag2)
                endif
             endif
          endif
       enddo
       !$omp end parallel do
    else
       !$omp parallel do default(none) schedule(static) &
       !$omp shared(npart,ntypes,maxp,maxphase,xyzh,fext,iphase,apr_level,massoftype,aprmassoftype) &
       !$omp shared(xs,ys,zs,ms,extrap,extrapfac,need_dt,dtfacphi2,tiny_h) &
       !$omp private(i,itype,xi,yi,zi,hi,dx,dy,dz,rr2,ddr,dr3,f1,f2,ftmpxi,ftmpyi,ftmpzi,phi,fmag2) &
       !$omp firstprivate(pmassi) &
       !$omp reduction(+:fsx,fsy,fsz) &
       !$omp reduction(max:fonrmax) &
       !$omp reduction(min:dtphi2)
       do i = 1,npart
          hi = xyzh(4,i)
          if (hi >= tiny_h) then
             if (ntypes > 1 .and. maxphase==maxp) then
                itype = abs(int(iphase(i)))
                if (use_apr) then
                   pmassi = aprmassoftype(itype,apr_level(i))
                else
                   pmassi = massoftype(itype)
                endif
             elseif (use_apr) then
                pmassi = aprmassoftype(igas,apr_level(i))
             endif
             if (extrap) then
                xi = xyzh(1,i) + extrapfac*fext(1,i)
                yi = xyzh(2,i) + extrapfac*fext(2,i)
                zi = xyzh(3,i) + extrapfac*fext(3,i)
             else
                xi = xyzh(1,i)
                yi = xyzh(2,i)
                zi = xyzh(3,i)
             endif
             dx     = xi - xs
             dy     = yi - ys
             dz     = zi - zs
             rr2    = dx*dx + dy*dy + dz*dz + epsilon(rr2)
             ddr    = 1./sqrt(rr2)
             dr3    = ddr*ddr*ddr
             f1     = ms*dr3
             f2     = pmassi*dr3
             ftmpxi = -dx*f1
             ftmpyi = -dy*f1
             ftmpzi = -dz*f1
             fext(1,i) = ftmpxi
             fext(2,i) = ftmpyi
             fext(3,i) = ftmpzi
             fsx = fsx + dx*f2
             fsy = fsy + dy*f2
             fsz = fsz + dz*f2
             if (need_dt) then
                fonrmax = max(fonrmax,f1,f2)
                phi = ms*ddr
                if (phi > epsilon(phi)) then
                   fmag2  = ftmpxi*ftmpxi + ftmpyi*ftmpyi + ftmpzi*ftmpzi
                   dtphi2 = min(dtphi2,dtfacphi2*phi/fmag2)
                endif
             endif
          endif
       enddo
       !$omp end parallel do
    endif
    k = isink_idx(1)
    fxyz_ptmass(1,k) = fxyz_ptmass(1,k) + fsx
    fxyz_ptmass(2,k) = fxyz_ptmass(2,k) + fsy
    fxyz_ptmass(3,k) = fxyz_ptmass(3,k) + fsz
 else
    fxyz_pt = 0.
    !$omp parallel do default(none) schedule(static) &
    !$omp shared(npart,nact,ntypes,maxp,maxphase,var_mass,xyzh,fext,iphase,apr_level,massoftype,aprmassoftype) &
    !$omp shared(xsink,msink,extrap,extrapfac,need_dt,dtfacphi2,tiny_h) &
    !$omp private(i,j,itype,xi,yi,zi,hi,dx,dy,dz,rr2,ddr,dr3,f1,f2,ftmpxi,ftmpyi,ftmpzi,phi,fmag2) &
    !$omp firstprivate(pmassi) &
    !$omp reduction(+:fxyz_pt) &
    !$omp reduction(max:fonrmax) &
    !$omp reduction(min:dtphi2)
    do i = 1,npart
       hi = xyzh(4,i)
       if (hi >= tiny_h) then
          if (var_mass) then
             if (ntypes > 1 .and. maxphase==maxp) then
                itype = abs(int(iphase(i)))
                if (use_apr) then
                   pmassi = aprmassoftype(itype,apr_level(i))
                else
                   pmassi = massoftype(itype)
                endif
             elseif (use_apr) then
                pmassi = aprmassoftype(igas,apr_level(i))
             endif
          endif
          if (extrap) then
             xi = xyzh(1,i) + extrapfac*fext(1,i)
             yi = xyzh(2,i) + extrapfac*fext(2,i)
             zi = xyzh(3,i) + extrapfac*fext(3,i)
          else
             xi = xyzh(1,i)
             yi = xyzh(2,i)
             zi = xyzh(3,i)
          endif
          ftmpxi = 0.
          ftmpyi = 0.
          ftmpzi = 0.
          phi    = 0.
          do j = 1,nact
             dx     = xi - xsink(1,j)
             dy     = yi - xsink(2,j)
             dz     = zi - xsink(3,j)
             rr2    = dx*dx + dy*dy + dz*dz + epsilon(rr2)
             ddr    = 1./sqrt(rr2)
             dr3    = ddr*ddr*ddr
             f1     = msink(j)*dr3
             f2     = pmassi*dr3
             ftmpxi = ftmpxi - dx*f1
             ftmpyi = ftmpyi - dy*f1
             ftmpzi = ftmpzi - dz*f1
             fxyz_pt(1,j) = fxyz_pt(1,j) + dx*f2
             fxyz_pt(2,j) = fxyz_pt(2,j) + dy*f2
             fxyz_pt(3,j) = fxyz_pt(3,j) + dz*f2
             if (need_dt) then
                phi     = phi - msink(j)*ddr
                fonrmax = max(fonrmax,f1,f2)
             endif
          enddo
          fext(1,i) = ftmpxi
          fext(2,i) = ftmpyi
          fext(3,i) = ftmpzi
          if (need_dt) then
             if (abs(phi) > epsilon(phi)) then
                fmag2  = ftmpxi*ftmpxi + ftmpyi*ftmpyi + ftmpzi*ftmpzi
                dtphi2 = min(dtphi2,dtfacphi2*abs(phi)/fmag2)
             endif
          endif
       endif
    enddo
    !$omp end parallel do
    do j = 1,nact
       k = isink_idx(j)
       fxyz_ptmass(1,k) = fxyz_ptmass(1,k) + fxyz_pt(1,j)
       fxyz_ptmass(2,k) = fxyz_ptmass(2,k) + fxyz_pt(2,j)
       fxyz_ptmass(3,k) = fxyz_ptmass(3,k) + fxyz_pt(3,j)
    enddo
 endif

end subroutine get_accel_sink_gas_all

!----------------------------------------------------------------
!+
!  Compute force on sink particles due to other sinks and
!  from external potentials
!+
!----------------------------------------------------------------
subroutine get_accel_sink_sink(nptmass,xyzmh_ptmass,fxyz_ptmass,phitot,dtsinksink,&
            iexternalforce,ti,merge_ij,merge_n,dsdt_ptmass,group_info,bin_info,&
            extrapfac,fsink_old,metrics_ptmass,metricderivs_ptmass,vxyz_ptmass,recompute_gr_force)
 use dim,            only:gr,use_sinktree
 use externalforces, only:externalforce
 use extern_geopot,  only:get_geopot_force
 use kernel,         only:kernel_softening,radkern
 use vectorutils,    only:unitvec
 use part,           only:igarg,igid,icomp,ihacc,ipert,shortsinktree,&
                          fgr_ptmass
 use extern_gr,      only:get_grforce
 use timestep,       only:C_force,bignumber,dtf_gr_ptmass_min
 integer, intent(in)  :: nptmass
 integer, intent(in)  :: iexternalforce
 real,    intent(in)  :: xyzmh_ptmass(nsinkproperties,nptmass)
 real,    intent(in)  :: ti
 real,    intent(out) :: fxyz_ptmass(4,nptmass)
 real,    intent(out) :: phitot,dtsinksink
 integer, intent(out) :: merge_ij(:),merge_n
 real,    intent(out) :: dsdt_ptmass(3,nptmass)
 integer, intent(in),  optional :: group_info(4,nptmass)
 real,    intent(out), optional :: bin_info(7,nptmass)
 real,    intent(in),  optional :: extrapfac
 real,    intent(in),  optional :: fsink_old(4,nptmass)
 real,    intent(in),  optional :: metrics_ptmass(:,:,:,:),metricderivs_ptmass(:,:,:,:),vxyz_ptmass(:,:)
 logical, intent(in),  optional :: recompute_gr_force
 real    :: xi,yi,zi,pmassi,pmassj,hacci,haccj,fxi,fyi,fzi,phii,dtf
 real    :: ddr,dx,dy,dz,rr2,rr2j,dr3,f1,f2
 real    :: hsoft1,hsoft21,q2i,qi,psoft,fsoft
 real    :: fextx,fexty,fextz,phiext,pert_out !,hsofti
 real    :: fterm,pterm,potensoft0,dsx,dsy,dsz
 real    :: xyzhi(4),vxyz(3),densi,pri,uui,fstar(3)
 real    :: J2i,rsinki,shati(3)
 real    :: J2j,rsinkj,shatj(3)
 integer :: k,l,i,j,gidi,gidj,compi
 logical :: extrap,calc_gr,do_recompute_gr

 calc_gr = .false.
 if (present(metrics_ptmass)) calc_gr = .true.
 do_recompute_gr = .false.
 if (present(recompute_gr_force)) do_recompute_gr = recompute_gr_force
 if (do_recompute_gr .and. calc_gr) dtf_gr_ptmass_min = bignumber
 dtf = bignumber
 dtsinksink = huge(dtsinksink)
 dtf = bignumber
 fxyz_ptmass(:,1:nptmass) = 0.
 dsdt_ptmass(:,1:nptmass) = 0.
 phitot   = 0.
 merge_n  = 0
 merge_ij = 0
 gidi = 0
 gidj = 0
 if (nptmass <= 0) return
 if (nptmass == 1 .and. iexternalforce == 0 .and. .not. calc_gr .and. .not. use_regnbody) return
 ! check if it is a force computed using Omelyan extrapolation method for FSI
 if (present(extrapfac) .and. present(fsink_old)) then
    extrap = .true.
 else
    extrap = .false.
 endif

 !
 !--get self-contribution to the potential if sink-sink softening is used
 !
 if (h_soft_sinksink > 0.) then
    hsoft1 = 1.0/h_soft_sinksink
    hsoft21= hsoft1**2
    call kernel_softening(0.,0.,potensoft0,fterm)
 else
    hsoft1 = 0.  ! to avoid compiler warnings
    hsoft21 = 0.
    potensoft0 = 0.
 endif
 !
 !--compute N^2 forces on point mass particles due to each other
 !
 !$omp parallel do if (nptmass > 16) default(none) &
 !$omp shared(nptmass,xyzmh_ptmass,fxyz_ptmass,merge_ij,r_merge2,dsdt_ptmass) &
 !$omp shared(iexternalforce,ti,h_soft_sinksink,potensoft0,hsoft1,hsoft21) &
 !$omp shared(extrapfac,extrap,fsink_old,h_acc,icreate_sinks,use_sinktree) &
 !$omp shared(group_info,bin_info,use_regnbody,shortsinktree) &
 !$omp shared(vxyz_ptmass,metrics_ptmass,metricderivs_ptmass,calc_gr) &
 !$omp shared(fgr_ptmass,do_recompute_gr) &
 !$omp private(i,j,xi,yi,zi,pmassi,pmassj,hacci,haccj) &
 !$omp private(compi,pert_out) &
 !$omp private(uui,densi,pri,xyzhi,vxyz,fstar,dtf) &
 !$omp reduction(min:dtf_gr_ptmass_min) &
 !$omp private(dx,dy,dz,rr2,rr2j,ddr,dr3,f1,f2) &
 !$omp private(fxi,fyi,fzi,phii,dsx,dsy,dsz) &
 !$omp private(fextx,fexty,fextz,phiext) &
 !$omp private(q2i,qi,psoft,fsoft) &
 !$omp private(fterm,pterm,J2i,J2j,shati,shatj,rsinki,rsinkj) &
 !$omp firstprivate(gidi,gidj)&
 !$omp reduction(min:dtsinksink) &
 !$omp reduction(+:phitot,merge_n)
 do k=1,nptmass
    if (use_regnbody) then
       pert_out = 0.
       i = group_info(igarg,k)     ! new id order when using group info
       gidi = group_info(igid,k)   ! id of the group to identify which ptmasses are in the same group
       compi = group_info(icomp,k) ! id of the companion if it exists
    else
       compi = 0
       pert_out = 0.
       i = k
    endif
    if (extrap) then
       xi     = xyzmh_ptmass(1,i) + extrapfac*fsink_old(1,i)
       yi     = xyzmh_ptmass(2,i) + extrapfac*fsink_old(2,i)
       zi     = xyzmh_ptmass(3,i) + extrapfac*fsink_old(3,i)
    else
       xi     = xyzmh_ptmass(1,i)
       yi     = xyzmh_ptmass(2,i)
       zi     = xyzmh_ptmass(3,i)
    endif
    pmassi = xyzmh_ptmass(4,i)
    hacci  = xyzmh_ptmass(ihacc,i)
    if (pmassi < 0.) cycle
    J2i    = xyzmh_ptmass(iJ2,i)

    fxi    = 0.
    fyi    = 0.
    fzi    = 0.
    phii   = 0.
    dsx    = 0.
    dsy    = 0.
    dsz    = 0.
    do l=1,nptmass
       if (use_regnbody) then
          j = group_info(igarg,l)
          gidj = group_info(igid,l)
          if (gidi==gidj) cycle
       else
          j = l
       endif
       if (use_sinktree) then
          if (shortsinktree(j,i)==0) cycle
       endif
       if (i==j) cycle
       if (extrap) then
          dx     = xi - (xyzmh_ptmass(1,j) + extrapfac*fsink_old(1,j))
          dy     = yi - (xyzmh_ptmass(2,j) + extrapfac*fsink_old(2,j))
          dz     = zi - (xyzmh_ptmass(3,j) + extrapfac*fsink_old(3,j))
       else
          dx     = xi - xyzmh_ptmass(1,j)
          dy     = yi - xyzmh_ptmass(2,j)
          dz     = zi - xyzmh_ptmass(3,j)
       endif
       pmassj = xyzmh_ptmass(4,j)
       haccj  = xyzmh_ptmass(ihacc,j)
       if (pmassj < 0.) cycle
       J2j = xyzmh_ptmass(iJ2,j)

       rr2  = dx*dx + dy*dy + dz*dz + epsilon(rr2)
       ddr  = 1./sqrt(rr2)

       if (rr2 < (radkern*h_soft_sinksink)**2) then
          !
          ! if the sink particle is given a softening length, soften the
          ! force and potential if r < radkern*h_soft_sinksink
          !
          q2i    = rr2*hsoft21
          qi     = sqrt(q2i)
          call kernel_softening(q2i,qi,psoft,fsoft)  ! Note: psoft < 0

          ! acceleration of sink1 from sink2
          fterm = fsoft*hsoft21*ddr
          f1    = pmassj*fterm
          fxi   = fxi - dx*f1
          fyi   = fyi - dy*f1
          fzi   = fzi - dz*f1
          pterm = psoft*hsoft1
          phii  = phii + pmassj*pterm ! potential (spline-softened)
       else
          ! no softening on the sink-sink interaction
          dr3   = ddr*ddr*ddr

          ! acceleration of sink1 from sink2
          f1    = pmassj*dr3
          fxi   = fxi - dx*f1
          fyi   = fyi - dy*f1
          fzi   = fzi - dz*f1
          pterm = -ddr
          phii  = phii + pmassj*pterm    ! potential (GM/r)

          ! additional acceleration due to oblateness of sink particles j and i
          if (abs(J2j) > 0.) then
             shatj = unitvec(xyzmh_ptmass(ispinx:ispinz,j))
             rsinkj = xyzmh_ptmass(iReff,j)
             call get_geopot_force(dx,dy,dz,ddr,f1,rsinkj,J2j,shatj,fxi,fyi,fzi,phii)
          endif
          if (abs(J2i) > 0.) then
             shati = unitvec(xyzmh_ptmass(ispinx:ispinz,i))
             rsinki = xyzmh_ptmass(iReff,i)
             call get_geopot_force(dx,dy,dz,ddr,f1,rsinki,J2i,shati,fxi,fyi,fzi,phii,dsx,dsy,dsz)
          endif
       endif
       if (rr2 < r_merge2) then
          if (icreate_sinks == 2) then
             if (hacci==h_acc .and. haccj==h_acc) then
                if (merge_ij(i)==0) then
                   merge_n = merge_n + 1
                   merge_ij(i) = j
                else
                   ! if we have already identified a nearby sink, replace the tag with the nearest sink
                   dx   = xi - xyzmh_ptmass(1,merge_ij(i))
                   dy   = yi - xyzmh_ptmass(2,merge_ij(i))
                   dz   = zi - xyzmh_ptmass(3,merge_ij(i))
                   rr2j = dx*dx + dy*dy + dz*dz + epsilon(rr2j)
                   if (rr2 < rr2j) merge_ij(i) = j
                endif
             endif
          else
             if (merge_ij(i)==0) then
                merge_n = merge_n + 1
                merge_ij(i) = j
             else
                ! if we have already identified a nearby sink, replace the tag with the nearest sink
                dx   = xi - xyzmh_ptmass(1,merge_ij(i))
                dy   = yi - xyzmh_ptmass(2,merge_ij(i))
                dz   = zi - xyzmh_ptmass(3,merge_ij(i))
                rr2j = dx*dx + dy*dy + dz*dz + epsilon(rr2j)
                if (rr2 < rr2j) merge_ij(i) = j
             endif
          endif
       endif
       if (use_regnbody) then
          if (compi /= i) pert_out = pert_out + f1
       endif
    enddo
    phitot = phitot + 0.5*pmassi*phii  ! total potential (G M_1 M_2/r)

    if (use_regnbody) bin_info(ipert,i) = pert_out

    !
    !--apply external forces
    !
    if (calc_gr) then
       !
       !--apply GR force from metric derivatives
       !
       xyzhi(1:3) = xyzmh_ptmass(1:3,i)
       xyzhi(4)   = xyzmh_ptmass(5,i)
       vxyz(1:3)  = vxyz_ptmass(1:3,i)
       densi = 1.
       pri   = 0.
       uui   = 0.
       if (do_recompute_gr) then
          fstar = 0.
          call get_grforce(xyzhi,metrics_ptmass(:,:,:,i),metricderivs_ptmass(:,:,:,i),vxyz,densi,uui,pri,fstar,dtf)
          fgr_ptmass(1:3,i) = fstar
          dtf_gr_ptmass_min = min(dtf_gr_ptmass_min,dtf)
       else
          fstar = fgr_ptmass(1:3,i)
       endif
       fxi = fxi + fstar(1)
       fyi = fyi + fstar(2)
       fzi = fzi + fstar(3)
    elseif (.not.gr .and. iexternalforce > 0) then
       call externalforce(iexternalforce,xi,yi,zi,0.,ti,fextx,fexty,fextz,phiext,ii=-i)
       fxi = fxi + fextx
       fyi = fyi + fexty
       fzi = fzi + fextz
       phii   = phii + phiext
       phitot = phitot + phiext
    endif
    !
    !--self-contribution to the potential if sink-sink softening is used
    !  Note: we do NOT add this for sink-sink interactions because the
    !  positions are assumed to be UNCORRELATED, hence the self-contribution
    !  is not important. Other particles (e.g. gas) are assumed to have
    !  correlated positions, so the self-contribution is important
    !
    !pterm = 0.5*pmassi*pmassi*potensoft0*hsoft1
    !phii = phii + pterm
    !phitot = phitot + pterm
    !
    !--store sink-sink forces (only)
    !
    fxyz_ptmass(1,i) = fxi
    fxyz_ptmass(2,i) = fyi
    fxyz_ptmass(3,i) = fzi
    fxyz_ptmass(4,i) = phii
    dsdt_ptmass(1,i) = pmassi*dsx
    dsdt_ptmass(2,i) = pmassi*dsy
    dsdt_ptmass(3,i) = pmassi*dsz
 enddo
 !$omp end parallel do

 !
 !--sink-sink timestep based on sqrt(phi)/accel
 !  minimum is taken over all sink particles
 !
 do i=1,nptmass
    fxi  = fxyz_ptmass(1,i)
    fyi  = fxyz_ptmass(2,i)
    fzi  = fxyz_ptmass(3,i)
    phii = fxyz_ptmass(4,i)
    f2   = fxi*fxi + fyi*fyi + fzi*fzi
    !
    !--we use an additional tolerance here on the sink-sink timestep
    !  so that with the default C_force of ~0.25 we get a few
    !  hundred steps per orbit
    !
    if (f2 > 0. .and. (nptmass > 1 .or. iexternalforce > 0) .and. .not. gr) then
       dtsinksink = min(dtsinksink,dtfacphi*sqrt(abs(phii)/f2))
    elseif (f2 > 0 .and. nptmass > 1 .and. gr) then
       dtsinksink = min(dtsinksink,dtfacphi*sqrt(abs(phii)/f2))
    endif
 enddo
 !
 !--GR metric-gradient force timestep (global min over sinks)
 !
 if (gr .and. calc_gr) dtsinksink = min(dtsinksink,C_force*dtf_gr_ptmass_min)

end subroutine get_accel_sink_sink

!----------------------------------------------------------------
!+
!  Update position of sink particles if they cross the periodic boundary
!+
!----------------------------------------------------------------
subroutine ptmass_boundary_crossing(nptmass,xyzmh_ptmass)
 use boundary,  only:cross_boundary
 use mpidomain, only:isperiodic
 integer, intent(in)    :: nptmass
 real,    intent(inout) :: xyzmh_ptmass(:,:)
 integer                :: i,ncross

 ncross = 0
 do i = 1,nptmass
    if (xyzmh_ptmass(4,i) > 0.) call cross_boundary(isperiodic,xyzmh_ptmass(:,i),ncross)
 enddo

end subroutine ptmass_boundary_crossing

!----------------------------------------------------------------
!+
!  predictor step for the point masses
!  (called from inside a parallel section)
!+
!----------------------------------------------------------------
subroutine ptmass_drift(nptmass,ckdt,xyzmh_ptmass,vxyz_ptmass,group_info,n_ingroup)
 use part,only:igarg
 integer, intent(in)    :: nptmass
 real,    intent(in)    :: ckdt
 real,    intent(inout) :: xyzmh_ptmass(nsinkproperties,nptmass)
 real,    intent(inout) :: vxyz_ptmass(3,nptmass)
 integer, intent(in), optional :: n_ingroup
 integer, intent(in), optional :: group_info(:,:)
 integer :: i,k,istart_ptmass
 logical :: wsub

 if (present(n_ingroup)) then
    istart_ptmass = n_ingroup + 1
    wsub = .true.
 else
    istart_ptmass = 1
    wsub = .false.
 endif

 !$omp parallel do if (nptmass > 16) schedule(static) default(none) &
 !$omp shared(nptmass,ckdt,xyzmh_ptmass,vxyz_ptmass) &
 !$omp shared(n_ingroup,group_info,wsub,istart_ptmass) &
 !$omp private(i,k)
 do k=istart_ptmass,nptmass
    if (wsub) then
       i = group_info(igarg,k)
    else
       i = k
    endif
    if (xyzmh_ptmass(4,i) > 0.) then
       xyzmh_ptmass(1,i) = xyzmh_ptmass(1,i) + ckdt*vxyz_ptmass(1,i)
       xyzmh_ptmass(2,i) = xyzmh_ptmass(2,i) + ckdt*vxyz_ptmass(2,i)
       xyzmh_ptmass(3,i) = xyzmh_ptmass(3,i) + ckdt*vxyz_ptmass(3,i)
    endif
 enddo
 !$omp end parallel do

end subroutine ptmass_drift

!----------------------------------------------------------------
!+
!  kick step for the point masses
!+
!----------------------------------------------------------------
subroutine ptmass_kick(nptmass,dkdt,pxyz_ptmass,fxyz_ptmass,xyzmh_ptmass,dsdt_ptmass,velonly)
 use part, only:iJ2,nvel_ptmass
 integer, intent(in)    :: nptmass
 real,    intent(in)    :: dkdt
 real,    intent(inout) :: pxyz_ptmass(nvel_ptmass,nptmass), xyzmh_ptmass(nsinkproperties,nptmass)
 real,    intent(in)    :: fxyz_ptmass(:,:)
 real,    intent(in)    :: dsdt_ptmass(3,nptmass)
 logical, intent(in), optional :: velonly

 integer :: i
 logical :: fullkick
 fullkick = .true.
 if (present(velonly)) fullkick = .false.

 !$omp parallel do if (nptmass > 16) schedule(static) default(none) &
 !$omp shared(xyzmh_ptmass,pxyz_ptmass,fxyz_ptmass,dsdt_ptmass,dkdt,nptmass,fullkick) &
 !$omp private(i)
 do i=1,nptmass
    if (xyzmh_ptmass(4,i) > 0.) then
       pxyz_ptmass(1,i) = pxyz_ptmass(1,i) + dkdt*fxyz_ptmass(1,i)
       pxyz_ptmass(2,i) = pxyz_ptmass(2,i) + dkdt*fxyz_ptmass(2,i)
       pxyz_ptmass(3,i) = pxyz_ptmass(3,i) + dkdt*fxyz_ptmass(3,i)
       if (xyzmh_ptmass(iJ2,i) > 0. .and. fullkick) then
          xyzmh_ptmass(ispinx,i) = xyzmh_ptmass(ispinx,i) + dkdt*dsdt_ptmass(1,i)
          xyzmh_ptmass(ispiny,i) = xyzmh_ptmass(ispiny,i) + dkdt*dsdt_ptmass(2,i)
          xyzmh_ptmass(ispinz,i) = xyzmh_ptmass(ispinz,i) + dkdt*dsdt_ptmass(3,i)
       endif
    endif
 enddo
 !$omp end parallel do

end subroutine ptmass_kick

!----------------------------------------------------------------
!+
!  force correction due to vdep force.
!+
!----------------------------------------------------------------
subroutine ptmass_vdependent_correction(nptmass,dkdt,vxyz_ptmass,fxyz_ptmass,xyzmh_ptmass,iexternalforce)
 use externalforces, only:update_vdependent_extforce
 integer, intent(in)    :: nptmass
 real,    intent(in)    :: dkdt
 real,    intent(inout) :: vxyz_ptmass(3,nptmass), xyzmh_ptmass(nsinkproperties,nptmass)
 real,    intent(inout) :: fxyz_ptmass(4,nptmass)
 integer, intent(in)    :: iexternalforce
 real :: fxi,fyi,fzi,vxhalfi,vyhalfi,vzhalfi,fextv(3)
 integer :: i

 !$omp parallel do schedule(static) default(none) &
 !$omp shared(vxyz_ptmass,fxyz_ptmass,xyzmh_ptmass,dkdt,nptmass,iexternalforce) &
 !$omp private(vxhalfi,vyhalfi,vzhalfi,fxi,fyi,fzi,fextv) &
 !$omp private(i)
 do i=1,nptmass
    if (xyzmh_ptmass(4,i) > 0.) then
       vxhalfi = vxyz_ptmass(1,i)
       vyhalfi = vxyz_ptmass(2,i)
       vzhalfi = vxyz_ptmass(3,i)
       fxi = fxyz_ptmass(1,i)
       fyi = fxyz_ptmass(2,i)
       fzi = fxyz_ptmass(3,i)
       call update_vdependent_extforce(iexternalforce,&
              vxhalfi,vyhalfi,vzhalfi,fxi,fyi,fzi,fextv,dkdt, &
              xyzmh_ptmass(1,i),xyzmh_ptmass(2,i), &
              xyzmh_ptmass(3,i))
       fxyz_ptmass(1,i) = fxi
       fxyz_ptmass(2,i) = fyi
       fxyz_ptmass(3,i) = fzi
    endif
 enddo
 !$omp end parallel do

end subroutine ptmass_vdependent_correction

!----------------------------------------------------------------
!+
!  check if a particle should be accreted on a point mass and
!  compare with previous candidate if necessary...
!+
!----------------------------------------------------------------
subroutine ptmass_check_acc(i,icand,itypei,nptmass,epartprev,ibin_wakei,nbinmax,accreted,xi,yi,zi,hi,&
                            pxi,pyi,pzi,xyzmh_ptmass,pxyz_ptmass,facc,time,ifail)
 use part,         only:ihacc,itbirth,ndptmass,nvel_ptmass
 use kernel,       only:radkern2
 use io,           only:iprint,iverbose,fatal
 integer,         intent(in)    :: i,nptmass,itypei
 integer,         intent(inout) :: icand
 integer(kind=1), intent(inout) :: ibin_wakei
 integer(kind=1), intent(in)    :: nbinmax
 logical,         intent(inout) :: accreted
 real,            intent(in)    :: xi,yi,zi,hi,pxi,pyi,pzi,facc,time
 real,            intent(in)    :: xyzmh_ptmass(nsinkproperties,nptmass)
 real,            intent(in)    :: pxyz_ptmass(nvel_ptmass,nptmass)
 real,            intent(inout) :: epartprev
 integer,         intent(inout) :: ifail
 real                   :: mpt,tbirthi,drdv,angmom2,angmomh2,epart
 real                   :: dx,dy,dz,r2,dvx,dvy,dvz,v2,hacc
 logical, parameter     :: iofailreason=.false.

 !
 ! Verify particle is 'accretable'
 !
 if (.not. is_accretable(itypei) ) then
    ifail = 5
    if (iverbose >= 1 .and. iofailreason) &
       write(iprint,"(/,a)") 'ptmass_accrete: FAILED: particle is not an accretable type'
    return
 endif

 hacc = xyzmh_ptmass(ihacc,i)
 mpt  = xyzmh_ptmass(4,i)
 tbirthi  = xyzmh_ptmass(itbirth,i)
 if (mpt < 0.) return
 if (icreate_sinks==2) then
    if (hacc < h_acc ) return
    if (tbirthi + tmax_acc < time) return
 endif
 dx = xi - xyzmh_ptmass(1,i)
 dy = yi - xyzmh_ptmass(2,i)
 dz = zi - xyzmh_ptmass(3,i)
 r2 = dx*dx + dy*dy + dz*dz
 if (r2 < (facc*hacc)**2) then
    icand = i
    epartprev = -huge(epartprev) ! will avoid any other conditionnal accretion to override this one !
    accreted  = .true.
    ifail     = -1
 elseif (r2 < hacc**2) then
    ibin_wakei = nbinmax
    dvx = pxi - pxyz_ptmass(1,i)
    dvy = pyi - pxyz_ptmass(2,i)
    dvz = pzi - pxyz_ptmass(3,i)
    v2 = dvx*dvx + dvy*dvy + dvz*dvz
    drdv = dx*dvx + dy*dvy + dz*dvz
    epart = 0.5*v2 - mpt/sqrt(r2)
    ! check if bound
    if (epart < 0.) then
       ! check to ensure it is most bound to this particle
       if ( epart < epartprev ) then
          epartprev = epart ! you're the most bound
          ! compare specific angular momentum
          angmom2  = r2*v2 - drdv*drdv
          angmomh2 = mpt*hacc
          if (angmom2 < angmomh2) then
             icand     = i
             accreted  = .true.
             ifail     = -2
          else
             icand     = 0 ! if most bound but not accretable, no candidate validate
             accreted = .false.
             ifail = 2
          endif
       else
          ifail = 4
       endif
    else
       ifail = 3
    endif
 else
    ifail = 1
    if (r2 < radkern2*hi*hi) ibin_wakei = nbinmax
 endif
 if (iverbose >= 1 .and. iofailreason) then
    !--Forced off since output will be unreasonably large
    select case(ifail)
    case(4)
       write(iprint,"(/,a)") 'ptmass_accrete: FAILED: particle is not most bound to this sink'
    case(3)
       write(iprint,"(/,a,Es9.2)") 'ptmass_accrete: FAILED: particle is not bound: e = ',epart
    case(2)
       write(iprint,"(/,a,Es9.2,a,Es9.2)") 'ptmass_accrete: FAILED: angular momentum is too large: ' &
                                              ,angmom2,' > ',angmomh2
    case(1)
       write(iprint,"(/,a)") 'ptmass_accrete: FAILED: r2 > hacc**2'
    case(-1)
       write(iprint,"(/,a)") 'ptmass_accrete: PASSED indiscriminately: particle will be accreted'
    case(-2)
       write(iprint,"(/,a)") 'ptmass_accrete: PASSED: particle will be accreted'
    case default
       write(iprint,"(/,a)") 'ptmass_accrete: FAILED: unknown reason'
    end select
 endif

end subroutine ptmass_check_acc

!----------------------------------------------------------------
!+
!  accrete particles onto point masses
!+
!----------------------------------------------------------------
!----------------------------------------------------------------
! Routine updated by CJN 12/06/11
! and again by CJN on 30/03/14
! and again by JHW on 09/12/14
!
! Also should include a thermal energy component of sinks for
! calculating conserved quantities - otherwise accreted particle
! energy is thrown away.
!
! Now includes check to ensure that the particle is actually bound
! to the point mass and not just passing through its neighbourhood:
!      (a) specific angular momentum of particle must be less than that
!          required for it to form a circular orbit at hacc
!      (b) particle must be bound
!      (c) particle must be more bound to current point mass than any other
! Since the order of accretion should not matter, the sink's original
! characteristics will be used in the checks.  However, the most updated
! values will be used to update the sink's characteristics since the order
! in which particles is added is irrelevant.
!----------------------------------------------------------------
subroutine ptmass_accrete(is,nptmass,xi,yi,zi,hi,pxi,pyi,pzi,fxi,fyi,fzi, &
                          itypei,pmassi,xyzmh_ptmass,pxyz_ptmass,accreted, &
                          dptmass,time,facc,nbinmax,ibin_wakei,nfaili,listneigh,&
                          nneigh)
 use part,       only:nvel_ptmass,ndptmass
 use io_summary, only:iosum_ptmass,maxisink,print_acc
 integer,         intent(in)    :: is,nptmass,itypei
 real,            intent(in)    :: xi,yi,zi,pmassi,pxi,pyi,pzi,fxi,fyi,fzi,time,facc
 real,            intent(inout) :: hi
 real,            intent(in)    :: xyzmh_ptmass(nsinkproperties,nptmass)
 real,            intent(in)    :: pxyz_ptmass(nvel_ptmass,nptmass)
 logical,         intent(out)   :: accreted
 real,            intent(inout) :: dptmass(ndptmass,nptmass)
 integer(kind=1), intent(in)    :: nbinmax
 integer(kind=1), intent(inout) :: ibin_wakei
 integer,         intent(out), optional :: nfaili
 integer,         intent(in),  optional :: listneigh(:),nneigh
 real                   :: epartprev
 integer                :: ifail,i,k,icand,ncand
 logical                :: fast_search

 accreted  = .false.
 ifail     = 0
 icand     = 0
 epartprev = huge(epartprev)
 if (present(nfaili)) nfaili = ifail
 if (present(listneigh) .and. present(nneigh)) then
    fast_search = .true.
    if (nneigh == 0) return
    ncand = nneigh
 else
    fast_search = .false.
    ncand = nptmass
 endif
 !
 ! check if the gas particle should be accreted on sink i
 !
 do k=is,ncand
    if (fast_search) then
       i = listneigh(k)
    else
       i = k
    endif

    call ptmass_check_acc(i,icand,itypei,nptmass,epartprev,ibin_wakei,nbinmax,accreted,&
                          xi,yi,zi,hi,pxi,pyi,pzi,xyzmh_ptmass,pxyz_ptmass,facc,&
                          time,ifail)
    if (ifail == 5 .or. ifail == -1) exit
 enddo

 if (present(nfaili)) nfaili = ifail

!
! if accreted==true, then checks all passed => accrete particle
!
 if ( accreted ) then
! Set new position for the sink particles
    dptmass(idxmsi,icand) = dptmass(idxmsi,icand) + xi*pmassi
    dptmass(idymsi,icand) = dptmass(idymsi,icand) + yi*pmassi
    dptmass(idzmsi,icand) = dptmass(idzmsi,icand) + zi*pmassi

! Set new mass and increment accreted mass
    dptmass(idmsi,icand) = dptmass(idmsi,icand) + pmassi

! Set new spin angular momentum; this component is the angular momentum
! of the accreted particles about the origin
    dptmass(idspinxsi,icand) = dptmass(idspinxsi,icand) + pmassi*(yi*pzi - zi*pyi)
    dptmass(idspinysi,icand) = dptmass(idspinysi,icand) + pmassi*(zi*pxi - xi*pzi)
    dptmass(idspinzsi,icand) = dptmass(idspinzsi,icand) + pmassi*(xi*pyi - yi*pxi)

! Set new velocities/specific momenta for the sink particles
    dptmass(idvxmsi,icand) = dptmass(idvxmsi,icand) + pxi*pmassi
    dptmass(idvymsi,icand) = dptmass(idvymsi,icand) + pyi*pmassi
    dptmass(idvzmsi,icand) = dptmass(idvzmsi,icand) + pzi*pmassi

! Set new accelerations for the sink particles
    dptmass(idfxmsi,icand) = dptmass(idfxmsi,icand) + fxi*pmassi
    dptmass(idfymsi,icand) = dptmass(idfymsi,icand) + fyi*pmassi
    dptmass(idfzmsi,icand) = dptmass(idfzmsi,icand) + fzi*pmassi

! Track values for summary
    print_acc = .true.
    if (nptmass > maxisink) then
       iosum_ptmass(1,1) = iosum_ptmass(1,1) + 1
       if (ifail == -1) iosum_ptmass(2,1) = iosum_ptmass(2,1) + 1
    else
       iosum_ptmass(1,icand) = iosum_ptmass(1,icand) + 1
       if (ifail == -1) iosum_ptmass(2,icand) = iosum_ptmass(2,icand) + 1
    endif

    hi = -abs(hi)
 endif

end subroutine ptmass_accrete

!-----------------------------------------------------------------------
!+
!  Update ptmass position, spin, velocity, acceleration, and mass
!  of sink particles once all particles are accreted
!  Regarding Spin Angular Momentum, S:
!  If calculated serially, then for particle i,
!  S = S + (m_i M_sink)/(M_sink+m_i) [(r_i-r_sink) x (v_i-v_sink)]
!  This assumes that the sink properties will be updated before the next
!  accretion event
!  To be compatible with parallel construction, this is equivalent to
!  S = S + sum_i (L_i) + L_{sink,before all accretion} - L_{sink, after all accretion}
!  where the angular momenta are calculated about the origin, x=y=z=0.
!  The latter is used; sum_i (L_i) is calculated in ptmass_accrete, and
!  two angular momentum terms are calculated here.
!+
!-----------------------------------------------------------------------
subroutine update_ptmass(dptmass,xyzmh_ptmass,pxyz_ptmass,fxyz_ptmass,nptmass)
 use part ,only:ndptmass
 integer, intent(in)    :: nptmass
 real,    intent(in)    :: dptmass(ndptmass,nptmass)
 real,    intent(inout) :: xyzmh_ptmass(:,:)
 real,    intent(inout) :: pxyz_ptmass(:,:)
 real,    intent(inout) :: fxyz_ptmass(:,:)
 real                   :: newm,newm1
 integer                :: i

 !$omp parallel do if (nptmass > 16) default(none) &
 !$omp shared(xyzmh_ptmass,pxyz_ptmass,fxyz_ptmass,nptmass,dptmass) &
 !$omp private(i,newm,newm1)
 do i=1,nptmass
    ! Add angular momentum of sink particle using old properties (taken about the origin)
    xyzmh_ptmass(ispinx,i) = xyzmh_ptmass(ispinx,i) + xyzmh_ptmass(4,i) &
                                   *(xyzmh_ptmass(2,i)*pxyz_ptmass(3,i) &
                                   - xyzmh_ptmass(3,i)*pxyz_ptmass(2,i))
    xyzmh_ptmass(ispiny,i) = xyzmh_ptmass(ispiny,i) + xyzmh_ptmass(4,i) &
                                   *(xyzmh_ptmass(3,i)*pxyz_ptmass(1,i) &
                                   - xyzmh_ptmass(1,i)*pxyz_ptmass(3,i))
    xyzmh_ptmass(ispinz,i) = xyzmh_ptmass(ispinz,i) + xyzmh_ptmass(4,i) &
                                   *(xyzmh_ptmass(1,i)*pxyz_ptmass(2,i) &
                                   - xyzmh_ptmass(2,i)*pxyz_ptmass(1,i))

    ! Calculate new mass
    newm = xyzmh_ptmass(4,i) + dptmass(idmsi,i)
    if (newm > 0.) then
       newm1 = 1./newm
    else
       cycle
    endif

    ! Update position and accreted mass
    xyzmh_ptmass(1,i)      = (dptmass(idxmsi,i) + xyzmh_ptmass(1,i)*xyzmh_ptmass(4,i))*newm1
    xyzmh_ptmass(2,i)      = (dptmass(idymsi,i) + xyzmh_ptmass(2,i)*xyzmh_ptmass(4,i))*newm1
    xyzmh_ptmass(3,i)      = (dptmass(idzmsi,i) + xyzmh_ptmass(3,i)*xyzmh_ptmass(4,i))*newm1
    xyzmh_ptmass(imacc, i) = xyzmh_ptmass(imacc,i) + dptmass(idmsi,i)

    ! Add angular momentum contribution from the gas particles
    xyzmh_ptmass(ispinx,i) = xyzmh_ptmass(ispinx,i) + dptmass(idspinxsi,i)
    xyzmh_ptmass(ispiny,i) = xyzmh_ptmass(ispiny,i) + dptmass(idspinysi,i)
    xyzmh_ptmass(ispinz,i) = xyzmh_ptmass(ispinz,i) + dptmass(idspinzsi,i)

    ! Update velocity, force, and final mass
    pxyz_ptmass(1,i)       = (dptmass(idvxmsi,i) + pxyz_ptmass(1,i)*xyzmh_ptmass(4,i))*newm1
    pxyz_ptmass(2,i)       = (dptmass(idvymsi,i) + pxyz_ptmass(2,i)*xyzmh_ptmass(4,i))*newm1
    pxyz_ptmass(3,i)       = (dptmass(idvzmsi,i) + pxyz_ptmass(3,i)*xyzmh_ptmass(4,i))*newm1
    fxyz_ptmass(1,i)       = (dptmass(idfxmsi,i) + fxyz_ptmass(1,i)*xyzmh_ptmass(4,i))*newm1
    fxyz_ptmass(2,i)       = (dptmass(idfymsi,i) + fxyz_ptmass(2,i)*xyzmh_ptmass(4,i))*newm1
    fxyz_ptmass(3,i)       = (dptmass(idfzmsi,i) + fxyz_ptmass(3,i)*xyzmh_ptmass(4,i))*newm1
    xyzmh_ptmass(4,i)      = newm

    ! Subtract angular momentum of sink particle using new properties (taken about the origin)
    xyzmh_ptmass(ispinx,i) = xyzmh_ptmass(ispinx,i) - xyzmh_ptmass(4,i) &
                                  *(xyzmh_ptmass(2,i)*pxyz_ptmass(3,i)      &
                                  - xyzmh_ptmass(3,i)*pxyz_ptmass(2,i))
    xyzmh_ptmass(ispiny,i) = xyzmh_ptmass(ispiny,i) - xyzmh_ptmass(4,i) &
                                  *(xyzmh_ptmass(3,i)*pxyz_ptmass(1,i)      &
                                  - xyzmh_ptmass(1,i)*pxyz_ptmass(3,i))
    xyzmh_ptmass(ispinz,i) = xyzmh_ptmass(ispinz,i) - xyzmh_ptmass(4,i) &
                                  *(xyzmh_ptmass(1,i)*pxyz_ptmass(2,i)      &
                                  - xyzmh_ptmass(2,i)*pxyz_ptmass(1,i))
 enddo
!$omp end parallel do

end subroutine update_ptmass

!-------------------------------------------------------------------------
!+
! Subroutine to automatically create and insert a sink particle
! once certain conditions are met
!
! Conditions are given in section 2.2.2 of BBP95 and in the Phantom paper
!+
!-------------------------------------------------------------------------
subroutine ptmass_create(nptmass,npart,itest,xyzh,pxyzu,fxyzu,fext,divcurlv,poten,&
                         massoftype,xyzmh_ptmass,pxyzu_ptmass,fxyz_ptmass,fxyz_ptmass_sinksink,dptmass,time)
 use part,          only:ihacc,ihsoft,itbirth,igas,iamtype,get_partinfo,iphase,iactive,maxphase,rho, &
                         ispinx,ispiny,ispinz,eos_vars,igasP,igamma,ndptmass,apr_level,aprmassoftype,metrics_ptmass,&
                         isftype,inseed
 use dim,           only:maxp,maxvxyzu,maxptmass,ind_timesteps,use_apr,maxpsph,gr
 use kernel,        only:kernel_softening,radkern
 use io,            only:id,iprint,fatal,iverbose,nprocs
#ifdef PERIODIC
 use boundary,      only:dxbound,dybound,dzbound
#endif
 use part,          only:ibin,twas
 use timestep,      only:dtmax
 use timestep_ind,  only:wake_particle
 use neighkdtree,   only:getneigh_pos,leaf_is_active,listneigh=>listneigh_global
 use eos,           only:gamma
 use eos_barotropic,only:gamma_barotropic
 use eos_piecewise, only:gamma_pwp
 use options,       only:ieos
 use units,         only:unit_density
 use io_summary,    only:summary_variable_rhomax,summary_ptmass_fail, &
                         inosink_notgas,inosink_divv,inosink_h,inosink_active, &
                         inosink_therm,inosink_grav,inosink_Etot,inosink_poten,inosink_max
 use mpiutils,      only:reduceall_mpi,bcast_mpi,reduceloc_mpi
 use metric_tools,  only:pack_metric
 integer, intent(inout) :: nptmass
 integer, intent(in)    :: npart,itest
 real,    intent(inout) :: xyzh(:,:)
 real,    intent(in)    :: pxyzu(:,:),fxyzu(:,:),fext(:,:),massoftype(:)
 real(4), intent(in)    :: divcurlv(:,:),poten(:)
 real,    intent(inout) :: xyzmh_ptmass(:,:),dptmass(ndptmass,maxptmass)
 real,    intent(inout) :: pxyzu_ptmass(:,:),fxyz_ptmass(4,maxptmass),fxyz_ptmass_sinksink(4,maxptmass)
 real,    intent(in)    :: time
 integer(kind=1)    :: iphasei,ibin_wakei,ibin_itest,apr_leveli
 integer            :: nneigh
 integer, parameter :: maxcache      = 12000
 integer, parameter :: nneigh_thresh = 1024 ! approximate epot if neigh>neigh_thresh; (-ve for off)
 real, allocatable, save :: xyzcache(:,:)
 real    :: xi,yi,zi,hi,hi1,hi21,xj,yj,zj,hj1,hj21,xk,yk,zk,hk1
 real    :: rij2,rik2,rjk2,dx,dy,dz
 real    :: vxi,vyi,vzi,dv2,dvx,dvy,dvz,rhomax
 real    :: alpha_grav,alphabeta_grav,radxy2,radxz2,radyz2
 real    :: etot,epot,ekin,etherm,erot,erotx,eroty,erotz
 real    :: rcrossvx,rcrossvy,rcrossvz,fxj,fyj,fzj
 real    :: pmassi,pmassj,pmassk,rhoj
 real    :: q2i,qi,psofti,psoftj,psoftk,fsoft,epot_mass,epot_rad,pmassgas1
 real    :: hcheck,hcheck2,f_acc_local
 real(4) :: divvi,potenj_min,poteni
 integer :: ifail,nacc,j,k,n,nk,itype,itypej,itypek,ifail_array(inosink_max),id_rhomax,nneigh_act,new_nptmass
 logical :: accreted,iactivej,isgasj,isdustj,calc_exact_epot,ForceCreation

 ifail       = 0
 ifail_array = 0
 apr_leveli  = 1_1
 poteni      = 0._4
 potenj_min  = huge(poteni)
!
! find the location of the maximum density across
! all MPI threads
!
 rhomax = 0.
 if (itest > 0 .and. itest <= npart) then
    iphasei = iphase(itest)
    itype   = iamtype(iphasei)
    rhomax  = rho(itest)
 endif
 call reduceloc_mpi('max',rhomax,id_rhomax)
 ForceCreation = (f_crit_override > 0. .and. rhomax > f_crit_override*rho_crit)
!
! get properties of particle on the thread
! where it belongs
!
 if (id == id_rhomax) then
    if (itest < 0 .or. itest > maxpsph) call fatal('ptmass','index out of range testing for sink creation')
    if (ForceCreation) then
       write(iprint,"(/,1x,a,2(Es18.6,a))") 'ptmass_create: WARNING! rhomax = ',rhomax*unit_density,' > ', &
                                             f_crit_override*rho_crit_cgs,' = f_crit_override*rho_crit  (cgs units)'
       write(iprint,"(/,1x,a)")             'ptmass_create: WARNING! Forcing sink formation despite tests not passing!'
    endif
    xi = xyzh(1,itest)
    yi = xyzh(2,itest)
    zi = xyzh(3,itest)
    hi = xyzh(4,itest)
    vxi = pxyzu(1,itest)
    vyi = pxyzu(2,itest)
    vzi = pxyzu(3,itest)
    iphasei = iphase(itest)
    if (use_apr) apr_leveli = apr_level(itest)
    divvi = divcurlv(1,itest)
    if (ind_timesteps) ibin_itest = ibin(itest)
    if (gravity) poteni = poten(itest)
 endif
!
! broadcast properties of the particle being tested to all threads
!
 call bcast_mpi(xi,id_rhomax)
 call bcast_mpi(yi,id_rhomax)
 call bcast_mpi(zi,id_rhomax)
 call bcast_mpi(hi,id_rhomax)
 call bcast_mpi(vxi,id_rhomax)
 call bcast_mpi(vyi,id_rhomax)
 call bcast_mpi(vzi,id_rhomax)
 call bcast_mpi(iphasei,id_rhomax)
 if (use_apr) call bcast_mpi(apr_leveli,id_rhomax)
 call bcast_mpi(divvi,id_rhomax)
 if (ind_timesteps) call bcast_mpi(ibin_itest,id_rhomax)
 if (gravity) call bcast_mpi(poteni,id_rhomax)
 !
 ! determine radius in which to check the criteria
 !
 hcheck      = radkern*hi               ! = h_acc in previous versions of Phantom; current method is faster
 f_acc_local = max(f_acc,hcheck/h_acc)  ! = 1.0   in previous versions of Phantom; current method is faster
 hcheck2     = hcheck*hcheck
 !
 ! initialise variables
 !
 hi1  = 1.0/hi
 hi21 = hi1**2
 if (maxphase==maxp) then
    itype = iamtype(iphasei)
 else
    itype = igas
 endif
 if (use_apr) then
    pmassi = aprmassoftype(itype,apr_leveli)
 else
    pmassi = massoftype(itype)
 endif
 pmassj = massoftype(igas)
 pmassk = pmassj
 itypej = igas
 itypek = igas
 iactivej = .true.
 pmassgas1 = 1.0/pmassj

 if (id==id_rhomax) call summary_variable_rhomax(itest,rho(itest)*real(unit_density),iprint,nptmass)

 if (iverbose >= 1 .and. id==id_rhomax) &
    write(iprint,"(a,i10,a,i2,a)",advance='no') &
     ' ptmass_create: Testing particle i=',itest,' on thread ',id,' for ptmass creation...'

 ! CHECK 0: make sure particle is a gas particle (sanity check, should be unnecessary)
 if (.not. is_accretable(itype)) then
    if (iverbose >= 1) write(iprint,"(/,1x,a)") 'ptmass_create: FAILED because not a gas particle'
    call summary_ptmass_fail(inosink_notgas)
    if (.not. record_created) return
    ifail_array(inosink_notgas) = 1
 endif

 ! CHECK 1: divv < 0
 if (divvi > 0._4) then
    if (iverbose >= 1) write(iprint,"(/,1x,a)") 'ptmass_create: FAILED because div v > 0'
    call summary_ptmass_fail(inosink_divv)
    if (.not. record_created .and. .not.ForceCreation) return
    ifail_array(inosink_divv) = 1
 endif

 ! CHECK 2: 2h < h_acc
 if (hi > 0.5*h_acc) then
    if (iverbose >= 1) write(iprint,"(/,1x,2(a,es10.3),a)") 'ptmass_create: FAILED because 2h > h_acc (',2*hi,' > ',h_acc,')'
    call summary_ptmass_fail(inosink_h)
    if (.not. record_created) return
    ifail_array(inosink_h) = 1
 endif

 ekin   = 0.
 epot   = -epsilon(epot)
 etherm = 0.
 erot   = 0.
 erotx  = 0.
 eroty  = 0.
 erotz  = 0.
 epot_mass  = 0.
 epot_rad   = 0.
 nneigh_act = 0

 ! CHECK 3: all neighbours are all active ( & perform math for checks 4-6)
 ! find neighbours within the checking radius of hcheck
 if (.not. allocated(xyzcache)) allocate(xyzcache(3,maxcache))
 call getneigh_pos((/xi,yi,zi/),0.,hcheck,listneigh,nneigh,xyzcache,maxcache,leaf_is_active)
 ! determine if we should approximate epot
 calc_exact_epot = .true.
 if ((nneigh_thresh > 0 .and. nneigh > nneigh_thresh) .or. (nprocs > 1)) calc_exact_epot = .false.
!$omp parallel default(none) &
!$omp shared(nprocs) &
!$omp shared(maxp,maxphase,npart,maxpsph) &
!$omp shared(nneigh,listneigh,xyzh,xyzcache,pxyzu,massoftype,iphase,pmassgas1,calc_exact_epot,hcheck2,eos_vars,rho) &
!$omp shared(itest,id,id_rhomax,ifail,xi,yi,zi,hi,vxi,vyi,vzi,hi1,hi21,itype,pmassi,ieos,gamma,poten) &
#ifdef PERIODIC
!$omp shared(dxbound,dybound,dzbound) &
#endif
!$omp shared(ibin,twas,ibin_itest,time,dtmax,apr_level,aprmassoftype) &
!$omp private(n,j,xj,yj,zj,hj1,hj21,psoftj,rij2,nk,k,xk,yk,zk,hk1,psoftk,rjk2,psofti,rik2) &
!$omp private(dx,dy,dz,dvx,dvy,dvz,dv2,isgasj,isdustj) &
!$omp private(rhoj,q2i,qi,fsoft,rcrossvx,rcrossvy,rcrossvz,radxy2,radyz2,radxz2) &
!$omp firstprivate(pmassj,pmassk,itypej,iactivej,itypek) &
!$omp reduction(+:nneigh_act,ekin,erotx,eroty,erotz,etherm,epot,epot_mass,epot_rad) &
!$omp reduction(min:potenj_min)
!$omp do
 over_neigh: do n=1,nneigh
    j = listneigh(n)
    if (j > maxpsph) cycle over_neigh
    !
    ! get mass and particle type to immediately determine if active and accretable
    if (maxphase==maxp) then
       call get_partinfo(iphase(j),iactivej,isgasj,isdustj,itypej)
       if (use_apr) then
          pmassj = aprmassoftype(itypej,apr_level(j))
       else
          pmassj = massoftype(itypej)
       endif
       if (.not. is_accretable(itypej) ) cycle over_neigh ! Verify particle is 'accretable'
    endif

    if (n <= maxcache) then
       xj = xyzcache(1,n)
       yj = xyzcache(2,n)
       zj = xyzcache(3,n)
    else
       xj = xyzh(1,j)
       yj = xyzh(2,j)
       zj = xyzh(3,j)
    endif
    dx = xi - xj
    dy = yi - yj
    dz = zi - zj
#ifdef PERIODIC
    if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*SIGN(1.0,dx)
    if (abs(dy) > 0.5*dybound) dy = dy - dybound*SIGN(1.0,dy)
    if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*SIGN(1.0,dz)
#endif
    rij2 = dx*dx + dy*dy + dz*dz
    if (rij2 < hcheck2) then

       if (ind_timesteps) then
          ! wake j now into the bin of the candidate, so that it is active at the next step
          ! of the candidate, i.e. the next time the candidate can be tested
          call wake_particle(ibin(j),twas(j),ibin_itest,time,dtmax)
          if (.not.iactivej .or. ifail==inosink_active) then
             ifail = inosink_active
             cycle over_neigh
          endif
       endif

       nneigh_act = nneigh_act + 1

       dvx = vxi - pxyzu(1,j)
       dvy = vyi - pxyzu(2,j)
       dvz = vzi - pxyzu(3,j)

       hj1  = 1.0/xyzh(4,j)
       hj21 = hj1**2

       ! kinetic energy
       dv2  = dvx*dvx + dvy*dvy + dvz*dvz
       ekin = ekin + pmassj*dv2

       ! rotational energies around each axis
       rcrossvx = (dy*dvz - dz*dvy)
       rcrossvy = (dz*dvx - dx*dvz)
       rcrossvz = (dx*dvy - dy*dvx)

       radxy2 = dx*dx + dy*dy
       radyz2 = dy*dy + dz*dz
       radxz2 = dx*dx + dz*dz

       if (radyz2 > 0.) erotx = erotx + pmassj*rcrossvx*rcrossvx/radyz2
       if (radxz2 > 0.) eroty = eroty + pmassj*rcrossvy*rcrossvy/radxz2
       if (radxy2 > 0.) erotz = erotz + pmassj*rcrossvz*rcrossvz/radxy2

       ! thermal energy (for gas only)
       if (itypej==igas) then
          rhoj = rho(j)
          if (maxvxyzu >= 4) then
             etherm = etherm + pmassj*pxyzu(4,j)
          else
             if ((ieos==2 .or. ieos==17) .and. gamma > 1.001) then
                etherm = etherm + pmassj*(eos_vars(igasP,j)/rhoj)/(gamma - 1.)
             elseif (ieos==5 .and. gamma > 1.001) then
                etherm = etherm + pmassj*(eos_vars(igasP,j)/rhoj)/(eos_vars(igamma,j) - 1.)
             elseif (ieos==8) then
                etherm = etherm + pmassj*(eos_vars(igasP,j)/rhoj)/(gamma_barotropic(rhoj) - 1.)
             elseif (ieos==9) then
                etherm = etherm + pmassj*(eos_vars(igasP,j)/rhoj)/(gamma_pwp(rhoj) - 1.)
             else
                etherm = etherm + pmassj*1.5*(eos_vars(igasP,j)/rhoj)
             endif
          endif
       endif

       ! gravitational potential energy of clump
       if (gravity) then
          potenj_min = min(potenj_min,poten(j))
          if (calc_exact_epot) then
             if (nprocs > 1) call fatal('ptmass_create', 'cannot use calc_exact_epot with MPI')
             ! Calculate potential energy exactly
             !
             ! add contribution of i-j (since, e.g., rij2 is already calculated)
             !
             q2i    = rij2*hi21
             qi     = sqrt(q2i)
             call kernel_softening(q2i,qi,psofti,fsoft)
             q2i    = rij2*hj21
             qi     = sqrt(q2i)
             call kernel_softening(q2i,qi,psoftj,fsoft)
             epot   = epot + 0.5*pmassi*pmassj*(psofti*hi1 + psoftj*hj1)
             !
             ! add contribution of k-j for all k >= j (to avoid double counting, but include self-contribution)
             !
             over_neigh_k: do nk=n,nneigh
                k = listneigh(nk)
                if ((k==itest .and. id==id_rhomax) .or. k > maxpsph) cycle over_neigh_k ! contribution already added
                if (maxphase==maxp) then
                   itypek = iamtype(iphase(k))
                   if (use_apr) then
                      pmassk = aprmassoftype(itypek,apr_level(k))
                   else
                      pmassk = massoftype(itypek)
                   endif
                   if (.not. is_accretable(itypek) ) cycle over_neigh_k
                endif

                if (nk <= maxcache) then
                   xk = xyzcache(1,nk)
                   yk = xyzcache(2,nk)
                   zk = xyzcache(3,nk)
                else
                   xk = xyzh(1,k)
                   yk = xyzh(2,k)
                   zk = xyzh(3,k)
                endif
                dx = xi - xk
                dy = yi - yk
                dz = zi - zk
#ifdef PERIODIC
                if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*SIGN(1.0,dx)
                if (abs(dy) > 0.5*dybound) dy = dy - dybound*SIGN(1.0,dy)
                if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*SIGN(1.0,dz)
#endif
                rik2 = dx*dx + dy*dy + dz*dz
                if (rik2 < hcheck2) then
                   dx = xj - xk
                   dy = yj - yk
                   dz = zj - zk
                   hk1 = 1.0/xyzh(4,k)
#ifdef PERIODIC
                   if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*SIGN(1.0,dx)
                   if (abs(dy) > 0.5*dybound) dy = dy - dybound*SIGN(1.0,dy)
                   if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*SIGN(1.0,dz)
#endif
                   rjk2   = dx*dx + dy*dy + dz*dz
                   ! Since neither j or k is dominant, sum half the contribution at each particle
                   ! Due to the construction of the loop, both j & k contributions are added here
                   q2i    = rjk2*hj21
                   qi     = sqrt(q2i)
                   call kernel_softening(q2i,qi,psoftj,fsoft)
                   q2i    = rjk2*hk1**2
                   qi     = sqrt(q2i)
                   call kernel_softening(q2i,qi,psoftk,fsoft)
                   epot   = epot + 0.5*pmassj*pmassk*(psoftj*hj1 + psoftk*hk1)
                endif
             enddo over_neigh_k
          else
             ! Calculate mass to approximate potential energy
             epot_mass = epot_mass + pmassj*pmassgas1             ! to avoid rounding errors
             ! Calculate the mass-weighted average distance to the sink particle candidate
             epot_rad  = epot_rad  + pmassj*pmassgas1*sqrt(rij2)
          endif
       endif
    endif
 enddo over_neigh
!$omp enddo
!$omp end parallel

 if (.not. calc_exact_epot) then
    epot_mass = reduceall_mpi('+', epot_mass)
    epot_rad  = reduceall_mpi('+', epot_rad)
    epot_mass = epot_mass + pmassi*pmassgas1  !self-contribution of the candidate particle
 endif
 !
 !--Update tracking array & reset ifail if required
 !  Note that if ifail_array(inosink_notgas,inosink_divv,inosink_h)==1 and record_created==.false.,
 !  this subroutine will already have been exited, and this loop will never be reached
 if ( record_created .or. ForceCreation) then
    if ( ifail==inosink_active ) then
       ifail_array(inosink_active) = 1
    elseif (ifail_array(inosink_notgas)==1) then
       ifail = inosink_notgas
    elseif (ifail_array(inosink_divv)==1) then
       ifail = inosink_divv
    elseif (ifail_array(inosink_h)==1) then
       ifail = inosink_h
    endif
 endif
 !
 ! communicate failure on any MPI thread to all threads
 !
 ifail = int(reduceall_mpi('max',ifail))
 ifail_array = int(reduceall_mpi('max',ifail_array))
 !
 ! Continue checks (non-sensical for ifail==1 since energies not completely calculated)
 !
 if (ifail==0 .or. ((ForceCreation .or. record_created) .and. ifail_array(inosink_active) == 0) ) then
    ! finish computing energies
    ekin  = 0.5*ekin
    erotx = 0.5*erotx
    eroty = 0.5*eroty
    erotz = 0.5*erotz
    erot  = sqrt(erotx*erotx + eroty*eroty + erotz*erotz)

    ekin = reduceall_mpi('+', ekin)
    erot = reduceall_mpi('+', erot)

    if (gravity) then
       if (.not. calc_exact_epot) then
          ! Approximate the potential enegy by approximating a uniform density sphere.
          ! If half the mass is in a sphere of radius epot_rad, then the total mass
          ! (assuming isotropy) should be in a sphere with twice this volume,
          ! (i.e. epot_rad -> epot_rad*2^(1/3)).
          epot_rad = epot_rad/epot_mass*1.25992
          epot     = -0.6*(epot_mass/pmassgas1)**2/epot_rad
       endif

       ! CHECK 4: ratio of thermal to gravitational energy alpha <= 1/2 (Eq. 2.9 of BBP95)
       alpha_grav = abs(etherm/epot)
       if (alpha_grav > 0.5) then
          ifail     = inosink_therm
          ifail_array(inosink_therm) = 1
       endif

       ! CHECK 5: ratio of thermal to grav plus ratio of rotational to grav energy <= 1 (Eq. 2.10 of BBP95)
       alphabeta_grav = alpha_grav + abs(erot/epot)
       if (alphabeta_grav > 1.0) then
          ifail     = inosink_grav
          ifail_array(inosink_grav) = 1
       endif

       ! CHECK 7: particle i is at minimum in potential
       if (poteni > potenj_min) then
          ifail = inosink_poten
          ifail_array(inosink_poten) = 1
       endif
    else
       alpha_grav     = 0.0
       alphabeta_grav = 0.0
    endif

    ! CHECK 6: total energy of clump is < 0
    etot = ekin + etherm + epot
    if (etot > 0.) then
       ifail     = inosink_Etot
       ifail_array(inosink_Etot) = 1
    endif
 else
    alpha_grav     = 0.0
    alphabeta_grav = 0.0
    etot           = 0.0
 endif

 ! communicate failure to all MPI threads
 ifail = int(reduceall_mpi('max',ifail))
 ifail_array = int(reduceall_mpi('max',ifail_array))

 ! override failure if the candidate particle is too dense! (some critera still apply)
 if (ForceCreation) then
    if (ifail > 0 .and. is_accretable(itype) .and. hi < 0.5*h_acc) then
       if (id==id_rhomax) then
          write(iprint,"(/,1x,a)")'ptmass_create: OVERRIDING sink failure creation given high density'
          ! list all failure modes that are overridden
          if (ifail_array(inosink_therm)==1) then
             write(iprint,"(/,1x,a,es10.3)") &
             'ptmass_create: FAILURE OVERRIDED when thermal energy/grav energy > 0.5: alpha_grav = ',alpha_grav
          endif
          if (ifail_array(inosink_grav)==1) then
             write(iprint,"(/,1x,a,2es10.3)") &
             'ptmass_create: FAILURE OVERRIDED when alpha_grav + beta_grav > 1, alpha, beta = ',alpha_grav, abs(erot/epot)
          endif
          if (ifail_array(inosink_Etot)==1) then
             write(iprint,"(/,1x,a,es10.3)") &
            'ptmass_create: FAILURE OVERRIDED when total energy > 0, etot = ',etot
          endif
          if (ifail_array(inosink_poten)==1) then
             write(iprint,"(/,1x,a,'phi = ',es10.3,' min =',es10.3)") &
             'ptmass_create: FAILURE OVERRIDED when not at potential minimum ',poteni,potenj_min
          endif
          if (ifail_array(inosink_divv)==1) then
             write(iprint,"(/,1x,a,es10.3)") 'ptmass_create: FAILURE OVERRIDED when  div v > 0', divvi
          endif
       endif
       ifail       = 0
       ifail_array = 0
    endif
 endif

 if (iverbose >= 1 .and. id==id_rhomax) then
    select case(ifail)
    case(0)
       write(iprint,"(1x,a)") 'ptmass_create: OK'
    case(inosink_active)
       write(iprint,"(/,1x,a)") &
       'ptmass_create: FAILED because not all particles within h_acc are active'
    case(inosink_therm)
       write(iprint,"(/,1x,a,es10.3)") &
       'ptmass_create: FAILED because thermal energy/grav energy > 0.5: alpha_grav = ',alpha_grav
    case(inosink_grav)
       write(iprint,"(/,1x,a,2es10.3)") &
       'ptmass_create: FAILED because alpha_grav + beta_grav > 1, alpha, beta = ',alpha_grav, abs(erot/epot)
    case(inosink_Etot)
       write(iprint,"(/,1x,a,es11.3)") &
       'ptmass_create: FAILED because total energy > 0, etot = ',etot
    case(inosink_poten)
       write(iprint,"(/,1x,a,'phi = ',es10.3,' min =',es10.3)") &
       'ptmass_create: FAILED because not at potential minimum ',poteni,potenj_min
    case default
       write(iprint,"(/,1x,a)") 'ptmass_create: FAILED (unknown reason)'
    end select
 endif
 !
 ! create new point mass, at position of original particle but with zero mass. Then accrete particles within hacc to form sink
 !
 if (ifail==0) then
    new_nptmass = nptmass + 1
    if (new_nptmass > maxptmass) call fatal('ptmass_create','nptmass > maxptmass')
    xyzmh_ptmass(:,new_nptmass)         = 0.              ! zero all quantities by default
    xyzmh_ptmass(1:3,new_nptmass)       = (/xi,yi,zi/)
    xyzmh_ptmass(4,new_nptmass)         = 0.              ! zero mass
    xyzmh_ptmass(ihacc,new_nptmass)     = h_acc
    xyzmh_ptmass(ihsoft,new_nptmass)    = h_soft_sinkgas
    xyzmh_ptmass(itbirth,new_nptmass)   = time
    pxyzu_ptmass(:,new_nptmass)         = 0. ! zero velocity, get this by accreting
    itypej = igas                            ! default particle type to be accreted
    pmassj = massoftype(igas)                ! default particle mass to be accreted
    !
    ! accrete neighbours (including self)
    !
    nacc       = 0
    dptmass    = 0.
    ibin_wakei = 0 ! dummy argument that has no meaning in this situation
    do n=1,nneigh
       j = listneigh(n)
       if (j > maxpsph) cycle
       if (maxphase==maxp) then
          itypej = iamtype(iphase(j))
          if (use_apr) then
             pmassj = aprmassoftype(itypej,apr_level(j))
          else
             pmassj = massoftype(itypej)
          endif
       endif
       fxj = fxyzu(1,j) + fext(1,j)
       fyj = fxyzu(2,j) + fext(2,j)
       fzj = fxyzu(3,j) + fext(3,j)
       call ptmass_accrete(new_nptmass,new_nptmass,xyzh(1,j),xyzh(2,j),xyzh(3,j),&
                           xyzh(4,j),pxyzu(1,j),pxyzu(2,j),pxyzu(3,j),fxj,fyj,fzj,&
                           itypej,pmassj,xyzmh_ptmass,pxyzu_ptmass,accreted, &
                           dptmass,time,f_acc_local,ibin_wakei,ibin_wakei)

       if (accreted) nacc = nacc + 1
    enddo

    ! perform reduction just for this sink
    dptmass(:,new_nptmass) = reduceall_mpi('+',dptmass(:,new_nptmass))
    nacc = int(reduceall_mpi('+', nacc))

    ! update ptmass position, spin, velocity, acceleration, and mass
    fxyz_ptmass(1:4,new_nptmass) = 0.0
    fxyz_ptmass_sinksink(1:4,new_nptmass) = 0.0
    call update_ptmass(dptmass,xyzmh_ptmass,pxyzu_ptmass,fxyz_ptmass,new_nptmass)

    ! initialise metric at new location
    if (gr) call pack_metric(xyzmh_ptmass(1:3,new_nptmass),metrics_ptmass(:,:,:,new_nptmass))

    if (id==id_rhomax) then
       write(iprint,"(a,i3,a,4(es10.3,1x),a,i6,a,es10.3)") ' created ptmass #',new_nptmass,&
       ' at (x,y,z,t)=(',xyzmh_ptmass(1:3,new_nptmass),time,') by accreting ',nacc,' particles: M=',xyzmh_ptmass(4,new_nptmass)
    endif
    if (nacc <= 0) call fatal('ptmass_create',' created ptmass but failed to accrete anything')
    nptmass = new_nptmass
    ! link the new sink to nothing (waiting for age > tseeds)
    if (icreate_sinks == 2) then
       xyzmh_ptmass(isftype,nptmass) = 1.
       xyzmh_ptmass(inseed,nptmass)  = 0.
    endif
    !
    ! open new file to track new sink particle details & and update all sink-tracking files;
    ! fxyz_ptmass, fxyz_ptmass_sinksink are total force on sinks and sink-sink forces.
    !
    if (write_one_ptfile) then
       if (nptmass==1) call pt_open_sinkev(0)  ! otherwise file is already open
    else
       call pt_open_sinkev(nptmass)
    endif
    call pt_write_sinkev(nptmass,time,xyzmh_ptmass,pxyzu_ptmass,fxyz_ptmass,fxyz_ptmass_sinksink)
 else
    !
    ! record failure reason for summary
    !
    call summary_ptmass_fail(ifail)
 endif
 ! print details to file, if requested
 if (record_created) then
    write(iscfile,'(es18.10,1x,3(i18,1x),8(es18.9,1x),8(i18,1x))') &
       time,nptmass+1,itest,nneigh_act,real(rho(itest)),divvi,alpha_grav,alphabeta_grav,etot,epot,ekin,etherm,ifail_array
    call flush(iscfile)
 endif

end subroutine ptmass_create

!-------------------------------------------------------------------------
!+
!  subroutine to create a bunch of star "seeds" inside a sink particle
!+
!-------------------------------------------------------------------------
subroutine ptmass_create_seeds(nptmass,itest,xyzmh_ptmass,time)
 use part,   only:itbirth,ihacc,inseed
 use random, only:ran2
 use io,     only:iprint
 integer, intent(inout) :: nptmass
 integer, intent(inout) :: itest
 real,    intent(inout) :: xyzmh_ptmass(:,:)
 real,    intent(in)    :: time
 integer :: nseed
!
!-- Draw the number of star seeds in the core
!
 nseed = ceiling(n_max*ran2(iseed_sf))
 xyzmh_ptmass(inseed,itest) = real(nseed)

 write(iprint,"(a,i3,a,i3,a,es10.3)") ' Star formation prescription : creation of :',&
                                           nseed, ' seeds in sink n° :', itest, " t= ",time

 itest = 0 ! reset pointer to zero

end subroutine ptmass_create_seeds

!-------------------------------------------------------------------------
!+
!  subroutine to create a bunch of stars inside a sink (core) particle
!+
!-------------------------------------------------------------------------
subroutine ptmass_create_stars(nptmass,itest,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,&
                               fxyz_ptmass_sinksink,time)
 use dim,       only:maxptmass
 use physcon,   only:solarm,pi
 use io,        only:iprint,iverbose
 use units,     only:umass
 use part,      only:itbirth,ihacc,ihsoft,ispinx,ispiny,ispinz,isftype,inseed
 use random ,   only:ran2,gauss_random,divide_unit_seg
 use HIIRegion, only:update_ionrate,iH2R
 integer, intent(inout) :: itest
 integer, intent(inout) :: nptmass
 real,    intent(inout) :: xyzmh_ptmass(nsinkproperties,maxptmass),vxyz_ptmass(3,maxptmass)
 real,    intent(inout) :: fxyz_ptmass(4,maxptmass),fxyz_ptmass_sinksink(4,maxptmass)
 real,    intent(in)    :: time
 integer, allocatable :: listid(:)
 real,    allocatable :: masses(:)
 real                 :: xi(3),vi(3),spini(3)
 integer              :: k,i,j,m,n
 real, parameter      :: mcutoff = 0.35355339059
 real                 :: mi,hacci,minmass,ke,phitot,phik,vscale,tscale,d2,d1
 real                 :: a(8),velk,rk,xk(3),vk(3),xcom(3),vcom(3),rvir,rvirf
 logical              :: converged

 converged = .false.

 !! save xcom and vcom before placing stars
 xi(1)    = xyzmh_ptmass(1,itest)
 xi(2)    = xyzmh_ptmass(2,itest)
 xi(3)    = xyzmh_ptmass(3,itest)
 mi       = xyzmh_ptmass(4,itest)
 hacci    = xyzmh_ptmass(ihacc,itest)
 spini(1) = xyzmh_ptmass(ispinx,itest)
 spini(2) = xyzmh_ptmass(ispiny,itest)
 spini(3) = xyzmh_ptmass(ispinz,itest)
 n        = nint(xyzmh_ptmass(inseed,itest))
 vi(1)    = vxyz_ptmass(1,itest)
 vi(2)    = vxyz_ptmass(2,itest)
 vi(3)    = vxyz_ptmass(3,itest)
 vcom = 0.
 xcom = 0.

 write(iprint,"(a,es10.3,a,es10.3,1x,3(es10.3,1x))") " ptmass_create_stars : new stars formed : ",time,"  (m,x,y,z) : ",mi,xi

 !
 !-- masses sampling method
 !
 if (n<2) then
    xyzmh_ptmass(ihacc,itest)       = hacci*1.e-3
    xyzmh_ptmass(isftype,itest)     = 2.
    fxyz_ptmass_sinksink(1:4,itest) = 0.
    fxyz_ptmass(1:4,itest)          = 0.
    if (iH2R > 0) call update_ionrate(itest,xyzmh_ptmass,h_acc)
 else
    allocate(masses(n))
    allocate(listid(n))
    minmass  = 0.08/(mi*(umass/solarm))

    if (iverbose > 1) write(iprint,*) "Mass sharing start ! "

    call divide_unit_seg(masses,minmass,n,iseed_sf)

    if (iverbose > 1) write(iprint,*) "Mass sharing  : ", masses*mi*(umass/solarm)

    !
    !-- Init index list
    !

    listid(1)   = itest
    listid(2:n) = (/ (i, i=nptmass+1,nptmass+(n-1)) /)

    until_converged: do while(.not.converged)
       converged = .true.
       vcom(:)=0.
       xcom(:)=0.
       !
       !-- Position and velocity sampling using Plummer methods
       !
       do i=1,n
          k = listid(i)
          a(:) = 0.
          !
          !-- Positions
          !
          a(1)  = ran2(iseed_sf)*mcutoff
          rk    = 1./sqrt((a(1)**(-2./3.)-1.0))
          a(2)  = ran2(iseed_sf)
          a(3)  = ran2(iseed_sf)
          xk(3) = (1.0-2.0*a(2))*rk
          xk(2) = sqrt(rk**2-xk(3)**2)*sin(2*pi*a(3))
          xk(1) = sqrt(rk**2-xk(3)**2)*cos(2*pi*a(3))
          !
          !-- Velocities
          !
          a(5) = 1.
          do while(0.1*a(5)> a(6))
             a(4) = ran2(iseed_sf)
             a(5) = ran2(iseed_sf)
             a(6) = a(4)**2*(1.0 - a(4)**2)**3.5
          enddo

          velk  = a(4)*sqrt(2.0)*(1.0 + rk**2)**(-0.25)
          a(7)  = ran2(iseed_sf)
          a(8)  = ran2(iseed_sf)
          vk(3) = (1.0 - 2.0*a(7))*velk
          vk(2) = sqrt(velk**2 - vk(3)**2)*sin(2*pi*a(8))
          vk(1) = sqrt(velk**2 - vk(3)**2)*cos(2*pi*a(8))
          !
          !-- Star creation
          !
          xyzmh_ptmass(ihacc,k)       = hacci*1.e-3
          xyzmh_ptmass(ihsoft,k)      = h_soft_sinkgas
          xyzmh_ptmass(4,k)           = masses(i)
          xyzmh_ptmass(3,k)           = xk(3)
          xyzmh_ptmass(2,k)           = xk(2)
          xyzmh_ptmass(1,k)           = xk(1)
          xyzmh_ptmass(ispinx,k)      = 0. !
          xyzmh_ptmass(ispiny,k)      = 0. ! -- No spin for the instant
          xyzmh_ptmass(ispinz,k)      = 0. !
          vxyz_ptmass(1,k)            = vk(1)
          vxyz_ptmass(2,k)            = vk(2)
          vxyz_ptmass(3,k)            = vk(3)
          fxyz_ptmass(1:4,k)          = 0.
          fxyz_ptmass_sinksink(1:4,k) = 0.
          xyzmh_ptmass(isftype,k) = 2.
          xyzmh_ptmass(inseed,k)  = 0.
       enddo

       !
       !-- Center the system on CoM
       !
       do i=1,n
          k = listid(i)
          xcom(1) = xcom(1) + xyzmh_ptmass(4,k) * xyzmh_ptmass(1,k)
          xcom(2) = xcom(2) + xyzmh_ptmass(4,k) * xyzmh_ptmass(2,k)
          xcom(3) = xcom(3) + xyzmh_ptmass(4,k) * xyzmh_ptmass(3,k)
          vcom(1) = vcom(1) + xyzmh_ptmass(4,k) * vxyz_ptmass(1,k)
          vcom(2) = vcom(2) + xyzmh_ptmass(4,k) * vxyz_ptmass(2,k)
          vcom(3) = vcom(3) + xyzmh_ptmass(4,k) * vxyz_ptmass(3,k)
       enddo

       do i=1,n
          k = listid(i)
          xyzmh_ptmass(1,k) = xyzmh_ptmass(1,k) - xcom(1)
          xyzmh_ptmass(2,k) = xyzmh_ptmass(2,k) - xcom(2)
          xyzmh_ptmass(3,k) = xyzmh_ptmass(3,k) - xcom(3)
          vxyz_ptmass(1,k)  = vxyz_ptmass(1,k)  - vcom(1)
          vxyz_ptmass(2,k)  = vxyz_ptmass(2,k)  - vcom(2)
          vxyz_ptmass(3,k)  = vxyz_ptmass(3,k)  - vcom(3)
          d1 = xyzmh_ptmass(1,k)**2 + xyzmh_ptmass(2,k)**2 + xyzmh_ptmass(3,k)**2
          if (d1>1.) converged = .false.
       enddo

    enddo until_converged

    !
    !-- Compute internal kinetic and potential energy
    !
    ke = 0.
    phitot = 0.

    do i=1,n
       k = listid(i)
       phik = 0.
       do j=1,n
          m = listid(j)
          if (m/=k) then
             d2 = (xyzmh_ptmass(1,k)-xyzmh_ptmass(1,m))**2+&
                  (xyzmh_ptmass(2,k)-xyzmh_ptmass(2,m))**2+&
                  (xyzmh_ptmass(3,k)-xyzmh_ptmass(3,m))**2
             d1 = 1./sqrt(d2)
             phik = phik + xyzmh_ptmass(4,m)*d1
          endif
       enddo
       ke  = ke + xyzmh_ptmass(4,k)*(vxyz_ptmass(1,k)**2 + vxyz_ptmass(2,k)**2 + vxyz_ptmass(3,k)**2)
       phitot = phitot + 0.5*xyzmh_ptmass(4,k)*phik
    enddo
    ke = 0.5*ke

    !
    !-- Scale the system to sink dimension, virialisation and add bulk motion from the parent sink
    !
    vscale = sqrt(4*ke)
    rvir   = ((2*phitot))
    rvirf  = h_acc/rvir
    tscale = sqrt(rvirf**3/mi)

    do i=1,n
       k = listid(i)
       xyzmh_ptmass(1,k) = xyzmh_ptmass(1,k) * h_acc   + xi(1)
       xyzmh_ptmass(2,k) = xyzmh_ptmass(2,k) * h_acc   + xi(2)
       xyzmh_ptmass(3,k) = xyzmh_ptmass(3,k) * h_acc   + xi(3)
       xyzmh_ptmass(4,k) =  xyzmh_ptmass(4,k) * mi
       vxyz_ptmass(1,k)  = (vxyz_ptmass(1,k)  / vscale) * (rvirf/tscale) + vi(1)
       vxyz_ptmass(2,k)  = (vxyz_ptmass(2,k)  / vscale) * (rvirf/tscale) + vi(2)
       vxyz_ptmass(3,k)  = (vxyz_ptmass(3,k)  / vscale) * (rvirf/tscale) + vi(3)
       if (iH2R > 0) call update_ionrate(k,xyzmh_ptmass,h_acc)
       spini(1) = spini(1) - xyzmh_ptmass(4,k)*(xyzmh_ptmass(2,k)*vxyz_ptmass(3,k)-xyzmh_ptmass(3,k)*vxyz_ptmass(2,k))
       spini(2) = spini(2) - xyzmh_ptmass(4,k)*(xyzmh_ptmass(3,k)*vxyz_ptmass(1,k)-xyzmh_ptmass(1,k)*vxyz_ptmass(3,k))
       spini(3) = spini(3) - xyzmh_ptmass(4,k)*(xyzmh_ptmass(2,k)*vxyz_ptmass(3,k)-xyzmh_ptmass(3,k)*vxyz_ptmass(2,k))
    enddo
    xyzmh_ptmass(ispinx,itest) = spini(1)
    xyzmh_ptmass(ispiny,itest) = spini(2)
    xyzmh_ptmass(ispinz,itest) = spini(3)

    deallocate(masses)
    deallocate(listid)
    nptmass = nptmass + (n-1)
 endif

 itest = 0 ! reset pointer to zero

end subroutine ptmass_create_stars

!-------------------------------------------------------------------------
!+
!  subroutine to create all sinks
!+
!-------------------------------------------------------------------------
subroutine ptmass_create_all(nptmass,npart,xyzh,vxyzu,fxyzu,fext,divcurlv,poten,massoftype,&
                             xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_sinksink,dptmass,time)
 use part, only:maxptmass,ndptmass
 integer,      intent(inout) :: nptmass
 integer,      intent(in)    :: npart
 real,         intent(inout) :: xyzh(:,:)
 real,         intent(in)    :: vxyzu(:,:),fxyzu(:,:),fext(:,:),massoftype(:)
 real(kind=4), intent(in)    :: divcurlv(:,:),poten(:)
 real,         intent(inout) :: xyzmh_ptmass(:,:),vxyz_ptmass(:,:),fxyz_ptmass(:,:),fxyz_ptmass_sinksink(:,:)
 real,         intent(inout) :: dptmass(ndptmass,maxptmass)
 real,         intent(in)    :: time

 if (icreate_sinks > 0 .and. ipart_rhomax /= 0) then
    !
    ! creation of new sink particles
    !
    call ptmass_create(nptmass,npart,ipart_rhomax,xyzh,vxyzu,fxyzu,fext,divcurlv,poten,massoftype,&
                       xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_sinksink,dptmass,time)
 endif
 if (icreate_sinks == 2) then
    !
    ! creation of new seeds into evolved sinks
    !
    if (ipart_createseeds /= 0) call ptmass_create_seeds(nptmass,ipart_createseeds,xyzmh_ptmass,time)
    !
    ! creation of new stars from sinks (cores)
    !
    if (ipart_createstars /= 0) call ptmass_create_stars(nptmass,ipart_createstars,xyzmh_ptmass,&
                                                         vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_sinksink,time)
 endif

end subroutine ptmass_create_all

!-------------------------------------------------------------------------
!+
! subroutine to update the number of seeds inside a merged sink
! by releasing and killing some of them...
!+
!-------------------------------------------------------------------------
subroutine ptmass_merge_release(itest,ni,nj,mi,mj,nptmass,xyzmh_ptmass,pxyz_ptmass,fxyz_ptmass)
 use random ,   only:ran2,divide_unit_seg,ronsphere
 use dim,       only:maxptmass,nvel_ptmass
 use io,        only:iverbose,iprint
 use units,     only:umass
 use physcon,   only:solarm
 use part,      only:isftype,inseed
 use HIIRegion, only:update_ionrate,iH2R
 integer, intent(in)    :: itest,ni,nj
 real,    intent(in)    :: mi,mj
 integer, intent(inout) :: nptmass
 real,    intent(inout) :: xyzmh_ptmass(nsinkproperties,maxptmass), &
                           pxyz_ptmass(nvel_ptmass,maxptmass),fxyz_ptmass(4,maxptmass)
 real, allocatable :: masses(:)
 real              :: xi(3),vi(3),xk(3),vk(3),xcom(3),vcom(3)
 real              :: vl,mrel,mk,hacci,minmass,mtmp,mij
 integer           :: ntot,nrel,nsav,i,itmp

 if (iverbose >1) then
    write(iprint,*) 'Update after merge !! '
 endif
 ntot = ni+nj
 mij  = mi+mj

 allocate(masses(ntot))
!
!-- Mass sharing of both sinks to be consistent with the star creation method
!
 minmass  = 0.08/(mi*(umass/solarm))
 call divide_unit_seg(masses(1:ni),minmass,ni,iseed_sf)
 masses(1:ni) = masses(1:ni)*mi
 minmass  = 0.08/(mj*(umass/solarm))
 call divide_unit_seg(masses(ni+1:ntot),minmass,nj,iseed_sf)
 masses(ni+1:ntot) = masses(ni+1:ntot)*mj
!
!-- Choose how many protostars (1 to 3) remains inside the sink
!
 nsav = ceiling(3*ran2(iseed_sf))
 nrel = ntot - nsav
!
!-- Select survivors and init all other escapers
!
 if (merge_release_sort) then
    if (nsav < 3) then
       do i=1,nsav
          itmp = maxloc(masses(i:ntot),dim=1)
          mtmp = masses(itmp)
          masses(itmp) = masses(i)
          masses(i)    = mtmp
       enddo
    endif
 endif

 write(iprint,*) 'Sink collision : ', nrel, 'escapers produced on ', ntot,'seeds'

 mrel    = sum(masses(nsav+1:ntot))
 xi(1)   = xyzmh_ptmass(1,itest)
 xi(2)   = xyzmh_ptmass(2,itest)
 xi(3)   = xyzmh_ptmass(3,itest)
 hacci   = xyzmh_ptmass(ihacc,itest)
 vi(1)   = pxyz_ptmass(1,itest)
 vi(2)   = pxyz_ptmass(2,itest)
 vi(3)   = pxyz_ptmass(3,itest)
 xyzmh_ptmass(inseed,itest) = real(nsav)

 vcom = 0.
 xcom = 0.

 vl = sqrt(2./hacci) ! liberation velocity...

 do i=1,nrel
    call ronsphere(xk,iseed_sf)
    call ronsphere(vk,iseed_sf)
    xk = xk * hacci
    mk = masses(nsav+i)
    vk = vk * vl * sqrt(mij-mk)
    !
    !-- Star creation
    !
    xyzmh_ptmass(ihacc,nptmass+i)       = hacci*1.e-3
    xyzmh_ptmass(ihsoft,nptmass+i)      = h_soft_sinkgas
    xyzmh_ptmass(4,nptmass+i)           = mk
    xyzmh_ptmass(3,nptmass+i)           = xk(3)
    xyzmh_ptmass(2,nptmass+i)           = xk(2)
    xyzmh_ptmass(1,nptmass+i)           = xk(1)
    xyzmh_ptmass(ispinx,nptmass+i)      = 0. !
    xyzmh_ptmass(ispiny,nptmass+i)      = 0. ! -- No spin for the instant
    xyzmh_ptmass(ispinz,nptmass+i)      = 0. !
    xyzmh_ptmass(isftype,nptmass+i)     = 2.
    xyzmh_ptmass(inseed,nptmass+i)      = 0.
    pxyz_ptmass(1,nptmass+i)            = vk(1)
    pxyz_ptmass(2,nptmass+i)            = vk(2)
    pxyz_ptmass(3,nptmass+i)            = vk(3)
    fxyz_ptmass(1:4,nptmass+i)          = 0.
    if (iH2R > 0) call update_ionrate(nptmass+i,xyzmh_ptmass,h_acc)
    xcom(1) = xcom(1) + xyzmh_ptmass(4,nptmass+i) * xyzmh_ptmass(1,nptmass+i)
    xcom(2) = xcom(2) + xyzmh_ptmass(4,nptmass+i) * xyzmh_ptmass(2,nptmass+i)
    xcom(3) = xcom(3) + xyzmh_ptmass(4,nptmass+i) * xyzmh_ptmass(3,nptmass+i)
    vcom(1) = vcom(1) + xyzmh_ptmass(4,nptmass+i) * pxyz_ptmass(1,nptmass+i)
    vcom(2) = vcom(2) + xyzmh_ptmass(4,nptmass+i) * pxyz_ptmass(2,nptmass+i)
    vcom(3) = vcom(3) + xyzmh_ptmass(4,nptmass+i) * pxyz_ptmass(3,nptmass+i)
 enddo

 xcom = xcom/(mij-mrel)
 vcom = vcom/(mij-mrel)

 !
 !-- Center the system on itest position and velocity
 !
 do i=1,nrel
    xyzmh_ptmass(1,nptmass+i) = xyzmh_ptmass(1,nptmass+i) + xi(1)
    xyzmh_ptmass(2,nptmass+i) = xyzmh_ptmass(2,nptmass+i) + xi(2)
    xyzmh_ptmass(3,nptmass+i) = xyzmh_ptmass(3,nptmass+i) + xi(3)
    pxyz_ptmass(1,nptmass+i)  = pxyz_ptmass(1,nptmass+i)  + vi(1)
    pxyz_ptmass(2,nptmass+i)  = pxyz_ptmass(2,nptmass+i)  + vi(2)
    pxyz_ptmass(3,nptmass+i)  = pxyz_ptmass(3,nptmass+i)  + vi(3)
 enddo

 if (mrel > 0.) then
    xyzmh_ptmass(1,itest) = xyzmh_ptmass(1,itest) - xcom(1)
    xyzmh_ptmass(2,itest) = xyzmh_ptmass(2,itest) - xcom(2)
    xyzmh_ptmass(3,itest) = xyzmh_ptmass(3,itest) - xcom(3)
    xyzmh_ptmass(4,itest) = xyzmh_ptmass(4,itest) - mrel
    pxyz_ptmass(1,itest)  = pxyz_ptmass(1,itest)  - vcom(1)
    pxyz_ptmass(2,itest)  = pxyz_ptmass(2,itest)  - vcom(2)
    pxyz_ptmass(3,itest)  = pxyz_ptmass(3,itest)  - vcom(3)
 endif

 nptmass = nptmass + nrel

 deallocate(masses)

end subroutine ptmass_merge_release

!-------------------------------------------------------------------------
!+
!  subroutine to check if a core needs to create seeds or stars
!+
!-------------------------------------------------------------------------
subroutine ptmass_check_stars(xyzmh_ptmass,nptmass,time)
 use part, only:itbirth,isftype,inseed
 real,    intent(in) :: time
 integer, intent(in) :: nptmass
 real,    intent(in) :: xyzmh_ptmass(:,:)
 integer :: i
 real    :: tbirthi

 do i=1,nptmass
    tbirthi = xyzmh_ptmass(itbirth,i)
    if (nint(xyzmh_ptmass(isftype,i)) == 1 .and. xyzmh_ptmass(4,i)>0.) then
       if (tbirthi + tmax_acc < time) then
          if (ipart_createstars == 0) ipart_createstars = i
       endif
       if ((tbirthi + tseeds < time) .and. (nint(xyzmh_ptmass(inseed,i)) == 0) .and. &
        (ipart_createseeds == 0)) then
          ipart_createseeds = i
       endif
    endif
 enddo

end subroutine ptmass_check_stars

!-----------------------------------------------------------------------
!+
!  Merge sinks
!  If sinks are within r_merge_uncond, they will be automatically merged
!  If sinks are within r_merge_cond, they will merge if they are bound
!  A system is bound if
!     Ekin + Epot < 0
!     0.5*mu*dv^2 - G*m1*m2/r < 0
!  where
!     mu = m1*m2/(m1+m2)
!  is the reduced mass.  Therefore, a system is bound if
!     0.5*m1*m2/(m1+m2) dv^2 - G*m1*m2/dr < 0
!  which can be rearranged to
!     0.5*dv^2 - G*(m1+m2)/dr < 0
!  to remove a division.  Therefore, in code units, we use
!     Ekin = 0.5*dv^2
!     Epot = -(m1+m2)/dr
!
!  The merging is similar to that in update_ptmass.
!  We do not remove merged sinks from the list, but tag them with a
!  negative mass.
!+
!-----------------------------------------------------------------------
subroutine merge_sinks(time,nptmass,xyzmh_ptmass,pxyz_ptmass,fxyz_ptmass,fxyz_ptmass_tree,&
                       merge_ij,metrics_ptmass)
 use io,           only:iprint,warning,iverbose,id,master,fatal
 use dim,          only:maxptmass,gr,nvel_ptmass
 use part,         only:itbirth,isftype,inseed
 use dim,          only:use_sinktree
 use metric_tools, only:pack_metric
 use orbits,       only:get_semimajor_axis
 real,    intent(in)    :: time
 integer, intent(inout) :: nptmass
 integer, intent(in)    :: merge_ij(nptmass)
 real,    intent(inout) :: xyzmh_ptmass(nsinkproperties,maxptmass)
 real,    intent(inout) :: pxyz_ptmass(nvel_ptmass,maxptmass),fxyz_ptmass(4,maxptmass)
 real,    intent(inout) :: fxyz_ptmass_tree(3,maxptmass)
 real,    intent(inout), optional :: metrics_ptmass(:,:,:,:)
 integer :: i,j,k,ni,nj
 real    :: rr2,r,xi,yi,zi,mi,pxi,pyi,pzi,xj,yj,zj,mj,pxj,pyj,pzj,Epot,Ekin
 real    :: mij,mij1,tbirthi,tbirthj,aij
 logical :: lmerge
 character(len=15) :: typ
 character(len=11), parameter :: label ="merge_sinks"

 do k=1,nptmass
    if (merge_ij(k) > 0 .and. xyzmh_ptmass(4,k) > 0.) then
       j = merge_ij(k)
       if (merge_ij(j) == k .and. xyzmh_ptmass(4,j) > 0.) then
          lmerge = .false.
          tbirthi = xyzmh_ptmass(itbirth,k)
          tbirthj = xyzmh_ptmass(itbirth,j)
          if (tbirthj<tbirthi) then
             i=j
             j=k !-- Inverse index to be sure that it's always the oldest sink that survive !
          else
             i=k
          endif
          xi  = xyzmh_ptmass(1,i)
          yi  = xyzmh_ptmass(2,i)
          zi  = xyzmh_ptmass(3,i)
          mi  = xyzmh_ptmass(4,i)
          xj  = xyzmh_ptmass(1,j)
          yj  = xyzmh_ptmass(2,j)
          zj  = xyzmh_ptmass(3,j)
          mj  = xyzmh_ptmass(4,j)
          pxi = pxyz_ptmass(1,i)
          pyi = pxyz_ptmass(2,i)
          pzi = pxyz_ptmass(3,i)
          pxj = pxyz_ptmass(1,j)
          pyj = pxyz_ptmass(2,j)
          pzj = pxyz_ptmass(3,j)
          rr2 = (xi-xj)**2 + (yi-yj)**2 + (zi-zj)**2
          mij = mi + mj
          if (rr2 < r_merge_uncond2) then
             lmerge = .true.
             typ    = 'unconditionally'
          elseif (rr2 < r_merge_cond2) then
             Ekin = 0.5*( (pxi-pxj)**2 + (pyi-pyj)**2 + (pzi-pzj)**2 )
             r = sqrt(rr2)
             Epot = -mij/sqrt(rr2)
             if (Ekin + Epot < 0.) then
                if (nint(xyzmh_ptmass(inseed,i))>0 .and. nint(xyzmh_ptmass(inseed,j))>0) then
                   aij = get_semimajor_axis(mij,r,2.*Ekin)
                   if (aij < h_acc .and. aij > 0.) lmerge = .true.
                else
                   lmerge = .true.
                endif
             endif
             typ    = 'conditionally'
          endif
          if (lmerge) then
             ! Add angular momentum of sink particle i using old properties (taken about the origin)
             xyzmh_ptmass(ispinx,i) = xyzmh_ptmass(ispinx,i) + mi*(yi*pzi - zi*pyi)
             xyzmh_ptmass(ispiny,i) = xyzmh_ptmass(ispiny,i) + mi*(zi*pxi - xi*pzi)
             xyzmh_ptmass(ispinz,i) = xyzmh_ptmass(ispinz,i) + mi*(xi*pyi - yi*pxi)
             ! Calculate new masses
             mij1 = 1.0/mij
             ! Update quantities
             xyzmh_ptmass(1:3,i)    = (xyzmh_ptmass(1:3,i)*mi + xyzmh_ptmass(1:3,j)*mj)*mij1
             if (gr) call pack_metric(xyzmh_ptmass(1:3,i),metrics_ptmass(:,:,:,i))
             xyzmh_ptmass(4,i)      = mij
             xyzmh_ptmass(imacc,i)  = xyzmh_ptmass(imacc,i)  + xyzmh_ptmass(imacc,j)
             xyzmh_ptmass(ispinx,i) = xyzmh_ptmass(ispinx,i) + xyzmh_ptmass(ispinx,j) + mj*(yj*pzj - zj*pyj)
             xyzmh_ptmass(ispiny,i) = xyzmh_ptmass(ispiny,i) + xyzmh_ptmass(ispiny,j) + mj*(zj*pxj - xj*pzj)
             xyzmh_ptmass(ispinz,i) = xyzmh_ptmass(ispinz,i) + xyzmh_ptmass(ispinz,j) + mj*(xj*pyj - yj*pxj)
             pxyz_ptmass(1:3,i)     = (pxyz_ptmass(1:3,i)*mi + pxyz_ptmass(1:3,j)*mj)*mij1
             fxyz_ptmass(1:3,i)     = (fxyz_ptmass(1:3,i)*mi + fxyz_ptmass(1:3,j)*mj)*mij1
             if (use_sinktree) then
                fxyz_ptmass_tree(1:3,k) = (fxyz_ptmass_tree(1:3,k)*mi + fxyz_ptmass_tree(1:3,j)*mj)*mij1
             endif
             ! Subtract angular momentum of sink particle using new properties (taken about the origin)
             xyzmh_ptmass(ispinx,i) = xyzmh_ptmass(ispinx,i) &
                                    - mij*(xyzmh_ptmass(2,i)*pxyz_ptmass(3,i) - xyzmh_ptmass(3,i)*pxyz_ptmass(2,i))
             xyzmh_ptmass(ispiny,i) = xyzmh_ptmass(ispiny,i) &
                                    - mij*(xyzmh_ptmass(3,i)*pxyz_ptmass(1,i) - xyzmh_ptmass(1,i)*pxyz_ptmass(3,i))
             xyzmh_ptmass(ispinz,i) = xyzmh_ptmass(ispinz,i) &
                                    - mij*(xyzmh_ptmass(1,i)*pxyz_ptmass(2,i) - xyzmh_ptmass(2,i)*pxyz_ptmass(1,i))
             ! Kill sink j by setting negative mass
             xyzmh_ptmass(4,j)      = -abs(mj)
             xyzmh_ptmass(ihacc,j)  = -1.
             if (icreate_sinks == 2) then
                if (nint(xyzmh_ptmass(isftype,j))==1) then ! Merge stars seeds and release escapers
                   ni = nint(xyzmh_ptmass(inseed,i))
                   nj = nint(xyzmh_ptmass(inseed,j))
                   if ((ni+nj > 3) .and. (nj /= 0)) then ! release only if seeds in both sinks and > 3
                      call ptmass_merge_release(i,ni,nj,mi,mj,nptmass,xyzmh_ptmass,pxyz_ptmass,fxyz_ptmass)
                   else
                      xyzmh_ptmass(inseed,i) = real(ni+nj)
                   endif
                else
                   call fatal(label,'Merge with a star or a dead clump of gas... Something wrong')
                endif
                xyzmh_ptmass(isftype,j) = 3.
             endif
             ! print success
             write(iprint,"(/,1x,3a,i8,a,i8,a,1pg12.4)") 'merge_sinks: ',typ,' merged sinks ',i,' & ',j,' at time = ',time
          elseif (id==master .and. iverbose>=1) then
             write(iprint,"(/,1x,a,i8,a,i8,a,1pg12.4)") &
             'merge_sinks: failed to conditionally merge sinks ',i,' & ',j,' at time = ',time
          endif
       elseif (xyzmh_ptmass(4,j) > 0. .and. id==master .and. iverbose>=1) then
          write(iprint,"(/,1x,a,i8,a,i8,a,1pg12.4)") &
          'merge_sinks: There is a mismatch in sink indicies and relative proximity for ',i,' & ',j,' at time = ',time
       endif
    endif
 enddo

end subroutine merge_sinks

!-----------------------------------------------------------------------
!+
!  Swap between leapfrog and 4th order forward sympletic integrator
!  for evolving sink particles
!+
!-----------------------------------------------------------------------
subroutine set_integration_precision

 if (use_fourthorder) then
    n_force_order = 3
    ck = ck4
    dk = dk4
    dtfacphi = dtfacphifsi
    dtfacphi2 = dtfacphi2fsi
 else
    n_force_order = 1
    ck = ck2
    dk = dk2
    dtfacphi = dtfacphilf
    dtfacphi2 = dtfacphi2lf
 endif

end subroutine set_integration_precision

!-----------------------------------------------------------------------
!+
!  Open files to track sink particle data
!+
!-----------------------------------------------------------------------
subroutine init_ptmass(nptmass,logfile)
 integer,          intent(in) :: nptmass
 character(len=*), intent(in) :: logfile
 integer                      :: i,idot
 character(len=150)           :: filename

 if (.not. write_files) return
 if (id /= master) return ! only do this on master thread
 !
 !--Extract prefix & suffix
 !
 idot = index(logfile,'.')
 if (idot==0) idot = len_trim(logfile) + 1
 pt_prefix = logfile(1:idot-3)

 !
 !--Define file name components and finalise suffix & open files
 !
 if (icreate_sinks > 0) then
    write_one_ptfile = .true.
    write(pt_suffix,'(2a)') logfile(len(trim(pt_prefix))+1:idot-1),".sink"
    if (nptmass > 0) call pt_open_sinkev(0)
 else
    write_one_ptfile = .false.
    write(pt_suffix,'(2a)') logfile(len(trim(pt_prefix))+1:idot-1),".ev"
    do i = 1,nptmass
       call pt_open_sinkev(i)
    enddo
 endif
 !
 !--Open file for tracking sink creation (if required)
 !
 if (record_created) then
    filename = trim(pt_prefix)//"SinkCreated"//trim(pt_suffix)
    open(unit=iscfile,file=trim(filename),form='formatted',status='replace')
    write(iscfile,'("# Data of particles attempting to be converted into sinks.  Columns 13-20: 0 = T, 1 = F")')
    write(iscfile,"('#',20(1x,'[',i2.2,1x,a11,']',2x))") &
           1,'time', &
           2,'nptmass+1', &
           3,'itest',     &
           4,'neigh',     &
           5,'rho',       &
           6,'div v',     &
           7,'alpha',     &
           8,'alphabeta', &
           9,'etot',      &
          10,'epot',      &
          11,'ekin',      &
          12,'etherm',    &
          13,'is gas',    &
          14,'div v < 0', &
          15,'2h < h_acc',&
          16,'all active',&
          17,'alpha < 0', &
          18,'a+b <= 1',  &
          19,'etot < 0',  &
          20,'pot_min'
 else
    iscfile = -abs(iscfile)
 endif

end subroutine init_ptmass
!-----------------------------------------------------------------------
!+
!  finalise ptmass stuff, free memory, close files
!+
!-----------------------------------------------------------------------
subroutine finish_ptmass(nptmass)
 integer, intent(in) :: nptmass

 call pt_close_sinkev(nptmass)

end subroutine finish_ptmass
!-----------------------------------------------------------------------
!+
!  write open sink data files
!+
!-----------------------------------------------------------------------
subroutine pt_open_sinkev(num)
 integer, intent(in) :: num
 integer             :: iunit
 character(len=200)  :: filename

 if (.not. write_files) return
 if (id /= master) return ! only do this on master thread

 if (write_one_ptfile) then
    write(filename,'(2a)') trim(pt_prefix),trim(pt_suffix)
 else
    write(filename,'(2a,I4.4,2a)') trim(pt_prefix),"Sink",num,"N",trim(pt_suffix)
 endif
 iunit = iskfile+num
 open(unit=iunit,file=trim(filename),form='formatted',status='replace')
 if (write_one_ptfile) then
    write(iunit,'(a)') 'To extract one file per sink: make sinks; ./phantomsinks '
 endif
 write(iunit,"('#',20(1x,'[',i2.2,1x,a11,']',2x))") &
          1,'time',    &
          2,'x',       &
          3,'y',       &
          4,'z',       &
          5,'mass',    &
          6,'vx',      &
          7,'vy',      &
          8,'vz',      &
          9,'spinx',   &
         10,'spiny',   &
         11,'spinz',   &
         12,'macc',    &  ! total mass accreted
         13,'fx',      &
         14,'fy',      &
         15,'fz',      &
         16,'fssx',    &
         17,'fssy',    &
         18,'fssz',    &
         19,'sink ID', &
         20,'nptmass'

end subroutine pt_open_sinkev
!-----------------------------------------------------------------------
!+
!  close sink data files
!+
!-----------------------------------------------------------------------
subroutine pt_close_sinkev(nptmass)
 integer, intent(in) :: nptmass
 integer             :: i,iunit

 if (id == master) then ! only on master thread
    if (write_one_ptfile) then
       close(iskfile)
    else
       do i = 1,nptmass
          iunit = iskfile+i
          close(iunit)
       enddo
    endif
 endif

end subroutine pt_close_sinkev
!-----------------------------------------------------------------------
!+
!  write sink data to files
!+
!-----------------------------------------------------------------------
subroutine pt_write_sinkev(nptmass,time,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,fxyz_ptmass_sinksink)
 integer, intent(in) :: nptmass
 real,    intent(in) :: time, xyzmh_ptmass(:,:),vxyz_ptmass(:,:),fxyz_ptmass(:,:),fxyz_ptmass_sinksink(:,:)
 integer             :: i,iunit

 if (id /= master) return ! only do this on master thread

 iunit = iskfile
 do i = 1,nptmass
    if (.not. write_one_ptfile) iunit = iskfile+i
    if (xyzmh_ptmass(4,i) > 0.) then
       write(iunit,"(18(1pe18.9,1x),2(I18,1x))") &
       time, xyzmh_ptmass(1:4,i),vxyz_ptmass(1:3,i), &
       xyzmh_ptmass(ispinx,i),xyzmh_ptmass(ispiny,i),xyzmh_ptmass(ispinz,i), &
       xyzmh_ptmass(imacc,i),fxyz_ptmass(1:3,i),fxyz_ptmass_sinksink(1:3,i),i,nptmass
       if (i==nptmass .or. (.not. write_one_ptfile)) call flush(iunit)
    endif
 enddo

end subroutine pt_write_sinkev
!-----------------------------------------------------------------------
!+
!  compute mass accretion rate
!+
!-----------------------------------------------------------------------
subroutine calculate_mdot(nptmass,time,xyzmh_ptmass)
 use part,        only: imdotav,imacc,i_tlast,i_mlast
 integer, intent(in)    :: nptmass
 real,    intent(in)    :: time
 real,    intent(inout) :: xyzmh_ptmass(:,:)
 integer             :: i
 real                :: dt

 do i=1,nptmass
    if (xyzmh_ptmass(4,i) > 0.) then
       dt = time - xyzmh_ptmass(i_tlast,i)
       xyzmh_ptmass(imdotav,i) = (xyzmh_ptmass(imacc,i) - xyzmh_ptmass(i_mlast,i))/dt
       xyzmh_ptmass(i_mlast,i) = xyzmh_ptmass(imacc,i)
       xyzmh_ptmass(i_tlast,i) = time
    endif
 enddo
end subroutine calculate_mdot

!-----------------------------------------------------------------------
!+
!  calculate (weighted) sum of particle mass enclosed in sink softening radius
!+
!-----------------------------------------------------------------------
subroutine ptmass_calc_enclosed_mass(nptmass,npart,xyzh)
 use io,             only:error
 use part,           only:sink_has_heating,imassenc,ihsoft,massoftype,&
                     igas,xyzmh_ptmass,isdead_or_accreted,aprmassoftype,apr_level
 use ptmass_heating, only:isink_heating,heating_kernel
 use kernel,         only:radkern2
 use dim,            only:use_apr
 integer, intent(in) :: nptmass,npart
 real,    intent(in) :: xyzh(:,:)
 integer             :: i,j
 real                :: wi,q2,x0,y0,z0,hsoft21

 do i = 1,nptmass
    if (.not. sink_has_heating(xyzmh_ptmass(:,i))) cycle
    wi = 0.
    x0 = xyzmh_ptmass(1,i)
    y0 = xyzmh_ptmass(2,i)
    z0 = xyzmh_ptmass(3,i)
    hsoft21 = 1./xyzmh_ptmass(ihsoft,i)**2

    !$omp parallel do default (none) &
    !$omp reduction(+:wi) &
    !$omp shared(npart,xyzh,x0,y0,z0,i,hsoft21,isink_heating) &
    !$omp private(j,q2)
    do j = 1,npart
       if (.not. isdead_or_accreted(xyzh(4,j))) then
          q2 = ((xyzh(1,j)-x0)**2 + (xyzh(2,j)-y0)**2 + (xyzh(3,j)-z0)**2)*hsoft21
          if (q2 < radkern2) wi = wi + heating_kernel(q2,isink_heating)  ! wj = 1 for uniform heating
       endif
    enddo
    !$omp end parallel do
    if (use_apr) then
       xyzmh_ptmass(imassenc,i) = wi * aprmassoftype(igas,apr_level(i))
    else
       xyzmh_ptmass(imassenc,i) = wi * massoftype(igas)
    endif
    if (wi == 0.) then   ! wi will be exactly zero if hasn't been touched
       call error('ptmass','Zero enclosed mass for a sink particle - heating from this sink will not be calculated properly')
    endif
 enddo

end subroutine ptmass_calc_enclosed_mass

!-----------------------------------------------------------------------
!+
!  writes sink particle options to the input file
!+
!-----------------------------------------------------------------------
subroutine write_options_ptmass(iunit)
 use infile_utils, only:write_inopt
 use subgroup,     only:r_neigh
 use dim,          only:use_sinktree
 integer, intent(in) :: iunit

 write(iunit,"(/,a)") '# options controlling sink particles'
 call write_inopt(isink_potential,'isink_potential','sink potential (0=1/r,1=surf)',iunit)
 if (gravity) then
    call write_inopt(icreate_sinks,'icreate_sinks','allow automatic sink particle creation',iunit)
    if (icreate_sinks > 0) then
       call write_inopt(rho_crit_cgs,'rho_crit_cgs','density above which sink particles are created (g/cm^3)',iunit)
       call write_inopt(r_crit,'r_crit','critical radius for point mass creation (no new sinks < r_crit from existing sink)', &
                        iunit)
       call write_inopt(h_acc, 'h_acc' ,'accretion radius for new sink particles',iunit)
       if (icreate_sinks==2) then
          call write_inopt(tmax_acc, "tmax_acc", "Maximum accretion time for star formation scheme", iunit)
          call write_inopt(tseeds, "tseeds", "delay between sink creation and its seeds", iunit)
          call write_inopt(iseed_sf, "iseed_sf", "Initial radom seed for star formation scheme", iunit)
          call write_inopt(n_max, "n_max","Maximum number of seeds in one sink core",iunit)
          call write_inopt(merge_release_sort,"merge_release_sort","Sort masses during release of stars (Sink merge)",iunit)
       endif
       if (f_crit_override > 0. .or. l_crit_override) then
          call write_inopt(f_crit_override,'f_crit_override' ,'unconditional sink formation if rho > f_crit_override*rho_crit',&
                           iunit)
       endif
       call write_inopt(h_soft_sinkgas,'h_soft_sinkgas','softening length for new sink particles', iunit)
    endif
 endif
 call write_inopt(h_soft_sinksink,'h_soft_sinksink','softening length between sink particles',iunit)
 call write_inopt(f_acc,'f_acc','particles < f_acc*h_acc accreted without checks',iunit)
 if (gravity .and. icreate_sinks > 0) then
    call write_inopt(r_merge_uncond,'r_merge_uncond','sinks will unconditionally merge within this separation',iunit)
    call write_inopt(r_merge_cond,'r_merge_cond','sinks will merge if bound within this radius',iunit)
 endif
 if (use_regnbody) then
    call write_inopt(use_regnbody, 'use_regnbody', 'allow subgroup integration method', iunit)
    call write_inopt(r_neigh, 'r_neigh', 'searching radius to detect subgroups', iunit)
 endif
 if (use_sinktree) then
    call write_inopt(use_sinktree,'use_sinktree','allow ptmasses to be pushed in the kd-tree',iunit)
 endif

end subroutine write_options_ptmass

!-----------------------------------------------------------------------
!+
!  reads sink particle options from the input file
!+
!-----------------------------------------------------------------------
subroutine read_options_ptmass(db,nerr)
 use io,           only:warning,error
 use subgroup,     only:r_neigh
 use dim,          only:use_sinktree
 use infile_utils, only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr
 character(len=*), parameter :: label = 'read_infile'

 call read_inopt(icreate_sinks,'icreate_sinks',db,errcount=nerr,min=0,max=2,default=icreate_sinks)
 call read_inopt(isink_potential,'isink_potential',db,errcount=nerr,min=0,max=1,default=isink_potential)
 call read_inopt(rho_crit_cgs,'rho_crit_cgs',db,errcount=nerr,min=0.,default=rho_crit_cgs)
 call read_inopt(r_crit,'r_crit',db,errcount=nerr,min=0.,default=r_crit)
 call read_inopt(h_acc,'h_acc',db,errcount=nerr,min=0.,default=h_acc)
 call read_inopt(f_crit_override,'f_crit_override',db,errcount=nerr,min=0.,default=f_crit_override)
 call read_inopt(h_soft_sinkgas,'h_soft_sinkgas',db,errcount=nerr,min=0.,default=h_soft_sinkgas)
 call read_inopt(h_soft_sinksink,'h_soft_sinksink',db,errcount=nerr,min=0.,default=h_soft_sinksink)
 call read_inopt(f_acc,'f_acc',db,errcount=nerr,min=0.,max=1.,default=f_acc)
 call read_inopt(r_merge_uncond,'r_merge_uncond',db,errcount=nerr,min=0.,default=r_merge_uncond)
 call read_inopt(r_merge_cond,'r_merge_cond',db,errcount=nerr,min=0.,max=r_merge_uncond,default=r_merge_cond)
 call read_inopt(merge_release_sort,'merge_release_sort',db,errcount=nerr,default=merge_release_sort)
 call read_inopt(tmax_acc,'tmax_acc',db,errcount=nerr,min=0.,default=tmax_acc)
 call read_inopt(tseeds,'tseeds',db,errcount=nerr,min=0.,default=tseeds)
 call read_inopt(iseed_sf,'iseed_sf',db,errcount=nerr,default=iseed_sf)
 call read_inopt(n_max,'n_max',db,errcount=nerr,min=0,default=n_max)
 call read_inopt(use_regnbody,'use_regnbody',db,errcount=nerr,default=use_regnbody)
 call read_inopt(r_neigh,'r_neigh',db,errcount=nerr,default=r_neigh)
 call read_inopt(use_sinktree,'use_sinktree',db,errcount=nerr,default=use_sinktree)

 if (icreate_sinks==1 .and. r_crit < 2.0*h_acc) call warning(label,'Strongly suggest r_crit >= 2.0*h_acc')

 if (f_crit_override > 0. .and. f_crit_override < 10. ) then
    call error(label,'Give star formation a chance! Reset to > 10')
    nerr = nerr + 1
 endif
 if (f_crit_override > 0.) l_crit_override = .true.

 if (icreate_sinks==1 .and. r_merge_uncond < 2.0*h_acc) call warning(label,'Strongly suggest r_merge_uncond >= 2.0*h_acc')

end subroutine read_options_ptmass

subroutine get_pressure_on_sinks(nptmass,xyzmh_ptmass)
 use part, only:igas,maxvxyzu,ipbondi,irbondi
 use options, only:ieos
 use eos, only:equationofstate
 use io, only:fatal
 use densityforce, only:get_density_at_pos
 integer, intent(in)    :: nptmass
 real,    intent(inout) :: xyzmh_ptmass(:,:)
 real :: rho,pbondi,cs,ponrho,rbondi,dum_temp
 integer :: i

 if (maxvxyzu >= 4) then
    ! use HonR parameter
    call fatal ('evolve planet', 'Bondi radius calculation not implemented for ISOTHERMAL=no')
 endif

 do i=1,nptmass
    call get_density_at_pos(xyzmh_ptmass(1:3,i),rho,igas)
    call equationofstate(ieos,ponrho,cs,rho,xyzmh_ptmass(1,i),xyzmh_ptmass(2,i),xyzmh_ptmass(3,i),dum_temp)
    pbondi = ponrho*rho
    rbondi = xyzmh_ptmass(4,i)/cs**2
    xyzmh_ptmass(ipbondi,i) = pbondi
    xyzmh_ptmass(irbondi,i) = rbondi
 enddo

end subroutine get_pressure_on_sinks

end module ptmass
