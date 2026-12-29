!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module dem
!
! This module implements the soft sphere discrete element method (DEM)
! for interactions between dem particles and between sink particles
! with hard surfaces (isink_potential=2).
!
! epsilon is a parameter [0,1] that controls the restitution of the collision.
! epsilon = 1 is perfectly elastic, epsilon = 0 is perfectly inelastic.
! epsilon = 0.5 is a reasonable default.
!
! Friction uses a tangential spring kept for each contact, with rolling
! and twisting resistance and granular-bridge cohesion
!
! :References: Schwartz+2012, Granular Matter 14, 363-380
!   Luding (2008), Granular Matter 10, 235
!   Zhang et al. (2017), Icarus 294, 98
!   Zhang et al. (2018), ApJ 857, 15
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - beta_dem      : *grain shape parameter: contact radius = beta*Rbar*
!   - cohesion_pa   : *interparticle cohesion (Pa; 0=off)*
!   - epsilon_n_dem : *normal coefficient of restitution (0=inelastic,1=elastic)*
!   - epsilon_t_dem : *tangential coefficient of restitution*
!   - kn_cgs        : *normal spring constant (g/s^2)*
!   - mu_r          : *rolling friction coefficient (0=off)*
!   - mu_s          : *static friction coefficient (0=frictionless)*
!   - mu_t          : *twisting friction coefficient (0=off)*
!
! :Dependencies: infile_utils, io, kernel, part, physcon, timestep_ind,
!   units, vectorutils
!
 implicit none
 private

 public :: get_ssdem_force,get_dem_dt,dem_radius,dem_inertia,init_dem
 public :: write_options_dem,read_options_dem
 public :: dem_friction_on,dem_predict_contacts,dem_commit_contacts

 real, public :: epsilon_n_dem = 0.5  ! normal coefficient of restitution (user-settable)
 real, public :: epsilon_t_dem = 0.5  ! tangential coefficient of restitution
 real, public :: kn_cgs = 1e7         ! spring constant (e.g. 10^4 kg/s^2 = 10^7 g/s^2)
 real, public :: mu_s = 0.            ! static friction coefficient
 real, public :: mu_r = 0.            ! rolling friction coefficient
 real, public :: mu_t = 0.            ! twisting friction coefficient
 real, public :: beta_dem = 0.5       ! grain shape parameter
 real, public :: cohesion_pa = 0.     ! interparticle cohesion (Pa)

 real, parameter :: C_dem = 0.1       ! safety factor on the contact timestep

 ! spring constants and cohesion in code units, set by init_dem
 real :: kn_code = 0.,kt_code = 0.,coh_code = 0.

contains

!-----------------------------------------------------------------------
!+
!  convert the contact parameters to code units
!  (call after the units are set)
!+
!-----------------------------------------------------------------------
subroutine init_dem()
 use units, only:umass,udist,utime

 kn_code  = real(kn_cgs/(umass/utime**2))
 kt_code  = 2./7.*kn_code
 coh_code = real(10.*cohesion_pa/(umass/(udist*utime**2)))  ! Pa -> dyn/cm^2 -> code units

end subroutine init_dem

!-----------------------------------------------------------------------
!+
!  radius of a dem grain, half the kernel support radius, so that
!  touching grains are always found in the neighbour search
!+
!-----------------------------------------------------------------------
pure real function dem_radius(h)
 use kernel, only:radkern
 real, intent(in) :: h

 dem_radius = 0.5*radkern*h

end function dem_radius

!-----------------------------------------------------------------------
!+
!  moment of inertia of a solid sphere of mass m and radius R,
!  to convert spin angular momentum to angular velocity
!+
!-----------------------------------------------------------------------
pure elemental real function dem_inertia(m,R)
 real, intent(in) :: m,R

 dem_inertia = 0.4*m*R**2

end function dem_inertia

!-----------------------------------------------------------------------
!+
!  dashpot coefficient for a spring k and coefficient of restitution
!  eps (Schwartz+2012, Eq. 15); eps=0 gives critical damping
!+
!-----------------------------------------------------------------------
pure real function damping_coeff(meff,k,eps)
 use physcon, only:pi
 real, intent(in) :: meff,k,eps
 real :: loge

 if (eps > 0.) then
    loge = log(eps)
    damping_coeff = -2.*sqrt(meff*k)*loge/sqrt(pi**2 + loge**2)
 else
    damping_coeff = 2.*sqrt(meff*k)
 endif

end function damping_coeff

!-----------------------------------------------------------------------
!+
!  contact force on sphere i (radius Ri, mass mi) from sphere j,
!  added to the acceleration f. ddr = 1/|r_ij|, dr = r_i - r_j,
!  dv = v_i - v_j, and wi, wj are the angular velocities.
!  The torque on i from friction is added to torque. Static friction
!  needs the contact history of i, used when i and jorig are given;
!  otherwise friction acts as a dashpot capped at the Coulomb limit.
!  If given, dtmin is reduced to the timescale of the contact spring.
!+
!-----------------------------------------------------------------------
subroutine get_ssdem_force(Ri,Rj,mi,mj,ddr,dr,f,dv,wi,wj,torque,i,jorig,dtmin)
 use vectorutils, only:cross_product,mag,unitvec
 use part,        only:maxcontact,icontact,xcontact,dxcontact,&
                       icontact_new,xcontact_new,dxcontact_new,dxcontact_old
 use io,          only:fatal
 real,            intent(in)    :: Ri,Rj,mi,mj,ddr,dr(3),dv(3),wi(3),wj(3)
 real,            intent(inout) :: f(3)
 real,            intent(inout), optional :: torque(3)
 integer,         intent(in),    optional :: i
 integer(kind=8), intent(in),    optional :: jorig
 real,            intent(inout), optional :: dtmin
 real :: r,overlap,meff,cn,ct,li,lj,u_dot_n,fn,fcoh,rbar
 real :: nvec(3),vrel(3),u_n(3),u_t(3),ft(3),torquei(3),x(9),xdot(9)
 integer :: kold,kfree
 logical :: has_history

 r = 1./ddr
 overlap = Ri + Rj - r
 if (overlap <= 0. .or. kn_code <= 0.) return

 nvec = dr*ddr                         ! unit vector from j to i
 meff = mi*mj/(mi + mj)

 ! distances from the centres to the contact point (Schwartz+2012, Eqs. 9-10)
 li = (Ri**2 - Rj**2 + r**2)/(2.*r)
 lj = (Rj**2 - Ri**2 + r**2)/(2.*r)

 ! relative velocity at the contact point (Schwartz+2012, Eq. 8)
 vrel    = dv + li*cross_product(nvec,wi) + lj*cross_product(nvec,wj)
 u_dot_n = dot_product(vrel,nvec)
 u_n     = u_dot_n*nvec
 u_t     = vrel - u_n

 ! normal spring and dashpot
 cn = damping_coeff(meff,kn_code,epsilon_n_dem)
 fn = kn_code*overlap - cn*u_dot_n
 f  = f + (kn_code*overlap*nvec - cn*u_n)/mi

 ! granular-bridge cohesion, pulling i towards j
 rbar = Ri*Rj/(Ri + Rj)
 if (coh_code > 0.) then
    fcoh = coh_code*(2.*beta_dem*rbar)**2
    f = f - fcoh*nvec/mi
 endif

 if (present(dtmin)) dtmin = min(dtmin,sqrt(meff/kn_code))

 if (mu_s <= 0.) return

 ! spring displacements of this contact, predicted to the end of the step
 ! (zero without a contact history, leaving only the dashpots)
 has_history = present(i) .and. present(jorig)
 x = 0.
 kold = 0
 if (has_history) then
    kold = find_contact(icontact(:,i),jorig)
    if (kold > 0) x = xcontact(:,kold,i)
 endif

 ! tangential spring with Coulomb limit, turned into the current tangent plane
 ct = damping_coeff(meff,kt_code,epsilon_t_dem)
 x(1:3) = mag(x(1:3))*unitvec(cross_product(cross_product(nvec,x(1:3)),nvec))
 call spring_force(ft,x(1:3),u_t,kt_code,ct,mu_s*max(fn,0.))
 xdot(1:3) = u_t

 ! the tangential force acts at the contact point, so also spins up i
 f = f + ft/mi
 torquei = -li*cross_product(nvec,ft)

 ! rolling and twisting resistance (Zhang+2017)
 call get_rolling_twisting(nvec,wi-wj,rbar,cn,ct,max(fn,0.),x(4:9),xdot(4:9),torquei)
 if (present(torque)) torque = torque + torquei
 if (.not.has_history) return

 ! record the trial history of this contact, integrated in the timestepping
 kfree = find_contact(icontact_new(:,i),0_8)
 if (kfree == 0) call fatal('dem','too many contacts on one grain',var='maxcontact',ival=maxcontact)
 icontact_new(kfree,i)    = jorig
 xcontact_new(:,kfree,i)  = x
 dxcontact_new(:,kfree,i) = xdot
 if (kold > 0) then
    dxcontact_old(:,kfree,i) = dxcontact(:,kold,i)
 else
    dxcontact_old(:,kfree,i) = 0.
 endif

end subroutine get_ssdem_force

!-----------------------------------------------------------------------
!+
!  first slot of a contact list holding the given id (0 = free slot),
!  or zero if there is none
!+
!-----------------------------------------------------------------------
pure integer function find_contact(list,id)
 integer(kind=8), intent(in) :: list(:),id
 integer :: k

 find_contact = 0
 do k=1,size(list)
    if (list(k) == id) then
       find_contact = k
       exit
    endif
 enddo

end function find_contact

!-----------------------------------------------------------------------
!+
!  rolling and twisting couples from the relative spin w of the pair,
!  with plastic limits (Zhang+2017). x holds the rolling (1:3) and
!  twisting (4:6, along nvec) spring displacements, xdot returns
!  their rates and the couples are added to torque
!+
!-----------------------------------------------------------------------
subroutine get_rolling_twisting(nvec,w,rbar,cn,ct,fn,x,xdot,torque)
 use vectorutils, only:cross_product,mag,unitvec
 real, intent(in)    :: nvec(3),w(3),rbar,cn,ct,fn
 real, intent(inout) :: x(6),torque(3)
 real, intent(out)   :: xdot(6)
 real :: mr(3),mt(3),arm2

 arm2 = (beta_dem*rbar)**2
 xdot(4:6) = dot_product(w,nvec)*nvec   ! twisting rate, about the normal
 xdot(1:3) = w - xdot(4:6)              ! rolling rate, in the tangent plane

 if (mu_r > 0.) then
    x(1:3) = mag(x(1:3))*unitvec(cross_product(cross_product(nvec,x(1:3)),nvec))
    call spring_force(mr,x(1:3),xdot(1:3),kn_code*arm2,cn*arm2,mu_r*beta_dem*rbar*fn)
    torque = torque + mr
 else
    x(1:3) = 0.; xdot(1:3) = 0.
 endif

 if (mu_t > 0.) then
    x(4:6) = dot_product(x(4:6),nvec)*nvec
    call spring_force(mt,x(4:6),xdot(4:6),2.*kt_code*arm2,2.*ct*arm2,mu_t*beta_dem*rbar*mu_s*fn)
    torque = torque + mt
 else
    x(4:6) = 0.; xdot(4:6) = 0.
 endif

end subroutine get_rolling_twisting

!-----------------------------------------------------------------------
!+
!  spring-dashpot force f = -k*x - c*v, capped at |f| <= fmax;
!  when capped, x is reset to match the capped force (Luding 2008)
!+
!-----------------------------------------------------------------------
pure subroutine spring_force(f,x,v,k,c,fmax)
 real, intent(out)   :: f(3)
 real, intent(inout) :: x(3)
 real, intent(in)    :: v(3),k,c,fmax
 real :: fmag

 f = -k*x - c*v
 fmag = sqrt(dot_product(f,f))
 if (fmag > fmax) then
    f = f*(fmax/fmag)
    x = -(f + c*v)/k
 endif

end subroutine spring_force

!-----------------------------------------------------------------------
!+
!  timestep from the contact spring for the lightest grain mass
!+
!-----------------------------------------------------------------------
real function get_dem_dt(mass_dem)
 real, intent(in) :: mass_dem

 if (kn_code > 0. .and. mass_dem > 0.) then
    get_dem_dt = C_dem*sqrt(0.5*mass_dem/kn_code)
 else
    get_dem_dt = huge(0.)
 endif

end function get_dem_dt

!-----------------------------------------------------------------------
!+
!  true if contacts need a friction history
!+
!-----------------------------------------------------------------------
logical function dem_friction_on()

 dem_friction_on = (mu_s > 0.)

end function dem_friction_on

!-----------------------------------------------------------------------
!+
!  predict the contact spring displacements to the end of the step
!+
!-----------------------------------------------------------------------
subroutine dem_predict_contacts(npart,dt)
 use part, only:icontact,xcontact,dxcontact
 integer, intent(in) :: npart
 real,    intent(in) :: dt
 integer :: i

 if (.not.allocated(icontact)) return
 !$omp parallel do default(none) shared(npart,dt,xcontact,dxcontact) private(i)
 do i=1,npart
    xcontact(:,:,i) = xcontact(:,:,i) + dt*dxcontact(:,:,i)
 enddo
 !$omp end parallel do

end subroutine dem_predict_contacts

!-----------------------------------------------------------------------
!+
!  correct the contact spring displacements with the rates from the
!  last force evaluation (trapezoidal rule, as for the velocity) and
!  replace the contact lists with those found in that evaluation.
!  With individual timesteps (ibin_dts given) only active particles
!  are updated, each over its own step
!+
!-----------------------------------------------------------------------
subroutine dem_commit_contacts(npart,dt,ibin_dts)
 use part,         only:icontact,xcontact,dxcontact,icontact_new,xcontact_new,dxcontact_new,dxcontact_old,&
                        iphase,iactive,ibin_old
 use timestep_ind, only:itdt
 integer, intent(in) :: npart
 real,    intent(in) :: dt
 real,    intent(in), optional :: ibin_dts(:,0:)
 integer :: i
 real    :: dti
 logical :: ind_dt

 if (.not.allocated(icontact)) return
 ind_dt = present(ibin_dts)
 !$omp parallel do default(none) shared(npart,dt,icontact,xcontact,dxcontact) &
 !$omp shared(icontact_new,xcontact_new,dxcontact_new,dxcontact_old) &
 !$omp shared(ind_dt,ibin_dts,iphase,ibin_old) private(i,dti)
 do i=1,npart
    dti = dt
    if (ind_dt) then
       if (.not.iactive(iphase(i))) cycle
       dti = ibin_dts(itdt,ibin_old(i))
    endif
    icontact(:,i)    = icontact_new(:,i)
    xcontact(:,:,i)  = xcontact_new(:,:,i) + 0.5*dti*(dxcontact_new(:,:,i) - dxcontact_old(:,:,i))
    dxcontact(:,:,i) = dxcontact_new(:,:,i)
 enddo
 !$omp end parallel do

end subroutine dem_commit_contacts

!-----------------------------------------------------------------------
!+
!  write dem options to the input file
!+
!-----------------------------------------------------------------------
subroutine write_options_dem(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 write(iunit,"(/,a)") '# options controlling DEM contacts'
 call write_inopt(kn_cgs,'kn_cgs','normal spring constant (g/s^2)',iunit)
 call write_inopt(epsilon_n_dem,'epsilon_n_dem','normal coefficient of restitution (0=inelastic,1=elastic)',iunit)
 call write_inopt(epsilon_t_dem,'epsilon_t_dem','tangential coefficient of restitution',iunit)
 call write_inopt(mu_s,'mu_s','static friction coefficient (0=frictionless)',iunit)
 call write_inopt(mu_r,'mu_r','rolling friction coefficient (0=off)',iunit)
 call write_inopt(mu_t,'mu_t','twisting friction coefficient (0=off)',iunit)
 call write_inopt(beta_dem,'beta_dem','grain shape parameter: contact radius = beta*Rbar',iunit)
 call write_inopt(cohesion_pa,'cohesion_pa','interparticle cohesion (Pa; 0=off)',iunit)

end subroutine write_options_dem

!-----------------------------------------------------------------------
!+
!  read dem options from the input file
!+
!-----------------------------------------------------------------------
subroutine read_options_dem(db,nerr)
 use infile_utils, only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

 call read_inopt(kn_cgs,'kn_cgs',db,errcount=nerr,min=0.,default=kn_cgs)
 call read_inopt(epsilon_n_dem,'epsilon_n_dem',db,errcount=nerr,min=0.,max=1.,default=epsilon_n_dem)
 call read_inopt(epsilon_t_dem,'epsilon_t_dem',db,errcount=nerr,min=0.,max=1.,default=epsilon_t_dem)
 call read_inopt(mu_s,'mu_s',db,errcount=nerr,min=0.,default=mu_s)
 call read_inopt(mu_r,'mu_r',db,errcount=nerr,min=0.,default=mu_r)
 call read_inopt(mu_t,'mu_t',db,errcount=nerr,min=0.,default=mu_t)
 call read_inopt(beta_dem,'beta_dem',db,errcount=nerr,min=0.,max=1.,default=beta_dem)
 call read_inopt(cohesion_pa,'cohesion_pa',db,errcount=nerr,min=0.,default=cohesion_pa)

end subroutine read_options_dem

end module dem
