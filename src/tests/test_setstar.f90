!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testsetstar
!
! Unit tests of set_star and relax_star modules
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: checksetup, datafiles, dim, eos, infile_utils, io,
!   mpidomain, mpiutils, nuclear_burning, options, part, physcon,
!   radiation_utils, readwrite_aton, readwrite_mesa, relaxstar,
!   rho_profile, setshape, setsoftenedcore, setstar, setstar_utils,
!   sortutils, table_utils, testutils, units, vectorutils
!
 use testutils, only:checkval,update_test_scores
 implicit none
 public :: test_setstar

 private

contains
!-----------------------------------------------------------------------
!+
!   Unit tests of the set_star routine and associated utilities
!+
!-----------------------------------------------------------------------
subroutine test_setstar(ntests,npass)
 use checksetup, only:check_setup
 use io,         only:id,master
 use dim,        only:gravity,do_radiation
 integer, intent(inout) :: ntests,npass

 if (.not.gravity) then
    if (id==master) write(*,"(/,a)") '--> SKIPPING STAR SETUP TESTS'
    return
 else
    if (id==master) write(*,"(/,a,/)") '--> TESTING STAR SETUP'
 endif

 ! test the get_mass_coordinate routine in relax_star
 call test_get_mass_coord(ntests,npass)
 call test_spin_options(ntests,npass)
 call test_convective_stability(ntests,npass)

 ! test that the regridded softened core ends exactly at the core radius
 call test_regrid_core(ntests,npass)

 ! test setting the species for nuclear burning from the composition of a stellar profile
 call test_species(ntests,npass)
 call test_species_from_file(ntests,npass,'kepler_MS.data','Kepler')
 call test_species_from_file(ntests,npass,'ATONStar.txt','ATON')

 ! test that a star moved onto a circular orbit is set corotating
 call test_shift_star_corotate(ntests,npass)

 ! test polytrope
 if (.not. do_radiation) call test_polytrope(ntests,npass)

 ! test uniform-density body of non-spherical shape
 if (.not. do_radiation) call test_uniform_shape(ntests,npass)

 ! test red supergiant
 call test_redsupergiant(ntests,npass)

 ! test white dwarf
 call test_whitedwarf(ntests,npass)

 ! test reading and writing ATON stellar profiles
 call test_read_aton(ntests,npass)

end subroutine test_setstar

!-----------------------------------------------------------------------
!+
!   Check that the mass fractions of the species in the nuclear network
!   are set correctly from a table of composition, as read from a MESA,
!   Kepler or ATON profile: columns are matched by label, the mass in
!   species not in the network is added to the heaviest species, and
!   nothing is done if the table contains no metals
!+
!-----------------------------------------------------------------------
subroutine test_species(ntests,npass)
 use part,            only:init_part,npart,npartoftype,xyzh,eos_vars,massoftype,igas,xspecies,iX,&
                           set_particle_type
 use setstar_utils,   only:set_star_species
 use nuclear_burning, only:nspecies
 use testutils,       only:checkvalbuf,checkvalbuf_end
 use io,              only:id,master
 integer, intent(inout) :: ntests,npass
 integer, parameter :: np = 100,ntab = 3
 character(len=20) :: comp_label(5)
 real    :: composition(ntab,5),m_compo(ntab),xh,errmax(3)
 real, parameter :: mcore = 0.5,tol = 1.e-14
 integer :: i,ierr,nfail(3),ncheck(3)

 if (id==master) write(*,"(/,a)") '--> testing species set from composition of stellar profile'
 !
 ! particles on a line, with unit mass in total around a core
 !
 call init_part()
 npart = np
 npartoftype(igas) = np
 massoftype(igas) = 1./np
 do i=1,np
    xyzh(:,i) = (/real(i),0.,0.,1./)
    call set_particle_type(i,igas)
 enddo
 !
 ! composition varying linearly with enclosed mass between m=0.5 and m=1.5: labels as in
 ! Kepler files, in different order to the network and with a species (si28) not in it
 !
 comp_label = (/'nt1 ','he4 ','h1  ','si28','c12 '/)
 m_compo    = (/0.,0.5,1.5/)
 composition(:,1) = 0.
 composition(:,2) = (/0.5,0.5,0.3/)
 composition(:,3) = (/0.0,0.0,0.7/)
 composition(:,4) = (/0.1,0.1,0.0/)
 composition(:,5) = (/0.4,0.4,0.0/)

 nfail = 0; ncheck = 0; errmax = 0.
 call set_star_species(composition,comp_label,m_compo,mcore,.false.,npart,xyzh,eos_vars,ierr)
 call checkval(ierr,0,0,nfail(1),'ierr = 0 setting species')
 call update_test_scores(ntests,nfail(1:1),npass)

 nfail = 0
 if (allocated(xspecies)) then
    do i=1,np
       xh = 0.7*real(i-1)/np  ! mass enclosed by particle i is (i-1)/np
       call checkvalbuf(xspecies(1,i),xh,tol,'h1',nfail(1),ncheck(1),errmax(1))
       call checkvalbuf(xspecies(nspecies,i),0.1*(1. - real(i-1)/np),tol,'si28 added to mg24',nfail(2),ncheck(2),errmax(2))
       call checkvalbuf(eos_vars(iX,i),xh,tol,'X',nfail(3),ncheck(3),errmax(3))
    enddo
    call checkvalbuf_end('h1 interpolated in mass coordinate',ncheck(1),nfail(1),errmax(1),tol)
    call checkvalbuf_end('mass not in network added to heaviest species',ncheck(2),nfail(2),errmax(2),tol)
    call checkvalbuf_end('hydrogen fraction for eos set from species',ncheck(3),nfail(3),errmax(3),tol)
 else
    nfail = 1
 endif
 call update_test_scores(ntests,nfail,npass)
 !
 ! nothing should be done if the table has only hydrogen and helium
 !
 nfail = 0
 call set_star_species(composition(:,1:3),comp_label(1:3),m_compo,mcore,.false.,npart,xyzh,eos_vars,ierr)
 call checkval(ierr,-1,0,nfail(1),'ierr = -1 if no metals in profile')
 call update_test_scores(ntests,nfail(1:1),npass)
 if (allocated(xspecies)) deallocate(xspecies)
 call init_part()

end subroutine test_species

!-----------------------------------------------------------------------
!+
!   Set up a star with variable composition from the default Kepler
!   and ATON profiles, and check the species for nuclear burning:
!   the Kepler file contains the mass fractions of the species, the ATON
!   file only hydrogen and helium, so the species should not be set
!+
!-----------------------------------------------------------------------
subroutine test_species_from_file(ntests,npass,profile,label)
 use io,        only:id,master,iverbose,warning
 use datafiles, only:find_phantom_datafile
 use part,      only:init_part,npart,npartoftype,xyzh,vxyzu,eos_vars,rad,massoftype,hfact,&
                     xyzmh_ptmass,vxyz_ptmass,nptmass,xspecies,iX
 use mpidomain, only:i_belong
 use options,   only:ieos
 use physcon,   only:solarr,solarm
 use eos,       only:init_eos,gamma,X_in,Z_in
 use setstar,   only:star_t,set_star,set_defaults_star,ikepler,iaton
 use units,     only:set_units
 use dim,       only:do_radiation
 integer,          intent(inout) :: ntests,npass
 character(len=*), intent(in)    :: profile,label
 character(len=500) :: filepath
 type(star_t) :: star
 real :: rhozero
 integer(kind=8) :: ntot
 integer :: ierr,nfail(5),iunit

 if (do_radiation) return
 if (label=='ATON') then
    filepath = find_phantom_datafile(profile,'star_data_files/aton')
 else
    filepath = find_phantom_datafile(profile,'star_data_files')
 endif
 open(newunit=iunit,file=filepath,status="old",iostat=ierr)
 if (ierr /= 0) then
    call warning('test_setstar',trim(profile)//' not found, skipping test of species from '//trim(label)//' file')
    return
 else
    close(unit=iunit)
 endif
 if (id==master) write(*,"(/,a)") '--> testing species set from '//trim(label)//' file'

 iverbose = 0
 call set_units(dist=solarr,mass=solarm,G=1.d0)
 call init_part()
 if (allocated(xspecies)) deallocate(xspecies)
 gamma = 5./3.
 ieos  = 2
 call init_eos(ieos,ierr)
 call set_defaults_star(star)
 star%np = 1000
 star%input_profile = trim(filepath)
 star%iprofile = ikepler
 if (label=='ATON') star%iprofile = iaton

 call set_star(id,master,star,xyzh,vxyzu,eos_vars,rad,&
               npart,npartoftype,massoftype,hfact,&
               xyzmh_ptmass,vxyz_ptmass,nptmass,ieos,gamma,X_in,Z_in,&
               relax=.false.,use_var_comp=.true.,write_rho_to_file=.false.,&
               rhozero=rhozero,npart_total=ntot,mask=i_belong,ierr=ierr,write_files=.false.)

 nfail = 0
 call checkval(ierr,0,0,nfail(1),'set_star runs without errors')
 if (label=='ATON') then
    call checkval(allocated(xspecies),.false.,nfail(2),'species not set as file has only hydrogen and helium')
    call checkval(all(eos_vars(iX,1:npart) >= 0. .and. eos_vars(iX,1:npart) < 1.),.true.,nfail(3),'X set from file')
 else
    call checkval(allocated(xspecies),.true.,nfail(2),'species set from composition in file')
    if (allocated(xspecies)) then
       call checkval(maxval(abs(sum(xspecies(:,1:npart),dim=1) - 1.)),0.,1.e-14,nfail(3),'sum of mass fractions')
       call checkval(maxval(abs(xspecies(1,1:npart) - eos_vars(iX,1:npart))),0.,tiny(0.),nfail(4),'X = mass fraction of h1')
       ! the default file is a main sequence star with X ~ 0.7 throughout
       call checkval(all(xspecies(1,1:npart) > 0.6 .and. xspecies(1,1:npart) < 0.8),.true.,nfail(5),&
                     'h1 ~ 0.7 in main sequence star')
       deallocate(xspecies)
    endif
 endif
 call update_test_scores(ntests,nfail,npass)
 call init_part()

end subroutine test_species_from_file

!-----------------------------------------------------------------------
!+
!   Check that the uniform grid in the softened core ends exactly at the
!   requested core radius, with the profile interpolated there, and that
!   only the original grid points outside the core radius are retained.
!   Profiles are linear in r, so linear interpolation is exact
!+
!-----------------------------------------------------------------------
subroutine test_regrid_core(ntests,npass)
 use setsoftenedcore, only:calc_regrid_core
 use table_utils,     only:linspace
 use io,              only:id,master
 integer, intent(inout) :: ntests,npass
 integer, parameter :: npts = 10, Ncore = 100
 real,    parameter :: rc_test(2) = (/4.6e10,4.e10/)  ! between grid points (nearer 5e10), and on a grid point
 character(len=*), parameter :: label(2) = (/'rc between grid points','rc on a grid point    '/)
 real, allocatable :: r2(:),den2(:),pres2(:),m2(:),X2(:),Y2(:),mu2(:)
 real    :: r1(npts),den1(npts),pres1(npts),m1(npts),X1(npts),Y1(npts),mu1(npts),rc,frac
 integer :: i,nfail(7)

 if (id==master) write(*,"(/,a,/)") '--> testing regrid of softened core'

 call linspace(r1,1.e10,1.e11)
 call linspace(den1,9.,0.)
 call linspace(pres1,2.,20.)
 call linspace(m1,3.,30.)
 call linspace(X1,0.74,0.65)
 call linspace(Y1,0.24,0.33)
 call linspace(mu1,0.62,0.8)

 do i=1,size(rc_test)
    rc = rc_test(i)
    frac = (rc - r1(1))/(r1(npts) - r1(1))  ! fractional position of rc along the linear profiles
    call calc_regrid_core(Ncore,rc,r1,den1,pres1,m1,X1,Y1,mu1,r2,den2,pres2,m2,X2,Y2,mu2)
    nfail = 0
    call checkval(size(r2),Ncore+count(r1 > rc),0,nfail(1),'number of points, '//trim(label(i)))
    call checkval(r2(Ncore),rc,0.,nfail(2),'core grid ends at rc, '//trim(label(i)))
    call checkval(den2(Ncore),9.*(1.-frac),1.e-14,nfail(3),'density at rc, '//trim(label(i)))
    call checkval(m2(Ncore),3.+27.*frac,1.e-14,nfail(4),'mass at rc, '//trim(label(i)))
    call checkval(mu2(Ncore),0.62+0.18*frac,1.e-14,nfail(5),'mu at rc, '//trim(label(i)))
    call checkval(count(r1 > rc),r2(Ncore+1:),pack(r1,r1 > rc),0.,nfail(6),'envelope points retained, '//trim(label(i)))
    call checkval(count(r2(2:) <= r2(1:size(r2)-1)),0,0,nfail(7),'radius increasing, '//trim(label(i)))
    call update_test_scores(ntests,nfail,npass)
 enddo

end subroutine test_regrid_core

!-----------------------------------------------------------------------
!+
!   Check that shift_star with corotate puts a star into rigid rotation
!   with its orbit: on a circular orbit v = omega x r for every particle,
!   so the star spins the same way as it orbits, and on an eccentric orbit
!   the star keeps its full orbital velocity (including the radial part),
!   v = v0 + omega x (r - x0)
!+
!-----------------------------------------------------------------------
subroutine test_shift_star_corotate(ntests,npass)
 use setstar,     only:shift_star
 use vectorutils, only:cross_product3D
 integer, intent(inout) :: ntests,npass
 integer, parameter :: np = 3
 integer :: i,npartoftype(1),nfail(2)
 real    :: xyz0(3,np),xyz(3,np),vxyz(3,np),vexact(3,np),x0(3),v0(3),omega(3),dv(3)

 ! particles at the centre and around it, initially at rest
 xyz0(:,1) = (/0.,0.,0./)
 xyz0(:,2) = (/0.1,0.,0./)
 xyz0(:,3) = (/0.,0.2,-0.1/)
 npartoftype = np
 xyz  = xyz0
 vxyz = 0.

 ! circular orbit at radius 2 with speed 1, so omega = (0,0,1/2)
 x0 = (/2.,0.,0./)
 v0 = (/0.,1.,0./)
 omega = (/0.,0.,0.5/)
 call shift_star(np,npartoftype,xyz,vxyz,x0,v0,corotate=.true.)
 do i=1,np
    call cross_product3D(omega,xyz(:,i),vexact(:,i))
 enddo
 call checkval(3*np,reshape(vxyz,(/3*np/)),reshape(vexact,(/3*np/)),epsilon(0.),nfail(1),'v = omega x r for corotating star')

 ! eccentric orbit: same position and angular momentum, so the same omega, plus a radial velocity
 xyz  = xyz0
 vxyz = 0.
 v0 = (/0.3,1.,0./)
 call shift_star(np,npartoftype,xyz,vxyz,x0,v0,corotate=.true.)
 do i=1,np
    call cross_product3D(omega,xyz(:,i)-x0,dv)
    vexact(:,i) = v0 + dv
 enddo
 call checkval(3*np,reshape(vxyz,(/3*np/)),reshape(vexact,(/3*np/)),epsilon(0.),nfail(2),&
               'v = v0 + omega x (r - x0) on eccentric orbit')
 call update_test_scores(ntests,nfail,npass)

end subroutine test_shift_star_corotate

!-----------------------------------------------------------------------
!+
!   Check that the procedure to get the Lagrangian mass coordinate
!   from the radius works
!+
!-----------------------------------------------------------------------
subroutine test_get_mass_coord(ntests,npass)
 use sortutils,     only:r2func,find_rank
 use part,          only:xyzh,massoftype,igas,init_part
 use setstar_utils, only:get_mass_coord
 use table_utils,   only:linspace
 use testutils,     only:checkvalbuf,checkvalbuf_end
 integer, intent(inout) :: ntests,npass
 real,    allocatable   :: mass_enclosed_r(:)
 integer, allocatable :: iorder(:)
 integer :: i,i1,itest,np,nfail(1),ncheck
 real    :: massri,errmax,x0(3)
 real, parameter :: tol = 1.e-14

 call init_part()
 i1 = 10  ! start at non-zero offset to check this
 np = 100
 x0 = 0.

 ! place the particles in a line between x=[0,1]
 xyzh(:,1:np) = 0.
 call linspace(xyzh(1,i1+1:np),0.,1.)

 ! give them equal masses
 massoftype(igas) = 3.e-6

 ! call the routine we are trying to test
 call get_mass_coord(i1,np,xyzh,mass_enclosed_r,x0)

 ! check memory was allocated correctly
 call checkval(size(mass_enclosed_r),np-i1,0,nfail(1),'size of mass_enclosed_r array')
 call update_test_scores(ntests,nfail,npass)

 ! check that the mass ranking is correct
 ncheck = 0; nfail = 0; errmax = 0.
 do i=i1+1,np
    call checkvalbuf(mass_enclosed_r(i-i1),(i-i1-1)*massoftype(igas),&
                     tol,'m(x) for particles in x=[0,1]',nfail(1),ncheck,errmax)
 enddo
 call checkvalbuf_end('m(x) for particles in x=[0,1]',ncheck,nfail(1),errmax,tol)
 call update_test_scores(ntests,nfail,npass)

 do itest=1,2
    if (itest==2) then
       ! now check pathological case where half the particles are at y=0, and half are at y=1
       xyzh(:,1:np) = 0.
       xyzh(2,i1+np/2:np) = 1.
       call get_mass_coord(i1,np,xyzh,mass_enclosed_r,x0)
    endif
    !
    ! check that this agrees with our previous method that
    ! works only for equal mass particles
    !
    mass_enclosed_r = mass_enclosed_r / ((np-i1)*massoftype(igas))  ! make it a mass fraction
    call find_rank(np-i1,r2func,xyzh(:,i1+1:np),iorder)

    ncheck = 0; nfail = 0; errmax = 0.
    do i=i1+1,np
       massri = real(iorder(i-i1)-1) / real(np-i1)
       call checkvalbuf(mass_enclosed_r(i-i1),massri,tol,'m(<r) agrees with previous method',nfail(1),ncheck,errmax)
    enddo
    call checkvalbuf_end('m(<r) same as previous method',ncheck,nfail(1),errmax,tol)
    call update_test_scores(ntests,nfail,npass)
 enddo

end subroutine test_get_mass_coord

!-----------------------------------------------------------------------
!+
!   Unit tests of the convective stability check: with an ideal gas
!   (gamma=5/3), polytropes with n >= 3/2 are stable (n=3/2 is neutrally
!   stable, i.e. isentropic) while n < 3/2 (e.g. n=1) is unstable everywhere
!+
!-----------------------------------------------------------------------
subroutine test_convective_stability(ntests,npass)
 use setstar_utils, only:check_convective_stability
 use rho_profile,   only:rho_polytrope,calc_mass_enc
 use units,         only:set_units
 use physcon,       only:solarr,solarm
 use io,            only:id,master
 use eos,           only:gamma
 integer, intent(inout) :: ntests,npass
 integer, parameter :: ng = 5000, ieos = 2
 real,    parameter :: gamma_poly(3) = (/5./3.,3./2.,2./)  ! not n=3, for which rho_polytrope cannot rescale the mass
 integer, parameter :: nunstable_exact(3) = (/0,0,1/)
 character(len=*), parameter :: label(3) = (/'n=3/2','n=2  ','n=1  '/)
 real    :: r(ng),den(ng),pres(ng),mu(ng),X(ng),Y(ng),m(ng),polyk,mstar,rstar,rinner,gamma_old
 integer :: i,npts,nunstable,nfail(2)

 if (id==master) write(*,"(/,a,/)") '--> testing convective stability check'
 call set_units(dist=solarr,mass=solarm,G=1.d0)

 gamma_old = gamma
 gamma = 5./3.  ! adiabatic index of the ideal gas equation of state
 mu = 0.6
 X  = 0.7
 Y  = 0.28
 do i=1,size(gamma_poly)
    mstar = 1.
    rstar = 1.
    polyk = 1.
    call rho_polytrope(gamma_poly(i),polyk,mstar,r,den,npts,set_polyk=.true.,Rstar=rstar)
    pres(1:npts) = polyk*den(1:npts)**gamma_poly(i)
    call calc_mass_enc(npts,r,den,mtab=m(1:npts))
    call check_convective_stability(ieos,r(1:npts),den(1:npts),pres(1:npts),&
                                    mu(1:npts),X(1:npts),Y(1:npts),m(1:npts),0.,nunstable,rinner)

    nfail = 0
    call checkval(nunstable,nunstable_exact(i),0,nfail(1),'number of unstable regions for '//trim(label(i))//' polytrope')
    if (nunstable > 0) call checkval(rinner,0.,0.,nfail(2),'unstable from centre for '//trim(label(i))//' polytrope')
    call update_test_scores(ntests,nfail,npass)
 enddo
 gamma = gamma_old

end subroutine test_convective_stability

!-----------------------------------------------------------------------
!+
!   Check signed spin periods and backwards-compatible setup files
!+
!-----------------------------------------------------------------------
subroutine test_spin_options(ntests,npass)
 use infile_utils, only:inopts
 use setstar, only:star_t,set_defaults_star,read_options_star
 use units, only:set_units,in_code_units
 use physcon, only:solarm,solarr
 integer, intent(inout) :: ntests,npass
 type(star_t) :: star
 type(inopts) :: db(5)
 integer :: i,nerr,nfailed(2)
 character(len=20), parameter :: periods(*) = [character(len=20) :: &
    '24 hr','-24 hr','0 hr','24 rsun','invalid','NaN hr','Inf hr']

 call set_units(dist=solarr,mass=solarm,G=1.d0)
 db(1:4) = [inopts('iprofile1','2',.false.),inopts('np1','1000',.false.), &
            inopts('Mstar1','1*msun',.false.),inopts('Rstar1','1*rsun',.false.)]
 call set_defaults_star(star)
 nerr = 0
 call read_options_star(star,db(1:4),nerr,label='1')
 call checkval(nerr,0,0,nfailed(1),'legacy setup needs no spin period')
 call checkval(in_code_units(star%spin_period,nerr),0.,0.,nfailed(2),'default star has no spin')
 call update_test_scores(ntests,nfailed,npass)
 do i=1,size(periods)
    call set_defaults_star(star)
    db(5) = inopts('spin_period1',periods(i),.false.)
    nerr = 0
    call read_options_star(star,db,nerr,label='1')
    call checkval(nerr,merge(0,1,i<=3),0,nfailed(1),'spin period validation: '//trim(periods(i)))
    call update_test_scores(ntests,nfailed(1:1),npass)
 enddo

end subroutine test_spin_options

!-----------------------------------------------------------------------
!+
!   test that we can successfully relax a polytrope
!   and that the profile matches the analytic solution
!+
!-----------------------------------------------------------------------
subroutine test_polytrope(ntests,npass)
 use io,        only:id,master,iverbose
 use part,      only:npart,npartoftype,xyzh,vxyzu,eos_vars,rad,massoftype,hfact,&
                     xyzmh_ptmass,vxyz_ptmass,nptmass,apr_level
 use dim,       only:use_apr
 use mpidomain, only:i_belong
 use options,   only:ieos
 use physcon,   only:solarr,solarm,pi
 use eos,       only:gamma,X_in,Z_in,polyk
 use setstar,   only:star_t,set_star,set_defaults_star,ipoly
 use units,     only:set_units,in_code_units
 use checksetup, only:check_setup
 integer, intent(inout) :: ntests,npass
 type(star_t) :: star
 real :: rhozero,rmserr,ekin,x0(3),v0(3),omega,velocity_error,jz,nbase
 integer(kind=8) :: ntot
 integer :: ierr,nfail(1),i,j,i1,nerror,nwarn

 npart = 0
 npartoftype = 0
 massoftype = 0.
 iverbose = 0
 call set_units(dist=10.*solarr,mass=10.*solarm,G=1.d0)
 ieos = 2
 gamma = 5./3.
 call set_defaults_star(star)
 star%m = '1*msun'
 star%r = '1*rsun'
 star%iprofile = ipoly  ! a polytrope
 star%np = 1000
 x0 = 0.
 v0 = 0.
 ! Also relax prograde and retrograde stars after an existing star.
 do i=1,3
    if (i > 1) then
       x0 = [3.*(i-1),0.,0.]
       v0 = [0.2,-0.1,0.3]
       star%spin_period = '24 hr'
       if (i==3) star%spin_period = '-24 hr'
    endif
    omega = 0.
    if (i > 1) omega = 2.*pi/in_code_units(star%spin_period,ierr)
    i1 = npart

    call set_star(id,master,star,xyzh,vxyzu,eos_vars,rad,&
               npart,npartoftype,massoftype,hfact,&
               xyzmh_ptmass,vxyz_ptmass,nptmass,ieos,gamma,X_in,Z_in,&
               relax=.true.,use_var_comp=.false.,write_rho_to_file=.false.,&
               rhozero=rhozero,npart_total=ntot,mask=i_belong,ierr=ierr,&
               write_files=.false.,density_error=rmserr,energy_error=ekin,x0=x0,v0=v0)

    call checkval(ierr,0,0,nfail(1),'set_star runs with ierr = 0')
    call update_test_scores(ntests,nfail,npass)

    call check_setup(nerror,nwarn,restart=.false.)
    call checkval(nerror+nwarn,0,0,nfail(1),'no errors or warnings')
    call update_test_scores(ntests,nfail,npass)

    call checkval(rhozero,100./(4./3.*pi),1e-6,nfail(1),'mean density')
    call update_test_scores(ntests,nfail,npass)

    call checkval(star%polyk,1.9694457e-2,1e-6,nfail(1),'polyk value for M=0.1,R=0.1')
    call update_test_scores(ntests,nfail,npass)

    call checkval(polyk,1.9694457e-2,1e-6,nfail(1),'polyk value for M=0.1,R=0.1')
    call update_test_scores(ntests,nfail,npass)

    call checkval(rmserr,0.0,0.04,nfail(1),'error in density profile')
    call update_test_scores(ntests,nfail,npass)

    call checkval(ekin,0.,1e-7,nfail(1),'ekin/epot < 1.e-7')
    call update_test_scores(ntests,nfail,npass)
    velocity_error = 0.
    jz = 0.
    do j=i1+1,npart
       velocity_error = max(velocity_error,abs(vxyzu(1,j)-v0(1)+omega*(xyzh(2,j)-x0(2))), &
                            abs(vxyzu(2,j)-v0(2)-omega*(xyzh(1,j)-x0(1))),abs(vxyzu(3,j)-v0(3)))
       jz = jz + (xyzh(1,j)-x0(1))*(vxyzu(2,j)-v0(2)) - (xyzh(2,j)-x0(2))*(vxyzu(1,j)-v0(1))
    enddo
    call checkval(velocity_error,0.,1.e-12,nfail(1),'physical spin and bulk velocity after relaxation')
    call update_test_scores(ntests,nfail,npass)
    if (i > 1) then
       call checkval(jz*omega > 0.,.true.,nfail(1),'spin angular momentum has requested sign')
       call update_test_scores(ntests,nfail,npass)
    endif
 enddo

 if (use_apr) then
    ! each particle at level l is one of 2**(l-1) children of an original particle
    nbase = sum(0.5**(apr_level(1:npart)-1))
    call checkval(nint(nbase),3*star%np,0,nfail(1),'np = 3000 before refinement')
 else
    call checkval(npart,3*star%np,0,nfail(1),'np = 3000')
 endif
 call update_test_scores(ntests,nfail,npass)

end subroutine test_polytrope

!-----------------------------------------------------------------------
!+
!   uniform-density ellipsoid: mass and mean density follow from its
!   semi-axes, with or without relaxing an enclosing sphere first
!+
!-----------------------------------------------------------------------
subroutine test_uniform_shape(ntests,npass)
 use io,        only:id,master,iverbose
 use part,      only:npart,npartoftype,xyzh,vxyzu,eos_vars,rad,massoftype,hfact,&
                     xyzmh_ptmass,vxyz_ptmass,nptmass,igas
 use mpidomain, only:i_belong
 use mpiutils,  only:reduceall_mpi
 use options,   only:ieos
 use physcon,   only:pi
 use eos,       only:gamma,X_in,Z_in
 use setstar,   only:star_t,set_star,set_defaults_star,iuniform
 use setshape,  only:ishape_ellipsoid,inside_shape
 use units,     only:set_units
 integer, intent(inout) :: ntests,npass
 type(star_t) :: star
 real :: rhozero
 integer(kind=8) :: ntot
 real :: dims(3)
 integer :: ierr,irelax,nfail(4),nout,i
 logical :: relax

 call set_units(dist=1.d0,mass=1.d0,G=1.d0)
 ieos = 2
 gamma = 5./3.
 iverbose = 0
 call set_defaults_star(star)
 star%iprofile = iuniform
 star%m = '1.'
 star%r = '1.'
 star%shape%ishape = ishape_ellipsoid
 star%shape%dims(1:2) = (/'0.8','0.5'/)
 star%np = 1000
 dims = (/1.,0.8,0.5/)
 do irelax=1,2
    nfail = 0
    relax = (irelax==2)
    npart = 0
    npartoftype = 0
    massoftype = 0.
    nptmass = 0
    call set_star(id,master,star,xyzh,vxyzu,eos_vars,rad,&
                  npart,npartoftype,massoftype,hfact,&
                  xyzmh_ptmass,vxyz_ptmass,nptmass,ieos,gamma,X_in,Z_in,&
                  relax=relax,use_var_comp=.false.,write_rho_to_file=.false.,&
                  rhozero=rhozero,npart_total=ntot,mask=i_belong,ierr=ierr,write_files=.false.)
    call checkval(ierr,0,0,nfail(1),'set_star with shape = ellipsoid')
    call checkval(rhozero,1./(4./3.*pi*0.4),1.e-15,nfail(2),'mean density of ellipsoid')
    call checkval(real(reduceall_mpi('+',npartoftype(igas)))*massoftype(igas),1.,1.e-15,nfail(3),&
                  'mass of ellipsoid')
    nout = 0
    do i=1,npart
       if (.not.inside_shape(ishape_ellipsoid,dims,xyzh(1:3,i))) nout = nout + 1
    enddo
    call checkval(nout,0,0,nfail(4),'particles inside ellipsoid')
    call update_test_scores(ntests,nfail,npass)
 enddo
 npart = 0
 npartoftype = 0
 massoftype = 0.

end subroutine test_uniform_shape

!-----------------------------------------------------------------------
!+
!   test that we can successfully relax a red supergiant star from
!   Lau et al. (2022a,b)
!+
!-----------------------------------------------------------------------
subroutine test_redsupergiant(ntests,npass)
 use eos,     only:gmw,X_in,Z_in,irecomb
 use setstar, only:star_t,set_defaults_star
 integer, intent(inout) :: ntests,npass
 integer, parameter :: ieos_list(4) = (/2,12,10,20/)  ! ideal gas, gas+rad, MESA, gas+rad+recombination
 type(star_t) :: star

 gmw     = 0.61821
 X_in    = 0.698
 Z_in    = 1.-X_in-0.287
 irecomb = 0
 call set_defaults_star(star)
 star%isinkcore = .true.
 star%hsoft     = '9.25'
 star%hacc      = '0.0'
 star%mcore     = '3.8405'
 call test_relax_mesa_star(ntests,npass,'lau22.data','red supergiant',star,ieos_list,100,0.04)

end subroutine test_redsupergiant

!-----------------------------------------------------------------------
!+
!   test that we can successfully relax a white dwarf with the
!   Helmholtz and zero temperature equations of state (Ali Pourmand)
!+
!-----------------------------------------------------------------------
subroutine test_whitedwarf(ntests,npass)
 use eos,     only:X_in,Z_in
 use setstar, only:star_t,set_defaults_star
 integer, intent(inout) :: ntests,npass
 integer, parameter :: ieos_list(2) = (/15,25/)  ! Helmholtz, zero temperature
 type(star_t) :: star

 X_in = 0.
 Z_in = 1.
 call set_defaults_star(star)
 call test_relax_mesa_star(ntests,npass,'pourmandwd.data','white dwarf',star,ieos_list,1500,0.05)

end subroutine test_whitedwarf

!-----------------------------------------------------------------------
!+
!   test reading an ATON stellar profile (0.814 Msun AGB star) against
!   values in the file, and that write_aton/read_aton is a round trip.
!   Skipped if the profile is not found.
!+
!-----------------------------------------------------------------------
subroutine test_read_aton(ntests,npass)
 use io,             only:id,master,warning
 use datafiles,      only:find_phantom_datafile
 use readwrite_aton, only:read_aton,write_aton
 use physcon,        only:solarm
 integer, intent(inout) :: ntests,npass
 character(len=*), parameter :: profile = 'ATONStar.txt'
 character(len=120) :: filepath,fileout
 real, parameter :: tol = 1.e-14
 real, allocatable :: r(:),den(:),pres(:),temp(:),en(:),m(:),Xfrac(:),Yfrac(:),mu(:)
 real, allocatable :: r2(:),den2(:),pres2(:),temp2(:),en2(:),m2(:),Xfrac2(:),Yfrac2(:),mu2(:)
 real    :: Mstar,Mstar2
 integer :: ierr,ierr_del,n,iunit,nfail(9)
 logical :: iexist

 if (id==master) write(*,"(/,a,/)") '--> testing read of ATON stellar profile'
 filepath = find_phantom_datafile(profile,'star_data_files/aton')
 inquire(file=trim(filepath),exist=iexist)
 if (.not.iexist) then
    call warning('test_setstar',profile//' not found, skipping ATON reader test')
    return
 endif

 ! read profile in cgs units and compare to the first (centre) and last (surface) rows of the file
 call read_aton(filepath,den,r,pres,m,en,temp,0.7,0.02,Xfrac,Yfrac,mu,Mstar,ierr,cgsunits=.true.)
 nfail = 0
 call checkval(ierr,0,0,nfail(1),'read_aton error code')
 call update_test_scores(ntests,nfail(1:1),npass)
 if (ierr /= 0) return
 n = size(r)
 call checkval(n,3910,0,nfail(1),'number of rows read from '//profile)
 call checkval(real(Mstar/solarm),8.12039437e-1,tol,nfail(2),'stellar mass')
 call checkval(r(1),3.27413918e5,tol,nfail(3),'central radius')
 call checkval(den(1),2.14646095e6,tol,nfail(4),'central density')
 call checkval(pres(1),8.45420888e22,tol,nfail(5),'central pressure')
 call checkval(temp(n),2.51499584e3,tol,nfail(6),'surface temperature')
 call checkval(Xfrac(n),7.02133193e-1,tol,nfail(7),'surface hydrogen mass fraction')
 call checkval(mu(n),1.31212579,tol,nfail(8),'surface mean molecular weight')
 call checkval(count(r(2:n) <= r(1:n-1) .or. m(2:n) < m(1:n-1)),0,0,nfail(9),'r and m increase outwards')
 call update_test_scores(ntests,nfail,npass)

 ! write the profile and read it back, using a separate file on each MPI rank
 write(fileout,"(a,i0,a)") 'test_aton_profile_',id,'.txt'
 call write_aton(fileout,m,pres,temp,r,den,en,Xfrac,Yfrac,mu=mu)
 call read_aton(fileout,den2,r2,pres2,m2,en2,temp2,0.7,0.02,Xfrac2,Yfrac2,mu2,Mstar2,ierr,cgsunits=.true.)
 open(newunit=iunit,file=fileout,status='old',iostat=ierr_del)
 if (ierr_del==0) close(iunit,status='delete')
 nfail = 0
 call checkval(ierr,0,0,nfail(1),'read_aton error code after write_aton')
 call update_test_scores(ntests,nfail(1:1),npass)
 if (ierr /= 0) return
 call checkval(size(r2),n,0,nfail(1),'number of rows after write/read')
 call update_test_scores(ntests,nfail(1:1),npass)
 if (size(r2) /= n) return
 call checkval(n,m2,m,tol,nfail(1),'mass after write/read')
 call checkval(n,r2,r,tol,nfail(2),'radius after write/read')
 call checkval(n,den2,den,tol,nfail(3),'density after write/read')
 call checkval(n,pres2,pres,tol,nfail(4),'pressure after write/read')
 call checkval(n,temp2,temp,tol,nfail(5),'temperature after write/read')
 call checkval(n,en2,en,tol,nfail(6),'internal energy after write/read')
 call checkval(n,Xfrac2,Xfrac,tol,nfail(7),'hydrogen after write/read')
 call checkval(n,Yfrac2,Yfrac,tol,nfail(8),'helium after write/read')
 call checkval(n,mu2,mu,tol,nfail(9),'mean molecular weight after write/read')
 call update_test_scores(ntests,nfail,npass)

end subroutine test_read_aton

!-----------------------------------------------------------------------
!+
!   set up and relax a star from a MESA profile with each of the
!   requested equations of state, and check the relaxed star matches
!   the profile. Skipped if the profile is not found.
!+
!-----------------------------------------------------------------------
subroutine test_relax_mesa_star(ntests,npass,profile,label,star,ieos_list,maxits_in,tol_relax)
 use io,        only:id,master,iverbose,warning
 use dim,       only:do_radiation
 use datafiles, only:find_phantom_datafile
 use part,      only:init_part,npart,npartoftype,xyzh,vxyzu,eos_vars,rad,massoftype,hfact,&
                     xyzmh_ptmass,vxyz_ptmass,nptmass,rho,iradxi,itemp
 use mpidomain, only:i_belong
 use options,   only:ieos
 use physcon,   only:solarr,solarm
 use eos,       only:init_eos,gamma,X_in,Z_in,eos_works_with_radiation
 use setstar,   only:star_t,set_star,imesa,ierr_radiation_conflict
 use units,     only:set_units
 use relaxstar, only:maxits
 use checksetup,  only:check_setup
 use testutils,   only:checkvalbuf,checkvalbuf_end
 use table_utils, only:yinterp
 use readwrite_mesa,  only:read_mesa
 use radiation_utils, only:Trad_from_radxi
 integer,          intent(inout) :: ntests,npass
 character(len=*), intent(in)    :: profile,label
 type(star_t),     intent(inout) :: star
 integer,          intent(in)    :: ieos_list(:),maxits_in
 real,             intent(in)    :: tol_relax
 real, parameter :: tolprof = 0.05
 character(len=500) :: filepath
 real :: rhozero,rmserr,ekin,errmax(2),Mstar,rhoj,rhoj_mesa,rhomax,rj,Tgas,Trad
 integer(kind=8) :: ntot
 integer :: ierr,nfail(2),ncheck(2),i,j,nerror,nwarn,iunit,expected_error
 real, allocatable :: r(:),den(:),pres(:),temp(:),en(:),mtab(:),Xfrac(:),Yfrac(:),mu(:)

 filepath = find_phantom_datafile(profile,'star_data_files')
 open(newunit=iunit,file=filepath,status="old",iostat=ierr)
 if (ierr /= 0) then
    call warning('test_setstar',trim(profile)//' not found, skipping '//trim(label)//' test')
    return
 else
    close(unit=iunit)
 endif

 iverbose = 0
 call set_units(dist=solarr,mass=solarm,G=1.d0)
 gamma = 5./3.
 maxits = maxits_in
 star%np            = 10000
 star%input_profile = trim(filepath)
 star%iprofile      = imesa

 nfail = 0; ncheck = 0; errmax = 0.
 call read_mesa(filepath,den,r,pres,mtab,en,temp,X_in,Z_in,Xfrac,Yfrac,mu,Mstar,ierr)

 do i=1,size(ieos_list)
    call init_part()
    ieos = ieos_list(i)
    if (id==master) write(*,"(/,a,i2/)") '--> Testing '//trim(label)//' with ieos = ',ieos
    call init_eos(ieos,ierr)
    if (ierr /= 0) then  ! e.g. eos tables not available
       call warning('test_setstar','could not initialise eos, skipping '//trim(label)//' test',var='ieos',ival=ieos)
       cycle
    endif

    rmserr = 0.
    call set_star(id,master,star,xyzh,vxyzu,eos_vars,rad,&
               npart,npartoftype,massoftype,hfact,&
               xyzmh_ptmass,vxyz_ptmass,nptmass,ieos,gamma,X_in,Z_in,&
               relax=.true.,use_var_comp=.false.,write_rho_to_file=.false.,&
               rhozero=rhozero,npart_total=ntot,mask=i_belong,ierr=ierr,&
               write_files=.false.,density_error=rmserr,energy_error=ekin)

    if (do_radiation .and. (.not. eos_works_with_radiation(ieos))) then
       expected_error = ierr_radiation_conflict
    else
       expected_error = 0
    endif
    call checkval(ierr,expected_error,0,nfail(1),'set_star runs with expected ierr')
    call update_test_scores(ntests,nfail,npass)
    if (ierr == ierr_radiation_conflict) cycle  ! skip the rest of the checks if we get a radiation conflict error

    call check_setup(nerror,nwarn,restart=.false.)
    call checkval(nerror+nwarn,0,0,nfail(1),'no errors or warnings')
    call update_test_scores(ntests,nfail,npass)

    call checkval(rmserr,0.0,tol_relax,nfail(1),'error in density profile')
    call update_test_scores(ntests,nfail,npass)

    call checkval(ekin,0.,5e-6,nfail(1),'ekin/epot < 1.e-7')
    call update_test_scores(ntests,nfail,npass)

    rmserr = 0.
    rhomax = 0.
    do j=1,npart
       rj = sqrt(dot_product(xyzh(1:3,j),xyzh(1:3,j)))
       rhoj = rho(j)
       rhoj_mesa = yinterp(den,r,rj)
       rmserr = rmserr + (rhoj - rhoj_mesa)**2
       rhomax = max(rhomax,rhoj_mesa)

       if (do_radiation) then
          Trad = Trad_from_radxi(rhoj, rad(iradxi,j))
          Tgas = eos_vars(itemp,j)
          call checkvalbuf(Trad/Tgas,1.,1e-15,'Trad/Tgas = 1 for radiative star',nfail(2),ncheck(2),errmax(2),use_rel_tol=.true.)
       endif
    enddo
    ! L2 error norm normalised by the maximum density, as in splash (a relative error
    ! per particle is dominated by the unresolved low density surface layers)
    rmserr = sqrt(rmserr/npart)/rhomax
    call checkval(rmserr,0.,tolprof,nfail(1),'density matches MESA profile')
    call update_test_scores(ntests,nfail,npass)

    if (do_radiation) then
       call checkvalbuf_end('Trad/Tgas ~ 1 for radiative star',ncheck(2),nfail(2),errmax(2),1.e-15)
       call update_test_scores(ntests,nfail,npass)
    endif
 enddo

end subroutine test_relax_mesa_star

end module testsetstar
