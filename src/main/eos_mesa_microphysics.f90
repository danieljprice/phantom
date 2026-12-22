!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module mesa_microphysics
!
! None
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: datafiles, io
!
 use datafiles, only:find_phantom_datafile
 use io,        only:fatal

 implicit none
 public

!For mesa_microphysics
 integer            :: mesa_eos_nz=3, mesa_eos_nh=5   !Number of Z values in EOS tables, number of hydrogen values in EOS tables
 real               :: mesa_eos_z1=0.d0, mesa_eos_h1=0.d0, mesa_eos_dz=0.02d0, mesa_eos_dh=0.2d0 !lowest Z, lowest H, delta Z, delta H in EOS tables
 character(len=200) :: mesa_eos_dir="mesa_data",mesa_opacs_dir="mesa_dir",mesa_eos_prefix="eos_",mesa_opacs_suffix="" ! path to EOS tables, path to opacity tables, prefix for EOS table files, prefix for oapcity table files
 logical            :: mesa_eos_full_output=.false.,mesa_binary_data=.true.  ! EOS table format (if ASCII), EOS table format (ASCII=t,binary=f)

!Opacity
 integer                           :: mesa_opacs_nz,mesa_opacs_nx,mesa_opacs_nr,mesa_opacs_nt
 real                              :: mesa_opacs_dr,mesa_opacs_dt
 real, allocatable :: mesa_opacs_zs(:),mesa_opacs_xs(:), mesa_opacs_rs(:),mesa_opacs_ts(:)
 real, allocatable :: mesa_opacs_k(:,:),mesa_opacs_kd(:,:),mesa_opacs_kt(:,:)
 real, allocatable :: mesa_opacs_kxz(:,:,:,:) ! log opacity for all compositions (z,x,r,t)

!EOS
 integer                                 :: mesa_eos_ne, mesa_eos_nv, mesa_eos_nvar2
 real                                    :: mesa_eos_v1, mesa_eos_e1, mesa_eos_de, mesa_eos_dv
 real, allocatable :: mesa_eos_z(:), mesa_eos_h(:), mesa_eos_logEs(:), mesa_eos_logVs(:)
 integer, allocatable :: mesa_eos_data_exists(:,:)
 real, allocatable :: mesa_de_data(:,:,:)
 real, allocatable :: mesa_eos0(:,:,:,:)
 real, allocatable :: mesa_de_data0(:,:,:,:,:)

! EOS tables in entropy and density for GR
 integer            :: mesa_eos_gr_nz=3, mesa_eos_gr_nh=5   !Number of Z values in EOS tables, number of hydrogen values in EOS tables
 real               :: mesa_eos_gr_z1=0.d0, mesa_eos_gr_h1=0.d0, mesa_eos_gr_dz=0.02d0, mesa_eos_gr_dh=0.2d0 !lowest Z, lowest H, delta Z, delta H in EOS tables
 integer                                 :: mesa_eos_gr_ns, mesa_eos_gr_nrho, mesa_eos_gr_nvar2
 real                                    :: mesa_eos_gr_rho1, mesa_eos_gr_s1, mesa_eos_gr_ds, mesa_eos_gr_drho
 character(len=200) :: mesa_eos_gr_prefix="eos_gr_" ! prefix for EOS GR table files
 real, allocatable :: mesa_eos_gr_z(:), mesa_eos_gr_h(:),mesa_eos_gr_logSs(:), mesa_eos_gr_logrhos(:)
 integer, allocatable :: mesa_eos_gr_data_exists(:,:)
 real, allocatable :: mesa_gr_ds_data(:,:,:)
 real, allocatable :: mesa_eos_gr0(:,:,:,:)
 real, allocatable :: mesa_gr_ds_data0(:,:,:,:,:)

 public :: get_opacity_constants_mesa
 public :: read_opacity_mesa
 public :: get_kappa_mesa,get_kappa_mesa_xz
 public :: get_eos_constants_mesa
 public :: read_eos_mesa
 !public :: fasteossc_mesa
 !public :: sloweossc_mesa
 !public :: getgamma_mesa
 !public :: getgamma1_mesa
 !public :: getpressure_mesa
 public :: getvalue_mesa
 public :: read_eos_mesa_gr
 public :: getvalue_mesa_gr

 private :: eos_cubic_spline_mesa
 private :: cubic_spline_mesa

contains

! Get the constants to be used in the MESA opacities
subroutine get_opacity_constants_mesa
 character(len=500) :: opacs_file,filename
 integer            :: fnum,ierr

 ! Find the opacity table
 filename   = 'opacs'//trim(mesa_opacs_suffix)//'.bindata'
 opacs_file = find_phantom_datafile(filename,'eos/mesa_opac')

 ! Read the constants from the header of the opacity file
 open(newunit=fnum,file=trim(opacs_file),status='old',action='read',form='unformatted',iostat=ierr)
 if (ierr /= 0) call fatal('mesa_microphysics','data file not found: '//trim(opacs_file))
 read(fnum) mesa_opacs_nz,mesa_opacs_nx,mesa_opacs_nr,mesa_opacs_nt
 close(fnum)

 ! Allocate ALL the arrays!
 allocate(mesa_opacs_zs(mesa_opacs_nz),mesa_opacs_xs(mesa_opacs_nx),mesa_opacs_rs(mesa_opacs_nr),mesa_opacs_ts(mesa_opacs_nt))
 allocate(mesa_opacs_k(mesa_opacs_nr,mesa_opacs_nt),mesa_opacs_kd(mesa_opacs_nr,mesa_opacs_nt))
 allocate(mesa_opacs_kt(mesa_opacs_nr,mesa_opacs_nt))

 return

end subroutine get_opacity_constants_mesa

! Read opacity values for a single composition
subroutine read_opacity_mesa(x,z)
 real, intent(in) :: x,z
 real :: dz, dx
 real, allocatable :: kappas(:,:,:,:)
 character(len=500) :: opacs_file,filename
 integer :: zz, xx, k, i, ierr
 character(len=7) :: empty
 integer :: nz2,nx2
 integer :: fnum

 fnum=121

 empty='       '

 !Find the opacity table
 filename = trim(mesa_opacs_dir)//'opacs'//trim(mesa_opacs_suffix)//'.bindata'
! filename = trim(mesa_opacs_dir)//'/'//'opacs'//trim(mesa_opacs_suffix)//'.bindata'
 opacs_file = find_phantom_datafile(filename,'eos/mesa_opac')
 open(unit=fnum,file=trim(opacs_file),status='old',action='read',form='unformatted',iostat=ierr)
 if (ierr /= 0) call fatal('mesa_microphysics','data file not found: '//trim(opacs_file))
 read(fnum) mesa_opacs_nz,mesa_opacs_nx,mesa_opacs_nr,mesa_opacs_nt

 ! Read in the size of the table and the data
 ! zz and xx hold the Z and X values respectively
 ! i and k hold the values of r and temperature respectively

 allocate(kappas(mesa_opacs_nz,mesa_opacs_nx,mesa_opacs_nr,mesa_opacs_nt))

 read(fnum) (mesa_opacs_zs(zz),zz=1,mesa_opacs_nz)
 read(fnum) (mesa_opacs_xs(xx),xx=1,mesa_opacs_nx)
 read(fnum) (mesa_opacs_ts(k),k=1,mesa_opacs_nt)
 read(fnum) (mesa_opacs_rs(i),i=1,mesa_opacs_nr)
 do zz=1,mesa_opacs_nz
    do xx=1,mesa_opacs_nx
       do k=1,mesa_opacs_nt
          read(fnum) (kappas(zz,xx,i,k),i=1,mesa_opacs_nr)
       enddo
    enddo
 enddo
 close(fnum)

 ! Chooses the Z values from the available values which is greater than the input Z
 nz2=mesa_opacs_nz
 do zz=2,mesa_opacs_nz-1
    if (mesa_opacs_zs(zz) >= z) then
       nz2=zz
       exit
    endif
 enddo

 ! Finds fraction of input Z distance between two enclosing Z (sorry if confusing, just read the code)
 dz=(z-mesa_opacs_zs(nz2-1))/(mesa_opacs_zs(nz2)-mesa_opacs_zs(nz2-1))

 ! Same for X
 nx2=mesa_opacs_nx
 do xx=2,mesa_opacs_nx-1
    if (mesa_opacs_xs(xx) >= x) then
       nx2=xx
       exit
    endif
 enddo
 dx=(x-mesa_opacs_xs(nx2-1))/(mesa_opacs_xs(nx2)-mesa_opacs_xs(nx2-1))

 ! Interpolate kappas between X and Z values
 do k=1,mesa_opacs_nt
    do i=1,mesa_opacs_nr
       mesa_opacs_k(i,k) =      dz  *       dx  * kappas(nz2,nx2,i,k)   + &
                                dz  * (1.d0-dx) * kappas(nz2,nx2-1,i,k) + &
                          (1.d0-dz) *       dx  * kappas(nz2-1,nx2,i,k) + &
                          (1.d0-dz) * (1.d0-dx) * kappas(nz2-1,nx2-1,i,k)
    enddo
 enddo

 ! Calculate the partial derivative of kappa with respect to r
 do k=1,mesa_opacs_nt
    do i=2,mesa_opacs_nr-1
       mesa_opacs_kd(i,k) = (mesa_opacs_k(i+1,k) - mesa_opacs_k(i-1,k)) / &
                            (mesa_opacs_rs(i+1)  - mesa_opacs_rs(i-1))
    enddo

    mesa_opacs_kd(1,k) = mesa_opacs_kd(3,k) + (mesa_opacs_rs(1)   - mesa_opacs_rs(3))   * &
                                              (mesa_opacs_kd(2,k) - mesa_opacs_kd(3,k)) / &
                                              (mesa_opacs_rs(2)   - mesa_opacs_rs(3))

    mesa_opacs_kd(mesa_opacs_nr,k) =  mesa_opacs_kd(mesa_opacs_nr+1-3,k) + &
                                     (mesa_opacs_rs(mesa_opacs_nr+1-1)   - mesa_opacs_rs(mesa_opacs_nr+1-3))   * &
                                     (mesa_opacs_kd(mesa_opacs_nr+1-2,k) - mesa_opacs_kd(mesa_opacs_nr+1-3,k)) / &
                                     (mesa_opacs_rs(mesa_opacs_nr+1-2)   - mesa_opacs_rs(mesa_opacs_nr+1-3))

 enddo

 ! Calculate the partial derivative of kappa with respect to temperature
 do i=1,mesa_opacs_nr
    do k=2,mesa_opacs_nt-1
       mesa_opacs_kt(i,k)= (mesa_opacs_k(i,k+1) - mesa_opacs_k(i,k-1)) / &
                           (mesa_opacs_ts(k+1)  - mesa_opacs_ts(k-1)) - &
                            3.d0 * mesa_opacs_kd(i,k) ! I don't know why this part is here (or below)
    enddo

    mesa_opacs_kt(i,1) = mesa_opacs_kt(i,3) + (mesa_opacs_ts(1)   - mesa_opacs_ts(3))   * &
                                              (mesa_opacs_kt(i,2) - mesa_opacs_kt(i,3)) / &
                                              (mesa_opacs_ts(2)   - mesa_opacs_ts(3))   - &
                                               3.d0 * mesa_opacs_kd(i,1)

    mesa_opacs_kt(i,mesa_opacs_nt+1-1) =  mesa_opacs_kt(i,mesa_opacs_nt+1-3) + &
                                         (mesa_opacs_ts(mesa_opacs_nt+1-1)   - mesa_opacs_ts(mesa_opacs_nt+1-3))   * &
                                         (mesa_opacs_kt(i,mesa_opacs_nt+1-2) - mesa_opacs_kt(i,mesa_opacs_nt+1-3)) / &
                                         (mesa_opacs_ts(mesa_opacs_nt+1-2)   - mesa_opacs_ts(mesa_opacs_nt+1-3))   - &
                                          3.d0 * mesa_opacs_kd(i,mesa_opacs_nt+1-1)

 enddo

 ! Save some values for faster interpolation
 mesa_opacs_dr = mesa_opacs_rs(2) - mesa_opacs_rs(1)
 mesa_opacs_dt = mesa_opacs_ts(2) - mesa_opacs_ts(1)

 ! keep the full table to allow the opacity to be evaluated for any composition
 call move_alloc(kappas,mesa_opacs_kxz)

end subroutine read_opacity_mesa

!----------------------------------------------------------------
!+
!  index of the upper of the two table values enclosing a given
!  value, and the fractional distance between them. Values outside
!  the range of the table are set to the nearest value in the table
!+
!----------------------------------------------------------------
pure subroutine get_table_bracket(n,tab,val,i2,frac)
 integer, intent(in)  :: n
 real,    intent(in)  :: tab(n),val
 integer, intent(out) :: i2
 real,    intent(out) :: frac
 integer :: i

 i2 = n
 do i=2,n-1
    if (tab(i) >= val) then
       i2 = i
       exit
    endif
 enddo
 frac = (val - tab(i2-1))/(tab(i2) - tab(i2-1))
 frac = min(max(frac,0.),1.)

end subroutine get_table_bracket

!----------------------------------------------------------------
!+
!  Return value of kappa for a value of density and temperature
!  for a given hydrogen fraction and metallicity, rather than the
!  single composition used in get_kappa_mesa.
!  Assumes inputs are in cgs units
!+
!----------------------------------------------------------------
subroutine get_kappa_mesa_xz(rho,temp,x,z,kap)
 real, intent(in)  :: rho,temp,x,z
 real, intent(out) :: kap
 real    :: dnr,dnt,logt,logr,dr,dt,dx,dz,opac_k
 integer :: nr,nt,nx2,nz2

 kap = 0.
 if (.not.allocated(mesa_opacs_kxz)) return ! avoid seg fault, but kappa undefined

 logt = log10(temp)
 logr = log10(rho) + 18.d0 - 3.d0 * logt

 ! Get the r and T indices for looking up the table
 dnr = 1.d0 + ((logr - mesa_opacs_rs(1)) / mesa_opacs_dr)
 dnt = 1.d0 + ((logt - mesa_opacs_ts(1)) / mesa_opacs_dt)

 ! Allow extrapolation
 nr = min(max(int(dnr),1),mesa_opacs_nr-1)
 nt = min(max(int(dnt),1),mesa_opacs_nt-1)

 dr = (logr - mesa_opacs_rs(nr)) / mesa_opacs_dr
 dt = (logt - mesa_opacs_ts(nt)) / mesa_opacs_dt

 ! Enclosing compositions in the table
 call get_table_bracket(mesa_opacs_nz,mesa_opacs_zs,z,nz2,dz)
 call get_table_bracket(mesa_opacs_nx,mesa_opacs_xs,x,nx2,dx)

 opac_k =       dz  *       dx  * interp_rt(mesa_opacs_kxz(nz2,nx2,nr:nr+1,nt:nt+1),dr,dt)     + &
                dz  * (1.d0-dx) * interp_rt(mesa_opacs_kxz(nz2,nx2-1,nr:nr+1,nt:nt+1),dr,dt)   + &
          (1.d0-dz) *       dx  * interp_rt(mesa_opacs_kxz(nz2-1,nx2,nr:nr+1,nt:nt+1),dr,dt)   + &
          (1.d0-dz) * (1.d0-dx) * interp_rt(mesa_opacs_kxz(nz2-1,nx2-1,nr:nr+1,nt:nt+1),dr,dt)

 kap = 10.d0**opac_k

end subroutine get_kappa_mesa_xz

!----------------------------------------------------------------
!+
!  bilinear interpolation between four values in the table
!+
!----------------------------------------------------------------
pure real function interp_rt(tab,dr,dt)
 real, intent(in) :: tab(2,2),dr,dt

 interp_rt =       dr  * (dt * tab(2,2) + (1.d0-dt) * tab(2,1)) + &
             (1.d0-dr) * (dt * tab(1,2) + (1.d0-dt) * tab(1,1))

end function interp_rt

! Return value of kappa for a value of density and temperature. Assumes inputs are in cgs units
subroutine get_kappa_mesa(rho,temp,kap,kapt,kapr)
 real, intent(in)  :: rho,temp
 real, intent(out) :: kap,kapt,kapr
 real :: opac_k,opac_kd,opac_kt
 real :: dnr, dnt
 integer :: nr,nt
 real :: logrho,logt,logr,dr,dt

 logrho = log10(rho)
 logt   = log10(temp)
 logr   = logrho + 18.d0 - 3.d0 * logt

 if (.not.allocated(mesa_opacs_rs)) return ! avoid seg fault, but kappa undefined

 ! Get the r and T indices for looking up the table
 dnr = 1.d0 + ((logr - mesa_opacs_rs(1)) / mesa_opacs_dr)
 dnt = 1.d0 + ((logt - mesa_opacs_ts(1)) / mesa_opacs_dt)

 nr = int(dnr)
 nt = int(dnt)

 ! Allow extrapolation
 if (nr > (mesa_opacs_nr-1)) nr = mesa_opacs_nr-1
 if (nr < 1) nr = 1

 if (nt > (mesa_opacs_nt-1)) nt = mesa_opacs_nt-1
 if (nt < 1) nt = 1

 dr = (logr - mesa_opacs_rs(nr)) / mesa_opacs_dr
 dt = (logt - mesa_opacs_ts(nt)) / mesa_opacs_dt

 ! Interpolate kappa (and derivatives?)
 opac_k  =       dr  * (dt * mesa_opacs_k(nr+1,nt+1)  + (1.d0-dt) * mesa_opacs_k(nr+1,nt)) + &
           (1.d0-dr) * (dt * mesa_opacs_k(nr,nt+1)    + (1.d0-dt) * mesa_opacs_k(nr,nt))

 opac_kt =       dr  * (dt * mesa_opacs_kt(nr+1,nt+1) + (1.d0-dt) * mesa_opacs_kt(nr+1,nt)) + &
           (1.d0-dr) * (dt * mesa_opacs_kt(nr,nt+1)   + (1.d0-dt) * mesa_opacs_kt(nr,nt))

 opac_kd =       dr  * (dt * mesa_opacs_kd(nr+1,nt+1) + (1.d0-dt) * mesa_opacs_kd(nr+1,nt)) + &
           (1.d0-dr) * (dt * mesa_opacs_kd(nr,nt+1)   + (1.d0-dt) * mesa_opacs_kd(nr,nt))

 kap  = 10.d0**opac_k
 kapt = opac_kt * kap / temp
 kapr = opac_kd * kap / rho

 return

end subroutine get_kappa_mesa

real function get_1overmu_mesa(rho,u) result(rmu)
 real, intent(in) :: rho,u
 real, parameter :: Rg = 8.31446261815324d7             !Gas constant              erg/K/g
 real :: temp,pgas
 integer :: ierr

 call getvalue_mesa(rho,u,3,pgas,ierr) ! Get gas pressure
 call getvalue_mesa(rho,u,4,temp,ierr) ! Get gas pressure
 rmu = pgas / (rho*Rg*temp)

end function get_1overmu_mesa

! Get the constants to be used in the MESA EoS
subroutine get_eos_constants_mesa(ierr)
 integer, intent(out) :: ierr
 character(len=20)   :: zz, hh
 character(len=300)  :: filename
 character(len=8)    :: fmt1
 integer              :: fnum, i

 ! Allocate the arrays to carry X and Z values.
 allocate(mesa_eos_z(mesa_eos_nz), mesa_eos_h(mesa_eos_nh))

 ! Assigning the X and Z values of the EoS tables to be read in (based on parameters at the beginning of the file.
 mesa_eos_z(1)=mesa_eos_z1
 mesa_eos_h(1)=mesa_eos_h1

 do i=2,mesa_eos_nz
    mesa_eos_z(i)=mesa_eos_z(i-1)+mesa_eos_dz
 enddo

 do i=2,mesa_eos_nh
    mesa_eos_h(i)=mesa_eos_h(i-1)+mesa_eos_dh
 enddo

 fmt1 = '(F4.2)' !

 fnum=122

 ! Convert first X and Z to string
 write (zz,fmt1) mesa_eos_z1
 write (hh,fmt1) mesa_eos_h1

 ! Find the first EoS tables
 filename = trim(mesa_eos_prefix)//'z'//trim(zz)//'x'//trim(hh)//'.bindata'
 filename = find_phantom_datafile(filename,'eos/mesa')

 ! Read constants from the header of first EoS tables
 open(unit=fnum,file=trim(filename),status='old',action='read',form='unformatted',iostat=ierr)
 if (ierr /= 0) return
 read(fnum) mesa_eos_ne, mesa_eos_nv, mesa_eos_nvar2
 close(fnum)

 ! Allocate ALL the arrays!
 allocate(mesa_eos_logEs(mesa_eos_ne), mesa_eos_logVs(mesa_eos_nv))
 allocate(mesa_eos_data_exists(mesa_eos_nz,mesa_eos_nh))
 allocate(mesa_de_data(mesa_eos_ne,mesa_eos_nv,mesa_eos_nvar2))
 allocate(mesa_eos0(mesa_eos_nz,mesa_eos_nh,mesa_eos_ne,mesa_eos_nv))
 allocate(mesa_de_data0(mesa_eos_nz,mesa_eos_nh,mesa_eos_ne,mesa_eos_nv,mesa_eos_nvar2))

 return

end subroutine get_eos_constants_mesa

! Get the constants to be used in the MESA EoS for GR
subroutine get_eos_constants_mesa_gr(ierr)
 integer, intent(out) :: ierr
 character(len=20)   :: zz, hh
 character(len=300)  :: filename
 character(len=8)    :: fmt1
 integer              :: fnum, i

 ! Allocate the arrays to carry X and Z values.
 allocate(mesa_eos_gr_z(mesa_eos_gr_nz), mesa_eos_gr_h(mesa_eos_gr_nh))

 ! Assigning the X and Z values of the EoS tables to be read in (based on parameters at the beginning of the file.
 mesa_eos_gr_z(1)=mesa_eos_gr_z1
 mesa_eos_gr_h(1)=mesa_eos_gr_h1

 do i=2,mesa_eos_gr_nz
    mesa_eos_gr_z(i)=mesa_eos_gr_z(i-1)+mesa_eos_gr_dz
 enddo

 do i=2,mesa_eos_gr_nh
    mesa_eos_gr_h(i)=mesa_eos_gr_h(i-1)+mesa_eos_gr_dh
 enddo

 fmt1 = '(F4.2)' !

 fnum=126

 ! Convert first X and Z to string
 write (zz,fmt1) mesa_eos_gr_z1
 write (hh,fmt1) mesa_eos_gr_h1

 ! Find the first EoS tables
 filename = trim(mesa_eos_gr_prefix)//'z'//trim(zz)//'x'//trim(hh)//'.bindata'
 filename = find_phantom_datafile(filename,'eos/mesa')

 ! Read constants from the header of first EoS tables
 open(unit=fnum,file=trim(filename),status='old',action='read',form='unformatted',iostat=ierr)
! allocate GR tables
 if (ierr /= 0) return
 read(fnum) mesa_eos_gr_ns, mesa_eos_gr_nrho, mesa_eos_gr_nvar2
 close(fnum)

 allocate(mesa_eos_gr_logSs(mesa_eos_gr_ns), mesa_eos_gr_logrhos(mesa_eos_gr_nrho))
 allocate(mesa_eos_gr_data_exists(mesa_eos_gr_nz,mesa_eos_gr_nh))
 allocate(mesa_gr_ds_data(mesa_eos_gr_ns,mesa_eos_gr_nrho,mesa_eos_gr_nvar2))
 allocate(mesa_eos_gr0(mesa_eos_gr_nz,mesa_eos_gr_nh,mesa_eos_gr_ns,mesa_eos_gr_nrho))
 allocate(mesa_gr_ds_data0(mesa_eos_gr_nz,mesa_eos_gr_nh,mesa_eos_gr_ns,mesa_eos_gr_nrho,mesa_eos_gr_nvar2))

 return

end subroutine get_eos_constants_mesa_gr

! Read MESA EoS tables, and then construct a new array for the specific values of X and Z
subroutine read_eos_mesa(x,z,ierr)
 real,    intent(in)  :: x, z
 integer, intent(out) :: ierr
 real, parameter      :: arad=7.5657d-15
 integer              :: i,j,k,l,m
 character(len=300)  :: filename
 character(len=8)    :: fmt1
 character(len=20)   :: zz, hh
 integer              :: nz1,nz2,nx1,nx2
 real                 :: dz,dx
 integer              :: fnum

 fmt1 = '(F4.2)'

 fnum = 120
 ierr = 0

 ! following lines to prevent compiler warnings
 nx1 = 0
 nx2 = 0
 dx = 0.

 !Loop over files
 do i=1,mesa_eos_nz
    write (zz,fmt1) mesa_eos_z(i) ! Z value as string

    do j=1,mesa_eos_nh
       write (hh,fmt1) mesa_eos_h(j) ! X value as string

       ! Find the EoS tables
       filename = trim(mesa_eos_prefix)//'z'//trim(zz)//'x'//trim(hh)//'.bindata'
       filename = find_phantom_datafile(filename,'eos/mesa')
       ! Note that the data exists
       mesa_eos_data_exists(i,j)=1

       ! Read in the size of the tables and the data
       ! i and j hold the Z and X values respectively
       ! k, l and m hold the values of V, Eint and the data respectively

       open(unit=fnum,file=trim(filename),status='old',action='read',form='unformatted')
       read(fnum) mesa_eos_ne, mesa_eos_nv, mesa_eos_nvar2
       read(fnum)(mesa_eos_logVs(k),k=1,mesa_eos_nv)
       read(fnum)(mesa_eos_logEs(l),l=1,mesa_eos_ne)
       do k=1,mesa_eos_nv
          do l=1,mesa_eos_ne
             read(fnum) (mesa_de_data0(i,j,l,k,m),m=1,mesa_eos_nvar2)
          enddo
       enddo

       close(fnum)
    enddo
 enddo

 ! Chooses the Z values from the available values which is greater than the input Z
 nz2=mesa_eos_nz
 do i=2,mesa_eos_nz-1
    if (mesa_eos_z(i) >= z) then
       nz2=i
       exit
    endif
 enddo

 ! Chooses Z values below input Z, and then finds fraction of input Z distance between two enclosing Z (sorry if confusing, just read the code)
 nz1 = nz2 - 1
 dz=(z-mesa_eos_z(nz1))/(mesa_eos_z(nz2)-mesa_eos_z(nz1))

 ! Seems to do the same as above, except for X. I can't quite figure out the weird if statements.
 do j=2,mesa_eos_nh
    if (mesa_eos_h(j) > x.or.j==mesa_eos_nh) then
       nx2=j
       if (j==2.and.mesa_eos_data_exists(i,j-2)==0) then
          nx2=3
       elseif (j==mesa_eos_nh.and.mesa_eos_data_exists(i,mesa_eos_nh-1)==0) then
          nx2=mesa_eos_nh-1
       endif
       exit
    endif
 enddo
 nx1 = nx2 - 1
 dx = (x-mesa_eos_h(nx1))/(mesa_eos_h(nx2)-mesa_eos_h(nx1))

 ! Bilinear interpolation of values from the four tables (two values each of X and Z)
 do l=1,mesa_eos_ne
    do k=1,mesa_eos_nv
       do m=1,mesa_eos_nvar2
          mesa_de_data(l,k,m)=(1.d0-dx)*(1.d0-dz)*mesa_de_data0(nz1,nx1,l,k,m)+dz*(1.d0-dx)*mesa_de_data0(nz2,nx1,l,k,m) &
               +dx*(1.d0-dz)*mesa_de_data0(nz1,nx2,l,k,m)+dx*dz*mesa_de_data0(nz2,nx2,l,k,m)
       enddo
    enddo
 enddo

 ! Save some things to make the interpolation fast
 mesa_eos_dv=mesa_eos_logVs(2)-mesa_eos_logVs(1)
 mesa_eos_de=mesa_eos_logEs(2)-mesa_eos_logEs(1)
 mesa_eos_v1=mesa_eos_logVs(1)
 mesa_eos_e1=mesa_eos_logEs(1)

 !deallocate(mesa_eos0)
 !deallocate(mesa_de_data0)

 return

end subroutine read_eos_mesa

! same as above but for GR tables (entropy and density instead of internal energy and density)
subroutine read_eos_mesa_gr(x,z,ierr)
 real,    intent(in)  :: x, z
 integer, intent(out) :: ierr
 real, parameter      :: arad=7.5657d-15
 integer              :: i,j,k,l,m
 character(len=300)  :: filename
 character(len=8)    :: fmt1
 character(len=20)   :: zz, hh
 integer              :: nz1,nz2,nx1,nx2
 real                 :: dz,dx
 integer              :: fnum

 fmt1 = '(F4.2)'

 fnum = 126
 ierr = 0

 ! following lines to prevent compiler warnings
 nx1 = 0
 nx2 = 0
 dx = 0.

 !Loop over files
 do i=1,mesa_eos_gr_nz
    write (zz,fmt1) mesa_eos_gr_z(i) ! Z value as string

    do j=1,mesa_eos_gr_nh
       write (hh,fmt1) mesa_eos_gr_h(j) ! X value as string
       ! Find the EoS tables
       filename = trim(mesa_eos_gr_prefix)//'z'//trim(zz)//'x'//trim(hh)//'.bindata'
       filename = find_phantom_datafile(filename,'eos/mesa')

       ! Note that the data exists
       mesa_eos_gr_data_exists(i,j)=1

       ! Read in the size of the tables and the data
       ! i and j hold the Z and X values respectively
       ! k, l and m hold the values of V, Eint and the data respectively
       open(unit=fnum,file=trim(filename),status='old',action='read',form='unformatted')
       read(fnum) mesa_eos_gr_ns, mesa_eos_gr_nrho, mesa_eos_gr_nvar2
       read(fnum)(mesa_eos_gr_logrhos(k),k=1,mesa_eos_gr_nrho)
       read(fnum)(mesa_eos_gr_logss(l),l=1,mesa_eos_gr_ns)
       do k=1,mesa_eos_gr_nrho
          do l=1,mesa_eos_gr_ns
             read(fnum) (mesa_gr_ds_data0(i,j,l,k,m),m=1,mesa_eos_gr_nvar2)
          enddo
       enddo

       close(fnum)
    enddo
 enddo

 ! Chooses the Z values from the available values which is greater than the input Z
 nz2=mesa_eos_gr_nz
 do i=2,mesa_eos_gr_nz-1
    if (mesa_eos_gr_z(i) >= z) then
       nz2=i
       exit
    endif
 enddo

 ! Chooses Z values below input Z, and then finds fraction of input Z distance between two enclosing Z (sorry if confusing, just read the code)
 nz1 = nz2 - 1
 dz=(z-mesa_eos_gr_z(nz1))/(mesa_eos_gr_z(nz2)-mesa_eos_gr_z(nz1))

 ! Seems to do the same as above, except for X. I can't quite figure out the weird if statements.
 do j=2,mesa_eos_gr_nh
    if (mesa_eos_gr_h(j) > x.or.j==mesa_eos_gr_nh) then
       nx2=j
       if (j==2.and.mesa_eos_gr_data_exists(i,j-2)==0) then
          nx2=3
       elseif (j==mesa_eos_gr_nh.and.mesa_eos_gr_data_exists(i,mesa_eos_gr_nh-1)==0) then
          nx2=mesa_eos_gr_nh-1
       endif
       exit
    endif
 enddo
 nx1 = nx2 - 1
 dx = (x-mesa_eos_gr_h(nx1))/(mesa_eos_gr_h(nx2)-mesa_eos_gr_h(nx1))

 ! Bilinear interpolation of values from the four tables (two values each of X and Z)
 do l=1,mesa_eos_gr_ns
    do k=1,mesa_eos_gr_nrho
       do m=1,mesa_eos_gr_nvar2
          mesa_gr_ds_data(l,k,m)=(1.d0-dx)*(1.d0-dz)*mesa_gr_ds_data0(nz1,nx1,l,k,m)+dz*(1.d0-dx)*mesa_gr_ds_data0(nz2,nx1,l,k,m) &
               +dx*(1.d0-dz)*mesa_gr_ds_data0(nz1,nx2,l,k,m)+dx*dz*mesa_gr_ds_data0(nz2,nx2,l,k,m)
       enddo
    enddo
 enddo

 ! Save some things to make the interpolation fast
 mesa_eos_gr_drho=mesa_eos_gr_logrhos(2)-mesa_eos_gr_logrhos(1)
 mesa_eos_gr_ds=mesa_eos_gr_logss(2)-mesa_eos_gr_logss(1)
 mesa_eos_gr_rho1=mesa_eos_gr_logrhos(1)
 mesa_eos_gr_s1=mesa_eos_gr_logss(1)

 !deallocate(mesa_eos_gr0)
 !deallocate(mesa_gr_ds_data0)

 return

end subroutine read_eos_mesa_gr

! Get value from the MESA tables given a specific value of density and internal energy
! The columns in the data are:
! 1. logRho        2. logP          3. logPgas       4. logT
! 5. dlnP/dlnrho|e 6. dlnP/dlne|rho 7. dlnT/dlnrho|e 8. dlnT/dlne|rho
! 9. logS         10. dlnT/dlnP|S  11. Gamma1       12. gamma
! Note: ivout=1,2,3,4 returns the unlogged quantity

pure subroutine getvalue_mesa(rho,eint,ivout,vout,ierr)
 real,    intent(in)  :: rho, eint
 real,    intent(out) :: vout
 integer, intent(in)  :: ivout
 integer, intent(out), optional :: ierr
 real :: loge, logv, de, dv
 integer :: ne, nv
 real :: dx
 integer :: nx

 ! logRho = logV + 0.7*logE - 20

 loge = log10(eint)
 logv = 20.d0 + log10(rho) - 0.7d0 * loge

 ! Get the Eint and V indices for looking up the tables
 ne = 1 + int((loge - mesa_eos_e1) / mesa_eos_de)
 nv = 1 + int((logv - mesa_eos_v1) / mesa_eos_dv)

 ! Allow extrapolation
 if (ne < 1) ne=1
 if (ne > mesa_eos_ne-1) ne=mesa_eos_ne-1
 if (nv < 1) nv=1
 if (nv > mesa_eos_nv-1) nv=mesa_eos_nv-1

 de = (loge - mesa_eos_logEs(ne)) / mesa_eos_de
 dv = (logv - mesa_eos_logVs(nv)) / mesa_eos_dv

 ! If the given Eint and V fall within the limits of the table, then use cubic spline interpolation to find value
 ! Else use linear extrapolation beyond the limits of the table
 if (ne > 1 .and. nv > 1 .and. ne < mesa_eos_ne-1 .and. nv < mesa_eos_nv-1) then
    call eos_cubic_spline_mesa(ne,nv,loge,logv,ivout,vout,nx,dx)
    if (ivout < 5 .or. ivout == 9) vout=10.d0**vout ! this is applied only for the first four columns of the data which are stored in log10 form.
    if (present(ierr)) ierr = 0
 else
    vout = (1.d0-de) * (1.d0-dv) * mesa_de_data(ne,nv,ivout) + &
            de      * (1.d0-dv) * mesa_de_data(ne+1,nv,ivout) + &
      (1.d0-de)     *       dv  * mesa_de_data(ne,nv+1,ivout) + &
            de      *       dv  * mesa_de_data(ne+1,nv+1,ivout)

    if (ivout <= 4 .or. ivout == 9) vout = 10.d0**vout
    if (present(ierr)) ierr = 1  ! warn if extrapolating
 endif

 return

end subroutine getvalue_mesa

! Get value from the MESA tables for GR given a specific value of density and entropy
! The columns in the data are:
! 1. logP          2. logu       3. logT         4. Gamma1
! Note: ivout=1,2,3,4 returns the unlogged quantity
! inputted s should be the specific entropy S in cgs units (erg/g/K), as tabulated (in log10) in the MESA tables
pure subroutine getvalue_mesa_gr(rho,s,ivout,vout,ierr)
 real,    intent(in)  :: rho, s
 real,    intent(out) :: vout
 integer, intent(in)  :: ivout
 integer, intent(out), optional :: ierr
 real :: logs, logrho, ds, drho
 integer :: ns, nrho
 real :: dx
 integer :: nx

 logs = log10(s)
 logrho = log10(rho)

 ! Get the s and rho indices for looking up the tables
 ns = 1 + int((logs - mesa_eos_gr_s1) / mesa_eos_gr_ds)
 nrho = 1 + int((logrho - mesa_eos_gr_rho1) / mesa_eos_gr_drho)

 ! Allow extrapolation
 if (ns < 1) ns=1
 if (ns > mesa_eos_gr_ns-1) ns=mesa_eos_gr_ns-1
 if (nrho < 1) nrho=1
 if (nrho > mesa_eos_gr_nrho-1) nrho=mesa_eos_gr_nrho-1

 ds = (logs - mesa_eos_gr_logSs(ns)) / mesa_eos_gr_ds
 drho = (logrho - mesa_eos_gr_logRhos(nrho)) / mesa_eos_gr_drho

 ! If the given S and Rho fall within the limits of the table, then use cubic spline interpolation to find value
 ! Else use linear extrapolation beyond the limits of the table
 if (ns > 1 .and. nrho > 1 .and. ns < mesa_eos_gr_ns-1 .and. nrho < mesa_eos_gr_nrho-1) then
    call eos_cubic_spline_mesa_gr(ns,nrho,logs,logrho,ivout,vout,nx,dx)
    if (ivout < 4) vout=10.d0**vout ! this is applied only for the first three columns of the data which are stored in log10 form.
    if (present(ierr)) ierr = 0
 else
    vout = (1.d0-ds) * (1.d0-drho) * mesa_gr_ds_data(ns,nrho,ivout)   + &
                 ds  * (1.d0-drho) * mesa_gr_ds_data(ns+1,nrho,ivout) + &
           (1.d0-ds) *       drho  * mesa_gr_ds_data(ns,nrho+1,ivout) + &
                 ds  *       drho  * mesa_gr_ds_data(ns+1,nrho+1,ivout)
    if (ivout <= 3) vout = 10.d0**vout
    if (present(ierr)) ierr = 1  ! warn if extrapolating
 endif

 return

end subroutine getvalue_mesa_gr

!only use if between e(2) < e < e(n_e-1) and v(2) < v < v(n_v-1)

pure subroutine  eos_cubic_spline_mesa(e1,v1,e,v,n_var,z,h1,dh)

! use mesa_eos_logEs, mesa_eos_logVs
 implicit none

 integer, intent(in) :: e1, v1, h1, n_var
 real,    intent(in) :: e, v, dh

 real, intent(out) :: z

 real :: x0,x1,x2,x3,y0,y1,y2,y3
 real :: as,bs,tt

 real :: yy(4)
 integer :: j

 x0=mesa_eos_logEs(e1-1)
 x1=mesa_eos_logEs(e1+0)
 x2=mesa_eos_logEs(e1+1)
 x3=mesa_eos_logEs(e1+2)

 tt=(e-x1)/mesa_eos_de

 do j=1,4

    y0 = mesa_de_data(e1-1,v1+j-2,n_var)
    y1 = mesa_de_data(e1+0,v1+j-2,n_var)
    y2 = mesa_de_data(e1+1,v1+j-2,n_var)
    y3 = mesa_de_data(e1+2,v1+j-2,n_var)

    call cubic_spline_mesa(x0,x1,x2,x3,y0,y1,y2,y3,as,bs)
    yy(j)=(1.d0-tt)*y1+tt*y2+tt*(1.d0-tt)*(as*(1.d0-tt)+bs*tt)

 enddo

 x0=mesa_eos_logVs(v1-1)
 x1=mesa_eos_logVs(v1+0)
 x2=mesa_eos_logVs(v1+1)
 x3=mesa_eos_logVs(v1+2)

 y0=yy(1)
 y1=yy(2)
 y2=yy(3)
 y3=yy(4)

 tt=(v-x1)/mesa_eos_dv

 call cubic_spline_mesa(x0,x1,x2,x3,y0,y1,y2,y3,as,bs)
 z=(1.d0-tt)*y1+tt*y2+tt*(1.d0-tt)*(as*(1.d0-tt)+bs*tt)

 return

end subroutine eos_cubic_spline_mesa

!Spline for GR: since eos_cubic_spline_mesa has the original tables embedded in it, I have to make a new one for the GR tables.
! It's basically the same as above but with different variables and using mesa_gr_ds_data instead of mesa_de_data
! only use if between s(2) < s < s(n_s-1) and rho(2) < rho < rho(n_rho-1)

pure subroutine  eos_cubic_spline_mesa_gr(s1,rho1,s,rho,n_var,z,h1,dh)

! use mesa_eos_gr_logss, mesa_eos_gr_logrhos
 implicit none

 integer, intent(in) :: s1, rho1, h1, n_var
 real,    intent(in) :: s, rho, dh

 real, intent(out) :: z

 real :: x0,x1,x2,x3,y0,y1,y2,y3
 real :: as,bs,tt

 real :: yy(4)
 integer :: j

 x0=mesa_eos_gr_logss(s1-1)
 x1=mesa_eos_gr_logss(s1+0)
 x2=mesa_eos_gr_logss(s1+1)
 x3=mesa_eos_gr_logss(s1+2)

 tt=(s-x1)/mesa_eos_gr_ds

 do j=1,4

    y0 = mesa_gr_ds_data(s1-1,rho1+j-2,n_var)
    y1 = mesa_gr_ds_data(s1+0,rho1+j-2,n_var)
    y2 = mesa_gr_ds_data(s1+1,rho1+j-2,n_var)
    y3 = mesa_gr_ds_data(s1+2,rho1+j-2,n_var)

    call cubic_spline_mesa(x0,x1,x2,x3,y0,y1,y2,y3,as,bs)
    yy(j)=(1.d0-tt)*y1+tt*y2+tt*(1.d0-tt)*(as*(1.d0-tt)+bs*tt)

 enddo

 x0=mesa_eos_gr_logrhos(rho1-1)
 x1=mesa_eos_gr_logrhos(rho1+0)
 x2=mesa_eos_gr_logrhos(rho1+1)
 x3=mesa_eos_gr_logrhos(rho1+2)

 y0=yy(1)
 y1=yy(2)
 y2=yy(3)
 y3=yy(4)

 tt=(rho-x1)/mesa_eos_gr_drho

 call cubic_spline_mesa(x0,x1,x2,x3,y0,y1,y2,y3,as,bs)
 z=(1.d0-tt)*y1+tt*y2+tt*(1.d0-tt)*(as*(1.d0-tt)+bs*tt)

 return

end subroutine eos_cubic_spline_mesa_gr

pure subroutine cubic_spline_mesa(x0,x1,x2,x3,y0,y1,y2,y3,as,bs)

 implicit none

 real, intent(in)  :: x0,x1,x2,x3,y0,y1,y2,y3
 real, intent(out) :: as,bs
 real :: k1,k2  !k1 and k2 are derivatives

 k2=(y3-y1)/(x3-x1)
 k1=(y2-y0)/(x2-x0)

 as=k1*(x2-x1)-(y2-y1)
 bs=-k2*(x2-x1)+(y2-y1)

end subroutine cubic_spline_mesa

subroutine deallocate_arrays_mesa

 if (allocated(mesa_opacs_zs)) deallocate(mesa_opacs_zs)
 if (allocated(mesa_opacs_xs)) deallocate(mesa_opacs_xs)
 if (allocated(mesa_opacs_rs)) deallocate(mesa_opacs_rs)
 if (allocated(mesa_opacs_ts)) deallocate(mesa_opacs_ts)

 if (allocated(mesa_opacs_k)) deallocate(mesa_opacs_k)
 if (allocated(mesa_opacs_kxz)) deallocate(mesa_opacs_kxz)
 if (allocated(mesa_opacs_kd)) deallocate(mesa_opacs_kd)
 if (allocated(mesa_opacs_kt)) deallocate(mesa_opacs_kt)

 if (allocated(mesa_eos_z)) deallocate(mesa_eos_z)
 if (allocated(mesa_eos_h)) deallocate(mesa_eos_h)
 if (allocated(mesa_eos_logEs)) deallocate(mesa_eos_logEs)
 if (allocated(mesa_eos_logVs)) deallocate(mesa_eos_logVs)
 if (allocated(mesa_eos_data_exists)) deallocate(mesa_eos_data_exists)

 if (allocated(mesa_eos0)) deallocate(mesa_eos0)
 if (allocated(mesa_de_data)) deallocate(mesa_de_data)
 if (allocated(mesa_de_data0)) deallocate(mesa_de_data0)
!eos gr
 if (allocated(mesa_eos_gr_z)) deallocate(mesa_eos_gr_z)
 if (allocated(mesa_eos_gr_h)) deallocate(mesa_eos_gr_h)
 if (allocated(mesa_eos_gr0)) deallocate(mesa_eos_gr0)
 if (allocated(mesa_eos_gr_logss)) deallocate(mesa_eos_gr_logss)
 if (allocated(mesa_eos_gr_logrhos)) deallocate(mesa_eos_gr_logrhos)
 if (allocated(mesa_eos_gr_data_exists)) deallocate(mesa_eos_gr_data_exists)
 if (allocated(mesa_gr_ds_data)) deallocate(mesa_gr_ds_data)
 if (allocated(mesa_gr_ds_data0)) deallocate(mesa_gr_ds_data0)

end subroutine deallocate_arrays_mesa

end module mesa_microphysics
