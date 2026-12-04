!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module nuclear_burning
!
! Nuclear burning: evolves the composition of each particle using a
! nuclear reaction network and returns the energy generation rate.
!
! The network has 8 species (h1, he3, he4, c12, n14, o16, ne20, mg24)
! for hydrogen and helium burning, see the nuclear_network module
!
! The burn is performed at fixed density and temperature over the timestep
! (operator splitting)
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters:
!   - inuclear : *nuclear burning (0=off, 1=H and He burning network)*
!
! :Dependencies: dim, eos, infile_utils, io, kernel, nuclear_network,
!   options, part, units
!
 use nuclear_network, only:nspecies,species_label,burn,get_enuc,temp_min_burn
 implicit none
 integer, public :: inuclear = 0

 public :: set_missing_species
 public :: init_nuclear,energ_nuclear,update_composition,can_burn
 public :: burn,get_enuc,get_composition_from_species,species_from_xyz,get_z_for_eos
 public :: write_options_nuclear,read_options_nuclear
 public :: nspecies,species_label

 private

contains
!-----------------------------------------------------------------------
!+
!  initialise nuclear burning: allocate memory for the composition and
!  set the species mass fractions on any particles where they were
!  not read from the dump file
!+
!-----------------------------------------------------------------------
subroutine init_nuclear(npart,ierr)
 use part,    only:xspecies,allocate_species
 use io,      only:warning,error,id,master
 use dim,     only:gr
 use options, only:use_var_comp
 integer, intent(in)  :: npart
 integer, intent(out) :: ierr
 integer :: nset

 ierr = 0
 if (inuclear <= 0) return
 if (gr) then
    call error('init_nuclear','nuclear burning is not implemented in general relativity')
    ierr = 2
    return
 endif

 call allocate_species(nspecies)
 if (size(xspecies,1) /= nspecies) then
    call error('init_nuclear','number of species in dump file does not match the nuclear network',&
               var='nspecies',ival=size(xspecies,1))
    ierr = 1
    return
 endif
 if (.not.use_var_comp .and. id==master) call warning('init_nuclear',&
    'composition is not stored on particles (use_var_comp=F): equation of state will not see the change in composition')
 call set_missing_species(1,npart,nset)
 if (nset > 0 .and. id==master) call warning('init_nuclear',&
    'species not found: composition set from X and Z w/solar mix of metals on n particles',ival=nset)

end subroutine init_nuclear

!-----------------------------------------------------------------------
!+
!  set the species mass fractions on particles i1 to i2 where they
!  have not been set (negative), from the hydrogen fraction and
!  metallicity. Used at the start of a calculation and for particles
!  injected during it
!+
!-----------------------------------------------------------------------
subroutine set_missing_species(i1,i2,nset)
 use part,    only:xspecies,eos_vars,iX,iZ
 use eos,     only:X_in,Z_in
 use options, only:use_var_comp
 integer, intent(in)  :: i1,i2
 integer, intent(out) :: nset
 integer :: i

 nset = 0
 if (inuclear <= 0 .or. .not.allocated(xspecies)) return
 do i=i1,i2
    if (any(xspecies(:,i) < 0.)) then
       nset = nset + 1
       if (use_var_comp) then
          call species_from_xyz(eos_vars(iX,i),eos_vars(iZ,i),xspecies(:,i))
       else
          call species_from_xyz(X_in,Z_in,xspecies(:,i))
       endif
    endif
 enddo

end subroutine set_missing_species

!-----------------------------------------------------------------------
!+
!  whether or not nuclear burning is allowed at a given position.
!  Burning is switched off inside the softening radius of sink particles,
!  since the gas there is not physical when a sink particle is used to
!  replace the core of a star (see set_softened_core)
!+
!-----------------------------------------------------------------------
pure logical function can_burn(xi,yi,zi,nptmass,xyzmh_ptmass)
 use part,   only:ihsoft
 use kernel, only:radkern2
 real,    intent(in) :: xi,yi,zi
 integer, intent(in) :: nptmass
 real,    intent(in) :: xyzmh_ptmass(:,:)
 integer :: j
 real    :: r2

 can_burn = .true.
 do j=1,nptmass
    if (xyzmh_ptmass(4,j) < 0.) cycle
    r2 = (xi - xyzmh_ptmass(1,j))**2 + (yi - xyzmh_ptmass(2,j))**2 + (zi - xyzmh_ptmass(3,j))**2
    if (r2 < radkern2*xyzmh_ptmass(ihsoft,j)**2) can_burn = .false.
 enddo

end function can_burn

!-----------------------------------------------------------------------
!+
!  rate of change of specific internal energy due to nuclear burning
!  input and output are in code units, except temperature in K
!+
!-----------------------------------------------------------------------
real function energ_nuclear(rhoi,tempi,xmass) result(dudt)
 use units, only:unit_density,unit_ergg,utime
 real, intent(in) :: rhoi,tempi,xmass(nspecies)

 dudt = 0.
 if (any(xmass < 0.)) return  ! species not set on this particle
 dudt = get_enuc(real(rhoi*unit_density),tempi,xmass)*real(utime/unit_ergg)

end function energ_nuclear

!-----------------------------------------------------------------------
!+
!  update the composition of a particle due to nuclear burning over
!  a time dt, at fixed density and temperature. The corresponding
!  energy release is added via energ_nuclear in the force routine.
!  input is in code units, except temperature in K
!+
!-----------------------------------------------------------------------
subroutine update_composition(rhoi,tempi,dt,xmass,X,Z)
 use units, only:unit_density,utime
 use io,    only:warning
 use eos,   only:ieos,eos_outputs_mu
 real, intent(in)    :: rhoi,tempi,dt
 real, intent(inout) :: xmass(nspecies)
 real, intent(out)   :: X,Z
 real    :: enuc,mu
 integer :: ierr

 if (tempi > temp_min_burn .and. all(xmass >= 0.)) then
    call burn(real(rhoi*unit_density),tempi,real(dt*utime),xmass,enuc,ierr)
    if (ierr /= 0) call warning('nuclear_burning',&
                        'burn did not complete in maximum number of sub-steps')
 endif
 call get_composition_from_species(xmass,X,Z,mu)
 Z = get_z_for_eos(X,Z,mu,eos_outputs_mu(ieos))

end subroutine update_composition

!-----------------------------------------------------------------------
!+
!  hydrogen and metal mass fractions and the mean molecular weight
!  of fully ionised gas for a given set of species mass fractions
!+
!-----------------------------------------------------------------------
pure subroutine get_composition_from_species(xmass,X,Z,mu)
 use nuclear_network, only:aion,zion,ih1,ihe3,ihe4
 real, intent(in)  :: xmass(nspecies)
 real, intent(out) :: X,Z,mu

 X  = xmass(ih1)
 Z  = max(1. - X - xmass(ihe3) - xmass(ihe4),0.)
 mu = 1./sum(xmass*(1. + zion)/aion)

end subroutine get_composition_from_species

!-----------------------------------------------------------------------
!+
!  metallicity to send to the equation of state. For equations of state
!  that compute the mean molecular weight from X and Z, the metals are
!  assumed to contribute half a particle per unit atomic mass. This is
!  not true for fully ionised C/O-rich gas, where the error in the
!  pressure at a given temperature can be more than 10 per cent. For
!  these we return the Z for which the mean molecular weight of fully
!  ionised gas, 1/mu = 2X + 3/4 Y + 1/2 Z, matches that of the species
!+
!-----------------------------------------------------------------------
pure real function get_z_for_eos(X,Z,mu,eos_outputs_mu) result(zeos)
 real,    intent(in) :: X,Z,mu
 logical, intent(in) :: eos_outputs_mu

 if (eos_outputs_mu) then
    zeos = min(max(4.*(1.25*X + 0.75 - 1./mu),0.),1. - X)
 else
    zeos = Z
 endif

end function get_z_for_eos

!-----------------------------------------------------------------------
!+
!  set species mass fractions when only X and Z are known, by
!  distributing the metals in solar proportions between c12, n14, o16,
!  ne20 and mg24 (Asplund et al. 2009)
!+
!-----------------------------------------------------------------------
pure subroutine species_from_xyz(X,Z,xmass)
 use nuclear_network, only:ih1,ihe4,ic12,in14,io16,ine20,img24
 real, intent(in)  :: X,Z
 real, intent(out) :: xmass(nspecies)
 real, parameter :: fc = 0.2365,fn = 0.0693,fo = 0.5733,fne = 0.1256,fmg = 0.0708
 real :: ftot

 ftot = fc + fn + fo + fne + fmg
 xmass = 0.
 xmass(ih1)   = X
 xmass(ihe4)  = max(1. - X - Z,0.)
 xmass(ic12)  = Z*fc/ftot
 xmass(in14)  = Z*fn/ftot
 xmass(io16)  = Z*fo/ftot
 xmass(ine20) = Z*fne/ftot
 xmass(img24) = Z*fmg/ftot

end subroutine species_from_xyz

!-----------------------------------------------------------------------
!+
!  writes input options to the input file
!+
!-----------------------------------------------------------------------
subroutine write_options_nuclear(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 call write_inopt(inuclear,'inuclear','nuclear burning (0=off, 1=H and He burning network)',iunit)

end subroutine write_options_nuclear

!-----------------------------------------------------------------------
!+
!  reads input options from the input file
!+
!-----------------------------------------------------------------------
subroutine read_options_nuclear(db,nerr)
 use infile_utils, only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

 call read_inopt(inuclear,'inuclear',db,errcount=nerr,min=0,max=1,default=0)

end subroutine read_options_nuclear

end module nuclear_burning
