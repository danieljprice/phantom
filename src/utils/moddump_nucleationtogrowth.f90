!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module moddump
!
! Convert a dump from a dust nucleation calculation into initial
! conditions for a dust growth calculation (one-fluid, single grain
! population). The dust fraction and grain size of each particle are
! set from the moments of the nucleation model.
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: dim, dust, dust_formation, growth, io, options,
!   orbital_freq, part, physcon, units
!
 implicit none
 character(len=*), parameter, public :: moddump_flags = ''

 real, private :: amincgs = 1.e-8  ! minimum grain size in cm

contains

subroutine modify_dump(npart,npartoftype,massoftype,xyzh,vxyzu)
 use dim,            only:use_dustgrowth,isothermal,do_nucleation
 use part,           only:ndusttypes,ndustsmall,grainsize,graindens,dustfrac,dustprop,nucleation,&
                          filfac,probastick
 use options,        only:use_dustfrac
 use dust,           only:grainsizecgs,graindenscgs
 use dust_formation, only:set_abundances,mass_per_H
 use growth,         only:set_dustprop_from_nucleation,ifrag,iporosity,ivrelkin,gsizemincgs
 use orbital_freq,   only:iomega,iomega_wind,isink_omega
 use physcon,        only:rho_Cdust
 use units,          only:udist,unit_density
 use io,             only:fatal
 integer, intent(inout) :: npart
 integer, intent(inout) :: npartoftype(:)
 real,    intent(inout) :: massoftype(:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)

 if (.not.(do_nucleation .and. use_dustgrowth .and. .not.isothermal)) then
    call fatal('moddump','compile with DUSTGROWTH=yes DUST_NUCLEATION=yes ISOTHERMAL=no')
 endif

 !--growth options written to the .in file
 ifrag       = 1         ! fragmentation on
 iporosity   = 0         ! no porosity
 ivrelkin    = 0         ! no relative dust motions from one-fluid
 gsizemincgs = amincgs

 !--Stokes number from the wind crossing time of the stellar radius
 iomega      = iomega_wind
 isink_omega = 1

 !--single population of carbon grains, treated as a mixture
 use_dustfrac = .true.
 ndusttypes   = 1
 ndustsmall   = 1
 grainsizecgs = amincgs
 graindenscgs = rho_Cdust
 grainsize(1) = grainsizecgs/udist
 graindens(1) = graindenscgs/unit_density

 !--dust fraction and grain mass from the nucleation moments
 call set_abundances
 call set_dustprop_from_nucleation(npart,nucleation,mass_per_H,real(amincgs/udist),dustfrac,dustprop)
 filfac(1:npart)     = 0.
 probastick(1:npart) = 1.

end subroutine modify_dump

end module moddump
