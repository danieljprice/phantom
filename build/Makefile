#--------------------------------------------------------------------------!
# The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
# Copyright (c) 2007-2025 The Authors (see AUTHORS)                        !
# See LICENCE file for usage and distribution conditions                   !
# http://users.monash.edu.au/~dprice/phantom                               !
#--------------------------------------------------------------------------!
#+
#  The Phantom Makefile
#
#  DESCRIPTION:
#   This is the main Makefile for all of the code and utilities
#   Compiler settings are grouped under the SYSTEM variable while
#   compile-time settings for different problems are grouped under
#   the SETUP variable
#
#  OWNER: Daniel Price
#+
#--------------------------------------------------------------------------

.KEEP_STATE:

PHANTOM_VERSION_MAJOR=2026
PHANTOM_VERSION_MINOR=0
PHANTOM_VERSION_MICRO=1
VERSION=$(PHANTOM_VERSION_MAJOR).$(PHANTOM_VERSION_MINOR).$(PHANTOM_VERSION_MICRO)

KNOWN_SYSTEM=no
SHELL = /bin/bash
VPATH = "${RUNDIR}" ../src/main ../src/utils ../src/setup ../src/tests ../src/lib/NICIL/src
BINDIR= ../bin
UNAME=${shell uname}
UNAMEP=${shell uname -p}
#----------------------------------------------------------------
# Sensible defaults for phantom configuration
#----------------------------------------------------------------
CONFIG        = config.F90
SETUPFILE     = setup_unifdis.f90
MODFILE       = moddump_default.f90
ANALYSIS      = analysis_dtheader.f90
MULTIRUNFILE  = multirun.f90
LIVE_ANALYSIS = no
DEBUG         = no
#
# can comment out the following lines and instead set
# the parameters as environment variables
#
ifndef DOUBLEPRECISION
    DOUBLEPRECISION= yes
endif
ifndef EDITOR
    EDITOR= emacs
endif
ifndef OPENMP
    OPENMP= yes
endif
ifndef SPLASH_DIR
    SPLASH_DIR=${shell if [ -d $$HOME/splash ]; then echo $$HOME/splash; fi}
endif
#MPI= yes
#
# endian can be "BIG", "LITTLE" or anything else which has no effect
#
# ENDIAN= default
#
CC = gcc
CCFLAGS = -O5
LIBCXX = -lstdc++
#FPPFLAGS=
LDFLAGS=
LIBTOOL=ar rcs

#----------------------------------------------------------------
# here follows specific configuration options used
# for various types of simulations
#
# preprocessor options are as follows:
#
# -DPERIODIC            ! periodic boundaries
# -DIND_TIMESTEPS       ! individual particle timesteps
# -DDRIVING             ! use turbulence driving
# -DMHD                 ! magnetic fields
# -DNONIDEALMHD         ! non-ideal magnetic fields including ionisation; uses NICIL
# -DAPR                 ! live adaptive particle refinement

include Makefile_setups

ifndef SETUPFILE
    SETUPFILE= setup_unifdis.f90
endif

ifndef SRCNIMHD
    SRCNIMHD = nicil.F90 nicil_supplement.f90
endif

ifndef SRCDUST
    SRCDUST = dust.f90 growth.f90 porosity.f90
endif

ifdef COALA
    FPPFLAGS += -DCOALA
    VPATH+= ../src/lib/coala_fortran/src_coala ../src/lib/coala_fortran/src_coala/coag_term
    SRCDUST+= coala_precision.f90 coala_progress_bar.f90 coala_tension_module.f90 \
              coala_init_grid.f90 coala_polynomials_legendre.f90 coala_reconstruction_g.f90 \
              coala_GQ_legendre_nodes_weights.f90 coala_kernels.f90 \
              coala_functions_coag.f90 coagflux_functions_GQ.f90 coagintflux_functions_GQ.f90 \
              coala_generate_tabflux_tabintflux.f90 coala_generate_flux_intflux.f90 coala_limiter.f90 \
              coala_L2proj_GQ.f90 coala_solver_DG.f90 coala_compute_coag.f90 \
              coala_interface_coag.f90
endif
SRCDUST+= growth_coala.f90

ifdef SRCINJECT
    INJECT_PARTICLES=yes
else
    # no particle injection by default (winds from sink particles are part of the main code)
    SRCINJECT=set_binary.f90 inject_none.f90
endif

#---  live feedback from mcfost
ifeq ($(MCFOST), yes)
    ANALYSIS= analysis_mcfost.f90
    LIVE_ANALYSIS=yes
    ISOTHERMAL=no
    MCFOST=yes

    #--if PREFIX is set (e.g. to /usr/local) set all the flags needed for mcfost
    ifneq ("X$(PREFIX)", "X")
       MCFOST_LIBS = $(PREFIX)/lib
       MCFOST_LIB = $(PREFIX)/lib
       MCFOST_INCLUDE = $(PREFIX)/include
       ifeq ("X$(HDF5_DIR)","X")
           HDF5_DIR=$(PREFIX)
       endif
    else
    #--otherwise assume the source code is lying around somewhere
       MCFOST_LIBS = $(MCFOST_INSTALL)/lib/$(FC)
       HDF5_DIR	= $(MCFOST_LIBS)
       MCFOST_INCLUDE = $(MCFOST_INSTALL)/include
       ifeq ("X$(MCFOST_LIB)","X")
          MCFOST_LIB = $(MCFOST_DIR)/src
       endif
    endif
    ifeq ($(MCFOST_XGBOOST), yes)
        LXGBOOST= -lxgboost -ldmlc -lrabit
    else
        LXGBOOST=""
    endif

    FPPFLAGS+= -DMCFOST
    LDFLAGS+= -I$(MCFOST_INCLUDE) -I$(MCFOST_INCLUDE)/voro++ -I$(MCFOST_INCLUDE)/hdf5 -I$(MCFOST_INCLUDE)/$(FC) \
	-L$(MCFOST_LIB) -lmcfost -L$(MCFOST_LIBS) $(LIBCXX) -lcfitsio -lvoro++ -lsprng \
   -L$(HDF5_DIR) -lhdf5_fortran -lhdf5 -lz #$(LXGBOOST)
endif

include Makefile_systems

FFLAGS+=-fPIC
# Set some default files if not defined above
ifdef MAXPTMASS
    FPPFLAGS += -DMAXPTMASS=${MAXPTMASS}
endif
ifdef NCELLSMAX
    FPPFLAGS += -DNCELLSMAX=${NCELLSMAX}
endif
ifdef STACKSIZE
    FPPFLAGS += -DSTACKSIZE=${STACKSIZE}
endif


# Set other optional flags depending on settings

ifeq ($(DEBUG), yes)
    FFLAGS += ${DEBUGFLAG}
    FFLAGS := $(FFLAGS:-O3=-O0)
    FFLAGS := $(FFLAGS:-ipo= )
    CCFLAGS := $(CCFLAGS:-ipo= )
    FFLAGS := $(filter-out -flto%,$(FFLAGS))
    CCFLAGS := $(filter-out -flto%,$(CCFLAGS))
endif

ifeq ($(ENDIAN), BIG)
    FFLAGS += ${ENDIANFLAGBIG}
endif

ifeq ($(ENDIAN), LITTLE)
    FFLAGS += ${ENDIANFLAGLITTLE}
endif

ifeq ($(OPENMP), yes)
    FFLAGS += ${OMPFLAGS}
endif

ifeq ($(PERIODIC), yes)
    FPPFLAGS += -DPERIODIC
endif

ifeq ($(GRAVITY), yes)
    FPPFLAGS += -DGRAVITY
endif

ifeq ($(ISOTHERMAL), yes)
    FPPFLAGS += -DISOTHERMAL
endif

ifeq ($(MHD), yes)
    FPPFLAGS += -DMHD
endif

ifeq ($(GR), yes)
    FPPFLAGS += -DGR
endif

ifeq ($(DUST), yes)
    FPPFLAGS += -DDUST
    ifndef KERNEL
        KERNEL=quintic
    endif
endif

ifdef MAXDUSTSMALL
    FPPFLAGS += -DMAXDUSTSMALL=${MAXDUSTSMALL}
endif
ifdef MAXDUSTLARGE
    FPPFLAGS += -DMAXDUSTLARGE=${MAXDUSTLARGE}
endif

ifeq ($(DUSTGROWTH), yes)
    FPPFLAGS += -DDUSTGROWTH
endif

ifeq ($(NONIDEALMHD), yes)
    FPPFLAGS += -DNONIDEALMHD
endif

ifeq ($(CONST_AV), yes)
    FPPFLAGS += -DCONST_AV
endif

ifeq ($(CONST_ARTRES), yes)
    FPPFLAGS += -DCONST_ARTRES
endif

ifeq ($(IND_TIMESTEPS), yes)
    FPPFLAGS += -DIND_TIMESTEPS
endif


ifeq ($(RADIATION), yes)
    FPPFLAGS += -DRADIATION
endif

ifeq ($(SINK_RADIATION), yes)
    FPPFLAGS += -DSINK_RADIATION
endif

ifeq ($(DUST_NUCLEATION), yes)
    FPPFLAGS += -DDUST_NUCLEATION
endif

ifeq ($(DRIVING), yes)
    FPPFLAGS += -DDRIVING
endif

ifeq ($(SINKTREE), yes)
    FPPFLAGS += -DSINKTREE
endif

ifeq ($(KROME), yes)
    HDF5 := yes
    FPPFLAGS += -DKROME
    LDFLAGS  += -llapack
endif

SRCAPR=utils_apr.f90 relaxem.f90 apr_region.f90 get_apr_level.f90 apr.f90
ifeq ($(APR), yes)
    FPPFLAGS += -DAPR
    KERNEL=WendlandC2
endif

#
# kernel choice
#
ifndef SRCKERNEL
ifdef KERNEL
    SRCKERNEL= kernel_${KERNEL}.f90
else
    SRCKERNEL= kernel_cubic.f90
    KERNEL=cubic
endif
endif

#
# can turn particle injection off
# by setting INJECT_PARTICLES=no
# on command line. Otherwise on
# if injection module selected
#
ifeq ($(INJECT_PARTICLES), yes)
    FPPFLAGS += -DINJECT_PARTICLES
endif

# do double precision flag last (append only to FFLAGS)
ZZFFLAGS := ${FFLAGS}
ifeq ($(DOUBLEPRECISION), yes)
    FFLAGS += ${DBLFLAG}
endif

# COALA modules need FFLAGS without -fdefault-real-8
# Remove -fdefault-real-8 from FFLAGS for COALA compilation
FFLAGS_COALA := $(filter-out -fdefault-real-8,$(FFLAGS))

ifeq ($(ANALYSISONLY), yes)
    FPPFLAGS += -DANALYSIS
endif

ifeq ($(LIVE_ANALYSIS), yes)
    FPPFLAGS += -DLIVE_ANALYSIS
    SRCAN = $(ANALYSIS)
else
    SRCAN=
endif

#
# MPI flavour (mostly openmpi these days)
#
ifeq ($(MPI), yes)
    FC= mpif90 `mpif90 --showme:compile`
    CC= mpicc `mpicc --showme:compile`
    USEMPI=yes
endif

ifeq ($(MPI), openmpi)
    FC= openmpif90 `openmpif90 --showme:compile`
    LDFLAGS+= `openmpif90 --showme:link`
    USEMPI=yes
endif

ifeq ($(MPI), zen)
    FC= mpif90
    LDFLAGS+= -lwmpi -lmpiif
    USEMPI=yes
endif

ifeq ($(MPI), psxe)
    FC= mpiifort
    LDFLAGS+= `mpiifort--showme:link`
    USEMPI=yes
endif

ifeq ($(MPI), mpifort)
    FC= mpifort
    USEMPI=yes
endif

ifeq ($(MPI), mpiifort)
    FC= mpiifort
    USEMPI=yes
endif

ifeq ($(MPI), intel)
    FC= mpif90
    USEMPI=yes
endif

ifeq ($(MPI), cray)
    FC= ftn
    CC= cc
    USEMPI=yes
endif

ifeq ($(USEMPI), yes)
    ifeq (X$(MPIEXEC), X)
        RUNMPI=mpirun -np 2
    else
        RUNMPI=$(MPIEXEC)
    endif
    FPPFLAGS += -DMPI
else
    RUNMPI=
endif

#
# HDF5 libraries (if required)
#
# Requires two directories:
#   - include for Fortran .mod files
#   - lib for the shared library .so files
#
# Often both directories are under one root,
# e.g. HDF5_DIR= /usr/local/opt/hdf5
# In this case just set HDF5_DIR for your machine.
#
# However, sometimes these directories are separate,
# then you must set both HDF5INCLUDE and HDF5LIB.
#
ifeq ($(HDF5), yes)
ifeq (X$(HDF5_DIR), X)
    HDF5_DIR= /usr/local/opt/hdf5
endif
ifeq (X$(HDF5INCLUDE), X)
    HDF5INCLUDE= $(HDF5_DIR)/include
endif
ifeq (X$(HDF5LIB), X)
    HDF5LIB= $(HDF5_DIR)/lib
endif
    FFLAGS+= -I$(HDF5INCLUDE)
    CCFLAGS+= -I$(HDF5INCLUDE)
    LDFLAGS+= -L$(HDF5LIB) -Wl,-rpath,$(HDF5LIB) -lhdf5 -lhdf5_fortran
endif

IDFLAGS=$(FPPFLAGS)
ifeq ($(DEBUG), yes)
    IDFLAGS += -DDEBUG
endif
#
# select domain decomposition type
#
DOMAIN= mpi_domain.F90
OBJDIR=obj

# define the implicit rule to make a .o file from a .f90 file

.SUFFIXES:
.SUFFIXES: .o .f90 .F90 .c .f

%.o : %.f90
	$(FC) -c $(FFLAGS) $< -o $@

%.o : %.F90
	$(FC) -c $(FFLAGS) ${FPP_PREFIX} $(FPPFLAGS) $< -o $@

%.o : %.c
	$(CC) -c $(CCFLAGS) $< -o $@

%.o : %.f
	$(FC) -c $(FFLAGS) $< -o $@
#
# turbulent driving
#
SRCTURB=forcing.f90
#
# external forces
#
ifeq (X$(SRCPOTS), X)
SRCPOTS= extern_gr.f90 \
         extern_corotate.f90 \
         extern_binary.f90 \
         extern_spiral.f90 \
         extern_lensethirring.f90 \
         extern_gnewton.f90 \
         extern_prdrag.f90 \
         extern_Bfield.f90 \
         extern_densprofile.f90 \
         extern_staticsine.f90 \
         extern_gwinspiral.f90 \
         extern_geopot.f90 \
         externalforces.f90
endif
ifeq (X$(SRCPOT), X)
SRCPOT=${SRCPOTS}
endif
#
# metrics for GR
#
ifeq ($(GR),yes)
    SRCPOT=$(SRCPOTS:externalforces.f90=externalforces_gr.f90)
endif

ifdef METRIC
    SRCMETRIC= metric_${METRIC}.f90
else
    SRCMETRIC= metric_minkowski.f90
endif

SRCGR=inverse4x4.f90 metric_et_utils.f90 einsteintk_utils.f90 $(SRCMETRIC) metric_tools.f90 utils_gr.f90 interpolate3D.f90 tmunu2grid.f90
#
# chemistry and cooling
#
SRCCHEM= fs_data.f90 mol_data.f90 utils_spline.f90 \
         cooling_gammie_PL.f90 \
         cooling_gammie.f90 \
         cooling_koyamainutsuka.f90 \
         cooling_ism.f90 \
         cooling_molecular.f90 \
         cooling_radapprox.f90\
         cooling_functions.f90 \
         cooling_solver.f90 nuclear_network.f90 nuclear_burning.f90 \
         h2chem.f90 cooling.f90
#
# equations of state
#
SRCMESA= eos_mesa_microphysics.f90 eos_mesa.f90

SRCEOS = eos_tillotson.f90 eos_barotropic.f90 eos_stratified.f90 eos_piecewise.f90 ${SRCMESA} \
         eos_shen.f90 eos_helmholtz.f90 eos_idealplusrad.f90 \
         ionization.f90 eos_gasradrec.f90 eos_HIIR.f90 eos_stamatellos.f90 eos_zerotemp.f90 eos.f90

SRCRW_DUMPS= readwrite_dumps_common.f90 readwrite_dumps.f90


SOURCES= physcon.f90 ${CONFIG} ${SRCKERNEL} io.F90 units.f90 geometry.f90 \
         mpi_dens.F90 mpi_force.F90 mpi_utils.F90 dtype_kdtree.F90 utils_omp.f90 utils_cpuinfo.f90 \
         utils_infiles.f90 utils_allocate.f90 icosahedron.f90 cubicsolve.f90 quartic.f90 \
         utils_system.f90 utils_mathfunc.f90 part.F90 utils_omega.f90 ${DOMAIN} boundary.f90 boundary_dynamic.f90 utils_timing.f90 mpi_balance.F90 \
         setup_params.f90 dynamic_dtmax.f90 timestep.f90 utils_dumpfiles.f90 utils_indtimesteps.f90 \
         utils_sort.f90 utils_tables.f90 utils_linalg.f90 utils_gravwave.f90 \
         utils_sphNG.f90 utils_vectors.f90 utils_orbits.f90 utils_subgroup.f90 utils_datafiles.f90 datafiles.f90 \
         gitinfo.f90 random.f90 ${SRCEOS} ${SRCNIMHD} ${SRCGR} checkoptions.F90 io_control.f90 \
         viscosity.f90 damping.f90 shock_capturing.f90 mcfost_utils.f90 radiation_utils.f90 options.f90 \
         cons2primsolver.f90 cons2prim.f90 \
         centreofmass.f90 ${SRCPOT} checkconserved.f90 \
         utils_filenames.f90 utils_summary.F90 ${SRCCHEM} ${SRCDUST} \
         mpi_memory.f90 mpi_derivs.F90 mpi_tree.F90 mpi_sections.F90 kdtree.F90 mpi_kdtree.F90 neigh_kdtree.F90 utils_healpix.f90 utils_raytracer.f90 \
         partinject.f90 utils_inject.f90 dust_formation.f90 ptmass_radiation.f90 ptmass_heating.f90 ptmass_tree.f90 \
         utils_deriv.f90 utils_neighcompact.f90 utils_implicit.f90 mpi_radiation.F90 radiation_implicit.f90 ${SRCTURB} \
         grids_for_setup.f90\
         ${SRCINJECT_DEPS} wind_equations.f90 wind.F90 ptmass_wind.f90 \
         krome.F90 memory.f90 ${SRCRW_DUMPS} ${SRCINJECT} injection.f90 \
         H2regions.f90 subgroup.f90 \
         quitdump.f90 dens.F90 dem.f90 \
         ptmass.F90 force.F90 deriv.f90 ${SRCAPR} readwrite_infile.f90 energies.f90 sort_particles.f90 \
         utils_shuffleparticles.F90 evwrite.f90 substepping.F90 step_leapfrog.f90 writeheader.f90 ${SRCAN} \
         mf_write.f90 egg.f90 evolve_utils.F90 utils_pcg.f90 divb_projection.f90 evolve.f90 \
         checksetup.f90 initial.F90

# Needed as einsteintk_wrapper depends on initial
ifeq ($(GR),yes)
	SOURCES+=einsteintk_wrapper.f90
endif
OBJECTS1 = $(SOURCES:.f90=.o)
OBJECTS = $(OBJECTS1:.F90=.o)

ifeq ($(KROME), yes)
    .PHONY: all

    all: checksystem checkparams krome_setup krome phantom
    include MakeKrome
else
    .PHONY: phantom
endif

phantom: checksystem checkparams $(OBJECTS) phantom.o
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJECTS) phantom.o $(LDFLAGS)
ifeq ($(UNAME), Darwin)
	dsymutil $(BINDIR)/$@
endif


ifeq ($(KROME), yes)
	@echo ""
	@echo "=============== CHEMISTRY ==============="
	@echo ""
	@echo "krome coupling status = enabled"
	@echo ""
	@echo "========================================="
endif
	@sh ../scripts/phantom_version_gen.sh "$(IDFLAGS)"
	@echo ""
	@echo "The Phantom is here (in $(BINDIR)/phantom)"
	@echo ""

#----------------------------------------------------
# generic target for compiling ALL phantom utilities
# this is used in the nightly build checks
#
utils: phantomsetup phantomanalysis \
       multirun phantom_moddump \
       phantom2divv phantom2divb combinedustdumps \
       diffdumps showheader showarrays ev2mdot phantomevcompare acc2ang \
       phantom2sphNG phantom2gadget phantomsinks testbinary \
       sfutils splitpart \
       libphantom libphantom-amuse \
       phantom2struct phantom2pdf-amr # do these last to minimise recompilation

cleanutils: cleansetup cleananalysis \
            cleanmultirun cleantestbinary cleanmoddump \
            cleanphantom2divv cleanphantom2divb \
            cleandiffdumps cleanshowheader cleanshowarrays cleanev2mdot cleanphantomevcompare cleanacc2ang \
            cleanp2s cleanphantom2gadget cleanphantomsinks cleantestbinary \
            cleansfutils cleansplitpart \
            cleanlibphantom cleanlibphantom-amuse \
            cleanphantom2struct cleanphantom2pdf-amr

#--------------------------------------------------------------
# edit target opens current setup module in the default editor
#
edit: checksetup
	$(EDITOR) ../src/setup/$(SETUPFILE)

#----------------------------------------------------
# these are the sources for anything which uses the readwrite_dumps module
#
SRCDUMP= physcon.f90 ${CONFIG} ${SRCKERNEL} utils_omp.f90 io.F90 units.f90 mpi_dens.F90 mpi_force.F90 mpi_utils.F90 \
         utils_timing.f90 utils_infiles.f90 dtype_kdtree.f90 utils_allocate.f90 part.F90 \
         ${DOMAIN} boundary.f90 boundary_dynamic.f90 \
         utils_sort.f90 mpi_balance.F90 mpi_memory.f90 mpi_derivs.F90 mpi_tree.F90 mpi_sections.F90 kdtree.F90 mpi_kdtree.F90 \
         neigh_kdtree.F90 ptmass_tree.f90 utils_dumpfiles.f90 utils_vectors.f90 utils_mathfunc.f90 cubicsolve.f90 \
         utils_datafiles.f90 utils_filenames.f90 utils_system.f90 utils_tables.f90 datafiles.f90 gitinfo.f90 \
         centreofmass.f90 dynamic_dtmax.f90 \
         timestep.f90 ${SRCEOS} dust_formation.f90 \
         ${SRCGR} ${SRCPOT} \
         memory.f90 utils_sphNG.f90 \
         setup_params.f90 checkoptions.F90 io_control.f90 \
         viscosity.f90 damping.f90 shock_capturing.f90\
         mcfost_utils.f90 radiation_utils.f90 options.f90 \
         checkconserved.f90 prompting.f90 dust.f90 \
         ${SRCRW_DUMPS} \
         sort_particles.f90
OBJDUMP1= $(SRCDUMP:.f90=.o)
OBJDUMP= $(OBJDUMP1:.F90=.o)

#-------------------------------------------------------
# these are the sources for phantom libsetup
# must NOT contain .F90 files or pre-processing options
#
LIBSETUP=$(BINDIR)/libphantomsetup.a
SRCLIBSETUP=physcon.f90 geometry.f90 utils_sort.f90 random.f90 utils_tables.f90 utils_vectors.f90 stretchmap.f90 \
            utils_orbits.f90 set_binary.f90 \
            set_hierarchical_utils.f90 \
            set_unifdis.f90 set_sphere.f90 set_plummer.f90 set_shock.f90 \
            set_dust.f90 libsetup.f90
OBJLIBSETUP=${SRCLIBSETUP:.f90=.o}

libsetup: $(OBJLIBSETUP)
	@echo ""
	@echo "Phantom libsetup built"
	@echo ""
	$(LIBTOOL) $(LIBSETUP) $^

#----------------------------------------------------
# these are the sources for phantom setup utility
# (just the list of extra files not included in libphantom)
#
.PHONY: phantomsetup
phantomsetup: setup

# sources for setting up solar system bodies
SRCSETSOLAR= utils_ephemeris.f90 utils_mpc.f90 set_solarsystem.f90

SRCSETSTAR= prompting.f90 density_profiles.f90 readwrite_kepler.f90 readwrite_mesa.f90 readwrite_aton.f90 \
            set_cubic_core.f90 set_fixedentropycore.f90 set_softened_core.f90 \
            set_shape.f90 set_star_utils.f90 relax_star.f90 set_rubblepile.f90 set_star.f90 set_asteroid.f90 set_hierarchical.f90 set_orbit.f90

SRCSETUP= utils_omp.f90 setup_params.f90 \
          ${SRCSETSTAR} set_dust_options.f90 set_units.f90 \
          set_slab.f90 utils_filenames.f90 utils_tables.f90 \
          grids_for_setup.f90 set_disc.f90 \
          velfield_fromcubes.f90 utils_dft.f90 velfield_turb.f90 set_vfield.f90 set_Bfield.f90 \
          ${SETUPFILE}

OBJSETSTAR= $(SRCSETSTAR:.f90=.o)
OBJSETUP1= $(SRCSETUP:.f90=.o)
OBJSETUP= $(OBJSETUP1:.F90=.o) phantomsetup.o

setup: checksystem checkparams libsetup libphantom $(OBJSETUP)
	$(FC) $(FFLAGS) -o $(BINDIR)/phantomsetup  $(OBJSETUP) $(LIBSETUP) $(LIBPHANTOM) $(LDFLAGS) $(LIBS)
	@echo ""
	@echo "Phantom setup built"
	@echo ""

cleansetup:
	rm -f $(BINDIR)/phantomsetup

#
# sources for the splitpart and mergepart utilities
#
SRCSPLITPART=utils_indtimesteps.f90 utils_getneighbours.F90 utils_splitmerge.f90 splitpart.f90

#----------------------------------------------------
# phantom test suite
# 22/4/24: added setup_params to avoid weird build failure with ifort on Mac OS
SRCTESTS=utils_testsuite.f90 test_kernel.f90 \
         ${SRCAPR} test_apr.f90 test_dust.f90 test_growth.f90 test_coala.F90 \
         test_nonidealmhd.f90 directsum.f90 set_disc.f90 test_gravity.f90 \
         test_derivs.f90 test_cooling.f90 test_nuclear.f90 test_eos_stratified.f90 \
         test_eos_stam.f90 test_eos.f90 test_externf.f90 test_rwdump.f90 \
         test_step.F90 test_indtstep.f90 ${SRCSETSTAR} utils_filenames.f90 utils_tables.f90 \
         grids_for_setup.f90 test_setdisc.f90 test_setstar.f90 \
         test_hierarchical.f90 test_damping.f90 test_dem.f90 test_setshape.f90 test_wind.f90 test_iorig.f90 \
         test_neigh.f90 test_kdtree.F90 ${SRCSETSOLAR} test_orbits.f90 \
         utils_splitmerge.f90 test_part.f90 test_ptmass.f90 test_luminosity.f90\
         test_gnewton.f90 test_corotate.f90 test_gr.f90 test_geometry.f90 \
         test_mpi.f90 test_sedov.f90 test_poly.f90 test_linalg.f90 test_divb_projection.f90 \
         test_radiation.f90 test_units.f90 test_infile.f90 \
         utils_dft.f90 velfield_turb.f90 test_velfield_turb.f90 \
         testsuite.f90 setup_params.f90 phantomtest.f90

ifeq (X$(SRCTEST), X)
SRCTEST=${SRCTESTS}
endif
# replace a few test routines for the GR code
ifeq ($(GR),yes)
    SRCTEST = $(SRCTESTS:test_externf.f90=test_externf_gr.f90)
endif
OBJTEST1= $(SRCTEST:.f90=.o)
OBJTEST= $(OBJTEST1:.F90=.o)

.PHONY: phantomtest

phantomtest: checksystem checkparams libphantom libsetup $(OBJTEST)
	@echo ""
	@echo "Phantomtest: Getting your life back one test at a time"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/phantomtest $(OBJTEST) $(LDFLAGS) $(LIBS) $(LIBPHANTOM) $(LIBSETUP)
ifeq ($(UNAME), Darwin)
	dsymutil $(BINDIR)/$@
endif

cleantest:
	rm -f $(BINDIR)/phantomtest

#----------------------------------------------------
# update phantom version number
#
config.o: phantom-version.h

phantom-version.h:
	@echo "creating $@"
	@echo "#define PHANTOM_VERSION_MAJOR $(PHANTOM_VERSION_MAJOR)" > $@
	@echo "#define PHANTOM_VERSION_MINOR $(PHANTOM_VERSION_MINOR)" >> $@
	@echo "#define PHANTOM_VERSION_MICRO $(PHANTOM_VERSION_MICRO)" >> $@
	@echo "#define PHANTOM_VERSION_STRING \"$(VERSION)\"" >> $@

#----------------------------------------------------
# Probability Distribution Functions from fixed grid
# (produced via splash to grid)
# these are the sources for the grid2pdf utility
#
utils_outputhdf5.o: checkhdf5

write_grid_hdf5.o: checkhdf5

pdfs.o: checksplash $(SPLASH_DIR)/src/pdfs.f90
	$(FC) $(FFLAGS) -o $@ -c $(SPLASH_DIR)/src/pdfs.f90

# In case you need the old pdfs.f90 module located in phantom/src/utils/
# rather than the on located in splash. (e.g. analysis_MWpdf.f90 requires the
# phantom version)
phantom_pdfs.o: ../src/utils/pdfs.f90
	$(FC) $(FFLAGS) -o $@ -c $<

asciiutils.o: checksplash $(SPLASH_DIR)/src/asciiutils.f90
	$(FC) $(FFLAGS) -o $@ -c $(SPLASH_DIR)/src/asciiutils.f90

write_griddata.o: checksplash $(SPLASH_DIR)/src/write_griddata.F90
	$(FC) $(FFLAGS) -o $@ -c $(SPLASH_DIR)/src/write_griddata.F90

OBJG2PDF= config.o io.o utils_filenames.o asciiutils.o write_griddata.o \
          hdf5utils.o read_grid_hdf5.o write_grid_hdf5.o io_grid.o pdfs.o rhomach.o grid2pdf.o

.PHONY: grid2pdf
grid2pdf: checksys checkparams checkhdf5 $(OBJG2PDF)
	@echo "objects are $(OBJG2PDF)"
	$(FC) $(FFLAGS) -o $(BINDIR)/grid2pdf $(OBJG2PDF) $(LDFLAGS) -L$(HDF5_DIR)/lib -lhdf5
	@echo ""
	@echo "Grid2pdf: we are Possibly Dangerously Fanatical"
	@echo ""

cleang2p:
	rm -f $(BINDIR)/grid2pdf

#------------------------------------------------------
# Probability Distribution Functions via adaptive mesh
#
phantom2pdf: phantom2pdf-amr

.PHONY: phantom2pdf-amr
phantom2pdf-amr:
	${MAKE} phantomanalysis ANALYSIS="adaptivemesh.f90 interpolate3D_amr.F90 asciiutils.f90 pdfs.f90 analysis_pdfs.f90"\
        ANALYSISBIN=$@ ANALYSISONLY=yes

cleanphantom2pdf-amr:
	rm -f $(BINDIR)/phantom2struct

analysis_pdfs.o: interpolate3D_amr.o adaptivemesh.o
interpolate3D_amr.o: adaptivemesh.o

#----------------------------------------------------
# these are the sources for the phantom_moddump utility
#
ifndef MODDUMPBIN
MODDUMPBIN=phantommoddump
endif
OBJMOD1 = ${OBJSETSTAR} eos_stamatellos.o velfield_fromcubes.o set_vfield.o\
          set_disc.o set_Bfield.o utils_omp.o utils_moddump.o\
	  ${MODFILE:.f90=.o} phantom_moddump.o
OBJMOD = ${OBJMOD1:.F90=.o}

phantom_moddump: checksystem checkparams libphantom libsetup $(OBJMOD)
	@echo ""
	@echo "phantom_moddump: we are here to help you"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$(MODDUMPBIN) $(OBJMOD) $(LIBPHANTOM) $(LIBSETUP) $(LIBS) $(LDFLAGS)

moddump: phantom_moddump

cleanmoddump:
	rm -f $(BINDIR)/phantommoddump

# files from MCFOST used by phantommoddump
mess_up_SPH.o: checkmcfost constants.o $(MCFOST_DIR)/src/mess_up_SPH.f90
	$(FC) $(FFLAGS) -o $@ -c $(MCFOST_DIR)/src/mess_up_SPH.f90

constants.o: checkmcfost $(MCFOST_DIR)/src/constants.f90
	$(FC) $(FFLAGS) -o $@ -c $(MCFOST_DIR)/src/constants.f90

parameters.o: checkmcfost $(MCFOST_DIR)/src/parameters.f90
	$(FC) $(FFLAGS) -o $@ -c $(MCFOST_DIR)/src/parameters.f90

mcfost_env.o: checkmcfost $(MCFOST_DIR)/src/mcfost_env.f90
	$(FC) $(FFLAGS) -o $@ -c $(MCFOST_DIR)/src/mcfost_env.f90

# target to build all available moddumps, for testing purposes
.PHONY: allmoddumps
allmoddumps:
	@echo "Building all moddumps"
	@for file in $(wildcard ../src/utils/moddump_*.f90); do \
	   echo "Building $$file"; \
       modfile=$$(basename $$file); \
       case $$modfile in \
          moddump_splitpart.f90 | moddump_mergepart.f90) \
             modfile="$(SRCSPLITPART) $$modfile"; \
          ;; \
          moddump_messupSPH.f90) \
             modfile="mcfost_env.o parameters.o constants.o mess_up_SPH.o $$modfile"; \
             if [ $(NOWARN)=='yes' ]; then continue; fi; \
          ;; \
       esac; \
	   $(MAKE) moddump MODFILE="$$modfile" || exit 1; \
	done

# target cycling over all kernel modules, for testing purposes
.PHONY: allkernels
allkernels:
	@echo "Building all kernel modules"
	@# clean between kernels: without module dependencies, objects using the
	@# kernel module would otherwise keep the previous kernel's definitions
	@# (also clean at the end, so later targets do not link the last kernel)
	@for file in $(wildcard ../src/main/kernel_*.f90); do \
	   echo "Building $$file"; \
	   $(MAKE) clean && $(MAKE) SRCKERNEL="$$(basename $$file)" || exit 1; \
	done
	@$(MAKE) clean

#----------------------------------------------------
# these are the sources for the phantomanalysis utility
# 17/5/23: added setup_params and options to avoid
#          weird build failure with ifort on Mac OS
#
OBJAN1= ${ANALYSIS:.f90=.o}
OBJAN= ${OBJAN1:.F90=.o}
OBJA= leastsquares.o solvelinearsystem.o prompting.o \
      setup_params.o options.o utils_getneighbours.o utils_omp.o \
      utils_disc.o set_dust.o utils_orbits.o set_binary.o ${OBJAN} phantomanalysis.o

ifndef ANALYSISBIN
ANALYSISBIN=phantomanalysis
endif

.PHONY: phantomanalysis
phantomanalysis: checksystem checkparams libphantom $(OBJA)
	@echo ""
	@echo "phantomanalysis: we live to serve you"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$(ANALYSISBIN) $(OBJA) $(LIBPHANTOM) $(LDFLAGS) $(LIBS)

analysis: phantomanalysis

cleananalysis:
	rm -f $(BINDIR)/phantomanalysis

# target to build all available analysis modules, for testing purposes
allanalysis:
	@echo "Building all analysis modules"
	@for file in $(wildcard ../src/utils/analysis_*.f90); do \
	   echo "Building $$file"; \
       analysisfile=$$(basename $$file); \
       case $$analysisfile in \
          analysis_MWpdf.f90) \
             analysisfile="phantom_pdfs.f90 $$analysisfile"; \
          ;; \
          analysis_pdfs.f90) \
             analysisfile="adaptivemesh.f90 interpolate3D_amr.F90 asciiutils.f90 pdfs.f90 $$analysisfile"; \
          ;; \
          analysis_polytropes.f90) \
             analysisfile="density_profiles.f90 $$analysisfile"; \
          ;; \
          analysis_ptmass.f90) \
             analysisfile="$$analysisfile"; \
          ;; \
          analysis_raytracer.f90) \
             analysisfile="utils_raytracer_all.f90 utils_raytracer.f90 $$analysisfile"; \
          ;; \
          analysis_structurefn.f90) \
             analysisfile="utils_timing.f90 io_structurefn.f90 utils_sort.f90 random.f90 struct_part.f90 $$analysisfile"; \
          ;; \
          analysis_krome.F90|analysis_mcfost.f90) \
             continue; \
          ;; \
       esac; \
	   $(MAKE) analysis ANALYSIS="$$analysisfile" || exit 1; \
	done

#------------------------------------------------------
# compile phantom as a library so the core routines
# can be called by various utilities
# (phantomsetup, phantomtest etc.)
#
.PHONY: libphantom

LIBPHANTOM=$(BINDIR)/libphantom.a

libphantom.a: checksystem checkparams $(OBJECTS)
	$(LIBTOOL) $(LIBPHANTOM) $(OBJECTS)

libphantom.so: checksystem checkparams phantom $(OBJECTS)
	$(FC) -shared $(FFLAGS) $(FPPFLAGS) $(DBLFLAG) $(OBJECTS) $(LDFLAGS) -o $(BINDIR)/libphantom.so

libphantom: libphantom.a

cleanlibphantom:
	rm -f $(BINDIR)/libphantom.so $(LIBPHANTOM)

.PHONY: libphantom-amuse
# extra files used in libphantom that are not in OBJECTS
SRCLIBA=libphantom-amuse.f90
OBJLIBA=${SRCLIBA:.f90=.o}

LIBPHANTOMAMUSE=$(BINDIR)/libphantom-amuse.a

libphantom-amuse.a: checksystem checkparams $(OBJECTS) $(OBJLIBA)
	$(LIBTOOL) $(LIBPHANTOMAMUSE) $(OBJLIBA) $(OBJECTS)

libphantom-amuse.so: checksystem checkparams phantom ${OBJLIBA}
	$(FC) -shared $(FFLAGS) $(FPPFLAGS) $(DBLFLAG) ${OBJLIBA} ${OBJECTS} $(LDFLAGS) -o $(BINDIR)/libphantom-amuse.so

libphantom-amuse: libphantom-amuse.a

cleanlibphantomamuse:
	rm -f $(BINDIR)/libphantom-amuse.so $(LIBPHANTOMAMUSE)


.PHONY: pyanalysis
pyanalysis: libphantom.so

#------------------------------------------------------
# Various utilities for computing structure functions
# and manipulating the resulting output
#
.PHONY: phantom2struct
phantom2struct:
	${MAKE} phantomanalysis ANALYSIS="utils_timing.f90 io_structurefn.f90 utils_sort.f90 random.f90 struct_part.f90 analysis_structurefn.f90"\
        ANALYSISBIN=$@ ANALYSISONLY=yes

cleanphantom2struct:
	rm -f $(BINDIR)/phantom2struct

# conversion between structure function file formats
.PHONY: struct2struct
STRUCT2STRUCTOBJ= config.o io.o utils_filenames.o io_structurefn.o struct2struct.o
struct2struct: checksys checkparams ${STRUCT2STRUCTOBJ}
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ ${STRUCT2STRUCTOBJ}

cleanstruct2struct:
	rm -f $(BINDIR)/struct2struct

# structure function slope calculation
.PHONY: get_struct_slope get_struct_slope
GETSLOPESFOBJ= config.o io.o utils_filenames.o io_structurefn.o leastsquares.o get_struct_slope.o
get_slope_sf: get_struct_slope
get_struct_slope: checksys checkparams ${GETSLOPESFOBJ}
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ ${GETSLOPESFOBJ}

cleanget_struct_slope:
	rm -f $(BINDIR)/get_struct_slope

sfutils: structutils
structutils: struct2struct get_slope_sf

cleansfutils: cleanstructutils
cleanstructutils: cleanstruct2struct cleanget_struct_slope

#------------------------------------------------------
# particle splitting utility (this is a moddump compiled as a standalone utility)
#
.PHONY: splitpart
splitpart:
	${MAKE} moddump MODFILE="${SRCSPLITPART} moddump_splitpart.f90"\
        MODDUMPBIN=$@

cleansplitpart:
	rm -f $(BINDIR)/splitpart

#------------------------------------------------------
# particle merging utility (this is a moddump compiled as a standalone utility)
#
.PHONY: mergepart
mergepart:
	${MAKE} moddump MODFILE="${SRCSPLITPART} moddump_mergepart.f90"\
        MODDUMPBIN=$@

cleanmergepart:
	rm -f $(BINDIR)/mergepart

#----------------------------------------------------
# utility to calculate divv from a dump file
# compile using all phantom files
#
phantom2divv: checksys checkparams $(OBJECTS) phantom2divv.o
	@echo ""
	@echo "phantom2divv: divergence is beautiful"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJECTS) phantom2divv.o

cleanphantom2divv:
	rm -f $(BINDIR)/phantom2divv

#----------------------------------------------------
# utility to calculate divB & curlB from a dump file
# compile using all phantom files
#
phantom2divb: checksys checkparams $(OBJECTS) phantom2divb.o
	@echo ""
	@echo "phantom2divb: divergence should be eradicated"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJECTS) phantom2divb.o

cleanphantom2divb:
	rm -f $(BINDIR)/phantom2divb

#----------------------------------------------------
# these are the sources for the diffdumps utility
#
diffdumps: checksys checkparams $(OBJDUMP) utils_testsuite.o diffdumps.o
	@echo ""
	@echo "diffdumps: we welcome you"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJDUMP) utils_testsuite.o diffdumps.o $(LDFLAGS)

cleandiffdumps:
	rm -f $(BINDIR)/phantom2divb

#----------------------------------------------------
# these are the sources for the phantom2sphNG utility
#
phantom2sphNG: checksystem checkparams $(OBJDUMP) phantom2sphNG.o
	@echo ""
	@echo "phantom2sphNG: now why would you want to do that?"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJDUMP) phantom2sphNG.o

p2s: phantom2sphNG

cleanp2s:
	rm -f $(BINDIR)/phantom2sphNG

#----------------------------------------------------
# these are the sources for the phantom2sphNG utility
#
phantom2gadget: checksystem checkparams $(OBJDUMP) phantom2gadget.o
	@echo ""
	@echo "phantom2gadget: now why would you want to do that?"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJDUMP) phantom2gadget.o

p2g: phantom2gadget

cleanphantom2gadget:
	rm -f $(BINDIR)/phantom2gadget

#----------------------------------------------------
# these are the sources for the phantom2mcfost utility
#
.PHONY: phantom2mcfost
phantom2mcfost: checkmcfost
	${MAKE} phantomanalysis ANALYSIS="analysis_mcfost.f90"\
        ANALYSISBIN=$@ ANALYSISONLY=yes LDFLAGS="-L$(MCFOST_DIR)/src -lmcfost $(LIBCXX)"

analysis_mcfost.o: analysis_mcfost.f90
	$(FC) -c $(FFLAGS) -I$(MCFOST_INCLUDE) -I$(MCFOST_DIR)/src $< -o $@

analysis_mcfost.o: checkmcfost

cleanphantom2mcfost:
	rm -f $(BINDIR)/phantom2mcfost

#----------------------------------------------------
# these are the sources for the phantom2hdf5 utility
#
checkhdf5flags:
   ifneq ($(HDF5), yes)
	@echo "-----------------------------------------------------"
	@echo "Need to compile with HDF5=yes HDF5_DIR=/opt/homebrew"
	@echo "-----------------------------------------------------"
	${MAKE} err
   endif

.PHONY: phantom2hdf5
OBJPHANTOM2HDF5= utils_dumpfiles.o phantom2hdf5_utils.o phantom2hdf5.o
phantom2hdf5: checksys checkhdf5flags $(OBJPHANTOM2HDF5)
	@echo ""
	@echo "phantom2hdf5: have you heard of Sarracen?"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJPHANTOM2HDF5) $(LDFLAGS) $(HDF5LIBS)

p2h: phantom2hdf5

cleanphantom2hdf5:
	rm -f $(BINDIR)/phantom2hdf5

#----------------------------------------------------
# utility to rewrite .ev files using a common header
#
SRCEV=utils_infiles.f90 utils_evfiles.f90 prompting.f90 phantomevcompare.f90
OBJEVC1 = ${SRCEV:.f90=.o}
OBJEVC = ${OBJEVC1:.F90=.o}

.PHONY: phantomevcompare
phantomevcompare: $(OBJEVC)
	@echo ""
	@echo "phantomevcompare: let the graphing begin!"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJEVC)

cleanphantomevcompare:
	rm -f $(BINDIR)/phantomevcompare

#----------------------------------------------------
# utility to extract sink information from a master file
#
.PHONY: phantomsinks
phantomsinks: phantomextractsinks.o
	@echo ""
	@echo "phantomsinks: extracting sink information!"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ phantomextractsinks.o

cleanphantomsinks:
	rm -f $(BINDIR)/phantomextractsinks

#----------------------------------------------------
# these are the sources for the multirun utility
#
SRCMULT = prompting.f90 utils_omp.f90 ${MULTIRUNFILE}
OBJM1 = ${SRCMULT:.f90=.o}
OBJMULT = ${OBJM1:.F90=.o}

multirun: checksystem checkparams libphantom $(OBJMULT)
	@echo ""
	@echo "multirun: your hope is our desire"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJMULT) $(LIBPHANTOM) $(LDFLAGS)

cleanmultirun:
	rm -f $(BINDIR)/multirun

#----------------------------------------------------
# utility to plot orbits based on orbital elements (a,e,i,o,w,f)
#
SRCBIN = prompting.f90 utils_datafiles.f90 datafiles.f90 ${CONFIG} physcon.f90 io.F90 \
         utils_filenames.f90 mpi_utils.F90 utils_allocate.f90 dtype_kdtree.F90 utils_orbits.f90 \
         utils_infiles.f90 units.f90 set_binary.f90 set_hierarchical_utils.f90 set_hierarchical.f90 \
         set_orbit.f90 test_binary.f90 testbinary.f90
OBJBIN1 = ${SRCBIN:.f90=.o}
OBJBIN = ${OBJBIN1:.F90=.o}

.PHONY: testbinary

testbin: testbinary

testbinary: checksys checkparams $(OBJBIN)
	@echo ""
	@echo "test_binary: may your orbits orbit"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/testbinary $(OBJBIN)

cleantestbinary:
	rm -f $(BINDIR)/testbinary

#----------------------------------------------------
# check for anything that depends on HDF5
#
checkhdf5:
   ifeq (X${HDF5_DIR}, X)
	@echo; echo "ERROR: HDF5_DIR should be set before compiling with HDF5 utilities"; echo; ${MAKE} err;
   else
	@if [ -d $$HDF5_DIR ]; then echo; echo "HDF5_DIR=$$HDF5_DIR"; echo; else echo; echo "ERROR: Directory given by HDF5_DIR=$$HDF5_DIR does not exist"; echo; ${MAKE} err; fi;
   endif

#----------------------------------------------------
# these are the sources for the plot_kernel utility
#

OBJPLOTK= physcon.o ${SRCKERNEL:.f90=.o} giza-fortran.o plot_kernel.o

plotkernel: checksys checkparams checksplash $(OBJPLOTK)
	@echo ""
	@echo "plot_kernel: may your kernels be normalised"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJPLOTK) $(LDFLAGS) -L$(SPLASH_DIR)/giza/lib -lgiza

plot_kernel.o: ${SRCKERNEL:.f90=.o}
#giza-fortran.o: ${SPLASH_DIR}/giza/src/$@
#	$(FC) $(FFLAGS) -o $@ -c ${SPLASH_DIR}/giza/interface/giza-fortran.F90

cleanplotkernel:
	rm -f $(BINDIR)/plotkernel

#----------------------------------------------------
# these are the sources for the showheader utility
#
SRCSHOWHEADER= utils_dumpfiles.f90 showheader.f90
OBJSHOWHEADER= $(SRCSHOWHEADER:.f90=.o)
showheader: checksys $(OBJSHOWHEADER)
	@echo ""
	@echo "showheader: show me the header!"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJSHOWHEADER) $(LDFLAGS)

cleanshowheader:
	rm -f $(BINDIR)/showheader

#----------------------------------------------------
# these are the sources for the showarrays utility
#
SRCSHOWARRAYS= utils_dumpfiles.f90 showarrays.f90
OBJSHOWARRAYS= $(SRCSHOWARRAYS:.f90=.o)
showarrays: checksys $(OBJSHOWARRAYS)
	@echo ""
	@echo "showarrays: show me the arrays!"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJSHOWARRAYS)

cleanshowarrays:
	rm -f $(BINDIR)/showheader

#----------------------------------------------------
# these are the sources for the evol_dustywaves utility
#
SRCDUSTEVOL= cubicsolve.f90 dustywaves.f90 evol_dustywaves.f90
OBJDUSTEVOL= $(SRCDUSTEVOL:.f90=.o)

evol_dustywaves: checksys $(OBJDUSTEVOL)
	@echo ""
	@echo "dusty wave .ev solutions^TM: All the energy you need."
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJDUSTEVOL)

#----------------------------------------------------
# these are the sources for the ev2mdot utility
#
.PHONY: ev2mdot
ev2mdot: checksys config.o io.o utils_filenames.o utils_infiles.o utils_evfiles.o ev2dot_utils.o ev2mdot.o
	@echo ""
	@echo "ev2mdot: Accretion rates R us."
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ ev2mdot.o config.o io.o utils_filenames.o utils_infiles.o utils_evfiles.o ev2dot_utils.o

cleanev2mdot:
	rm -f $(BINDIR)/ev2mdot
#----------------------------------------------------
# these are the sources for the ev2kdot utility
#
.PHONY: ev2kdot
ev2kdot: checksys config.o io.o utils_filenames.o utils_infiles.o utils_evfiles.o ev2dot_utils.o ev2kdot.o
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ ev2kdot.o config.o io.o utils_filenames.o utils_infiles.o utils_evfiles.o ev2dot_utils.o

cleanev2kdot:
	rm -f $(BINDIR)/ev2kdot

#----------------------------------------------------
# these are the sources for the acc2ang utility
#
.PHONY: acc2ang
acc2ang: checksys acc2ang.o
	@echo ""
	@echo "acc2ang: Accreted ang. mom. R us."
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ acc2ang.o

cleanacc2ang:
	rm -f $(BINDIR)/acc2ang

#---------------------------
# sources for the mass_flow utility
#
OBJMF1 = ${ANALYSIS:.f90=.o}
OBJMF2 = ${OBJMF1:.F90=.o}
OBJMF = ${OBJMF2:.f=.o}
OBJM= utils_sort.o leastsquares.o solvelinearsystem.o ${OBJDUMP} ${OBJMF} utils_orbits.o set_binary.o mf_write.o

.PHONY: mflow
mflow: checksys $(OBJM)  mflow.o ev2mdot lombperiod
	@echo ""
	@echo "mflow: mass flow R us."
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@  $(OBJM) mflow.o

.PHONY:lombperiod
lombperiod: powerspectrums.o lombperiod.o
	$(FC) $(FFLAGS) -o $(BINDIR)/$@  lombperiod.o powerspectrums.o

#----------------------------------------------------
# these are the sources for the combinedustdumps utility
#
OBJCDD= ${OBJECTS} combinedustdumps.o

combinedustdumps: checksys checkparams $(OBJCDD)
	@echo ""
	@echo "combinedustdumps: many grains make light work"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJCDD) $(LDFLAGS)

cleancombinedustdumps:
	rm -f $(BINDIR)/combinedustdumps

#----------------------------------------------------
# these are the sources for the tabulate_metric tility
.PHONY: tabulate_metric
SRCTAB= io.F90 utils_infiles.f90 metric_${METRIC}.f90 metric_et_utils.f90 tabulate_metric.f90 #metric_tools.F90
OBJTAB1= $(SRCTAB:.F90=.o)
OBJTAB= $(OBJTAB1:.f90=.o)

tabulate_metric: checksys $(OBJTAB)
	@echo ""
	@echo "tabulate_metric: Because grids are great"
	@echo ""
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $(OBJTAB)

cleantabulatemetric:
	rm -f $(BINDIR)/tabulate_metric




include Makefile_qscripts

#----------------------------------------------------
# run test suite
#
.PHONY: test test2 testcyl testgrav testall
test:
	${MAKE} SETUP=test phantomtest && $(RUNMPI) $(BINDIR)/phantomtest

test2:
	${MAKE} SETUP=test2 phantomtest && $(RUNMPI) $(BINDIR)/phantomtest

testkd:
	${MAKE} SETUP=testkd phantomtest && $(RUNMPI) $(BINDIR)/phantomtest

testcyl:
	${MAKE} SETUP=testcyl phantomtest && $(RUNMPI) $(BINDIR)/phantomtest

testgrav:
	${MAKE} SETUP=testgrav phantomtest && $(RUNMPI) $(BINDIR)/phantomtest gravity

testdust:
	${MAKE} SETUP=testdust phantomtest && $(RUNMPI) $(BINDIR)/phantomtest dust

testcoala:
	${MAKE} SETUP=coaladisc phantomtest && $(RUNMPI) $(BINDIR)/phantomtest coala

testgr:
	${MAKE} SETUP=testgr phantomtest && $(RUNMPI) $(BINDIR)/phantomtest gr ptmass

testapr:
	${MAKE} SETUP=testapr phantomtest && $(RUNMPI) $(BINDIR)/phantomtest apr

testgrowth:
	${MAKE} SETUP=testgrowth phantomtest && $(RUNMPI) $(BINDIR)/phantomtest growth

testnimhd:
	${MAKE} SETUP=testnimhd phantomtest && $(RUNMPI) $(BINDIR)/phantomtest nimhd

testmpi:
	${MAKE} MPI=yes _testmpi

_testmpi:
	${MAKE} SETUP=test phantomtest && $(RUNMPI) $(BINDIR)/phantomtest mpi

testall: test test2 testcyl testgrav

LASTSYSTEM = ${shell if [ -e .make_lastsystem ]; then cat .make_lastsystem; fi}
LASTSETUP = ${shell if [ -e .make_lastsetup ]; then cat .make_lastsetup; fi}
LASTFPPFLAGS = ${shell if [ -e .make_lastfppflags ]; then cat .make_lastfppflags; fi}
LASTFFLAGS = ${shell if [ -e .make_lastfflags ]; then cat .make_lastfflags; fi}

include Makefile_checks

giza-fortran.o : $(SPLASH_DIR)/giza/interface/giza-fortran.F90 $(SPLASH_DIR)/giza/lib/libgiza.a
	$(FC) $(FFLAGS) -I$(SPLASH_DIR)/giza/include/ -c $< -o $@

compilers:
	@echo "I suggest one of the following, based on detected Fortran compilers..."; echo;
	@if type -p ifx > /dev/null; then echo "make SYSTEM=ifx"; fi;
	@if type -p ifort > /dev/null; then echo "make SYSTEM=ifort"; fi;
	@if type -p pathf90 > /dev/null; then echo "make SYSTEM=pathf90"; fi;
	@if type -p pgf90 > /dev/null; then echo "make SYSTEM=pgf90"; fi;
	@if type -p nvfortran > /dev/null; then echo "make SYSTEM=nvfortran"; fi;
	@if type -p xlf90_r > /dev/null; then echo "make SYSTEM=ukaff1a [uses xlf90_r]"; fi;
	@if type -p gfortran > /dev/null; then echo "make SYSTEM=gfortran"; fi;
	@if type -p g95 > /dev/null; then echo "make SYSTEM=g95"; fi;
	@if type -p aocc > /dev/null; then echo "make SYSTEM=aocc"; fi;
	@echo "(end of possible selections)"; echo;

#----------------------------------------------------
# target to automatically include dependencies in Makefile
# relies on the g95 compiler being present
# (does not have to be used for the main compilation)

depends: clean checksetup
	#@echo '*********************************************************************************'
	#@echo 'First run of Makefile -- creating dependency lines using gfortran, writing to .depends'
	#@echo '*********************************************************************************'
	#@gfortran -M -cpp -c ../src/*/*.*90 > .depends
	#@echo '*************************************************************************'
	#@echo 'If no errors above, then Makefile dependencies were created successfully '
	#@echo ' -- be sure to run "make depends" again if you alter code dependencies'
	#@echo '*************************************************************************'
	#@${MAKE} clean

.depends:
	@if type -p gfortran; then touch .depends; ${MAKE} --quiet SETUP=test depends; else echo "warning: no gfortran so dependencies not calculated"; touch .depends; fi;

include .depends

# only emit DISPLAY when VAR is yes (avoids printing "no" in setup opts)
yesopt = $(if $(filter yes,$($1)),$2,)
get_setup_opts:
	@echo "$(call yesopt,GR,GR) $(if $(filter no,$(METRIC)),,$(METRIC)) $(call yesopt,MHD,MHD) $(call yesopt,NONIDEALMHD,non-ideal) $(call yesopt,DUST,dust) $(call yesopt,GRAVITY,self-gravity) $(call yesopt,RADIATION,radiation) $(call yesopt,ISOTHERMAL,isothermal) $(call yesopt,PERIODIC,periodic)" | xargs | sed -e 's/ /, /g' -e 's/_/ /g'

get_setup_file:
	@echo "$(SETUPFILE)"

err:
	$(error aborting);

clean: cleanlibphantom
	rm -f *.o *.mod phantom-version.h
	cd $(BINDIR); rm -f phantom phantomsetup
ifeq ($(KROME),yes)
	rm -f ${KROMEPATH}/build/*.o ${KROMEPATH}/build/*.mod ${KROMEPATH}/build/libkrome.so
endif

cleanall: clean
	cd $(BINDIR); rm -f phantom phantomsetup

cleandist: clean cleanall
	rm -f .make_lastsystem .make_lastsetup .make_lastfppflags .depends
