# make opt            builds eagle-opt, with the solvers of jive only
# make opt MPI=1      builds eagle-mpi-opt, for parallel runs (WITH_MPI)
#
# Linear solvers of external libraries are added with
#
#   PETSC=1             the PETSc linear solvers (see petsc.mk)
#   PARDISO=1           the Intel oneMKL PARDISO solver (see pardiso.mk)
#
# in any combination, with and without MPI=1, for example
#   make opt PETSC=1 PARDISO=1 MPI=1
#
# On macOS the Apple Accelerate solver is always added (OSX, see
# accelerate.mk).
#
# The name of the program only depends on MPI. Each combination of options
# has its own object folder, because main.cpp is compiled with other flags.
# The program is linked again if the options differ from the last build.

# The operating system: Darwin is macOS

OS_NAME := $(shell uname -s)

program = eagle
OBJDIR  = OBJ

subdirs = ../src/constraints \
          $(wildcard ../src/fem/*/) \
          $(wildcard ../src/fem/*/*/) \
          $(wildcard ../src/io/*/) \
          ../src/loads \
          $(wildcard ../src/materials/*/) \
          $(wildcard ../src/materials/*/*/) \
          ../src/solvers/implicit \
          ../src/steppers \
          ../src/util

ifeq ($(PETSC),1)
  include petsc.mk

  OBJDIR  := $(OBJDIR)_PETSC
endif

ifeq ($(PARDISO),1)
  include pardiso.mk

  OBJDIR  := $(OBJDIR)_PARDISO
endif

ifeq ($(OS_NAME),Darwin)
  include accelerate.mk
endif

# Each solver is only compiled if its library is used (WITH_PETSC, WITH_PARDISO,
# OSX)

ifneq ($(filter 1,$(PETSC) $(PARDISO))$(ACCELERATE_CXX_FLAGS),)
  subdirs += ../src/solvers/linear
endif

# Eigenvalue solvers: only with SLEPc (see petsc.mk)

ifeq ($(WITH_SLEPC),1)
  subdirs += ../src/solvers/eigen
endif

ifeq ($(MPI),1)
  ifeq ($(shell grep -s JEM_USE_MPI $(JEMDIR)/include/jem/mp/config.h),)
    $(error Jem in $(JEMDIR) has not been configured with MPI)
  endif

  program := $(program)-mpi
  OBJDIR  := $(OBJDIR)_MPI

  MPI_CXX_FLAGS = -DWITH_MPI
endif

# The options of the last build are stored in .<program>.options. If they
# have changed, the programs are removed, so that they are linked again
# with the objects of the new options. The libraries are part of the
# options, so that a new MKLROOT or PETSC_DIR also gives a new link.

BUILD_OPTIONS := $(OBJDIR) $(PETSC_PREFIX) $(MKLROOT)
OPTIONS_FILE  := .$(program).options

ifeq ($(filter clean clean-all,$(MAKECMDGOALS)),)
  ifneq ($(BUILD_OPTIONS),$(shell cat $(OPTIONS_FILE) 2>/dev/null))
    $(shell rm -f $(program) $(program)-opt $(program)-debug; \
            echo '$(BUILD_OPTIONS)' > $(OPTIONS_FILE))
  endif
endif

include $(JIVEDIR)/makefiles/prog.mk
include $(JIVEDIR)/makefiles/packages/*.mk

# The PETSC_*, PARDISO_*, ACCELERATE_* and MPI_* variables are empty if not used

MY_LIBS          = $(PETSC_LIBS) $(PARDISO_LIBS)
MY_INCDIRS       = ../include $(PETSC_INCDIRS) $(PARDISO_INCDIRS)
MY_LIBDIRS       = $(PETSC_LIBDIRS) $(PARDISO_LIBDIRS)
MY_CXX_STD_FLAGS = $(PETSC_CXX_FLAGS) $(PARDISO_CXX_FLAGS) $(ACCELERATE_CXX_FLAGS) $(MPI_CXX_FLAGS)
MY_CXX_LNK_FLAGS = $(PETSC_LNK_FLAGS) $(PARDISO_LNK_FLAGS) $(ACCELERATE_LNK_FLAGS)
MY_LD_FLAGS      = 
