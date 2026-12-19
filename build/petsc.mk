# Compiler settings for the PETSc linear solvers (PetscSolver). Included
# by the makefile if PETSC=1, and by tests/unittest/petsc/makefile.
#
# PETSc built in its source tree:   set PETSC_DIR and PETSC_ARCH.
# PETSc installed with a prefix:    set PETSC_DIR only.
#
# PETSc must use the same MPI library as Jem and Jive.

ifndef PETSC_DIR
  PETSC_DIR  := $(HOME)/libraries/petsc
  PETSC_ARCH := arch-linux-gnu-openmpi-opt
endif

ifdef PETSC_ARCH
  PETSC_PREFIX := $(PETSC_DIR)/$(PETSC_ARCH)
else
  PETSC_PREFIX := $(PETSC_DIR)
endif

ifeq ($(shell grep -s JEM_USE_MPI $(JEMDIR)/include/jem/mp/config.h),)
  $(error Jem in $(JEMDIR) has not been configured with MPI)
endif

ifeq ($(wildcard $(PETSC_PREFIX)/include/petscconf.h),)
  $(error no PETSc found in $(PETSC_PREFIX))
endif

PETSC_CXX_FLAGS = -DWITH_PETSC
PETSC_INCDIRS   = $(sort $(PETSC_DIR)/include $(PETSC_PREFIX)/include)
PETSC_LIBDIRS   = $(PETSC_PREFIX)/lib
PETSC_LIBS      = petsc

# Let the program find the PETSc library at run time.

PETSC_LNK_FLAGS = -Wl,-rpath,$(PETSC_PREFIX)/lib
