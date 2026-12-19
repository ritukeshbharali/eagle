
# make opt            builds eagle-opt, without external solvers
# make opt PETSC=1    builds eagle-petsc-opt, with the PETSc linear solvers
# make opt MPI=1      builds eagle-mpi-opt, for parallel runs (WITH_MPI)
# make opt PETSC=1 MPI=1    builds eagle-petsc-mpi-opt, with both
#
# Each variant has its own program and object folder, because main.cpp is
# compiled with other flags.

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

  program := $(program)-petsc
  OBJDIR  := $(OBJDIR)_PETSC
  subdirs += ../src/solvers/linear
endif

ifeq ($(MPI),1)
  ifeq ($(shell grep -s JEM_USE_MPI $(JEMDIR)/include/jem/mp/config.h),)
    $(error Jem in $(JEMDIR) has not been configured with MPI)
  endif

  program := $(program)-mpi
  OBJDIR  := $(OBJDIR)_MPI

  MPI_CXX_FLAGS = -DWITH_MPI
endif

include $(JIVEDIR)/makefiles/prog.mk
include $(JIVEDIR)/makefiles/packages/*.mk

# The PETSC_* and MPI_* variables are empty without PETSc and MPI

MY_LIBS          = $(PETSC_LIBS)
MY_INCDIRS       = ../include $(PETSC_INCDIRS)
MY_LIBDIRS       = $(PETSC_LIBDIRS)
MY_CXX_STD_FLAGS = $(PETSC_CXX_FLAGS) $(MPI_CXX_FLAGS)
MY_CXX_LNK_FLAGS = $(PETSC_LNK_FLAGS)
MY_LD_FLAGS      = 
