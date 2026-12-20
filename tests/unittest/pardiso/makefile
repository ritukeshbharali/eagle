# Unit tests: the Intel oneMKL PARDISO solver (needs oneMKL, see
# build/pardiso.mk)
#
# This program has its own objects (../OBJ_PARDISO_OPT), because
# PardisoSolver.cpp is empty when compiled without WITH_PARDISO, as it is
# for the PETSc tests.

program = testpardiso

subdirs = ../../../src/constraints \
          $(wildcard ../../../src/fem/*/) \
          $(wildcard ../../../src/fem/*/*/) \
          $(wildcard ../../../src/io/*/) \
          ../../../src/loads \
          $(wildcard ../../../src/materials/*/) \
          $(wildcard ../../../src/materials/*/*/) \
          ../../../src/solvers/implicit \
          ../../../src/solvers/linear \
          ../../../src/steppers \
          ../../../src/util

OBJDIR  = ../OBJ_PARDISO

include ../../../build/pardiso.mk
include $(JIVEDIR)/makefiles/prog.mk
include $(JIVEDIR)/makefiles/packages/*.mk

MY_LIBS          = $(PARDISO_LIBS)
MY_INCDIRS       = ../../../include ../common $(PARDISO_INCDIRS)
MY_LIBDIRS       = $(PARDISO_LIBDIRS)
MY_CXX_STD_FLAGS = $(PARDISO_CXX_FLAGS)
MY_CXX_LNK_FLAGS = $(PARDISO_LNK_FLAGS)
MY_LD_FLAGS      =
