# Unit tests: the PETSc linear solver (needs PETSc, see build/petsc.mk)
#
# Objects are shared by all test programs (../OBJ_OPT, ../OBJ_DBG), so
# build the programs one at a time (the makefile in tests/unittest does).

program = testpetsc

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

OBJDIR  = ../OBJ

include ../../../build/petsc.mk
include $(JIVEDIR)/makefiles/prog.mk
include $(JIVEDIR)/makefiles/packages/*.mk

MY_LIBS          = $(PETSC_LIBS)
MY_INCDIRS       = ../../../include ../common $(PETSC_INCDIRS)
MY_LIBDIRS       = $(PETSC_LIBDIRS)
MY_CXX_STD_FLAGS = $(PETSC_CXX_FLAGS)
MY_CXX_LNK_FLAGS = $(PETSC_LNK_FLAGS)
MY_LD_FLAGS      =
