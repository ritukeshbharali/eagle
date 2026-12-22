# Unit tests: the Apple Accelerate solver (needs macOS, see
# build/accelerate.mk)
#
# This program has its own objects (../OBJ_ACCELERATE_OPT), because
# AppleAccelerateSolver.cpp is empty when compiled without OSX, as it is
# for the PETSc tests.

program = testaccelerate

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

OBJDIR  = ../OBJ_ACCELERATE

include ../../../build/accelerate.mk

ifeq ($(ACCELERATE_CXX_FLAGS),)
  $(error these tests need macOS 15.5 or later)
endif

include $(JIVEDIR)/makefiles/prog.mk
include $(JIVEDIR)/makefiles/packages/*.mk

MY_LIBS          =
MY_INCDIRS       = ../../../include ../common
MY_LIBDIRS       =
MY_CXX_STD_FLAGS = $(ACCELERATE_CXX_FLAGS)
MY_CXX_LNK_FLAGS = $(ACCELERATE_LNK_FLAGS)
MY_LD_FLAGS      =
