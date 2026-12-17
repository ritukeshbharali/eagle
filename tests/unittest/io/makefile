# Unit tests: input and output (Lodi model, Paraview module)
#
# Objects are shared by all test programs (../OBJ_OPT, ../OBJ_DBG), so
# build the programs one at a time (the makefile in tests/unittest does).

program = testio

subdirs = ../../../src/constraints \
          $(wildcard ../../../src/fem/*/) \
          $(wildcard ../../../src/fem/*/*/) \
          $(wildcard ../../../src/io/*/) \
          ../../../src/loads \
          $(wildcard ../../../src/materials/*/) \
          $(wildcard ../../../src/materials/*/*/) \
          ../../../src/solvers/implicit \
          ../../../src/steppers \
          ../../../src/util

OBJDIR  = ../OBJ

include $(JIVEDIR)/makefiles/prog.mk
include $(JIVEDIR)/makefiles/packages/*.mk

MY_LIBS          =
MY_INCDIRS       = ../../../include ../common
MY_LIBDIRS       =
MY_CXX_STD_FLAGS =
MY_LD_FLAGS      =
