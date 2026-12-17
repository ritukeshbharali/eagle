# Unit tests: materials (src/materials and src/util only)
#
# Objects are shared by all test programs (../OBJ_OPT, ../OBJ_DBG), so
# build the programs one at a time (the makefile in tests/unittest does).

program = testmaterials

subdirs = $(wildcard ../../../src/materials/*/) \
          $(wildcard ../../../src/materials/*/*/) \
          ../../../src/util

OBJDIR  = ../OBJ

include $(JIVEDIR)/makefiles/prog.mk
include $(JIVEDIR)/makefiles/packages/*.mk

MY_LIBS          =
MY_INCDIRS       = ../../../include ../common
MY_LIBDIRS       =
MY_CXX_STD_FLAGS =
MY_LD_FLAGS      =
