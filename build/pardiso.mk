# Compiler settings for the Intel oneMKL PARDISO solver (PardisoSolver).
# Included by the makefile if PARDISO=1.
#
# Set MKLROOT, which the scripts of oneMKL do, for example
#   source /opt/intel/oneapi/mkl/latest/env/vars.sh
#
# The GNU threading layer is used, so the Intel compiler and its OpenMP
# library are not needed. With another MKLROOT the program is linked again.

ifndef MKLROOT
  $(error MKLROOT is not set; source the vars.sh of oneMKL first)
endif

ifeq ($(wildcard $(MKLROOT)/include/mkl_pardiso.h),)
  $(error no oneMKL found in $(MKLROOT))
endif

PARDISO_CXX_FLAGS = -DWITH_PARDISO
PARDISO_INCDIRS   = $(MKLROOT)/include
PARDISO_LIBDIRS   = $(MKLROOT)/lib
PARDISO_LIBS      = mkl_intel_lp64 mkl_gnu_thread mkl_core gomp

# Let the program find the oneMKL libraries at run time.

PARDISO_LNK_FLAGS = -Wl,-rpath,$(MKLROOT)/lib
