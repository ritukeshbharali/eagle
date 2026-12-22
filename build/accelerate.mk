# Compiler settings for the sparse solvers of Apple Accelerate
# (AppleAccelerateSolver). Included by the makefile on macOS, and by
# tests/unittest/accelerate/makefile.
#
# Defines OSX for the compiler. Accelerate is a part of macOS, so nothing has
# to be installed. The sparse LU factorization needs macOS 15.5 or later, and
# its SDK (from Xcode or the command line tools). With an older SDK, OSX is
# not defined and eagle is built without this solver.

ACCELERATE_SDK := $(shell xcrun --show-sdk-path 2>/dev/null)
ACCELERATE_HDR := $(ACCELERATE_SDK)/System/Library/Frameworks/Accelerate.framework/Frameworks/vecLib.framework/Headers/Sparse/Solve.h

ifneq ($(shell grep -s SparseFactorizationLUTPP $(ACCELERATE_HDR)),)
  ACCELERATE_CXX_FLAGS = -DOSX
  ACCELERATE_LNK_FLAGS = -framework Accelerate
else
  $(warning no Accelerate with sparse LU found (needs the SDK of macOS 15.5); \
            building without AppleAccelerateSolver)
endif
