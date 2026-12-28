# Unit tests of eagle: one test program per folder.
#
#   make          build all test programs (optimized)
#   make debug    build all test programs (debug)
#   make test     build (optimized) and run all test programs; fails if
#                 any check fails
#   make test petsc   the same, with the tests of the PETSc solver. These
#                 are only built and run if the goal `petsc` is given,
#                 and need PETSc (see build/petsc.mk)
#   make test pardiso the same, with the tests of the Intel oneMKL PARDISO
#                 solver; needs oneMKL (see build/pardiso.mk)
#   make test accelerate   the same, with the tests of the Apple Accelerate
#                 solver; needs macOS (see build/accelerate.mk)
#   make test mpi     the same, and then the parallel tests in
#                 tests/parallel. These build eagle-mpi-opt with
#                 PETSc and run it
#   make clean    remove the programs and the objects
#
# One folder can be built and run on its own, for example
#   cd fem && make opt && ./testfem-opt
#
# The programs share the objects in OBJ_OPT (OBJ_DBG), so they are built
# one after the other. The PARDISO and the Accelerate tests have
# their own objects.

TESTS = util materials fem loads constraints io solvers multiscale

# Optional tests, added by a goal with the same name

OPTIONAL_TESTS = petsc pardiso accelerate

TESTS += $(filter $(OPTIONAL_TESTS),$(MAKECMDGOALS))

.PHONY: all opt debug test clean mpi $(OPTIONAL_TESTS)

all: opt

opt debug:
	@for d in $(TESTS); do \
	  $(MAKE) -C $$d $@ || exit 1; \
	done

# Without `test`, the goal only builds the programs

$(OPTIONAL_TESTS): opt

test: opt
	@failed=""; \
	for d in $(TESTS); do \
	  echo "=== $$d"; \
	  ( cd $$d && ./test$$d-opt > test$$d.log 2>&1 ); \
	  status=$$?; \
	  tail -n 1 $$d/test$$d.log; \
	  if [ $$status -ne 0 ]; then failed="$$failed $$d"; fi; \
	done; \
	if [ -n "$$failed" ]; then \
	  echo "FAILED:$$failed (see <folder>/test<folder>.log)"; exit 1; \
	else \
	  echo "All unit tests passed."; \
	fi

# The parallel tests use the eagle program itself. With `test`, they run
# after the unit tests.

mpi: $(filter test,$(MAKECMDGOALS))
	$(MAKE) -C ../../build opt PETSC=1 MPI=1
	../parallel/check.sh

clean:
	@for d in $(sort $(TESTS) $(OPTIONAL_TESTS)); do \
	  rm -f $$d/test$$d $$d/test$$d-opt $$d/test$$d-dbg $$d/test$$d.log; \
	done
	rm -rf OBJ OBJ_OPT OBJ_DBG OBJ_PARDISO OBJ_PARDISO_OPT OBJ_PARDISO_DBG \
	       OBJ_ACCELERATE OBJ_ACCELERATE_OPT OBJ_ACCELERATE_DBG ../parallel/check
