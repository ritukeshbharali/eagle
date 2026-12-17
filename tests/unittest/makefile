# Unit tests of eagle: one test program per folder.
#
#   make          build all test programs (optimized)
#   make debug    build all test programs (debug)
#   make test     build (optimized) and run all test programs; fails if
#                 any check fails
#   make clean    remove the programs and the objects
#
# One folder can be built and run on its own, for example
#   cd fem && make opt && ./testfem-opt
#
# The programs share the objects in OBJ_OPT (OBJ_DBG), so they are built
# one after the other.

TESTS = util materials fem loads constraints io solvers

.PHONY: all opt debug test clean

all: opt

opt debug:
	@for d in $(TESTS); do \
	  $(MAKE) -C $$d $@ || exit 1; \
	done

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

clean:
	@for d in $(TESTS); do \
	  rm -f $$d/test$$d $$d/test$$d-opt $$d/test$$d-dbg $$d/test$$d.log; \
	done
	rm -rf OBJ OBJ_OPT OBJ_DBG
