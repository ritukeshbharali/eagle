# Unit tests {#tests}

The unit tests live in `tests/unittest`, one test program per folder:

| Folder | Program | What is tested |
|:-------|:--------|:---------------|
| `util/` | `testutil` | MathUtils, TensorUtils, TupleUtils, Invariants, ShapeUtils (small and total Lagrangian strain-displacement matrices, axisymmetric terms), TableUtils, XNames |
| `materials/` | `testmaterials` | every material: elastic constants, consistent tangents (finite differences), return mapping, damage and phase-field splits, temperature dependence |
| `fem/` | `testfem` | SmallStrainContinuum, TotalLagrangianContinuum, GradientDamage, PhaseFracture, TDepSmallStrainContinuum, TDepUpdatedLagrangianContinuum: patch tests, rigid body motions, stress tables, tangent matrices (finite differences), history and input checks |
| `loads/` | `testloads` | SurfaceLoad and BodyLoad: resultants, nodal distribution, time functions, axisymmetric rings, 3D faces, input checks |
| `constraints/` | `testconstraints` | Dirichlet (increments, commit, step size) and DispArclen (displacement control, unit load, switch to arc-length control and back, termination), PeriodicityConstraints (periodic, cyclic and general ties, corners, axis nodes, prescribed nodes, a sector against the full ring, input checks) |
| `io/` | `testio` | the Lodi model (variables and file) and the Paraview module (`.vtu` content, `.pvd` collection, print interval) |
| `solvers/` | `testsolvers` | BFGS (against jive's Nonlin), AdaptiveStepping (each adaptivity type, end time, retry after a failure) and FlexArclen (peak and softening of a homogeneous AT2 bar) |
| `petsc/` | `testpetsc` | the PETSc linear solver (optional, see below): exact solutions, constraints, new matrix values and structure, options and prefixes, failure to converge, use in Nonlin; with SLEPc also Modal (axial frequencies of a bar, constraints, spin softening) |
| `pardiso/` | `testpardiso` | the Intel oneMKL PARDISO solver (optional, see below): matrix types, orderings, constraints, new matrix values and structure, properties and errors, use in Nonlin |
| `accelerate/` | `testaccelerate` | the Apple Accelerate solver (optional, see below): factorizations, orderings, constraints, singular matrices, new matrix values and structure, properties and errors, use in Nonlin |

## Running

```sh
cd tests/unittest
make test        # build (optimized) and run all; fails if a check fails
make             # only build; `make debug` for the debug programs
make clean
make test petsc  # also build and run the tests of the PETSc solver
make test pardiso  # also build and run the tests of the PARDISO solver
make test accelerate  # also build and run the tests of the Apple Accelerate solver
make test mpi    # also build eagle-mpi-opt (with PETSc) and run the parallel tests
```

The tests in `petsc/` need PETSc (see @ref petsc) and are only built and
run if the goal `petsc` is given. The same holds for `pardiso/`, which
needs Intel oneMKL (see @ref pardiso), and for `accelerate/`, which needs
macOS (see @ref accelerate).

`make test` prints the last line of every program and writes the full
output to `<folder>/test<folder>.log`. One folder can also be built and
run on its own:

```sh
cd tests/unittest/fem
make opt
./testfem-opt    # exits with a non-zero status if a check fails
```

The programs share their object files (`tests/unittest/OBJ_OPT`), so
build them one after the other; the makefile in `tests/unittest` does.
Only `testpardiso` and `testaccelerate` have their own, in
`OBJ_PARDISO_OPT` and `OBJ_ACCELERATE_OPT`.

## Parallel tests {#parallel_tests}

`tests/parallel/check.sh` (or `make test mpi`) runs a small tapered bar on
one process and on two and four, and compares the load-displacement data
(relative tolerance 1e-5; for `moisture`, the two sampled moisture values). The mesh is cut in fixed ways, along and across
the bar, so that the loaded end is on one process or divided over two.

| Case | What is tested |
|:-----|:---------------|
| `lodi` | `Lodi` with nodes of its group on the border |
| `surface` | `SurfaceLoad` with the loaded faces on one process or divided over two |
| `arclen` | `FlexArclen`, `DispArclen` and `PhaseFracture`, with the loaded nodes tied in the `.data` file; without the ties, a divided group must give an error |
| `loads` | the same with point loads, some of them on border nodes |
| `moisture` | `MoistureFracture` drying from one end: the mean moisture content (summed over the processes) and the moisture at a sampled node on the border of the processes |
| `invert` | a step in which elements of one process are turned inside out: all processes must retry with a smaller step |
| `paraview` | `Paraview` on an element group that some processes do not have: every `.vtu` file must be complete |

The output of the runs is in `tests/parallel/check`. Set `MPIEXEC` to use
another launcher than `mpiexec --oversubscribe`. To add a case, put a
`.pro` and a `.data` file in `cases/` and call `serial` and `compare` in
the script.

## Writing a test

A test program is a list of named groups of checks:

```cpp
#include "TestFixture.h"

using namespace test;

int main ()
{
  return run([]()
  {
    block("SmallStrainContinuum: patch test", [&]()
    {
      Fixture fx;

      // mesh, groups and props.model ...

      fx.init();

      check("dof count", fx.dofCount(), 8);
      check("tangent (FD)", fx.tangentError(), 0.0, 1.0e-6);
    });
  });
}
```

`common/TestUtils.h` has the checks: `check(what, value, expected, tol)`
(relative tolerance, absolute near zero), `checkTrue`, `throws(f)` and
`block(title, f)`. A group that throws an unexpected exception counts as
one failure, and the next groups still run.

`common/TestFixture.h` builds a model without input files. `Fixture`
holds the `conf`, `props` and `globdat` property sets, a node and an
element set, and helpers to:

- add nodes, elements and node or element groups;
- create the model from `props.model` with `init()` (jive's fem
  InitModule, as in a run);
- get and change the state vector, send actions, and assemble the
  matrix, the internal and the external force vector and tables;
- check the tangent matrix against finite differences of the internal
  force (`tangentError()`).

To add a test program, create a folder with a `TestXxx.cpp` and a copy
of `fem/makefile` with `program = test<folder>`, and add the folder to
`TESTS` in `tests/unittest/makefile`.
