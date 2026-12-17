# Unit tests {#tests}

The unit tests live in `tests/unittest`, one test program per folder:

| Folder | Program | What is tested |
|:-------|:--------|:---------------|
| `util/` | `testutil` | MathUtils, TensorUtils, TupleUtils, Invariants, ShapeUtils (small and total Lagrangian strain-displacement matrices, axisymmetric terms), TableUtils, XNames |
| `materials/` | `testmaterials` | every material: elastic constants, consistent tangents (finite differences), return mapping, damage and phase-field splits, temperature dependence |
| `fem/` | `testfem` | SmallStrainContinuum, TotalLagrangianContinuum, GradientDamage, PhaseFracture, TDepSmallStrainContinuum: patch tests, rigid body motions, stress tables, tangent matrices (finite differences), history and input checks |
| `loads/` | `testloads` | SurfaceLoad and BodyLoad: resultants, nodal distribution, time functions, axisymmetric rings, 3D faces, input checks |
| `constraints/` | `testconstraints` | Dirichlet (increments, commit, step size) and DispArclen (displacement control, unit load, switch to arc-length control and back, termination) |
| `io/` | `testio` | the Lodi model (variables and file) and the Paraview module (`.vtu` content, `.pvd` collection, print interval) |
| `solvers/` | `testsolvers` | BFGS (against jive's Nonlin), AdaptiveStepping (each adaptivity type, end time, retry after a failure) and FlexArclen (peak and softening of a homogeneous AT2 bar) |

## Running

```sh
cd tests/unittest
make test        # build (optimized) and run all; fails if a check fails
make             # only build; `make debug` for the debug programs
make clean
```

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
