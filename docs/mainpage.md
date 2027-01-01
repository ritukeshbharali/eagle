# eagle {#mainpage}

**eagle** is a C++ finite element analysis program built on the
[jem/jive 3.0](https://software.dynaflow.com/jive/) libraries.

This page shows how to build and run eagle. The models, materials,
loads, constraints, solvers and output are described in the *Related
Pages*; the class and file documentation is generated from the
docstrings in `include/` and `src/`.

## Getting started {#getting_started}

### 1. Build {#build}

eagle needs `JEMDIR` and `JIVEDIR` to point to the jem and jive
installations:

```sh
export JEMDIR=/path/to/jem-3.0
export JIVEDIR=/path/to/jive-3.0

cd build
make opt -j4                          # produces build/eagle-opt
```

Two options can be combined; each combination has its own program:

| Command | Program | |
|:--------|:--------|:-|
| `make opt` | `eagle-opt` | multi-threaded, jive's solvers |
| `make opt MPI=1` | `eagle-mpi-opt` | parallel runs with `mpirun` (defines `WITH_MPI`) |

The linear solvers of external libraries are added with `PETSC=1` (see
@ref petsc) and `PARDISO=1` (see @ref pardiso), in any combination and with
or without `MPI=1`, e.g. `make opt PETSC=1 PARDISO=1 MPI=1`. The name of the
program does not change; it is linked again if the options differ from
those of the last build. On macOS the solver of Apple Accelerate is always
included (see @ref accelerate).

`MPI=1` needs jem and jive configured with MPI. The input files are the
same as in a serial run, but the linear solver must support parallel
runs: PETSc or an iterative solver of jive (e.g. `AGMRES`).

@warning Parallel runs with `DispArclen` (arc-length control): if the
loaded group has more than one node, its nodes must be tied in the `.data`
file. See @ref parallel_ties.

### 2. Run a demo {#run}

An analysis is described by a `.pro` input file and a `.data` file
holding the mesh, the constraints and any tables:

```sh
cd demo/research/solidmech/smallstrain/elasticity/winklerLPanel/serial
../../../../../../../build/eagle-opt problem.pro
```

### 3. Test {#test}

Build and run all unit tests (see @ref tests):

```sh
cd tests/unittest
make test                             # fails if any check fails
```

### 4. Build this documentation {#docs}

```sh
cd docs
make                                  # needs doxygen (and graphviz for diagrams)
# then open docs/html/index.html
```

### 5. Further reading {#further}

The other pages are listed under *Related Pages*:

| Page | Contents |
|:-----|:---------|
| @ref demos | the demos and what they show |
| @ref layout | where the code lives |
| @ref fem | finite element models: continuum, gradient damage, phase-field fracture, axisymmetric analysis |
| @ref materials | constitutive models and the Voigt convention |
| @ref loads | surface and body loads |
| @ref constraints | prescribed displacements, arc-length control, periodic and cyclic symmetry |
| @ref solvers | nonlinear solvers and adaptive stepping |
| @ref output | load-displacement data and Paraview output |
| @ref tests | the unit tests and how to add one |
