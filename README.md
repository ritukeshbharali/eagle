# eagle

A C++ finite element analysis code built on the Jem-Jive library.

## Build

```sh
jive30
cd build
make opt -j4
```

With the PETSc linear solvers (optional; set `PETSC_DIR` and, if needed,
`PETSC_ARCH`), as `build/eagle-petsc-opt`:

```sh
make opt PETSC=1 -j4
```

For parallel runs, add `MPI=1` (with or without `PETSC=1`) and start the
program, `build/eagle-petsc-mpi-opt` or `build/eagle-mpi-opt`, with
`mpirun -n <processes>`.

> **Note:** for parallel runs with `DispArclen` (arc-length control), a
> loaded group with more than one node must be tied in the `.data` file,
> for example `ux[40:44] = ux[3];`. See "Ties for parallel runs" in
> `docs/pages/constraints.md`.

## Run a demo

Each demo directory under `demo/` has a `problem.pro` input file:

```sh
cd demo/research/solidmech/smallstrain/elasticity/winklerLPanel
../../../../../../build/eagle-opt problem.pro
```

Demos cover elasticity, gradient damage and phase-field fracture at
small strain (`demo/research/solidmech/smallstrain/`), hyperelasticity
and phase-field fracture at finite strain
(`demo/research/solidmech/finitestrain/`), and temperature-dependent
elasticity and plasticity (`demo/commercial/`).

## Unit tests

One test program per folder in `tests/unittest` (util, materials, fem,
loads, constraints, io, solvers). To build and run them all:

```sh
jive30
cd tests/unittest
make test
```

`make test petsc` also runs the tests of the PETSc solver, and
`make test mpi` the parallel tests.

## Documentation

Needs doxygen (and graphviz for diagrams):

```sh
cd docs
make
```

Then open `docs/html/index.html`.
