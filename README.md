# eagle

A C++ finite element analysis code built on the Jem-Jive library.

## Build

```sh
jive30
cd build
make opt -j4
```

With the PETSc linear solvers (optional; set `PETSC_DIR` and, if needed,
`PETSC_ARCH`):

```sh
make opt PETSC=1 -j4
```

With the PARDISO solver of Intel oneMKL (optional):

```sh
source /opt/intel/oneapi/mkl/latest/env/vars.sh    # sets MKLROOT
make opt PARDISO=1 -j4
```

On macOS (15.5 or later) the sparse solvers of Apple Accelerate are always
included, without any option.

`PETSC=1` and `PARDISO=1` can be combined. The program is
`build/eagle-opt` with any of these options. For parallel runs, add
`MPI=1`, which gives `build/eagle-mpi-opt`, and start it with
`mpirun -n <processes>`.

> **Note:** for parallel runs with `DispArclen` (arc-length control), a
> loaded group with more than one node must be tied in the `.data` file,
> for example `ux[40:44] = ux[3];`. See "Ties for parallel runs" in
> `docs/pages/constraints.md`.

## Run a demo

Each demo directory under `demo/` has one `problem.pro` input file
(solver variants are in `serial/`, `petsc/`, `pardiso/` and `accelerate/` subfolders):

```sh
cd demo/research/solidmech/smallstrain/elasticity/winklerLPanel/serial
../../../../../../../build/eagle-opt problem.pro
```

Demos cover elasticity, gradient damage and phase-field fracture at
small strain (`demo/research/solidmech/smallstrain/`), hyperelasticity
and phase-field fracture at finite strain
(`demo/research/solidmech/finitestrain/`), consolidation and hydraulic
fracturing of saturated porous media (`demo/research/poromech/`), and
temperature-dependent elasticity and plasticity (`demo/commercial/`).

## Unit tests

One test program per folder in `tests/unittest` (util, materials, fem,
loads, constraints, io, solvers). To build and run them all:

```sh
jive30
cd tests/unittest
make test
```

`make test petsc` also runs the tests of the PETSc solver,
`make test pardiso` those of the PARDISO solver, `make test accelerate`
those of the Apple Accelerate solver, and `make test mpi` the
parallel tests.

## Documentation

Needs doxygen (and graphviz for diagrams):

```sh
cd docs
make
```

Then open `docs/html/index.html`.

## License

GNU Lesser General Public License, version 2.1 or later; see
[LICENSE.LGPLv21](LICENSE.LGPLv21) and [LICENSE.LGPLv3](LICENSE.LGPLv3).
Some parts come from Jive, falcon, TU Delft and other authors:
[NOTICE.md](NOTICE.md) lists them with their copyright.
