# eagle

A C++ finite element analysis code built on the Jem-Jive library.

## Build

```sh
jive30
cd build
make opt -j4
```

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

## Documentation

Needs doxygen (and graphviz for diagrams):

```sh
cd docs
make
```

Then open `docs/html/index.html`.
