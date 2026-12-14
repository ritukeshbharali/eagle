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
cd demo/research/solidmech/elasticity/winklerLPanel
../../../../../build/eagle-opt problem.pro
```

Demos cover elasticity, hyperelasticity, gradient damage, phase-field
fracture (`demo/research/`), and temperature-dependent elasticity and
plasticity (`demo/commercial/`).

## Unit tests

```sh
jive30
cd tests/unittest
make opt
./testmaterial-opt
```

## Documentation

Needs doxygen (and graphviz for diagrams):

```sh
cd docs
make
```

Then open `docs/html/index.html`.
