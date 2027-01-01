# Build {#build}

eagle needs `JEMDIR` and `JIVEDIR` to point to the jem and jive
installations:

```sh
export JEMDIR=/path/to/jem-3.0
export JIVEDIR=/path/to/jive-3.0

cd build
make opt -j4                          # produces build/eagle-opt
```

## Options {#build_options}

| Option | Program | Adds |
|:-------|:--------|:-----|
| none | `eagle-opt` | multi-threaded, jive's solvers |
| `MPI=1` | `eagle-mpi-opt` | parallel runs with `mpirun` (defines `WITH_MPI`), see @ref parallel |
| `PETSC=1` | as above | the linear solvers of PETSc, see @ref petsc, and `Modal` if PETSc has SLEPc, see @ref modal |
| `PARDISO=1` | as above | Intel oneMKL PARDISO, see @ref pardiso |
| macOS | as above | Apple Accelerate, always included, see @ref accelerate |

The options can be combined, e.g.
`make opt PETSC=1 PARDISO=1 MPI=1`. Only `MPI=1` changes the name of the
program; it is linked again if the options differ from those of the last
build. `MPI=1` needs jem and jive configured with MPI.

## Check the build {#test}

Build and run all unit tests (see @ref tests):

```sh
cd tests/unittest
make test                             # fails if any check fails
```

## Build this documentation {#docs}

```sh
cd docs
make                                  # needs doxygen (and graphviz for diagrams)
# then open docs/html/index.html
```
