# Linear solvers {#linear_solvers}

The linear solver is the `solver` block inside a solver module:

| Type | Method | Build | Parallel |
|:-----|:-------|:------|:---------|
| `SkylineLU`, `SparseLU` | direct, of jive | always | one process |
| `AGMRES` | iterative, of jive | always | MPI |
| `PETSc` | iterative and direct | `PETSC=1` | MPI |
| `Pardiso` | direct | `PARDISO=1` | threads |
| `AppleAccelerate` | direct | macOS | one process |

Check first if the matrix is symmetric, see @ref matrix_symmetry.

## PETSc linear solvers {#petsc}

`PETSc` (jive::solver::PetscSolver) is a linear solver that can be used
in place of `SkylineLU` and other jive solvers, in any solver module. It
needs a build with PETSc 3.17 or newer, which must use the same MPI
library as jem and jive:

```sh
export PETSC_DIR=/path/to/petsc
export PETSC_ARCH=arch-name       # leave out for a prefix install
cd build
make opt PETSC=1 -j4              # build/eagle-opt, with PETSc
```

```
solver =
{
  type      = "PETSc";
  precision = 1.e-10;
  maxIter   = 5000;
  options   = "-ksp_type cg -pc_type hypre";
};
```

`options` takes PETSc options as on a command line:

| Options | Solver |
|:--------|:-------|
| `-ksp_type cg -pc_type hypre` | conjugate gradients with algebraic multigrid (hypre); symmetric matrices |
| `-ksp_type cg -pc_type gamg` | the same, with the multigrid method of PETSc |
| `-ksp_type gmres -pc_type hypre` | also for non-symmetric matrices |
| `-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type mumps` | direct solver (MUMPS) |
| `-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist` | direct solver (SuperLU_DIST); used by the `petsc/` demos and the parallel tests |

If there is more than one PETSc solver, as in `FlexArclen`, give each its
own `prefix` (e.g. `"nl_"`); otherwise they share their options.

With a direct solver (SuperLU_DIST, MUMPS), set `maxIter = 1`. Otherwise
Jive repeats the solve until the residual meets `precision`, up to `maxIter`
times (default 2000), which can make an ill-conditioned step many times
slower without changing the result. The direct solvers do no iterative
refinement unless `-mat_superlu_dist_iterrefine` or
`-mat_mumps_icntl_10 <n>` is given in `options`.

For parallel runs, build with `make opt PETSC=1 MPI=1` and start the
program with `mpirun`; the input file stays the same (see @ref build):

```sh
mpirun -n 4 ../../../build/eagle-mpi-opt problem.pro
```

With `DispArclen`, the `.data` file may need ties between the loaded nodes
(see @ref parallel_ties).

See @ref mpirun if each process runs the whole problem alone.

The demo `demo/research/solidmech/smallstrain/elasticity/winklerLPanel/petsc` uses this solver (see @ref demos).
Other demos can be run with PETSc without changing their input file, by
replacing the linear solver on the command line:

```sh
eagle-opt problem.pro -p \
  'extraModules.solver.solver = { type = "PETSc"; precision = 1.e-10;
   maxIter = 5000; options = "-ksp_type cg -pc_type hypre"; };'
```

## Intel oneMKL PARDISO {#pardiso}

`Pardiso` (jive::solver::PardisoSolver) is a multi-threaded direct solver.
It needs a build with Intel oneMKL; the Intel compiler is not needed:

```sh
source /opt/intel/oneapi/mkl/latest/env/vars.sh    # sets MKLROOT
cd build
make opt PARDISO=1 -j4            # build/eagle-opt, with PARDISO
```

To use a specific version, replace `latest` (e.g. by `2024.0`).
Add `PETSC=1` for both external solvers in one program.

With `MPI=1` the program can be started with `mpirun`, but PARDISO
itself solves on one process: use it with `mpirun -n 1`, or in a serial
run.

```
solver =
{
  type           = "Pardiso";
  mtype          = 11;
  numThreads     = 4;
  matrixOrdering = "metis";
};
```

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `mtype` | 11: non-symmetric (always works), 1: structurally symmetric, 2: symmetric positive definite, -2: symmetric indefinite | 11 |
| `numThreads` | number of threads | 1 |
| `matrixOrdering` | `amd`, `metis` or `nd` (parallel nested dissection) | `amd` |
| `matrixScaling` | weighted matching, for `mtype` 11 and -2 | false |
| `parFactorize` | two-level parallel factorization | false |
| `sortColumns` | sort the column indices in each row | true |
| `matrixChecker` | let PARDISO check the matrix | false |
| `msglvl` | 1: print the statistics of PARDISO | 0 |

The demo `demo/research/solidmech/smallstrain/elasticity/winklerLPanel/pardiso` uses this solver (see @ref demos).

## Apple Accelerate {#accelerate}

`AppleAccelerate` (jive::solver::AppleAccelerateSolver) uses the sparse
direct solvers of the Accelerate framework. It needs macOS 15.5 or later;
nothing has to be installed besides the command line tools. The makefile
detects macOS and then defines `OSX`, which adds the solver to every build:

```sh
cd build
make opt -j4                      # build/eagle-opt, with Accelerate on macOS
```

As for PARDISO, a program built with `MPI=1` can only use it on one process.

```
solver =
{
  type           = "AppleAccelerate";
  factorization  = "LU";
  matrixOrdering = "metis";
};
```

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `factorization` | `LU`: non-symmetric (always works), `Cholesky`: symmetric positive definite, `LDLT`: symmetric indefinite, `QR`: non-symmetric, slower | `LU` |
| `matrixOrdering` | `amd`, `metis` or `default` (the choice of Accelerate) | `default` |
| `matrixScaling` | scale the matrix with the maximum norm; no effect with `QR`, always on with `LDLT` | false |
| `pivotTolerance` | threshold for pivoting, from 0 to 0.5, for `LU` and `LDLT` | 0.01 |

`LU` and `LDLT` do not report a singular matrix; the solver then only fails
if the residual does not meet `precision`.

The demo `demo/research/solidmech/smallstrain/elasticity/winklerLPanel/accelerate` uses this solver (see @ref demos).
