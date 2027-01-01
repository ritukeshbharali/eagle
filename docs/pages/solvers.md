# Solvers and stepping {#solvers}

The solver is a module in `extraModules`, run before the output modules.
Besides jive's own solvers (`Nonlin`, `Arclen`, ...) eagle provides
`BFGS`, `FlexArclen`, `AdaptiveStepping` and `Modal`.

All nonlinear solvers accept `bounds` to keep a DOF type within limits,
for example the phase field:

```
bounds = [ "b1" ];
b1     = { dofType = "phi"; lowerBound = 0.; upperBound = 1.; };
```

## BFGS {#bfgs}

`BFGS` (BFGSModule) is a Newton-Raphson or quasi-Newton (BFGS) solver
with optional line search and bounds. `reformIter` is the number of BFGS
updates before the matrix is formed again; 0 gives Newton-Raphson.

```
solver = "BFGS"
{
  precision   = 1.e-4;
  maxIter     = 100;
  reformIter  = 10;
  lineSearch  = false;
  solver.type = "SkylineLU";
};
```

## Flexible arc-length {#flexarclen}

`FlexArclen` (FlexArclenModule) starts under displacement control
(`nonLin`, a jive `Nonlin` module) and switches to dissipation based
arc-length control (`arcLen`, a jive `Arclen` module) when dissipation
becomes significant or convergence difficult, and back when the
response hardens. The strategy is decided with the `DispArclen` model
(see @ref constraints); for phase-field fracture, set `arcLenMode =
true` in `PhaseFracture`.

```
solver =
{
  type = "FlexArclen";

  nonLin =
  {
    precision   = 1.e-4;
    maxIter     = 10;
    solver.type = "SkylineLU";
  };

  arcLen =
  {
    precision   = 1.e-4;
    maxIter     = 50;
    deltaCons   = false;
    model       = none;     // the arc-length function comes from the main model
    solver.type = "SkylineLU";
  };
};
```

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `timeStepBased` | use `tsArcLen` (TSArclenModule, the time step as the arc-length unknown) in place of `arcLen` | false |
| `doTmpNonlin` | finish a converged but not accepted arc-length step under displacement control | false |
| `keepLargeTmp` | keep a temporary displacement control solution with a large dissipation | true |
| `writeStats` | write the counters to `flex.stats` | false |

A failed step is retried with temporary displacement control off, with
a smaller step, with the other solver, with a larger energy increment,
and without the residual based switch, in that order.

@note The matrix of `PhaseFracture` with `keepOffDiags = true` is not
symmetric: set `matrix.symmetric = false`.

@warning In a parallel run, tie the nodes of the loaded group in the
`.data` file if there is more than one (see @ref parallel_ties).

## Natural frequencies {#modal}

`Modal` (ModalModule) computes the natural frequencies closest to zero about
the last converged state, with the stress stiffening of the large strain
models. It uses the eigenvalue solvers of SLEPc, so it needs a build with
`PETSC=1` (see @ref petsc) and a PETSc configured with `--download-slepc`. For
a SLEPc in another place, set `SLEPC_PREFIX`. The other solvers can be of any
type. Put the module after the solver in `extraModules`, and give the `Matrix` model a mass matrix:

```
model = "Matrix"
{
  matrix.type = "FEM";
  matrix2     = { type = "FEM"; symmetric = true; };
  ...
};

modal = "Modal"
{
  when  = "abs( i - 10 ) < 0.5";   // only at step 10
  count = 3;
  omega = "1680.";                 // spin softening
};
```

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `count` | number of frequencies | 1 |
| `when` | condition on the step `i` and the time `t` | every step |
| `omega` | angular velocity, a function of `i` and `t`: adds the spin softening −Ω²M normal to the axis | none |
| `axis` | rotation axis | [0, 0, 1] |
| `precision`, `maxIter` | of the eigenvalue solver | 1e-8, 100 |
| `options` | SLEPc options, as on a command line | none |
| `prefix` | prefix for the options of this module | none |

The default is the Krylov-Schur method with shift-and-invert at zero, which
factorizes the matrix with SuperLU_DIST. Some `options`:

| Options | Effect |
|:--------|:-------|
| `-eps_type subspace`, `-eps_type lobpcg`, ... | another eigenvalue solver |
| `-eps_ncv 40` | larger subspace |
| `-st_ksp_type cg -st_pc_type hypre` | iterative solver in place of the factorization |
| `-eps_view`, `-eps_monitor` | print the settings, the convergence |

The matrices are reduced to the DOFs that are not slaves of constraints. Of a
non-symmetric matrix the symmetric part is used.

The `Sample` module can write `<module name>.freq[k]`, in cycles per unit of
time. A negative value means that the state is unstable. The Coriolis force
is neglected.

With `Cyclic` constraints only the modes in which all sectors move alike
(harmonic index 0) are found.

For the blade of NASA Rotor 67, clamped at the hub and at rest, the first three
frequencies are 374, 1021 and 1721 Hz. A published finite element model gives
369, 994 and 1730 Hz (see the demo).

Example: `demo/research/solidmech/finitestrain/elasticity/rotor67`.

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

@note Run the program with the MPI that was used to compile it (eagle, Jem
and PETSc must use the same one). For an Open MPI from the system packages,
the launcher is `/usr/bin/mpirun`. If
Intel MPI or another MPI is also loaded in the environment (oneAPI's
`setvars.sh`, for example, puts Intel MPI first on the `PATH`), give the
full path of the launcher, e.g. for the demo
`poromech/saturatedPoroFracture/wickOneFrac/linear/petsc`:
@code{.sh}
/usr/bin/mpirun -n 4 ../../../../../../../build/eagle-mpi-opt problem.pro
@endcode
With the wrong `mpirun`, each process runs the whole problem alone, and the
Paraview module writes only `_p0` files. `mpirun --version` shows which MPI
is used.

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

## Adaptive stepping {#adaptive_stepping}

`AdaptiveStepping` (AdaptiveSteppingModule) wraps a solver (`Nonlin`,
`BFGS`, ...) and controls the load or time increment. With n the
iterations of the last step:

| `adaptivity` | Next increment |
|:-------------|:---------------|
| `adaptive` (default) | dt·0.5^((n − optIter)/4) |
| `crisfield` | dt·(optIter / n)^exponent |
| `reduce` | dt: the step only becomes smaller |
| `fixed` | `startIncr`; a cut after a failure lasts one step |

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `startIncr` | first increment | 1 |
| `minIncr`, `maxIncr` | bounds of the increment | startIncr·1e-3, startIncr |
| `reduction` | factor after a failed step, in (0, 1) | 0.45 |
| `optIter` | target number of iterations | 5 |
| `exponent` | exponent of `crisfield` | 0.5 |
| `tryLarger` | try larger steps once `minIncr` failed | true for `adaptive` |
| `reduceStep` | steps after which the increment is multiplied by `reduction` | none |
| `timeMax` | end time | none |
| `writeStats`, `statsFile` | write statistics | false, `flex.stats` |
| `solver` | the wrapped solver | — |

The increment is passed to the models (`Dirichlet` uses it as its step
size). Exceptions of the solver count as a failed step, except input
errors, which stop the run.

```
solver = "AdaptiveStepping"
{
  adaptivity = "reduce";
  startIncr  = 1.e-2;
  minIncr    = 1.e-8;
  reduction  = 0.005;
  reduceStep = 27;

  solver = "Nonlin"
  {
    precision   = 1.e-3;
    maxIter     = 100;
    solver.type = "SkylineLU";
  };
};
```
