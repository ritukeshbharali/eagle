# Nonlinear solvers and stepping {#nonlinear}

## Bounds {#bounds}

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

An iteration is

\f[
  \Delta\mathbf{a} = \tilde{\mathbf{K}}^{-1} \mathbf{r} , \qquad
  \mathbf{a} \leftarrow \mathbf{a} + s \, \Delta\mathbf{a} ,
\f]

with \f$s\f$ from the line search (1 without). For Newton-Raphson
\f$\tilde{\mathbf{K}}\f$ is the tangent matrix. BFGS keeps the factorized
matrix and corrects its inverse after each iteration. With
\f$\mathbf{r}_0\f$ the residual before the iteration, \f$\mathbf{r}\f$ the
one after it and \f$\Delta\mathbf{r} = \mathbf{r}_0 - \mathbf{r}\f$:

\f[
  \tilde{\mathbf{K}}^{-1} \leftarrow
    \left( \mathbf{I} - \mathbf{q} \mathbf{p}^T \right) \tilde{\mathbf{K}}^{-1}
    \left( \mathbf{I} - \mathbf{p} \mathbf{q}^T \right) ,
\f]

\f[
  \mathbf{p} = \Delta\mathbf{r} + \alpha \, \mathbf{r}_0 , \qquad
  \mathbf{q} = \frac{\Delta\mathbf{a}}{\Delta\mathbf{a}^T \Delta\mathbf{r}} , \qquad
  \alpha = \sqrt{ s \, \frac{\Delta\mathbf{a}^T \Delta\mathbf{r}}{\Delta\mathbf{a}^T \mathbf{r}_0} } .
\f]

The matrix is formed again after `reformIter` updates, or earlier if the
residual does not become smaller than `maxResIncr` times the smallest one
so far.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `precision` | tolerance for the scaled norm of the residual | 1e-3 |
| `maxIter` | largest number of iterations | 20 |
| `reformIter` | number of BFGS updates per matrix | 0 |
| `lineSearch` | use a line search | false |
| `maxIncr` | largest growth of the increment from one iteration to the next, without bounds | 10 |
| `maxResIncr` | see above | 0.99 |
| `solver` | the linear solver, see @ref linear_solvers | — |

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

## Adaptive stepping {#adaptive_stepping}

`AdaptiveStepping` (AdaptiveSteppingModule) wraps a solver (`Nonlin`,
`BFGS`, ...) and controls the load or time increment. With n the
iterations of the last step:

| adaptivity | Next increment |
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
