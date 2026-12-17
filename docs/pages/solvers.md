# Solvers and stepping {#solvers}

The solver is a module in `extraModules`, run before the output modules.
Besides jive's own solvers (`Nonlin`, `Arclen`, ...) eagle provides
`BFGS`, `FlexArclen` and `AdaptiveStepping`.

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
