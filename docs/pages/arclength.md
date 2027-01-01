# Arc-length control {#arclength}

Arc-length control follows the equilibrium path through a snap-back, where
load and displacement both decrease. In eagle it takes three parts:

| Part | Input | Where |
|:-----|:------|:------|
| solver | `FlexArclen` | `extraModules`, see @ref flexarclen |
| boundary conditions | `DispArclen` or `ConstLoadArclen` | `models`, after the finite element model |
| dissipated energy | `arcLenMode = true` in `PhaseFracture` or `SaturatedPorousFracture` | the finite element model; not needed for other models with `DispArclen` |

## Equations {#arclength_equations}

The load scale \f$\lambda\f$ of a unit load \f$\hat{\mathbf{f}}\f$ becomes
an unknown, and the energy dissipated in the step is prescribed:

\f[
  \mathbf{f}_{ext} + \lambda \hat{\mathbf{f}} - \mathbf{f}_{int}(\mathbf{a}) = \mathbf{0} , \qquad
  \Delta\mathcal{E}(\mathbf{a}, \lambda) - \Delta\tau = 0 ,
\f]

with \f$\Delta\tau\f$ the energy increment (path parameter) of the step. A
phase-field model supplies the dissipated energy

\f[
  \Delta\mathcal{E} = \int_\Omega \left( g(\phi_0) - g(\phi) \right) \Psi^+ \, d\Omega ,
\f]

with \f$\phi_0\f$ the phase field of the last step. Otherwise it is
computed from the load and the displacement of the loaded DOF, with the
index 0 for the last step:

\f[
  \Delta\mathcal{E} = \tfrac{1}{2} \, \hat{\mathbf{f}}^T
    \left( \lambda_0 \, \Delta\mathbf{a} - \Delta\lambda \, \mathbf{a}_0 \right) .
\f]

This is the released energy if the material unloads elastically to the
origin, as with damage.

With `ConstLoadArclen` the load stays constant and the time step
\f$\Delta t\f$ takes the place of \f$\lambda\f$:

\f[
  \mathbf{f}_{ext} - \mathbf{f}_{int}(\mathbf{a}, \Delta t) = \mathbf{0} , \qquad
  \Delta\mathcal{E}(\mathbf{a}) - \Delta\tau = 0 .
\f]

## Flexible arc-length {#flexarclen}

`FlexArclen` (FlexArclenModule) starts under displacement control
(`nonLin`, a jive `Nonlin` module) and switches to dissipation based
arc-length control (`arcLen`, a jive `Arclen` module) when dissipation
becomes significant or convergence difficult, and back when the
response hardens. The strategy is decided with the `DispArclen` model
(see @ref disparclen); for phase-field fracture, set `arcLenMode =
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

## DispArclen {#disparclen}

`DispArclen` (DispArclenModel, with DispArclenBCs) is used with the
`FlexArclen` solver. It starts with displacement control of one loaded
node group and switches to dissipation based arc-length control when
the energy released in a step exceeds `swtEnergy`, or when a step needs
more than `swtIter` iterations. Under arc-length control the loaded DOFs
are tied to a master DOF that carries a scaled unit load.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `dispIncr` | displacement increment | required |
| `initDisp` | initial displacement | 0 |
| `minDispIncr` | smallest displacement increment | \|`dispIncr`\| |
| `optIter` | optimal number of iterations, for the step size | 4 |
| `minIncr`, `maxIncr` | bounds of the energy increment | 1e-3, 10 |
| `swtEnergy` | released energy above which to switch to arc-length control | no switch |
| `swtIter` | iterations above which to switch | 100 |
| `reduction` | factor for a failed step | 0.55 |
| `preferDisp` | switch back to displacement control when the load increases | false |
| `maxDisp` | stop when the displacement exceeds this value | no limit |
| `maxTotalDiss` | stop when the total dissipation exceeds this value | no limit |
| `constraints` | the boundary conditions, below | — |

The `constraints` block:

| Property | Meaning |
|:---------|:--------|
| `nodeGroups` | node groups with a boundary condition |
| `dofs` | DOF type of each node group |
| `loaded` | index of the loaded node group; the others get u = 0. If it is left out, `loads` is used |
| `loads` | point loads instead of a loaded group: `{ loadTable = "name"; }`, a NodeTable of the unit load. `dispIncr` is then an increment of the load scale |
| `imaster` | optional one-node group: the master node (default: the first node of the loaded group; in a parallel run the one with the lowest number) |

@warning For a parallel run, a loaded group with more than one node must
be tied in the `.data` file. See @ref parallel_ties.

Step sizes: under displacement control du·0.5^((n − optIter)/4), at most
`dispIncr`; under arc-length control ΔE·1.2 if n < optIter, otherwise
ΔE·0.5^((n − optIter)/4), within [`minIncr`, `maxIncr`].

Under arc-length control the dissipated energy comes from the finite
element model if it supplies it (`PhaseFracture` with `arcLenMode =
true`). Otherwise, and in the displacement controlled steps of
`PhaseFracture`, it is computed from the load and displacement of the
loaded DOF.

```
cons =
{
  type      = "DispArclen";
  dispIncr  = 1.e-2;
  optIter   = 5;
  minIncr   = 1.e-6;
  maxIncr   = 5.e-3;
  swtEnergy = 5.e-3;
  swtIter   = 10;

  constraints =
  {
    nodeGroups = [ "RightNodes" ];
    dofs       = [ "ux" ];
    loaded     = 0;
  };
};
```

## ConstLoadArclen {#constlstarclen}

`ConstLoadArclen` (ConstLoadArclenModel) is the boundary condition
model of `FlexArclen` with `timeStepBased = true` (TSArclenModule), for
problems whose external load cannot be scaled, such as fluid injection
in hydraulic fracturing. The load stays constant; under arc-length
control the time step is computed so that the energy dissipated in a
step equals the path parameter. The finite element model supplies the
dissipated energy and the unit load (`SaturatedPorousFracture` with
`arcLenMode = true`), so `ConstLoadArclen` must come after it.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `optIter` | optimal number of iterations, for the path parameter | 4 |
| `minIncr`, `maxIncr` | bounds of the dissipated energy per step | 1e-3, 10 |
| `swtEnergy` | dissipated energy above which to switch to arc-length control | no switch |
| `swtIter` | iterations above which to switch (if the step dissipates more than `minIncr`) | 10 |
| `reduction` | factor on the path parameter after a failed step | 0.55 |

A failed step is retried with smaller path parameters down to `minIncr`,
then under load control, and then with larger ones up to `maxIncr`. If all
fail, the run stops: give a smaller `minIncr` if smaller steps are needed.
