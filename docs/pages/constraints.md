# Constraints {#constraints}

Fixed supports (zero or constant values) are given in the
`NodeConstraints` block of the data file:

```
<NodeConstraints>
  ux[LeftNodes] = 0.0;
  uy[LeftNodes] = 0.0;
</NodeConstraints>
```

Values that change during the run are applied by a constraint model,
which must come after the finite element model in the `models` list.

## Dirichlet {#dirichlet}

`Dirichlet` (DirichletModel) prescribes, for node group i, the value
`factors[i] * total` on DOF type `dofs[i]`, where `total` grows by
`stepSize` in every step.

| Property | Meaning |
|:---------|:--------|
| `nodeGroups` | node groups, one per condition |
| `dofs` | DOF type of each group |
| `factors` | factor of each group |
| `stepSize` | increment of `total` per step |

Under `AdaptiveStepping` the step size follows the increment of the
stepper, which replaces `stepSize` (see @ref solvers).

```
cons =
{
  type       = "Dirichlet";
  nodeGroups = [ "RightNodes" ];
  dofs       = [ "ux" ];
  factors    = [ 1.0 ];
  stepSize   = 1.e-2;
};
```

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
| `loaded` | index of the loaded node group; the others get u = 0 |
| `imaster` | optional one-node group: the master node (default: the first node of the loaded group) |

Step sizes: under displacement control du·0.5^((n − optIter)/4), at most
`dispIncr`; under arc-length control ΔE·1.2 if n < optIter, otherwise
ΔE·0.5^((n − optIter)/4), within [`minIncr`, `maxIncr`].

The dissipated energy comes from the finite element model if it supplies
it (`PhaseFracture` with `arcLenMode = true`), otherwise from the load
and displacement of the loaded DOF.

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
