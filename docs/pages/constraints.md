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
| `loaded` | index of the loaded node group; the others get u = 0. If it is left out, `loads` is used |
| `loads` | point loads instead of a loaded group: `{ loadTable = "name"; }`, a NodeTable of the unit load. `dispIncr` is then an increment of the load scale |
| `imaster` | optional one-node group: the master node (default: the first node of the loaded group; in a parallel run the one with the lowest number) |

@warning For a parallel run, a loaded group with more than one node must
be tied in the `.data` file. See @ref parallel_ties.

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

### Ties for parallel runs {#parallel_ties}

`DispArclen` ties the loaded nodes to one master node, so all of them must
be on the same process. When jive partitions the mesh (`mpart`), it can
divide the group over several processes. The run then stops with:

```
the loaded node group is divided over several processes; tie its nodes in
the input file
```

`mpart` keeps nodes together that are connected by a constraint. So tie
all loaded nodes to one of them, for the loaded DOF, in the `.data` file.
For a group with the nodes 3, 4 and 40 to 43, loaded in `ux`:

```
<NodeConstraints>

  ux[4]     = ux[3];
  ux[40:44] = ux[3];

</NodeConstraints>
```

- A range does not include its last number: `40:44` is 40 to 43.
- Do not tie the first node (3) to itself.
- Comments in a `.data` file are written as `<!-- ... -->`, not `//`.

| Case | Ties needed |
|:-----|:------------|
| one process | no |
| parallel, loaded group with one node | no |
| parallel, loaded group with more nodes | **yes** |
| parallel, point loads (`loads`) | no |
| `Dirichlet` instead of `DispArclen` | no |

The ties only guide the partitioning: `DispArclen` replaces them by its
own constraints. The same `.data` file can be used on one process, with
the same results. If the mesh is made again, check the node numbers.

A run without ties may work by chance, if the group happens to end up on
one process; with another number of processes it can stop.

Example: `demo/research/solidmech/smallstrain/phasefield/taperBarFlexArclen/petsc`.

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
