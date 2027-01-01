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

A failed step is retried with smaller path parameters down to `minIncr`,
then under load control, and then with larger ones up to `maxIncr`. If all
fail, the run stops: give a smaller `minIncr` if smaller steps are needed.

## PeriodicityConstraints {#periodicityconstraints}

`PeriodicityConstraints` (PeriodicityConstraintsModel) ties the nodes of two
groups by

u_a = H u_b + L,

with a the slave and b the master node. It covers periodic boundary
conditions (H = I), cyclic symmetry (H is a rotation) and any other
linear relation. The nodes are paired by their coordinates, so the meshes
of the two groups must match; the order of the nodes does not matter.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `dofs` | vector DOFs, transformed by H | `ux`, `uy`, `uz` |
| `scalarDofs` | DOFs without a direction (phase field, pressure), tied by u_a = u_b | none |
| `tolerance` | for matching nodes, relative to the size of the groups | 1e-6 |
| `constraints` | names of the constraint blocks | required, unless `micro = true` |
| `micro` | boundary conditions of an RVE, see below | false |

Each constraint block:

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `type` | `Periodic`, `Cyclic` or `Linear` | required |
| `slaveNodes`, `masterNodes` | node groups a and b | required |
| `L` | one entry per vector DOF: all numbers, or all functions of `i` and `t` as strings | 0 |
| `translation` | offset x_a − Q x_b between the groups | `Cyclic`: 0; otherwise from the node positions |
| `angle` | `Cyclic`: rotation from b to a in degrees, counterclockwise about the axis | this or `sectors` |
| `sectors` | `Cyclic`: number of sectors, angle = 360 / `sectors` | |
| `center` | `Cyclic`: a point on the axis | origin |
| `axis` | `Cyclic`, 3D: direction of the axis | z |
| `H` | `Linear`: the matrix, row by row | required |
| `positionMap` | `Linear`: matrix Q that maps the positions of b to a, row by row | identity |

A periodic cell under a growing strain, and a sector of a rotor:

```
cell = "PeriodicityConstraints"
{
  constraints = [ "lr", "bt" ];

  lr = "Periodic"
  {
    slaveNodes  = "RightNodes";
    masterNodes = "LeftNodes";
    L           = [ "1.e-3 * i", "0." ];
  };

  bt = "Periodic"
  {
    slaveNodes  = "TopNodes";
    masterNodes = "BottomNodes";
  };
};

rotor = "PeriodicityConstraints"
{
  constraints = [ "sector" ];

  sector = "Cyclic"
  {
    slaveNodes  = "UpperNodes";
    masterNodes = "LowerNodes";
    sectors     = 12;
  };
};
```

- The model must come after all other models that set constraints
  (`Dirichlet`); otherwise these can overwrite the ties.
- A node may be in several groups (corners), masters and slaves may be
  prescribed, and nodes on the axis of a sector may be in both groups.
  Contradictory constraints are an error.
- The ties leave some rigid body motions free: the translations of a
  periodic cell, the rotation about (and in 3D the translation along) the
  axis of a sector. Prevent these with other constraints.

In a parallel run, both nodes of a pair must be on the same process. Tie
each slave to its master in the `.data` file, for one DOF, so that `mpart`
keeps them together (as in @ref parallel_ties). The model replaces a tie
between the same DOF of two nodes that it ties itself.

```
<NodeConstraints>

  ux[17] = ux[1];     <!-- slave and master -->
  ux[34] = ux[18];

</NodeConstraints>
```

Example: `demo/research/solidmech/finitestrain/elasticity/rotor67`.

@warning jive drops a tie whose master is prescribed in the `.data` file,
so `mpart` can separate such a pair and the run stops with an error.
Prescribe the tied nodes with a `Dirichlet` model instead, before this
model (for a fixed node with `stepSize = 0.`).
