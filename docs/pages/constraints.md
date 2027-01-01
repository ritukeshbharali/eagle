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
`stepSize` in every step. In step n, with the factor \f$f_i\f$:

\f[
  u_i = f_i \, \bar{u}_n , \qquad \bar{u}_n = \bar{u}_{n-1} + \Delta\bar{u} .
\f]

| Property | Meaning |
|:---------|:--------|
| `nodeGroups` | node groups, one per condition |
| `dofs` | DOF type of each group |
| `factors` | factor of each group |
| `stepSize` | increment of `total` per step |

Under `AdaptiveStepping` the step size follows the increment of the
stepper, which replaces `stepSize` (see @ref adaptive_stepping).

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

## Arc-length control {#constraints_arclength}

`DispArclen` and `ConstLoadArclen` are the boundary condition models of the
`FlexArclen` solver. They are described with it in @ref arclength.

## Ties for parallel runs {#constraints_parallel}

In a parallel run, `DispArclen` and `PeriodicityConstraints` need tied
nodes in the `.data` file, for example `ux[40:44] = ux[3];`. See
@ref parallel_ties and @ref parallel_periodic (`docs/pages/parallel.md`).

## PeriodicityConstraints {#periodicityconstraints}

`PeriodicityConstraints` (PeriodicityConstraintsModel) ties the nodes of two
groups by

\f[
  \boldsymbol{u}_a = \mathbf{H} \, \boldsymbol{u}_b + \boldsymbol{L} ,
\f]

with a the slave and b the master node. It covers periodic boundary
conditions (H = I), cyclic symmetry (H is a rotation) and any other
linear relation. The nodes are paired by their coordinates, so the meshes
of the two groups must match; the order of the nodes does not matter. Node
a belongs to the node b with

\f[
  \boldsymbol{x}_a = \mathbf{Q} \, (\boldsymbol{x}_b - \boldsymbol{c}) + \boldsymbol{c} + \boldsymbol{t} ,
\f]

where c is the `center` and t the `translation`. Q is the identity for
`Periodic`, the rotation H for `Cyclic` and `positionMap` for `Linear`. For
a cyclic sector with the angle θ about the z axis

\f[
  \mathbf{H} = \begin{bmatrix} \cos\theta & -\sin\theta & 0 \\ \sin\theta & \cos\theta & 0 \\ 0 & 0 & 1 \end{bmatrix} .
\f]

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

In a parallel run, both nodes of a pair must be on the same process: tie
them in the `.data` file, see @ref parallel_periodic.

Example: `demo/research/solidmech/finitestrain/elasticity/rotor67`.
