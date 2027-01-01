# Parallel runs {#parallel}

Build with `MPI=1` (see @ref build) and start the program with `mpirun`.
The model input stays the same as in a serial run:

```sh
cd build
make opt PETSC=1 MPI=1

cd ../demo/research/solidmech/smallstrain/elasticity/winklerLPanel/petsc
mpirun -n 4 ../../../../../../../build/eagle-mpi-opt problem.pro
```

Checklist:

1. Use a linear solver that supports parallel runs: PETSc (see
   @ref petsc) or an iterative solver of jive (e.g. `AGMRES`). PARDISO and
   Accelerate solve on one process only.
2. With `DispArclen`, tie the nodes of the loaded group if it has more
   than one node, see @ref parallel_ties.
3. With `PeriodicityConstraints`, tie each slave to its master, see
   @ref parallel_periodic.
4. Set `mpart.mapFile = ""`, so that no old partitioning is reused.
5. Open the `.pvd` file in ParaView: it lists the parts of all processes
   (see @ref paraview).

"Mesh partition summary" in the log shows that a run is parallel.

## The right mpirun {#mpirun}

Run the program with the MPI that was used to compile it (eagle, Jem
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

## Ties for parallel runs {#parallel_ties}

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

## Periodic and cyclic constraints {#parallel_periodic}

Both nodes of a pair of `PeriodicityConstraints` must be on the same process. Tie
each slave to its master in the `.data` file, for one DOF, so that `mpart`
keeps them together (as in @ref parallel_ties). The model replaces a tie
between the same DOF of two nodes that it ties itself.

```
<NodeConstraints>

  ux[17] = ux[1];     <!-- slave and master -->
  ux[34] = ux[18];

</NodeConstraints>
```

@warning jive drops a tie whose master is prescribed in the `.data` file,
so `mpart` can separate such a pair and the run stops with an error.
Prescribe the tied nodes with a `Dirichlet` model instead, before this
model (for a fixed node with `stepSize = 0.`).
