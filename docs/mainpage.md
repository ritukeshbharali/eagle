# eagle {#mainpage}

**eagle** is a C++ finite element analysis program built on the
[jem/jive 3.0](https://software.dynaflow.com/jive/) libraries. It covers
small and large strain continua, temperature-dependent elasticity and
plasticity, gradient damage, phase-field fracture and poromechanics.

| I want to ... | Go to |
|:--------------|:------|
| build eagle and run a first analysis | @subpage getting_started |
| look up a model, material, load, constraint or solver | @subpage user_guide |
| start from a working example | @subpage demos |
| find my way in the code, or add a test | @subpage developer_guide |

The class and file documentation is generated from the docstrings in
`include/` and `src/`. The pages describe the input and the main
equations; the class pages also give the discrete forms and tangents.

## Common tasks {#further}

| Task | Pages |
|:-----|:------|
| choose a finite element model | @ref fem |
| choose a material | @ref materials |
| trace a snap-back | @ref arclength |
| run in parallel | @ref parallel |
| use PETSc, PARDISO or Accelerate | @ref linear_solvers |
| periodic cell or rotor sector | @ref periodicityconstraints |
| natural frequencies under load | @ref modal |
| plot load-displacement curves, open results in ParaView | @ref output |
