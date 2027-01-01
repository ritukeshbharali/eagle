# Solving {#solvers}

| Page | Contents |
|:-----|:---------|
| @subpage nonlinear | `BFGS`, `AdaptiveStepping`, bounds |
| @subpage arclength | `FlexArclen` with `DispArclen` or `ConstLoadArclen` |
| @subpage linear_solvers | jive's solvers, PETSc, PARDISO, Accelerate |
| @subpage modal | natural frequencies of the loaded structure |

The solver is a module in `extraModules`, run before the output modules.
Besides jive's own solvers (`Nonlin`, `Arclen`, ...) eagle provides
`BFGS`, `FlexArclen`, `AdaptiveStepping` and `Modal`.

## Which solver? {#which_solver}

| Problem | Solver |
|:--------|:-------|
| linear, or mildly nonlinear | `Nonlin` |
| nonlinear with difficult steps | `Nonlin` or `BFGS` inside `AdaptiveStepping` |
| phase-field fracture without coupling blocks | `BFGS` inside `AdaptiveStepping` |
| snap-back, load can be scaled | `FlexArclen` with `DispArclen` |
| snap-back, constant load (fluid injection) | `FlexArclen` with `timeStepBased = true` and `ConstLoadArclen` |

These solve, in every step, the equilibrium

\f[
  \mathbf{r}(\mathbf{a}) = \mathbf{f}_{ext} - \mathbf{f}_{int}(\mathbf{a}) = \mathbf{0} ,
\f]

and each iteration needs a linear solver, given in the `solver` block
inside the module.
