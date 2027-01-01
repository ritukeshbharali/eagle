# Natural frequencies {#modal}

`Modal` (ModalModule) computes the natural frequencies closest to zero about
the last converged state, with the stress stiffening of the large strain
models. It uses the eigenvalue solvers of SLEPc, so it needs a build with
`PETSC=1` (see @ref petsc) and a PETSc configured with `--download-slepc`. For
a SLEPc in another place, set `SLEPC_PREFIX`. The other solvers can be of any
type.

## Equations {#modal_equations}

Small undamped vibrations about the converged state solve

\f[
  \mathbf{M} \, \ddot{\mathbf{a}} + \left( \mathbf{K} - \Omega^2 \mathbf{M} \mathbf{P} \right) \mathbf{a} = \mathbf{0} .
\f]

With \f$\mathbf{a}(t) = \boldsymbol{\phi} \, e^{i \omega t}\f$ this is the
eigenvalue problem

\f[
  \left( \mathbf{K} - \Omega^2 \mathbf{M} \mathbf{P} \right) \boldsymbol{\phi}
  = \omega^2 \, \mathbf{M} \, \boldsymbol{\phi} .
\f]

- \f$\mathbf{K}\f$ is the tangent matrix of the last converged state. In a
  large strain model it contains the geometric stiffness, so tension
  (for example from the centrifugal force) raises the frequencies.
- \f$\mathbf{M}\f$ is the consistent mass matrix. It needs the density `rho` of the
  material.
- \f$\Omega\f$ is the angular velocity `omega`, and \f$\mathbf{P}\f$
  projects the displacements (and nothing else) on the plane normal to the
  unit vector \f$\boldsymbol{n}\f$
  along `axis`, for each node:

\f[
  \mathbf{P}_{node} = \boldsymbol{I} - \boldsymbol{n} \otimes \boldsymbol{n} .
\f]

The term with \f$\Omega^2\f$ is the spin softening: the centrifugal force
\f$\rho \, \Omega^2 \boldsymbol{r}_\perp\f$ grows with the radial
displacement. The Coriolis force
\f$2 \, \Omega \, \mathbf{G} \, \dot{\mathbf{a}}\f$, with a skew-symmetric
\f$\mathbf{G}\f$, is neglected.

**Constraints.** The modes satisfy the constraints without their right-hand
sides. With \f$\boldsymbol{\psi}\f$ the DOFs that are not slaves,
\f$\boldsymbol{\phi} = \mathbf{C} \boldsymbol{\psi}\f$, and SLEPc solves

\f[
  \mathbf{C}^T \left( \mathbf{K} - \Omega^2 \mathbf{M} \mathbf{P} \right) \mathbf{C} \, \boldsymbol{\psi}
  = \omega^2 \, \mathbf{C}^T \mathbf{M} \mathbf{C} \, \boldsymbol{\psi} .
\f]

**Symmetry.** The symmetric part
\f$\tfrac{1}{2} (\mathbf{A} + \mathbf{A}^T)\f$ of the matrix
\f$\mathbf{A}\f$ on the left is used, which matters if \f$\mathbf{K}\f$ is
not symmetric. The error of the
frequencies is of second order in the part that is left out.

**Solver.** The default looks for the \f$\omega^2\f$ closest to zero with
shift-and-invert at zero: with \f$\mathbf{B}\f$ the
matrix on the right, the \f$\theta\f$ of largest magnitude in

\f[
  \mathbf{A}^{-1} \mathbf{B} \, \boldsymbol{\psi} = \theta \, \boldsymbol{\psi} , \qquad
  \theta = \frac{1}{\omega^2} .
\f]

**Frequencies.** The output is in cycles per unit of time; a negative value
means that the state is unstable (\f$\omega^2 < 0\f$):

\f[
  f = \mathrm{sign}(\omega^2) \, \frac{\sqrt{\vert\omega^2\vert}}{2 \pi} .
\f]

## Input {#modal_input}

Put the module after the solver in `extraModules`, and give the
`Matrix` model a mass matrix:

```
model = "Matrix"
{
  matrix.type = "FEM";
  matrix2     = { type = "FEM"; symmetric = true; };
  ...
};

modal = "Modal"
{
  when  = "abs( i - 10 ) < 0.5";   // only at step 10
  count = 3;
  omega = "1680.";                 // spin softening
};
```

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `count` | number of frequencies | 1 |
| `when` | condition on the step `i` and the time `t` | every step |
| `omega` | angular velocity, a function of `i` and `t`: adds the spin softening −Ω²M normal to the axis | none |
| `axis` | rotation axis | [0, 0, 1] |
| `precision`, `maxIter` | of the eigenvalue solver | 1e-8, 100 |
| `options` | SLEPc options, as on a command line | none |
| `prefix` | prefix for the options of this module | none |

The default is the Krylov-Schur method with shift-and-invert at zero, which
factorizes the matrix with SuperLU_DIST. Some `options`:

| Options | Effect |
|:--------|:-------|
| `-eps_type subspace`, `-eps_type lobpcg`, ... | another eigenvalue solver |
| `-eps_ncv 40` | larger subspace |
| `-st_ksp_type cg -st_pc_type hypre` | iterative solver in place of the factorization |
| `-eps_view`, `-eps_monitor` | print the settings, the convergence |

## Output and limits {#modal_output}

The `Sample` module can write `<module name>.freq[k]`, in cycles per unit of
time.

With `Cyclic` constraints only the modes in which all sectors move alike
(harmonic index 0) are found.

For the blade of NASA Rotor 67, clamped at the hub and at rest, the first three
frequencies are 374, 1021 and 1721 Hz. A published finite element model gives
369, 994 and 1730 Hz (see the demo).

Example: `demo/research/solidmech/finitestrain/elasticity/rotor67`.
