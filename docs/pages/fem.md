# Finite element models {#fem}

| Page | Models |
|:-----|:-------|
| @subpage continuum | small strain, total and updated Lagrangian, with or without nodal temperatures |
| @subpage fracture | gradient damage and phase-field fracture |
| @subpage poromech | consolidation, hydraulic fracturing, desiccation cracking |

## Overview {#fem_overview}

| Type name | Class | Kinematics | Materials |
|:----------|:------|:-----------|:----------|
| `SmallStrainContinuum` | SmallStrainContinuumModel | small strain, 1D / 2D (incl. axisymmetric) / 3D | `SMALL_STRAIN` |
| `TotalLagrangianContinuum` | TotalLagrangianContinuumModel | large strain, total Lagrangian, 2D (incl. axisymmetric) / 3D | `LARGE_STRAIN` |
| `GradientDamage` | GradientDamageModel | small strain, gradient enhanced damage, 1D / 2D / 3D (not axisymmetric) | `Damage` only |
| `PhaseFracture` | PhaseFractureModel | phase-field fracture; small or large strain, following the material | phase-field materials |
| `SaturatedPorous` | SaturatedPorousModel | small strain Biot consolidation (u, p), 1D / 2D / 3D (not axisymmetric) | `SMALL_STRAIN` |
| `SaturatedPorousFracture` | SaturatedPorousFractureModel | small strain hydraulic fracture (u, p, phi), 1D / 2D / 3D (not axisymmetric) | small strain phase-field materials |
| `MoistureFracture` | MoistureFractureModel | desiccation cracking (u, dw, phi); small or large strain, following the material, 1D / 2D (incl. axisymmetric) / 3D | phase-field materials |
| `TDepSmallStrainContinuum` | TDepSmallStrainContinuumModel | as `SmallStrainContinuum`, plus nodal temperatures | `SMALL_STRAIN` (temperature used by `TDep*` materials) |
| `TDepUpdatedLagrangianContinuum` | TDepUpdatedLagrangianContinuumModel | large strain, updated Lagrangian, Hencky strain and Cauchy stress, plus nodal temperatures, 2D (incl. axisymmetric) / 3D | `SMALL_STRAIN` (gets the Hencky strain) |

The `TDep*` models are continuum models that also pass a temperature to
the material.

Each continuum model checks the material's kinematics when it is
created and rejects materials of the wrong kind. Boundary conditions
and loads are models too: see @ref constraints and @ref loads; the
`Lodi` model is described in @ref output.

The large strain models check in every integration point that the
element is not turned inside out (det F > 0, and F_θθ > 0 if
axisymmetric). If it is, they throw an exception, and an adaptive
stepper retries with a smaller step.

## Matrix symmetry {#matrix_symmetry}

Set `matrix.symmetric` in the `Matrix` model according to the tangent:

| Model | matrix.symmetric |
|:------|:-------------------|
| `SmallStrainContinuum`, `TDepSmallStrainContinuum` | `true`; `false` with the material `Damage` |
| `TotalLagrangianContinuum` | `true` |
| `TDepUpdatedLagrangianContinuum` | `false` |
| `GradientDamage` | `false` |
| `PhaseFracture` | `true`; `false` with `keepOffDiags = true` |
| `SaturatedPorous` | `true` |
| `SaturatedPorousFracture`, `MoistureFracture` | `false` |

The linear solver must fit too: conjugate gradients, `Cholesky` and the
symmetric `mtype` of PARDISO are only for symmetric matrices.

## Combining models {#multi_model}

All models are combined in a `Multi` model inside a `Matrix` model:

```
model = "Matrix"
{
  matrix.type = "FEM";

  model = "Multi"
  {
    models = [ "bulk", "cons", "lodi" ];

    bulk = "SmallStrainContinuum" { elements = "DomainElems"; shape = { ... }; material = { ... }; };
    cons = "Dirichlet"            { ... };
    lodi = "Lodi"                 { group = "RightNodes"; };
  };
};
```
