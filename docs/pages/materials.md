# Materials {#materials}

| Page | Materials |
|:-----|:----------|
| @subpage mat_elasticity | `Hooke` |
| @subpage mat_largestrain | `NeoHooke`, `StVenantKirchhoff` |
| @subpage mat_damage | `Damage` |
| @subpage mat_phasefield | `BourdinPhase`, `AmorPhase`, `MiehePhase`, `NeoHookePhase`, `MooneyRivlinPhase` |
| @subpage mat_temperature | `TDepHooke`, and what all temperature-dependent materials share |
| @subpage plasticity | `BISO`, `MISO`, `BKIN`, `MKIN` |

## Kinematics {#mat_kinematics}

All materials derive from Material. A material declares its kinematics,
which fixes the meaning of the arguments of Material::update():

| Kinematics | strain (input) | stress (output) | stiff (output) |
|:-----------|:---------------|:----------------|:---------------|
| `SMALL_STRAIN` | small strain ε | Cauchy stress σ | dσ/dε |
| `LARGE_STRAIN` | Green-Lagrange strain E | 2nd Piola-Kirchhoff stress S | dS/dE |

## Overview {#materials_research}

| Type name | Kinematics | 1D | 2D states | Models |
|:----------|:-----------|:---|:----------|:-------|
| `Hooke` | `SMALL_STRAIN` | yes | plane strain, plane stress, axisymmetric | small strain and updated Lagrangian continuum, `SaturatedPorous` |
| `NeoHooke`, `StVenantKirchhoff` | `LARGE_STRAIN` | no | plane strain, axisymmetric | `TotalLagrangianContinuum` |
| `Damage` | `SMALL_STRAIN` | yes | as `Hooke` | `GradientDamage`, `SmallStrainContinuum` (local) |
| `BourdinPhase` | `SMALL_STRAIN` | yes | as `Hooke` | `PhaseFracture`, `SaturatedPorousFracture`, `MoistureFracture` |
| `AmorPhase`, `MiehePhase` | `SMALL_STRAIN` | no | plane strain, axisymmetric | as `BourdinPhase` |
| `NeoHookePhase`, `MooneyRivlinPhase` | `LARGE_STRAIN` | no | plane strain, axisymmetric | `PhaseFracture`, `MoistureFracture` |
| `TDepHooke` | `SMALL_STRAIN` | yes | as `Hooke` | `TDepSmallStrainContinuum`, `TDepUpdatedLagrangianContinuum` |
| `BISO`, `MISO`, `BKIN`, `MKIN` | `SMALL_STRAIN` | yes | plane strain, axisymmetric | as `TDepHooke` |

All materials support 3D. A model can restrict the states further: for
example, `GradientDamage`, `SaturatedPorous` and `SaturatedPorousFracture`
are not axisymmetric, and `TDepUpdatedLagrangianContinuum` rejects plane
stress. The state is set with `state = "PLANE_STRAIN"` (default),
`"PLANE_STRESS"` or `"AXISYMMETRIC"`.

@anchor materials_commercial
The materials of the last two rows follow the
conventions of commercial finite element codes and derive from
TDepMaterial.

## Voigt convention {#voigt}

Stresses and strains are stored as vectors:

| Rank | Components |
|:-----|:-----------|
| 1D | `xx` |
| 2D | `xx, yy, zz, xy` (axisymmetric: `axial, rr, θθ, axial-r`; x = axial, y = radial) |
| 3D | `xx, yy, zz, xy, yz, zx` |

Strains use engineering shear components (γ_xy = 2 ε_xy, or 2 E_xy).
Stresses use tensor components, so that stress · strain is the
work-conjugate product.
