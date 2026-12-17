# Demos {#demos}

Demos of the research models are in `demo/research/`; demos of the
commercial-style (ANSYS-like) models are in `demo/commercial/`. Every
demo states its expected results in the header of its `problem.pro`.

## Research demos {#demos_research}

Paths are relative to `demo/research/solidmech/`. The demos are grouped
by kinematics: `smallstrain/` (`SMALL_STRAIN` materials) and
`finitestrain/` (`LARGE_STRAIN` materials, total Lagrangian). `loads/`
holds the demos of the load models.

### Small strain {#demos_smallstrain}

| Demo | Shows | Model | Material |
|:-----|:------|:------|:---------|
| `smallstrain/elasticity/winklerLPanel` | L-shaped panel | `SmallStrainContinuum` | `Hooke` |
| `smallstrain/elasticity/thickCylinder` | Lamé thick-walled cylinder, axisymmetric | `SmallStrainContinuum` | `Hooke` |
| `smallstrain/damage/taperbar` | tapered bar under tension | `GradientDamage` | `Damage` |
| `smallstrain/phasefield/taperbar` | tapered bar, AT2 phase-field fracture; `AdaptiveStepping` (reducing only) | `PhaseFracture` | `AmorPhase` |
| `smallstrain/phasefield/taperbarFlexArclen` | same bar, traced through snap-back with `FlexArclen` and `DispArclen` (`arcLenMode`, `keepOffDiags`) | `PhaseFracture` | `AmorPhase` |
| `smallstrain/phasefield/sent` | single edge notched specimen under tension, AT2; `BFGS` in `AdaptiveStepping` (reducing only) | `PhaseFracture` | `MiehePhase` |
| `smallstrain/phasefield/sentFlexArcLength` | same specimen, traced with `FlexArclen` and `DispArclen` (`arcLenMode`, `keepOffDiags`) | `PhaseFracture` | `BourdinPhase` |
| `smallstrain/phasefield/lpanelFlexArclen` | Winkler L-panel, PF-CZM (`czmCornelissen`); `FlexArclen` and `DispArclen` | `PhaseFracture` | `AmorPhase` |
| `smallstrain/phasefield/rots3ptBendingFlexArclen` | Rots notched beam in three-point bending, PF-CZM (`czmCornelissen`); `FlexArclen` and `DispArclen` | `PhaseFracture` | `MiehePhase` |
| `smallstrain/phasefield/sensFlexArclen` | single edge notched specimen under shear, AT2; `FlexArclen` and `DispArclen` | `PhaseFracture` | `MiehePhase` |

### Finite strain {#demos_finitestrain}

Each uses the mesh of its small strain counterpart.

| Demo | Shows | Model | Material |
|:-----|:------|:------|:---------|
| `finitestrain/hyperelasticity/winklerLPanel` | L-shaped panel, large deformation | `TotalLagrangianContinuum` | `NeoHooke` |
| `finitestrain/hyperelasticity/thickCylinder` | cylinder inflation, axisymmetric | `TotalLagrangianContinuum` | `NeoHooke` |
| `finitestrain/phasefield/taperbar` | tapered bar, AT2; `FlexArclen` and `DispArclen` | `PhaseFracture` | `NeoHookePhase` |
| `finitestrain/phasefield/rots3ptBending` | Rots notched beam in three-point bending, PF-CZM (`czmCornelissen`); `FlexArclen` and `DispArclen` | `PhaseFracture` | `NeoHookePhase` |

### Loads {#demos_loads}

| Demo | Shows | Model | Material |
|:-----|:------|:------|:---------|
| `loads/gravityDam` | dam on rock: self-weight (`BodyLoad`) and rising water (`SurfaceLoad`); `AdaptiveStepping` (fixed) | `SmallStrainContinuum` | `Hooke` |

## Commercial demos {#demos_commercial}

Paths are relative to `demo/commercial/solidmech/`.

| Demo | Shows | Model | Material |
|:-----|:------|:------|:---------|
| `thermal/heatedBar` | 1D bar, free thermal expansion; nodal temperatures from two NodeTables | `TDepSmallStrainContinuum` | `TDepHooke`, E(T) and α(T) |
| `thermal/constrainedPlate` | plane stress plate, edges held, uniform heating | `TDepSmallStrainContinuum` | `TDepHooke`, E(T) |
| `plasticity/indeterminateBar` | 1D bar fixed at both ends, displacement cycle at an inner point, T = 300 | `TDepSmallStrainContinuum` | `BISO`, tables in T |
| `plasticity/heatedPlate` | 3D plate held in its plane, heated 20 → 420 → 20; Bauschinger effect on cooling | `TDepSmallStrainContinuum` | `BKIN`, α |
| `plasticity/tensileHeating` | 3D uniaxial tension, heating at constant strain (stress relaxation), more tension | `TDepSmallStrainContinuum` | `MISO`, curves at 20 and 400 |
| `plasticity/cyclicRod` | axisymmetric rod, cyclic tension-compression (Masing loop) at T = 210 | `TDepSmallStrainContinuum` | `MKIN`, curves at 20 and 400 |

Each plasticity demo has a closed-form solution, given in the comment
of its `problem.pro`; `plasticity/closedForm.py` computes it. The
displacement cycles use the jive models `LoadScale` and `Constraints`
(a constraint table scaled by a function of time).
