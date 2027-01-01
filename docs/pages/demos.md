# Demos {#demos}

Demos of the research models are in `demo/research/`, and demos of the
commercial-style models are in `demo/commercial/`. Below
these, the folders are sorted by physics, as in `src/fem/`.

Every demo folder has one subfolder per version (most have `serial/` and
`petsc/`), and each subfolder has exactly one `problem.pro`:

To run your first demo, see @ref first_analysis.

| Subfolder | Linear solver | Program |
|:----------|:--------------|:--------|
| `serial/` | built-in (SkylineLU, SparseLU), with the graphical windows if any | `eagle-opt` |
| `petsc/` | PETSc (SuperLU_DIST; CG with hypre in `winklerLPanel`), in parallel with MPI | `eagle-mpi-opt` (`make opt PETSC=1 MPI=1`, see @ref petsc) |
| `pardiso/` | Intel oneMKL PARDISO, multi-threaded (`winklerLPanel` only) | `eagle-opt` (`make opt PARDISO=1`, see @ref pardiso) |
| `accelerate/` | Apple Accelerate, on macOS (`winklerLPanel` only) | `eagle-opt` (`make opt` on macOS, see @ref accelerate) |

The versions share the `problem.mesh` and `problem.data` in the demo
folder (`../problem.data`), so they solve the same problem. A `petsc/`
version that needs ties between loaded nodes has its own
`problem.data` instead (see @ref demos_parallel). Reference results, if
any, are in a `results/` subfolder. Every demo states its expected
results in the header of its `serial/problem.pro`; the header of
`petsc/problem.pro` gives the command for a parallel run, e.g.

@code{.sh}
cd demo/research/solidmech/smallstrain/elasticity/winklerLPanel/petsc
/usr/bin/mpirun -n 2 ../../../../../../../build/eagle-mpi-opt problem.pro
@endcode

## Research demos {#demos_research}

Paths are relative to `demo/research/solidmech/`. The demos are grouped
by kinematics: `smallstrain/` (`SMALL_STRAIN` materials) and
`finitestrain/` (`LARGE_STRAIN` materials, total Lagrangian).

### Small strain {#demos_smallstrain}

| Demo | Shows | Model | %Material |
|:-----|:------|:------|:---------|
| `smallstrain/elasticity/winklerLPanel` | L-shaped panel | `SmallStrainContinuum` | `Hooke` |
| `smallstrain/elasticity/thickCylinder` | Lamé thick-walled cylinder, axisymmetric | `SmallStrainContinuum` | `Hooke` |
| `smallstrain/elasticity/gravityDam` | dam on rock: self-weight (`BodyLoad`) and rising water (`SurfaceLoad`); `AdaptiveStepping` (fixed) | `SmallStrainContinuum` | `Hooke` |
| `smallstrain/damage/3ptBending` | beam in three-point bending; live graph and viewer windows | `GradientDamage` | `Damage` |
| `smallstrain/damage/taperBar` | tapered bar under tension | `GradientDamage` | `Damage` |
| `smallstrain/phasefield/taperBar` | tapered bar, AT2 phase-field fracture; `AdaptiveStepping` (reducing only) | `PhaseFracture` | `AmorPhase` |
| `smallstrain/phasefield/taperBarFlexArclen` | same bar, traced through snap-back with `FlexArclen` and `DispArclen` (`arcLenMode`, `keepOffDiags`) | `PhaseFracture` | `AmorPhase` |
| `smallstrain/phasefield/sent` | single edge notched specimen under tension, AT2; `BFGS` in `AdaptiveStepping` (reducing only) | `PhaseFracture` | `MiehePhase` |
| `smallstrain/phasefield/sentFlexArclen` | same specimen, traced with `FlexArclen` and `DispArclen` (`arcLenMode`, `keepOffDiags`) | `PhaseFracture` | `BourdinPhase` |
| `smallstrain/phasefield/winklerLPanelFlexArclen` | Winkler L-panel, PF-CZM (`czmCornelissen`); `FlexArclen` and `DispArclen` | `PhaseFracture` | `AmorPhase` |
| `smallstrain/phasefield/rots3ptBendingFlexArclen` | Rots notched beam in three-point bending, PF-CZM (`czmCornelissen`); `FlexArclen` and `DispArclen` | `PhaseFracture` | `MiehePhase` |
| `smallstrain/phasefield/sensFlexArclen` | single edge notched specimen under shear, AT2; `FlexArclen` and `DispArclen` | `PhaseFracture` | `MiehePhase` |

### Finite strain {#demos_finitestrain}

Each uses the mesh of its small strain counterpart, except `rotor67`.

| Demo | Shows | Model | %Material |
|:-----|:------|:------|:---------|
| `finitestrain/elasticity/rotor67` | sector of the fan NASA Rotor 67 (disc and one of 22 blades), 3D `Hex20`: cyclic symmetry (`PeriodicityConstraints`), centrifugal force (`BodyLoad`) and natural frequencies up to the design speed (`Modal`), blade compared with a published finite element model; geometry of NASA TP-2879, meshed with gmsh by `scripts/meshes/rotor67/rotor67.py`; only `petsc/`, because `Modal` needs SLEPc | `TotalLagrangianContinuum` | `StVenantKirchhoff` |
| `finitestrain/hyperelasticity/winklerLPanel` | L-shaped panel, large deformation | `TotalLagrangianContinuum` | `NeoHooke` |
| `finitestrain/hyperelasticity/thickCylinder` | cylinder inflation, axisymmetric | `TotalLagrangianContinuum` | `NeoHooke` |
| `finitestrain/phasefield/taperBar` | tapered bar, AT2; `FlexArclen` and `DispArclen` | `PhaseFracture` | `NeoHookePhase` |
| `finitestrain/phasefield/rots3ptBending` | Rots notched beam in three-point bending, PF-CZM (`czmCornelissen`); `FlexArclen` and `DispArclen` | `PhaseFracture` | `NeoHookePhase` |

### Poromechanics {#demos_poromech}

Paths are relative to `demo/research/poromech/`. All of them stop after
10 steps (`control.runWhile = "i < 10"`); remove that limit for the
full analysis.

| Demo | Shows | Model | %Material |
|:-----|:------|:------|:---------|
| `saturatedPoroElasticity/terzaghi` | Terzaghi consolidation under a constant top load (`LineLoad`), Taylor-Hood `Quad8`; `Nonlin` | `SaturatedPorous` | `Hooke` |
| `saturatedPoroFracture/wickOneFrac/linear` | hydraulic fracturing from one crack by fluid injection (`LineLoad` on `p`); `FlexArclen` (`timeStepBased`) and `ConstLoadArclen` | `SaturatedPorousFracture` | `MiehePhase` |
| `saturatedPoroFracture/wickOneFrac/taylorhood` | same, Taylor-Hood `Triangle6` | `SaturatedPorousFracture` | `MiehePhase` |
| `saturatedPoroFracture/wickTwoFrac/linear` | two cracks, injection in one | `SaturatedPorousFracture` | `MiehePhase` |
| `saturatedPoroFracture/wickThreeFrac/linear` | three cracks | `SaturatedPorousFracture` | `MiehePhase` |
| `desiccation/peronStrip` | desiccation cracking of a soil strip on a serrated metal mold (Lan et al. 2024, Fig. 6); moisture diffusion and shrinkage, two models sharing the interface nodes, `BFGS` in `AdaptiveStepping`, mean moisture and point values in `Sample`; mesh from `scripts/meshes/peronStrip/makeMesh.py`; `serial/` and `petsc/` | `MoistureFracture`, `SmallStrainContinuum` | `BourdinPhase`, `Hooke` |

## Parallel runs {#demos_parallel}

The `petsc/` versions differ from `serial/` only in the linear solver
(SuperLU_DIST, with one option prefix per solver), the graphical windows (left
out), `writeStats = false` in `FlexArclen`, and `mpart.mapFile = ""`.
They run on 2 processes by default. See @ref parallel for parallel runs in
general.

With `DispArclen`, the loaded node group must stay on one process (see
@ref parallel_ties). The `petsc/` versions of these demos have their own
`problem.data` with the loaded nodes tied: `smallstrain/phasefield/`
`taperBarFlexArclen`, `sensFlexArclen`, `sentFlexArclen`,
`winklerLPanelFlexArclen`, and `finitestrain/phasefield/taperBar`. The
`serial/` versions read `../problem.data` without ties.

`finitestrain/elasticity/rotor67` and the commercial demos
`thermal/rotor67` and `thermal/e3blisk` tie the node pairs of the two sector faces for the same reason (see @ref parallel_periodic).

The commercial plasticity demos `cyclicRod`, `heatedPlate` and
`tensileHeating` have a mesh of one element, which can not be split:
their `petsc/` versions run on one process.

## Commercial demos {#demos_commercial}

Paths are relative to `demo/commercial/solidmech/`.

| Demo | Shows | Model | %Material |
|:-----|:------|:------|:---------|
| `thermal/heatedBar` | 1D bar, free thermal expansion; nodal temperatures from two NodeTables | `TDepSmallStrainContinuum` | `TDepHooke`, E(T) and α(T) |
| `thermal/constrainedPlate` | plane stress plate, edges held, uniform heating | `TDepSmallStrainContinuum` | `TDepHooke`, E(T) |
| `thermal/rotor67` | the Rotor 67 sector of the research demos: spin-up to 1680 rad/s at 22 degrees, then heat-up to 50; natural frequencies (`Modal`); only `petsc/` | `TDepUpdatedLagrangianContinuum` | `TDepHooke`, constant E and α |
| `thermal/e3blisk` | turbine blisk based on the NASA/P&W Energy Efficient Engine, one of 54 sectors, 3D `Tet10`: spin-up to 1452 rad/s, then heat-up to 500-965 degrees; cyclic symmetry, hub face free to grow radially, natural frequencies (`Modal`); simplified, compared with published values; meshed with gmsh by `scripts/meshes/e3blisk/e3blisk.py`; only `petsc/` | `TDepUpdatedLagrangianContinuum` | `BISO`, disc and blade, tables in T |
| `plasticity/indeterminateBar` | 1D bar fixed at both ends, displacement cycle at an inner point, T = 300 | `TDepSmallStrainContinuum` | `BISO`, tables in T |
| `plasticity/heatedPlate` | 3D plate held in its plane, heated 20 → 420 → 20; Bauschinger effect on cooling | `TDepSmallStrainContinuum` | `BKIN`, α |
| `plasticity/tensileHeating` | 3D uniaxial tension, heating at constant strain (stress relaxation), more tension | `TDepSmallStrainContinuum` | `MISO`, curves at 20 and 400 |
| `plasticity/cyclicRod` | axisymmetric rod, cyclic tension-compression (Masing loop) at T = 210 | `TDepSmallStrainContinuum` | `MKIN`, curves at 20 and 400 |

Each plasticity demo has a closed-form solution, given in the comment
of its `problem.pro`; `plasticity/closedForm.py` computes it. The
displacement cycles use the jive models `LoadScale` and `Constraints`
(a constraint table scaled by a function of time).
