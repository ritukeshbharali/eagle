# Code layout {#layout}

Headers (`.h`) live in `include/` and sources (`.cpp`) in `src/`, with
the same sub-folder structure. A header is included with its path below
`include/`, e.g. `#include "materials/research/Material.h"`.

`fem/` and `materials/` are each split into **`research/`** (the research
models and materials) and **`commercial/`** (models and materials that
follow the conventions of commercial finite element codes).

```
include/  src/
├── fem/
│   ├── research/solidmech/      continuum, gradient damage, phase-field models
│   ├── research/poromech/       consolidation, hydraulic fracturing, desiccation
│   └── commercial/solidmech/    temperature-dependent continuum models
├── materials/
│   ├── research/                Material (base class) + elasticity, damage,
│   │                            largestrain, phasefield
│   └── commercial/              TDepMaterial (base class), TempTable + elasticity,
│                                plasticity
├── solvers/implicit/            BFGS / Newton solver, flexible arc-length
├── solvers/eigen/               natural frequencies (SLEPc)
├── solvers/linear/              interfaces to external linear solvers (PETSc, PARDISO, Accelerate)
├── steppers/                    adaptive load stepping
├── constraints/                 prescribed displacements, arc-length control, periodicity
├── loads/                       surface and body loads
├── io/                          Lodi model, Paraview module
└── util/                        shape functions, tensors, math
```

| Folder | Classes | Described in |
|:-------|:--------|:-------------|
| `fem/research/solidmech` | SmallStrainContinuumModel, TotalLagrangianContinuumModel, GradientDamageModel, PhaseFractureModel | @ref continuum, @ref fracture |
| `fem/research/poromech` | SaturatedPorousModel, SaturatedPorousFractureModel, MoistureFractureModel | @ref poromech |
| `fem/commercial/solidmech` | TDepSmallStrainContinuumModel, TDepUpdatedLagrangianContinuumModel | @ref continuum |
| `materials/research` | Material, the base class of all constitutive models | @ref materials |
| `materials/research/elasticity` | HookeMaterial | @ref mat_elasticity |
| `materials/research/damage` | DamageMaterial, VonMisesStrain | @ref mat_damage |
| `materials/research/largestrain` | NeoHookeMaterial, StVenantKirchhoffMaterial | @ref mat_largestrain |
| `materials/research/phasefield` | PhaseFractureMaterial (base class), BourdinPhaseMaterial, AmorPhaseMaterial, MiehePhaseMaterial, NeoHookePhaseMaterial, MooneyRivlinPhaseMaterial | @ref mat_phasefield |
| `materials/commercial` | TDepMaterial (base class), TempTable | @ref mat_temperature |
| `materials/commercial/elasticity` | TDepHookeMaterial | @ref mat_temperature |
| `materials/commercial/plasticity` | TDepPlasticityMaterial (base class), IsoHardeningMaterial (BisoMaterial, MisoMaterial), KinHardeningMaterial (BkinMaterial, MkinMaterial), CurveTable | @ref plasticity |
| `solvers/implicit` | BFGSModule, FlexArclenModule, TSArclenModule (used by FlexArclen) | @ref nonlinear, @ref arclength |
| `solvers/eigen` | ModalModule; only compiled with `PETSC=1`, if PETSc has SLEPc | @ref modal |
| `solvers/linear` | PetscSolver (`PETSC=1`), PardisoSolver (`PARDISO=1`), AppleAccelerateSolver (macOS) | @ref linear_solvers |
| `steppers` | AdaptiveSteppingModule | @ref adaptive_stepping |
| `constraints` | DirichletModel, PeriodicityConstraintsModel | @ref constraints |
| | DispArclenModel, DispArclenBCs, ConstLoadArclenModel | @ref arclength |
| `loads` | SurfaceLoad and BodyLoad, on the base class ElementLoad; LineLoad | @ref loads |
| `io/models`, `io/modules` | LodiModel, ParaviewModule | @ref output |
| `util` | shape function, tensor, invariant, Hencky strain and math utilities | |

@note New models, materials and modules are registered by name (in the
`declareFalcon*` and `declareCommercial*` functions, and in
newMaterial()). That name is the `type` in the `.pro` file.
