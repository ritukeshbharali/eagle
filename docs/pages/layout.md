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
│   └── commercial/solidmech/    temperature-dependent continuum models
├── materials/
│   ├── research/                Material (base class) + elasticity, damage,
│   │                            largestrain, phasefield
│   └── commercial/              TDepMaterial (base class), TempTable + elasticity
├── solvers/implicit/            BFGS / Newton solver, flexible arc-length
├── solvers/linear/              interfaces to external linear solvers (PETSc, PARDISO, Accelerate)
├── steppers/                    adaptive load stepping
├── constraints/                 prescribed displacements, arc-length control, periodicity
├── loads/                       surface and body loads
├── io/                          Lodi model, Paraview module
└── util/                        shape functions, tensors, math
```

| Folder | Contents |
|:-------|:---------|
| **Finite element models** | |
| `fem/research/solidmech` | SmallStrainContinuumModel, TotalLagrangianContinuumModel, GradientDamageModel, PhaseFractureModel |
| `fem/commercial/solidmech` | TDepSmallStrainContinuumModel: SmallStrainContinuumModel with nodal temperatures from NodeTables; TDepUpdatedLagrangianContinuumModel: the same for large strains (Hencky strain, Cauchy stress) |
| **Materials** | |
| `materials/research` | Material, the base class of all constitutive models |
| `materials/research/elasticity` | HookeMaterial |
| `materials/research/damage` | DamageMaterial, VonMisesStrain |
| `materials/research/largestrain` | NeoHookeMaterial, StVenantKirchhoffMaterial |
| `materials/research/phasefield` | PhaseFractureMaterial (base class), BourdinPhaseMaterial, AmorPhaseMaterial, MiehePhaseMaterial, NeoHookePhaseMaterial, MooneyRivlinPhaseMaterial |
| `materials/commercial` | TDepMaterial, the base class of the temperature-dependent materials, and TempTable |
| `materials/commercial/elasticity` | TDepHookeMaterial: temperature-dependent isotropic linear elasticity |
| `materials/commercial/plasticity` | TDepPlasticityMaterial (base class), IsoHardeningMaterial (BisoMaterial, MisoMaterial), KinHardeningMaterial (BkinMaterial, MkinMaterial), CurveTable |
| **Solution** | |
| `solvers/implicit` | BFGSModule: Newton or L-BFGS quasi-Newton solver (`type = "BFGS"`), with bounds on DOFs; FlexArclenModule (`type = "FlexArclen"`): displacement control switching to dissipation based arc-length control; TSArclenModule (used by FlexArclen) |
| `solvers/eigen` | ModalModule (`type = "Modal"`): natural frequencies of the loaded structure, with SLEPc; only compiled with `make opt PETSC=1`, if PETSc has SLEPc |
| `solvers/linear` | PetscSolver (`type = "PETSc"`): the linear solvers of PETSc; only compiled with `make opt PETSC=1`; PardisoSolver (`type = "Pardiso"`): Intel oneMKL PARDISO; only compiled with `make opt PARDISO=1`; AppleAccelerateSolver (`type = "AppleAccelerate"`): the sparse direct solvers of macOS; only compiled on macOS |
| `steppers` | AdaptiveSteppingModule (`AdaptiveStepping`): wraps a solver, cuts the step when it fails and adapts it after each step (`adaptivity` = `adaptive`, `crisfield`, `reduce` or `fixed`) |
| **Boundary conditions and loads** | |
| `constraints` | DirichletModel (prescribed displacements), DispArclenModel and DispArclenBCs (displacement / arc-length control, with FlexArclen), PeriodicityConstraintsModel (periodic, cyclic and linear ties, boundary conditions of an RVE) |
| `loads` | SurfaceLoad (pressure, shear and traction on element faces) and BodyLoad (gravity and centrifugal force), on the base class ElementLoad |
| **Input / output** | |
| `io/models` | LodiModel (load-displacement data) |
| `io/modules` | ParaviewModule (`.vtu` / `.pvd` output) |
| **Utilities** | |
| `util` | Shape function, tensor, invariant, Hencky strain and math utilities |

@note New models, materials and modules are registered by name (in the
`declareFalcon*` and `declareCommercial*` functions, and in
newMaterial()). That name is the `type` in the `.pro` file.
