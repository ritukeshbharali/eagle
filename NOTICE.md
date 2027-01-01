# Copyright and license

Copyright (C) 2022-2026 Ritukesh Bharali, except for the parts listed below.

| | |
|:--|:--|
| **License** | GNU Lesser General Public License (LGPL), version 2.1 or, at your option, any later version |
| **Exception** | The parts from Jive (sections [2](#2-jive) and [4](#4-jemjive-petsc)) are under version 2.1 or version 3 only |
| **License texts** | [LICENSE.LGPLv21](LICENSE.LGPLv21), [LICENSE.LGPLv3](LICENSE.LGPLv3) |
| **Warranty** | None |

eagle is free software: you can redistribute it and/or modify it under the
terms of the GNU Lesser General Public License as published by the Free
Software Foundation, either version 2.1 of the License or, at your option, any
later version.

eagle is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more
details.

# Parts from other sources

Each name stands for the header and the source file. All files have been
modified for eagle; the main changes are usually listed at the top of the file.

| Section | Source | License |
|:--------|:-------|:--------|
| [1](#1-tu-delft) | TU Delft: V.P. Nguyen, F.P. van der Meer, E.C. Simons | LGPL 2.1 or later |
| [2](#2-jive) | Jive 3.0: Dynaflow Research Group (DRG); Y. Huang, J.-Y. Wu | LGPL 2.1 or 3 |
| [3](#3-falcon) | falcon: R. Bharali, F.P. van der Meer | LGPL 2.1 or later |
| [4](#4-jemjive-petsc) | jemjive-petsc: R. Bharali | LGPL 2.1 or later; parts from Jive: LGPL 2.1 or 3 |
| [5](#5-data) | NASA reports | |

## 1. TU Delft

These files came to eagle through falcon.

| File | Authors | Copyright | Note |
|:-----|:--------|:----------|:-----|
| **Solvers and stepping** | | | |
| `FlexArclenModule` | V.P. Nguyen, F.P. van der Meer | (C) 2007 TU Delft | |
| `AdaptiveSteppingModule` | F.P. van der Meer, E.C. Simons, R. Bharali | | based on `AdaptiveStepGeneralModule` |
| **Constraints** | | | |
| `DispArclenModel` | V.P. Nguyen, F.P. van der Meer | (C) 2009 TU Delft | |
| `DispArclenBCs` | V.P. Nguyen, F.P. van der Meer | (C) 2009 TU Delft | |
| `ConstLoadArclenModel` | R. Bharali | (C) 2009 TU Delft | based on `DispArclenModel` |
| `DirichletModel` | F.P. van der Meer, R. Bharali | | |
| **Elasticity and damage** | | | |
| `HookeMaterial` | V.P. Nguyen, R. Bharali | (C) 2007 TU Delft | |
| `GradientDamageModel` | V.P. Nguyen | (C) 2007 TU Delft | |
| `DamageMaterial` | V.P. Nguyen | (C) 2007 TU Delft | |
| `VonMisesStrain` | V.P. Nguyen | | |
| **Output** | | | |
| `LodiModel` | F.P. van der Meer, V.P. Nguyen | | `evalMasterDof` by V.P. Nguyen |
| **Utilities** | | | |
| `Invariants` | F.P. van der Meer, R. Bharali | (C) 2013 TU Delft | |
| `TupleUtils` | F.P. van der Meer | | |
| `ShapeUtils` | V.P. Nguyen, F.P. van der Meer, R. Bharali | | based on their functions |
| `TableUtils` | V.P. Nguyen, F.P. van der Meer | | built on their code |
| `MathUtils` | V.P. Nguyen, F.P. van der Meer | | built on their code |

## 2. Jive

Copyright (C) 2019 DRG (Dynaflow Research Group). LGPL version 2.1 or 3.

| File | Jive class | Other authors |
|:-----|:-----------|:--------------|
| `BFGSModule` | `NonlinModule` | BFGS method: Yuli Huang (Arup), Jian-Ying Wu (SCUT) |
| `TSArclenModule` | `ArclenModule` | R. Bharali |
| `PardisoSolver` | `SparseLU` | R. Bharali |
| `AppleAccelerateSolver` | `SparseLU` | R. Bharali |
| `ElementLoad` | `LoadModel` | R. Bharali |

## 3. falcon

Ported from falcon (LGPL 2.1 or later), whose authors are R. Bharali and
F.P. van der Meer. Files that name an author name R. Bharali.

| Group | Files |
|:------|:------|
| Solid mechanics | `SmallStrainContinuumModel` (`LinearElasticityModel` in falcon), `PhaseFractureModel` |
| Poromechanics | `SaturatedPorousModel`, `SaturatedPorousFractureModel` |
| Materials | `Material`, `NeoHookeMaterial` |
| Phase-field materials | `PhaseFractureMaterial`, `AmorPhaseMaterial`, `BourdinPhaseMaterial`, `MiehePhaseMaterial`, `MooneyRivlinPhaseMaterial`, `NeoHookePhaseMaterial` |
| Loads and output | `LineLoad` (`NeumannModel` in falcon), `ParaviewModule` |
| Utilities | `Arrays`, `Constants`, `TensorUtils`, `XNames` |
| Registration | `FalconConstraintModels`, `FalconSolidMechModels`, `FalconPoroMechModels`, `FalconIOModels`, `FalconIOModules`, `FalconStepperModules` |

## 4. jemjive-petsc

Written by R. Bharali (LGPL 2.1 or later) and ported to eagle.

| File | Author | Parts from Jive |
|:-----|:-------|:----------------|
| `PetscSolver` | R. Bharali | the parts that follow its iterative solvers (`StdIterativeSolver`): (C) 2019 DRG, LGPL 2.1 or 3 |

## 5. Data

| File | Source |
|:-----|:-------|
| `scripts/meshes/rotor67/sections.csv` | NASA TP-2879 (1989), Table I; transcription from [SirPicklee/rotor67-cfd](https://github.com/SirPicklee/rotor67-cfd) |
| `scripts/meshes/e3blisk/sections.csv` | NASA CR-165608 (1984), Appendix A |

# Libraries

eagle is linked with these libraries. They are not part of this repository and
have their own licenses.

| Library | Needed | Used for |
|:--------|:-------|:---------|
| Jem and Jive (LGPL 2.1 or 3) | always | finite element toolkit |
| PETSc | optional | `PetscSolver` |
| SLEPc | optional | `ModalModule` |
| Intel oneMKL | optional | `PardisoSolver` |
| Apple Accelerate | on macOS | `AppleAccelerateSolver` |
