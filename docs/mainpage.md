# eagle {#mainpage}

**eagle** is a C++ finite element analysis program built on the
[jem/jive 3.0](https://software.dynaflow.com/jive/) libraries.

This page gives an overview of the program. The class and file
documentation is generated from the docstrings in `include/` and `src/`;
use the tree on the left or the search box to find a class.

[TOC]

---

## Getting started {#getting_started}

### 1. Build {#build}

eagle needs `JEMDIR` and `JIVEDIR` to point to the jem and jive
installations:

```sh
export JEMDIR=/path/to/jem-3.0
export JIVEDIR=/path/to/jive-3.0

cd build
make opt -j4                          # produces build/eagle-opt
```

### 2. Run a demo {#run}

An analysis is described by a `.pro` input file and a `.data` file
holding the mesh, the constraints and any tables:

```sh
cd demo/research/solidmech/elasticity/winklerLPanel
../../../../../build/eagle-opt problem.pro
```

### 3. Test {#test}

Unit tests of the materials and the math utilities:

```sh
cd tests/unittest
make opt
./testmaterial-opt                    # exits non-zero if a check fails
```

### 4. Build this documentation {#docs}

```sh
cd docs
make                                  # needs doxygen (and graphviz for diagrams)
# then open docs/html/index.html
```

---

## Demos {#demos}

Demos of the research models are in `demo/research/`; demos of the
commercial-style (ANSYS-like) models are in `demo/commercial/`. Every
demo states its expected results in the header of its `problem.pro`.

### Research demos {#demos_research}

Paths are relative to `demo/research/solidmech/`.

| Demo | Shows | Model | Material |
|:-----|:------|:------|:---------|
| `elasticity/winklerLPanel` | L-shaped panel | `SmallStrainContinuum` | `Hooke` |
| `elasticity/thickCylinder` | Lamé thick-walled cylinder, axisymmetric | `SmallStrainContinuum` | `Hooke` |
| `hyperelasticity/winklerLPanel` | L-shaped panel, large deformation | `TotalLagrangianContinuum` | `NeoHooke` |
| `hyperelasticity/thickCylinder` | cylinder inflation, axisymmetric | `TotalLagrangianContinuum` | `NeoHooke` |
| `damage/taperbar` | tapered bar under tension | `GradientDamage` | `Damage` |
| `phasefield/taperbar` | tapered bar, AT2 phase-field fracture; `AdaptiveStepping` (reducing only) | `PhaseFracture` | `AmorPhase` |
| `phasefield/taperbarFlexArclen` | same bar, traced through snap-back with `FlexArclen` and `DispArclen` (`arcLenMode`, `keepOffDiags`) | `PhaseFracture` | `AmorPhase` |
| `phasefield/sent` | single edge notched specimen under tension, AT2; `BFGS` in `AdaptiveStepping` (reducing only) | `PhaseFracture` | `MiehePhase` |
| `phasefield/sentFlexArcLength` | same specimen, traced with `FlexArclen` and `DispArclen` (`arcLenMode`, `keepOffDiags`) | `PhaseFracture` | `BourdinPhase` |
| `phasefield/lpanelFlexArclen` | Winkler L-panel, PF-CZM (`czmCornelissen`); `FlexArclen` and `DispArclen` | `PhaseFracture` | `AmorPhase` |
| `phasefield/rots3ptBendingFlexArclen` | Rots notched beam in three-point bending, PF-CZM (`czmCornelissen`); `FlexArclen` and `DispArclen` | `PhaseFracture` | `MiehePhase` |
| `phasefield/sensFlexArclen` | single edge notched specimen under shear, AT2; `FlexArclen` and `DispArclen` | `PhaseFracture` | `MiehePhase` |
| `loads/gravityDam` | dam on rock: self-weight (`BodyLoad`) and rising water (`SurfaceLoad`); `AdaptiveStepping` (fixed) | `SmallStrainContinuum` | `Hooke` |

### Commercial demos {#demos_commercial}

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

---

## Code layout {#layout}

Headers (`.h`) live in `include/` and sources (`.cpp`) in `src/`, with
the same sub-folder structure. A header is included with its path below
`include/`, e.g. `#include "materials/research/Material.h"`.

`fem/` and `materials/` are each split into **`research/`** (the research
models and materials) and **`commercial/`** (models and materials that
follow commercial codes such as ANSYS).

```
include/  src/
├── fem/
│   ├── research/solidmech/      continuum, gradient damage, phase-field models
│   └── commercial/solidmech/    temperature-dependent continuum model
├── materials/
│   ├── research/                Material (base class) + elasticity, damage,
│   │                            largestrain, phasefield
│   └── commercial/              TDepMaterial (base class), TempTable + elasticity
├── solvers/implicit/            BFGS / Newton solver, flexible arc-length
├── steppers/                    adaptive load stepping
├── constraints/                 prescribed displacements, arc-length control
├── loads/                       surface and body loads
├── io/                          Lodi model, Paraview module
└── util/                        shape functions, tensors, math
```

| Folder | Contents |
|:-------|:---------|
| **Finite element models** | |
| `fem/research/solidmech` | SmallStrainContinuumModel, TotalLagrangianContinuumModel, GradientDamageModel, PhaseFractureModel |
| `fem/commercial/solidmech` | TDepSmallStrainContinuumModel: SmallStrainContinuumModel with nodal temperatures from NodeTables |
| **Materials** | |
| `materials/research` | Material, the base class of all constitutive models |
| `materials/research/elasticity` | HookeMaterial |
| `materials/research/damage` | DamageMaterial, VonMisesStrain |
| `materials/research/largestrain` | NeoHookeMaterial |
| `materials/research/phasefield` | PhaseFractureMaterial (base class), BourdinPhaseMaterial, AmorPhaseMaterial, MiehePhaseMaterial, NeoHookePhaseMaterial, MooneyRivlinPhaseMaterial |
| `materials/commercial` | TDepMaterial, the base class of the temperature-dependent (ANSYS-style) materials, and TempTable |
| `materials/commercial/elasticity` | TDepHookeMaterial: temperature-dependent isotropic linear elasticity |
| `materials/commercial/plasticity` | TDepPlasticityMaterial (base class), IsoHardeningMaterial (BisoMaterial, MisoMaterial), KinHardeningMaterial (BkinMaterial, MkinMaterial), CurveTable |
| **Solution** | |
| `solvers/implicit` | BFGSModule: Newton or L-BFGS quasi-Newton solver (`type = "BFGS"`), with bounds on DOFs; FlexArclenModule (`type = "FlexArclen"`): displacement control switching to dissipation based arc-length control; TSArclenModule (used by FlexArclen) |
| `steppers` | AdaptiveSteppingModule (`AdaptiveStepping`): wraps a solver, cuts the step when it fails and adapts it after each step (`adaptivity` = `adaptive`, `crisfield`, `reduce` or `fixed`) |
| **Boundary conditions and loads** | |
| `constraints` | DirichletModel (prescribed displacements), DispArclenModel and DispArclenBCs (displacement / arc-length control, with FlexArclen) |
| `loads` | SurfaceLoad (pressure, shear and traction on element faces) and BodyLoad (gravity and centrifugal force), on the base class ElementLoad |
| **Input / output** | |
| `io/models` | LodiModel (load-displacement data) |
| `io/modules` | ParaviewModule (`.vtu` / `.pvd` output) |
| **Utilities** | |
| `util` | Shape function, tensor, invariant and math utilities |

@note New models, materials and modules are registered by name (in the
`declareFalcon*` and `declareCommercial*` functions, and in
newMaterial()). That name is the `type` in the `.pro` file.

---

## Models {#models}

| Type name | Class | Kinematics | Materials |
|:----------|:------|:-----------|:----------|
| `SmallStrainContinuum` | SmallStrainContinuumModel | small strain, 1D / 2D (incl. axisymmetric) / 3D | `SMALL_STRAIN` |
| `TotalLagrangianContinuum` | TotalLagrangianContinuumModel | large strain, total Lagrangian, 2D (incl. axisymmetric) / 3D | `LARGE_STRAIN` |
| `GradientDamage` | GradientDamageModel | small strain, gradient enhanced damage, 1D / 2D / 3D (not axisymmetric) | `Damage` only |
| `PhaseFracture` | PhaseFractureModel | phase-field fracture; small or large strain, following the material | phase-field materials |
| `TDepSmallStrainContinuum` | TDepSmallStrainContinuumModel | as `SmallStrainContinuum`, plus nodal temperatures | `SMALL_STRAIN` (temperature used by `TDep*` materials) |
| `Dirichlet` | DirichletModel | prescribed displacement increments | — |
| `DispArclen` | DispArclenModel | displacement control or dissipation based arc-length control (with `FlexArclen`) | — |
| `Lodi` | LodiModel | load-displacement output | — |

Each continuum model checks the material's kinematics when it is
created and rejects materials of the wrong kind.

### Axisymmetric analysis {#axisymmetric}

`SmallStrainContinuum` and `TotalLagrangianContinuum` switch to an
axisymmetric formulation when the material has `state = "AXISYMMETRIC"`
(2D mesh):

- **Coordinates:** x is the axial coordinate z and y the radius r
  (dofs `ux` = u_z, `uy` = u_r). The mesh must lie in y ≥ 0. Nodes on
  the axis are allowed, but integration points must have r > 0.
  Constrain `uy` on the axis yourself if the mesh touches it.
- **Hoop component:** the out-of-plane Voigt component (index 2, column
  `zz`) is the hoop (θθ) component:
  - small strain: ε_θθ = u_r / r;
  - total Lagrangian: F_θθ = 1 + u_r / R and E_θθ = (F_θθ² − 1)/2, with
    R the reference radius. The hoop terms enter B (and B_L), the
    geometric stiffness (S_θθ N_a N_b / R²) and the Cauchy stress
    σ = F S Fᵀ / J with J = det(F_2D) F_θθ.
- **Full ring:** integration weights are multiplied by 2πr (2πR), so
  internal forces, reactions and `Lodi` loads are for the full ring, and
  the mass matrix is the full ring mass.

@note `Hooke`, `Damage` (local, with `SmallStrainContinuum`) and
`NeoHooke` accept `AXISYMMETRIC`; `GradientDamage` rejects it.

### Gradient damage {#gradient_damage}

`GradientDamage` (Peerlings et al., 1996) adds a nonlocal equivalent
strain DOF `eqv` to every node, solving eqv − c ∇²eqv = ε_eq(ε), and
drives the damage with it. With quadratic elements (Line3, Triangle6,
Quad8) the mid-side `eqv` DOFs are constrained so that `eqv` is
interpolated linearly.

@warning The tangent matrix of `GradientDamage` is not symmetric: the
`.pro` file must set `matrix.symmetric = false`.

### Temperature field {#temperature}

`TDepSmallStrainContinuum` reads nodal temperatures from NodeTables in
the data file, one table per time:

```
bulk = "TDepSmallStrainContinuum"
{
  ...
  tempTableTimes = [ 0.0, 1.0 ];          // one time per table
  tempTables     = [ "temp0", "temp1" ];  // NodeTable names, one column each
  material       = { type = "TDepHooke"; ... };
};
```

The temperature is interpolated linearly in time between the tables
(constant before the first and after the last time), and to the
integration points with the shape functions. Without tables it is the
material's reference temperature `tref`, so there is no thermal strain.

---

## Materials {#materials}

All materials derive from Material. A material declares its kinematics,
which fixes the meaning of the arguments of Material::update():

| Kinematics | strain (input) | stress (output) | stiff (output) |
|:-----------|:---------------|:----------------|:---------------|
| `SMALL_STRAIN` | small strain ε | Cauchy stress σ | dσ/dε |
| `LARGE_STRAIN` | Green-Lagrange strain E | 2nd Piola-Kirchhoff stress S | dS/dE |

### Research materials {#materials_research}

| Type name | Class | Kinematics | Properties |
|:----------|:------|:-----------|:-----------|
| `Hooke` | HookeMaterial | `SMALL_STRAIN` | `young`, `poisson`, `state` (2D: `PLANE_STRAIN`, `PLANE_STRESS`, `AXISYMMETRIC`), `area` (1D), `rho` |
| `Damage` | DamageMaterial | `SMALL_STRAIN` | Hooke properties, plus `eqvStrain`, `softening`, `kappaI` or `ft`, the parameters of the softening law, `lengthScale` |
| `NeoHooke` | NeoHookeMaterial | `LARGE_STRAIN` | `lambda`, `mu`, `state` (2D: `PLANE_STRAIN` or `AXISYMMETRIC`), `rho` |
| `BourdinPhase`, `AmorPhase`, `MiehePhase` | BourdinPhaseMaterial, AmorPhaseMaterial, MiehePhaseMaterial | `SMALL_STRAIN` | `young`, `poisson` (no split, volumetric-deviatoric split, spectral split) |
| `NeoHookePhase`, `MooneyRivlinPhase` | NeoHookePhaseMaterial, MooneyRivlinPhaseMaterial | `LARGE_STRAIN` | `lambda`, `mu`; `c1`, `c2`, `kappa` |

**Damage.** `Damage` computes σ = (1 − ω(κ)) D ε, with κ the largest
equivalent strain reached so far.

- `eqvStrain`: `Mazars`, `vonMises` (with `eta` = fc/ft) or `Energy`.
- `softening`: `perfect`, `linear1`, `linear2`, `exponential1`,
  `exponential2`, `power`, `hyperbolic`, `expoEnergy`, `polynomial` or
  `multilinear`. DamageMaterial lists their formulas and parameters.
- With `SmallStrainContinuum` it is a local damage model (consistent
  tangent, mesh-dependent once it softens); with `GradientDamage` it is
  regularized.

### Commercial materials {#materials_commercial}

Temperature-dependent materials that follow the ANSYS conventions derive
from TDepMaterial. Every property can be a constant or a table in the
temperature (TempTable, like ANSYS `MPTEMP` / `MP`): linear between the
table temperatures and constant outside the range.

| Type name | Class | Kinematics | Properties |
|:----------|:------|:-----------|:-----------|
| `TDepHooke` | TDepHookeMaterial | `SMALL_STRAIN` | `young`, `poisson` (tables), `area` (1D), plus the TDepMaterial properties below |
| `BISO` | BisoMaterial | `SMALL_STRAIN` | bilinear isotropic hardening: `young`, `poisson`, `yieldStress`, `tangentModulus` (tables) |
| `MISO` | MisoMaterial | `SMALL_STRAIN` | multilinear isotropic hardening: `young`, `poisson`, curves `curve0`, `curve1`, ... on `curveTemps` |
| `BKIN` | BkinMaterial | `SMALL_STRAIN` | bilinear kinematic hardening: as `BISO` |
| `MKIN` | MkinMaterial | `SMALL_STRAIN` | multilinear kinematic hardening (Besseling sublayers): as `MISO`, the same number of points per curve |

| TDepMaterial property | ANSYS | Meaning |
|:----------------------|:------|:--------|
| `temps` | `MPTEMP` | shared table temperatures |
| `tref` | `TREF` / `MP,REFT` | reference (strain-free) temperature |
| `rho` | `MP,DENS` | density ρ(T) |
| `alpha` | `MP,ALPX` / `CTEX` / `THSX` | thermal expansion, as selected by `alphaType` = `secant` (default), `instantaneous` or `strain` |
| `alphaDefTemp` | `MPAMOD` | temperature the secant `alpha` was measured from (default `tref`) |

```
material =
{
  type    = "TDepHooke";
  state   = "PLANE_STRESS";
  temps   = [ 20.0, 120.0 ];
  young   = [ 200000.0, 100000.0 ];   // one value per temperature
  poisson = 0.3;                      // a constant is allowed
  alpha   = 1.0e-5;
  tref    = 20.0;
};
```

#### Plasticity {#plasticity}

The four plasticity materials are rate-independent von Mises (J2)
models, as ANSYS `TB,BISO`, `TB,MISO`, `TB,BKIN` and `TB,MKIN`
(`TB,PLAS`). They support 1D (uniaxial stress), plane strain,
axisymmetric and 3D; `PLANE_STRESS` is rejected. The stress is
σ = D(T) (ε − ε_th − ε_p), and the tangent is the consistent tangent.

| Property | ANSYS | Meaning |
|:---------|:------|:--------|
| `yieldStress` | C1 (`TBDATA`) | initial yield stress σ_y(T) (BISO, BKIN) |
| `tangentModulus` | C2 (`TBDATA`) | slope E_t(T) after yield, E_t < E (BISO, BKIN) |
| `curveTemps` | `TBTEMP` | temperatures of the curves (MISO, MKIN) |
| `curve0`, `curve1`, ... | `TBPT` | `{ strain = [...]; stress = [...]; }`, one per temperature |
| `strainType` | `TB,PLAS` / `TB,MISO` | `plastic` (default; first strain 0) or `total` (first point on the elastic line) |

- **MISO:** at a given equivalent plastic strain the yield stress is
  interpolated linearly between the curves; perfectly plastic after
  the last point.
- **MKIN:** the curve is interpolated point by point and split into
  sublayers with the ANSYS weights. The slope of each curve must not
  increase.
- **BKIN:** one yielding and one elastic sublayer, which is the same as
  linear (Prager) kinematic hardening.
- **Temperature:** the history is kept and the yield surface is
  evaluated at the current temperature (ANSYS default, no Rice
  relaxation).

```
material =
{
  type       = "MKIN";
  state      = "PLANE_STRAIN";
  young      = 200000.0;
  poisson    = 0.3;
  curveTemps = [ 20.0, 400.0 ];
  strainType = "total";
  curve0     = { strain = [ 0.00125, 0.005, 0.02 ]; stress = [ 250.0, 300.0, 340.0 ]; };
  curve1     = { strain = [ 0.0009,  0.005, 0.02 ]; stress = [ 180.0, 220.0, 250.0 ]; };
};
```

### Voigt convention {#voigt}

Stresses and strains are stored as vectors:

| Rank | Components |
|:-----|:-----------|
| 1D | `xx` |
| 2D | `xx, yy, zz, xy` (axisymmetric: `axial, rr, θθ, axial-r`; x = axial, y = radial) |
| 3D | `xx, yy, zz, xy, yz, zx` |

Strains use engineering shear components (γ_xy = 2 ε_xy, or 2 E_xy).
Stresses use tensor components, so that stress · strain is the
work-conjugate product.

---

## Output {#output}

The ParaviewModule writes a `.vtu` file per step and a `.pvd`
collection. The displacement field is always written. Extra fields are
requested with `pointData` (nodal, smoothed) and `cellData` (element
average):

| Table | SmallStrainContinuum | TotalLagrangianContinuum | GradientDamage |
|:------|:---------------------|:-------------------------|:---------------|
| `stress` | Cauchy stress | Cauchy stress σ = F S Fᵀ / J | Cauchy stress |
| `pk2` | — | 2nd Piola-Kirchhoff stress | — |
| `strain` | small strain | Green-Lagrange strain | small strain |
| `damage` | — | — | damage ω |

Every DOF is written as point data, including `eqv` for GradientDamage.
`TDepSmallStrainContinuum` writes the same tables as
`SmallStrainContinuum`.
