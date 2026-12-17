# Materials {#materials}

All materials derive from Material. A material declares its kinematics,
which fixes the meaning of the arguments of Material::update():

| Kinematics | strain (input) | stress (output) | stiff (output) |
|:-----------|:---------------|:----------------|:---------------|
| `SMALL_STRAIN` | small strain ε | Cauchy stress σ | dσ/dε |
| `LARGE_STRAIN` | Green-Lagrange strain E | 2nd Piola-Kirchhoff stress S | dS/dE |

## Research materials {#materials_research}

| Type name | Class | Kinematics | Properties |
|:----------|:------|:-----------|:-----------|
| `Hooke` | HookeMaterial | `SMALL_STRAIN` | `young`, `poisson`, `state` (2D: `PLANE_STRAIN`, `PLANE_STRESS`, `AXISYMMETRIC`), `area` (1D), `rho` |
| `Damage` | DamageMaterial | `SMALL_STRAIN` | Hooke properties, plus `eqvStrain`, `softening`, `kappaI` or `ft`, the parameters of the softening law, `lengthScale` |
| `NeoHooke` | NeoHookeMaterial | `LARGE_STRAIN` | `lambda`, `mu`, `state` (2D: `PLANE_STRAIN` or `AXISYMMETRIC`), `rho` |
| `BourdinPhase`, `AmorPhase`, `MiehePhase` | BourdinPhaseMaterial, AmorPhaseMaterial, MiehePhaseMaterial | `SMALL_STRAIN` | `young`, `poisson` (no split, volumetric-deviatoric split, spectral split) |
| `NeoHookePhase`, `MooneyRivlinPhase` | NeoHookePhaseMaterial, MooneyRivlinPhaseMaterial | `LARGE_STRAIN` | `lambda`, `mu` (volumetric-deviatoric split, as `AmorPhase`); `c1`, `c2`, `kappa` (volumetric part never degraded) |

**Damage.** `Damage` computes σ = (1 − ω(κ)) D ε, with κ the largest
equivalent strain reached so far.

- `eqvStrain`: `Mazars`, `vonMises` (with `eta` = fc/ft) or `Energy`.
- `softening`: `perfect`, `linear1`, `linear2`, `exponential1`,
  `exponential2`, `power`, `hyperbolic`, `expoEnergy`, `polynomial` or
  `multilinear`. DamageMaterial lists their formulas and parameters.
- With `SmallStrainContinuum` it is a local damage model (consistent
  tangent, mesh-dependent once it softens); with `GradientDamage` it is
  regularized.

## Commercial materials {#materials_commercial}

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

### Plasticity {#plasticity}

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
