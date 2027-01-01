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
| `StVenantKirchhoff` | StVenantKirchhoffMaterial | `LARGE_STRAIN` | `young`, `poisson`, `state` (2D: `PLANE_STRAIN` or `AXISYMMETRIC`), `rho`; linear elasticity between S and E, for large rotations with small to moderate strains |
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

Temperature-dependent materials derive from TDepMaterial. Every property
can be a constant or a table in the temperature (TempTable). See
@ref tempinterpolation for the values between the table temperatures.

| Type name | Class | Kinematics | Properties |
|:----------|:------|:-----------|:-----------|
| `TDepHooke` | TDepHookeMaterial | `SMALL_STRAIN` | `young`, `poisson` (tables), `area` (1D), plus the TDepMaterial properties below |
| `BISO` | BisoMaterial | `SMALL_STRAIN` | bilinear isotropic hardening: `young`, `poisson`, `yieldStress`, `tangentModulus` (tables) |
| `MISO` | MisoMaterial | `SMALL_STRAIN` | multilinear isotropic hardening: `young`, `poisson`, curves `curve0`, `curve1`, ... on `curveTemps` |
| `BKIN` | BkinMaterial | `SMALL_STRAIN` | bilinear kinematic hardening: as `BISO` |
| `MKIN` | MkinMaterial | `SMALL_STRAIN` | multilinear kinematic hardening (Besseling sublayers): as `MISO`, the same number of points per curve |

| TDepMaterial property | Meaning |
|:----------------------|:--------|
| `temps` | shared table temperatures |
| `tref` | reference (strain-free) temperature |
| `rho` | density ρ(T) |
| `alpha` | thermal expansion, as selected by `alphaType` = `secant` (default), `instantaneous` or `strain` |
| `alphaDefTemp` | temperature the secant `alpha` was measured from (default `tref`) |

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
models: bilinear (`BISO`, `BKIN`) or multilinear (`MISO`, `MKIN`), with
isotropic or kinematic hardening. They support 1D (uniaxial stress),
plane strain, axisymmetric and 3D; `PLANE_STRESS` is rejected. The stress is
σ = D(T) (ε − ε_th − ε_p), and the tangent is the consistent tangent.

| Property | Meaning |
|:---------|:--------|
| `yieldStress` | initial yield stress σ_y(T) (BISO, BKIN) |
| `tangentModulus` | slope E_t(T) after yield, E_t < E (BISO, BKIN) |
| `curveTemps` | temperatures of the curves (MISO, MKIN) |
| `curve0`, `curve1`, ... | `{ strain = [...]; stress = [...]; }`, one per temperature |
| `strainType` | `plastic` (default; first strain 0) or `total` (first point on the elastic line) |

- **MISO:** the curve is the yield stress against the equivalent plastic
  strain; perfectly plastic after the last point.
- **MKIN:** the curve is split into elastic-perfectly plastic sublayers
  (Besseling), one per point (see KinHardeningMaterial for the weights).
  The slope of each curve must not increase; perfectly plastic after the
  last point.
- **BKIN:** one yielding and one elastic sublayer, which is the same as
  linear (Prager) kinematic hardening.
- **Temperature:** the history is kept and the yield surface is
  evaluated at the current temperature, without stress relaxation
  (Rice).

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

### Interpolation in temperature {#tempinterpolation}

The temperature T at an integration point comes from the nodal
temperatures (see @ref temperature). Everything below is evaluated at the
current T, except that `TDepUpdatedLagrangianContinuum` and `BodyLoad` use
ρ(`tref`). Between two neighbouring table temperatures T_i ≤ T ≤ T_(i+1), all
interpolation is linear, with the weight

    ξ = (T − T_i) / (T_(i+1) − T_i)

There is no extrapolation: below the first and above the last temperature
the first or the last value (or curve) is used.

**Properties** (TempTable: `young`, `poisson`, `rho`, `alpha`,
`yieldStress`, `tangentModulus`):

    p(T) = (1 − ξ) p_i + ξ p_(i+1)

- Each property is interpolated on its own, and quantities made from them
  follow after that. So D(T) is built from E(T) and ν(T), and the hardening
  modulus of `BISO` and `BKIN` is H(T) = E E_t / (E − E_t) with the
  interpolated E and E_t: H is not linear in T.
- `alpha` is interpolated as it is given, and then gives the thermal
  strain. With `alphaType = "instantaneous"`, α(T) is integrated exactly
  from `tref` to T.

**Stress-strain curves** (CurveTable: `curve0`, `curve1`, ... at
`curveTemps`). The curves are first written in plastic strain. With
`strainType = "total"`, each point is converted once, with Young's modulus
at the temperature of its own curve: ε_p = ε − σ / E(T_i). After that:

- **MISO: at equal plastic strain.** Both curves are evaluated at the
  current equivalent plastic strain p, and the two stresses are
  interpolated:

      σ_y(p, T) = (1 − ξ) σ_i(p) + ξ σ_(i+1)(p)

  The curves may have different numbers of points. The result has a kink at
  the points of both curves. Where one curve has ended, its last stress is
  used.

- **MKIN: point by point.** Point k of one curve belongs to point k of the
  next, and both its plastic strain and its stress are interpolated:

      ε_p,k(T) = (1 − ξ) ε_p,k,i + ξ ε_p,k,i+1
      σ_k(T)   = (1 − ξ) σ_k,i   + ξ σ_k,i+1

  So all curves need the same number of points. The sublayers are then made
  from the points at total strain ε_k = ε_p,k + σ_k / E(T). The run stops
  if the slope of an interpolated curve increases.

Example at T = 210, halfway between curves at 20 and 400 (ξ = 0.5).

`MISO`, at p = 0.003, with `strainType = "plastic"`:

| Curve | `strain` | `stress` | σ at p = 0.003 |
|:------|:---------|:---------|:---------------|
| 20 | 0, 0.002, 0.01 | 250, 280, 300 | 282.5 |
| 400 | 0, 0.004 | 180, 200 | 195 |
| **210** | | | **238.75** |

`MKIN`, with the input above (E = 200000 at all temperatures):

| Curve | ε_p of the points | σ of the points |
|:------|:------------------|:----------------|
| 20 | 0, 0.0035, 0.0183 | 250, 300, 340 |
| 400 | 0, 0.0039, 0.01875 | 180, 220, 250 |
| **210** | **0, 0.0037, 0.018525** | **215, 260, 295** |

When T changes during a step, the plastic strains are kept and only the
curve moves. If the yield stress drops below the current stress, the
stress returns to the new yield surface, with more plastic strain.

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
