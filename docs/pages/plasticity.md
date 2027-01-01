# Plasticity {#plasticity}

| Type name | Class | Hardening | Curve |
|:----------|:------|:----------|:------|
| `BISO` | BisoMaterial | isotropic | bilinear |
| `MISO` | MisoMaterial | isotropic | multilinear |
| `BKIN` | BkinMaterial | kinematic | bilinear |
| `MKIN` | MkinMaterial | kinematic (Besseling sublayers) | multilinear |

These are rate-independent von Mises (J2) models for small strain, or for
large strain with `TDepUpdatedLagrangianContinuum`. They support 1D
(uniaxial stress), plane strain, axisymmetric and 3D; `PLANE_STRESS` is
rejected. They are temperature-dependent: the shared properties (`temps`,
`tref`, `alpha`, `rho`, ...) are in @ref mat_temperature. The tangent is the
consistent tangent.

| Property | Meaning |
|:---------|:--------|
| `young`, `poisson` | elastic constants (tables) |
| `area` | 1D: cross-section area |
| `yieldStress` | initial yield stress σ_y(T) (BISO, BKIN) |
| `tangentModulus` | slope E_t(T) after yield, E_t < E (BISO, BKIN) |
| `curveTemps` | temperatures of the curves (MISO, MKIN) |
| `curve0`, `curve1`, ... | `{ strain = [...]; stress = [...]; }`, one per temperature |
| `strainType` | `plastic` (default; first strain 0) or `total` (first point on the elastic line) |

## Equations {#plasticity_equations}

With \f$\boldsymbol{\varepsilon}_p\f$ the plastic strain, \f$\boldsymbol{s}\f$
the deviatoric stress and \f$q\f$ the von Mises stress:

\f[
  \boldsymbol{\sigma} = \mathbb{D}(T) : \left( \boldsymbol{\varepsilon}
    - \boldsymbol{\varepsilon}_{th}(T) - \boldsymbol{\varepsilon}_p \right) , \qquad
  q = \sqrt{\tfrac{3}{2} \, \boldsymbol{s} : \boldsymbol{s}} ,
\f]

\f[
  \dot{\boldsymbol{\varepsilon}}_p = \dot{\gamma} \, \frac{3}{2} \, \frac{\boldsymbol{s}}{q} , \qquad
  \dot{\gamma} \ge 0 , \quad f \le 0 , \quad \dot{\gamma} f = 0 .
\f]

## Isotropic hardening {#isohardening}

The yield surface grows with the equivalent plastic strain
\f$\bar{\varepsilon}_p\f$ (IsoHardeningMaterial):

\f[
  f = q - \sigma_y(\bar{\varepsilon}_p, T) , \qquad
  \dot{\bar{\varepsilon}}_p = \sqrt{\tfrac{2}{3} \, \dot{\boldsymbol{\varepsilon}}_p : \dot{\boldsymbol{\varepsilon}}_p} .
\f]

- **BISO:** linear hardening from the `yieldStress` \f$\sigma_{y0}\f$ and
  the `tangentModulus` \f$E_t\f$:

\f[
  \sigma_y = \sigma_{y0}(T) + H(T) \, \bar{\varepsilon}_p , \qquad H = \frac{E E_t}{E - E_t} .
\f]

- **MISO:** the curve is the yield stress against the equivalent plastic
  strain; perfectly plastic after the last point. Between the points
  \f$(\bar{\varepsilon}_{p,k}, \sigma_k)\f$:

\f[
  \sigma_y = \sigma_k + \frac{\sigma_{k+1} - \sigma_k}{\bar{\varepsilon}_{p,k+1} - \bar{\varepsilon}_{p,k}} \,
    (\bar{\varepsilon}_p - \bar{\varepsilon}_{p,k}) .
\f]

The radial return solves for the plastic multiplier of the step, with
\f$q_{tr}\f$ the trial stress and \f$\bar{\varepsilon}_p^0\f$ the value of
the last step:

\f[
  q_{tr} - 3 G \, \Delta\gamma - \sigma_y(\bar{\varepsilon}_p^0 + \Delta\gamma, T) = 0 .
\f]

## Kinematic hardening {#kinhardening}

The material is a set of sublayers with the same total strain
(KinHardeningMaterial). Sublayer \f$k\f$ is elastic-perfectly plastic with
the yield stress \f$\sigma_{y,k}\f$ and the weight \f$w_k\f$. They yield
one after the other, which gives the curve and the Bauschinger effect:

\f[
  \boldsymbol{\sigma} = \sum_{k=1}^{N} w_k \boldsymbol{\sigma}_k + w_{el} \, \mathbb{D} : \boldsymbol{\varepsilon}_m , \qquad
  \boldsymbol{\sigma}_k = \mathbb{D} : (\boldsymbol{\varepsilon}_m - \boldsymbol{\varepsilon}_{p,k}) , \qquad
  f_k = q(\boldsymbol{\sigma}_k) - \sigma_{y,k}(T) ,
\f]

with \f$\boldsymbol{\varepsilon}_m = \boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}_{th}\f$.
For a curve with the points \f$(\varepsilon_k, \sigma_k)\f$ in total strain
and the slope \f$E_{t,k}\f$ after point \f$k\f$, in 2D and 3D:

\f[
  W_k = \frac{E - E_{t,k}}{E - \tfrac{1}{3} (1 - 2\nu) E_{t,k}} , \qquad
  w_k = W_k - W_{k-1} , \qquad
  \sigma_{y,k} = \frac{3 E \varepsilon_k - (1 - 2\nu) \sigma_k}{2 (1 + \nu)} ,
\f]

with \f$W_0 = 0\f$ and \f$w_{el} = 1 - W_N\f$. In 1D,
\f$W_k = (E - E_{t,k}) / E\f$ and \f$\sigma_{y,k} = E \varepsilon_k\f$.

- **MKIN:** one sublayer per point. The slope of each curve must not
  increase; perfectly plastic after the last point.
- **BKIN:** one yielding and one elastic sublayer. At constant temperature
  this is the same as linear (Prager) kinematic hardening with the back
  stress \f$\boldsymbol{\beta}\f$:

\f[
  f = \sqrt{\tfrac{3}{2} \, (\boldsymbol{s} - \boldsymbol{\beta}) : (\boldsymbol{s} - \boldsymbol{\beta})} - \sigma_y , \qquad
  \dot{\boldsymbol{\beta}} = \tfrac{2}{3} H \, \dot{\boldsymbol{\varepsilon}}_p , \qquad
  H = \frac{E E_t}{E - E_t} .
\f]

## Example {#plasticity_example}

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

## Temperature changes {#plasticity_temperature}

The history is kept and the yield surface is evaluated at the current
temperature, without stress relaxation (Rice). The properties are
interpolated as described in @ref tempinterpolation, with the weight ξ
given there. For the curves:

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

| Curve | strain | stress | σ at p = 0.003 |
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
