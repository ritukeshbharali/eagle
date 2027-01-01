# Damage {#mat_damage}

`Damage` (DamageMaterial) is isotropic elastic damage at small strain:

\f[
  \boldsymbol{\sigma} = \left( 1 - \omega(\kappa) \right) \mathbb{D} : \boldsymbol{\varepsilon} , \qquad
  \kappa(t) = \max_{\tau \le t} \varepsilon_{eq}(\tau) ,
\f]

with \f$\mathbb{D}\f$ the stiffness of `Hooke` and \f$\kappa\f$ the largest
equivalent strain reached so far. There is no damage below the threshold
\f$\kappa_I\f$.

- With `SmallStrainContinuum` it is a local damage model: consistent
  tangent, but mesh-dependent once it softens. The tangent is in general
  not symmetric while the damage grows:

\f[
  \frac{\partial\boldsymbol{\sigma}}{\partial\boldsymbol{\varepsilon}}
  = (1 - \omega) \, \mathbb{D} - \frac{d\omega}{d\kappa} \,
    (\mathbb{D} : \boldsymbol{\varepsilon}) \otimes
    \frac{\partial\varepsilon_{eq}}{\partial\boldsymbol{\varepsilon}} .
\f]

- With `GradientDamage` it is regularized: \f$\kappa\f$ follows the
  nonlocal equivalent strain, see @ref gradient_damage.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `young`, `poisson`, `state`, `area`, `rho` | as for `Hooke`, see @ref mat_elasticity | |
| `eqvStrain` | `Mazars`, `vonMises` or `Energy` | — |
| `eta` | ratio of the compressive and the tensile strength, for `vonMises` | — |
| `softening` | the softening law, below | — |
| `kappaI` or `ft` | damage threshold, or the tensile strength: \f$\kappa_I = f_t / E\f$ | — |
| `kappaC`, `kappaP`, `alpha`, `beta`, `b`, `s` | parameters of the softening law | — |
| `lengthScale` | gradient parameter c (a length squared), for `GradientDamage` | 0 |

## Equivalent strain {#eqvstrain}

With \f$\varepsilon_a\f$ the principal strains and
\f$\langle x \rangle = \max(x, 0)\f$:

\f[
  \varepsilon_{eq} = \sqrt{ \sum_{a=1}^{3} \langle\varepsilon_a\rangle^2 } \;\; \text{(Mazars)} , \qquad
  \varepsilon_{eq} = \tfrac{1}{2} \, \boldsymbol{\varepsilon} : \mathbb{D} : \boldsymbol{\varepsilon} \;\; \text{(Energy)} .
\f]

`vonMises` is the modified von Mises strain of de Vree et al. (1995), with
\f$k\f$ = `eta` and the invariants \f$I_1\f$ of the strain and \f$J_2\f$ of
its deviator:

\f[
  \varepsilon_{eq} = \frac{k - 1}{2 k (1 - 2\nu)} \, I_1
    + \frac{1}{2 k} \sqrt{ \left( \frac{k - 1}{1 - 2\nu} \right)^2 I_1^2
    + \frac{12 k}{(1 + \nu)^2} \, J_2 } .
\f]

## Softening laws {#softening}

\f$\omega(\kappa)\f$ for \f$\kappa \ge \kappa_I\f$:

| softening | Parameters | \f$\omega(\kappa)\f$ |
|:------------|:-----------|:---------------------|
| `perfect` | | \f$1 - \frac{\kappa_I}{\kappa}\f$ |
| `linear1` | `kappaC` | \f$\frac{\kappa_C (\kappa - \kappa_I)}{\kappa (\kappa_C - \kappa_I)}\f$ |
| `linear2` | `kappaC` | \f$\frac{\kappa - \kappa_I}{\kappa_C - \kappa_I}\f$ |
| `exponential1` | `alpha`, `beta` | \f$1 - \frac{\kappa_I}{\kappa} \left( 1 - \alpha + \alpha \, e^{-\beta (\kappa - \kappa_I)} \right)\f$ |
| `exponential2` | `kappaC` | \f$1 - \frac{\kappa_I}{\kappa} \exp\left( -\frac{\kappa - \kappa_I}{\kappa_C - \kappa_I} \right)\f$ |
| `power` | `kappaC`, `alpha`, `beta` | \f$1 - \left( \frac{\kappa_I}{\kappa} \right)^\beta \left( \frac{\kappa_C - \kappa}{\kappa_C - \kappa_I} \right)^\alpha\f$ |
| `hyperbolic` | `b` | \f$1 - \frac{1}{1 + b (\kappa - \kappa_I)}\f$ |
| `expoEnergy` | `kappaC`, `s` | \f$1 - \exp\left( -\left( \frac{\kappa - \kappa_I}{\kappa_C} \right)^s \right)\f$ |
| `polynomial` | `kappaC` | \f$1 - \frac{\kappa_I}{\kappa} \left( 1 - 3 a^2 + 2 a^3 \right)\f$, \f$a = \frac{\kappa - \kappa_I}{\kappa_C - \kappa_I}\f$ |
| `multilinear` | `kappaP`, `kappaC` | \f$1 - \frac{\kappa_I}{\kappa}\f$ up to \f$\kappa_P\f$, then \f$1 - \frac{\kappa_I}{\kappa} \frac{\kappa_C - \kappa}{\kappa_C - \kappa_P}\f$ |

Laws that reach \f$\omega = 1\f$ at \f$\kappa_C\f$ are capped just below it.
