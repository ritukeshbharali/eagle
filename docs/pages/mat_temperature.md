# Temperature-dependent materials {#mat_temperature}

Temperature-dependent materials derive from TDepMaterial. They need one of
the `TDep*` continuum models, which pass the temperature to the material
(see @ref temperature). Every property can be a constant or a table in the
temperature (TempTable).

| Type name | See |
|:----------|:----|
| `TDepHooke` | @ref tdephooke |
| `BISO`, `MISO`, `BKIN`, `MKIN` | @ref plasticity |

## Shared properties {#tdep_properties}

| Property | Meaning |
|:---------|:--------|
| `temps` | shared table temperatures |
| `tref` | reference (strain-free) temperature |
| `rho` | density ρ(T) |
| `alpha` | thermal expansion, as selected by `alphaType` = `secant` (default), `instantaneous` or `strain` |
| `alphaDefTemp` | temperature the secant `alpha` was measured from (default `tref`) |

With a shared list `temps`, a table has one value per temperature. A
property can also have its own temperatures:
`young = { temps = [...]; values = [...]; }`.

## Thermal strain {#thermal_strain}

The thermal strain is isotropic and is subtracted from the total strain:

\f[
  \boldsymbol{\sigma} = \boldsymbol{\sigma}_m(\boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}_{th}, T) , \qquad
  \boldsymbol{\varepsilon}_{th} = \varepsilon_{th}(T) \, \boldsymbol{I} .
\f]

With \f$T_r\f$ = `tref` and \f$T_d\f$ = `alphaDefTemp`:

\f[
  \varepsilon_{th}(T) =
  \begin{cases}
    \alpha(T) (T - T_d) - \alpha(T_r) (T_r - T_d) & \text{secant} \\[4pt]
    \displaystyle\int_{T_r}^{T} \alpha(\vartheta) \, d\vartheta & \text{instantaneous} \\[4pt]
    \alpha(T) - \alpha(T_r) & \text{strain}
  \end{cases}
\f]

For \f$T_d = T_r\f$ the secant form is the usual
\f$\alpha(T) (T - T_r)\f$. In `TDepUpdatedLagrangianContinuum` the strains
are logarithmic, so the stress-free stretch is
\f$\exp(\varepsilon_{th})\f$.

## TDepHooke {#tdephooke}

`TDepHooke` (TDepHookeMaterial) is the law of `Hooke` (see
@ref mat_elasticity) with the elastic constants at the current temperature:

\f[
  \boldsymbol{\sigma} = \mathbf{D}\left( E(T), \nu(T) \right) \left( \boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}_{th}(T) \right) .
\f]

The stress depends only on the current strain and temperature, not on the
path. The properties are `young` and `poisson` (tables), `state`, `area`
(1D) and the shared properties above.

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

## Interpolation in temperature {#tempinterpolation}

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

The stress-strain curves of `MISO` and `MKIN` are interpolated as described
in @ref plasticity_temperature.
