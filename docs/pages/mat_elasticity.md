# Elasticity {#mat_elasticity}

`Hooke` (HookeMaterial) is isotropic linear elasticity at small strain. In
3D, plane strain (\f$\varepsilon_{zz} = 0\f$) and axisymmetry:

\f[
  \boldsymbol{\sigma} = \lambda \, \mathrm{tr}(\boldsymbol{\varepsilon}) \, \boldsymbol{I}
    + 2 \mu \, \boldsymbol{\varepsilon} , \qquad
  \lambda = \frac{E \nu}{(1 + \nu)(1 - 2\nu)} , \qquad
  \mu = \frac{E}{2 (1 + \nu)} .
\f]

Plane stress (\f$\sigma_{zz} = 0\f$):

\f[
  \begin{Bmatrix} \sigma_{xx} \\ \sigma_{yy} \\ \sigma_{xy} \end{Bmatrix}
  = \frac{E}{1 - \nu^2}
  \begin{bmatrix} 1 & \nu & 0 \\ \nu & 1 & 0 \\ 0 & 0 & \frac{1 - \nu}{2} \end{bmatrix}
  \begin{Bmatrix} \varepsilon_{xx} \\ \varepsilon_{yy} \\ 2\varepsilon_{xy} \end{Bmatrix} .
\f]

In 1D the stress is the axial force, \f$\sigma = E A \, \varepsilon\f$.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `young` | Young's modulus E | 1 |
| `poisson` | Poisson's ratio ν | 0 |
| `state` | 2D: `PLANE_STRAIN`, `PLANE_STRESS` or `AXISYMMETRIC` | `PLANE_STRAIN` |
| `area` | 1D: cross-section area A | 1 |
| `rho` | density, for the mass matrix and `BodyLoad` | 0 |

```
material =
{
  type    = "Hooke";
  state   = "PLANE_STRAIN";
  young   = 20.e3;
  poisson = 0.18;
};
```

For elastic constants that depend on the temperature, use `TDepHooke` (see
@ref mat_temperature). For large rotations, use `StVenantKirchhoff` (see
@ref mat_largestrain).
