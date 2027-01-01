# Large strain {#mat_largestrain}

These materials give the 2nd Piola-Kirchhoff stress S as a function of the
Green-Lagrange strain E, for `TotalLagrangianContinuum`. They support 3D,
plane strain and axisymmetry. The large strain materials with a phase
field are described in @ref mat_phasefield.

## NeoHooke {#neohooke}

`NeoHooke` (NeoHookeMaterial) is compressible hyperelasticity with an
isochoric-volumetric split. With
\f$\boldsymbol{C} = \boldsymbol{I} + 2 \boldsymbol{E}\f$,
\f$I_1 = \mathrm{tr}(\boldsymbol{C})\f$,
\f$J = \sqrt{\det\boldsymbol{C}}\f$ and
\f$\kappa = \lambda + \tfrac{2}{3} \mu\f$:

\f[
  \Psi = \frac{\mu}{2} \left( J^{-2/3} I_1 - 3 \right) + \frac{\kappa}{2} \left( \ln J \right)^2 ,
\f]

\f[
  \boldsymbol{S} = \frac{\partial\Psi}{\partial\boldsymbol{E}}
    = \mu J^{-2/3} \left( \boldsymbol{I} - \tfrac{1}{3} I_1 \boldsymbol{C}^{-1} \right)
    + \kappa \ln J \, \boldsymbol{C}^{-1} .
\f]

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `lambda` | Lamé parameter λ | — |
| `mu` | shear modulus μ | — |
| `state` | 2D: `PLANE_STRAIN` or `AXISYMMETRIC` | `PLANE_STRAIN` |
| `rho` | density | 0 |

```
material = { type = "NeoHooke"; state = "PLANE_STRAIN"; lambda = 1.2e4; mu = 8.0e3; };
```

## StVenantKirchhoff {#stvenant}

`StVenantKirchhoff` (StVenantKirchhoffMaterial) is the law of `Hooke`
between S and E:

\f[
  \Psi = \frac{\lambda}{2} \, \mathrm{tr}(\boldsymbol{E})^2 + \mu \, \boldsymbol{E} : \boldsymbol{E} , \qquad
  \boldsymbol{S} = \lambda \, \mathrm{tr}(\boldsymbol{E}) \, \boldsymbol{I} + 2 \mu \, \boldsymbol{E} .
\f]

It is meant for large displacements and rotations with small to moderate
strains. It softens under strong compression; use `NeoHooke` there. The
properties are `young`, `poisson`, `state` and `rho`, as for `Hooke` (see
@ref mat_elasticity).

```
material = { type = "StVenantKirchhoff"; young = 1.14e5; poisson = 0.33; rho = 4.43e-9; };
```
