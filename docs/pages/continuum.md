# Continuum models {#continuum}

| Type name | Strain | Stress | Integrals over | Temperature |
|:----------|:-------|:-------|:---------------|:------------|
| `SmallStrainContinuum` | small strain ε | Cauchy σ | undeformed body | no |
| `TDepSmallStrainContinuum` | small strain ε | Cauchy σ | undeformed body | yes |
| `TotalLagrangianContinuum` | Green-Lagrange E | 2nd Piola-Kirchhoff S | undeformed body | no |
| `TDepUpdatedLagrangianContinuum` | Hencky ln U | Cauchy σ | deformed body | yes |

All of them have the displacements `ux`, `uy`, `uz` as unknowns and the
properties `elements`, `shape` and `material`. They assemble the left-hand
side of the weak forms below; the loads come from the load models (see
@ref loads). The inertia term is only used by modules that ask for the
mass matrix, such as `Modal`.

## Small strain {#smallstrain}

`SmallStrainContinuum` (SmallStrainContinuumModel) and
`TDepSmallStrainContinuum` (TDepSmallStrainContinuumModel) solve

\f[
  \int_\Omega \rho \, \delta\boldsymbol{u} \cdot \ddot{\boldsymbol{u}} \, d\Omega
  + \int_\Omega \delta\boldsymbol{\varepsilon} : \boldsymbol{\sigma}(\boldsymbol{\varepsilon}, T) \, d\Omega
  = \int_\Omega \delta\boldsymbol{u} \cdot \boldsymbol{b} \, d\Omega
  + \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
  \qquad
  \boldsymbol{\varepsilon} = \tfrac{1}{2} \left( \nabla\boldsymbol{u} + \nabla\boldsymbol{u}^T \right) .
\f]

With the strain-displacement matrix \f$\mathbf{B}\f$ and the material
tangent \f$\mathbf{D} = \partial\boldsymbol{\sigma} / \partial\boldsymbol{\varepsilon}\f$:

\f[
  \mathbf{f}_{int} = \int_\Omega \mathbf{B}^T \boldsymbol{\sigma} \, d\Omega , \qquad
  \mathbf{K} = \int_\Omega \mathbf{B}^T \mathbf{D} \mathbf{B} \, d\Omega , \qquad
  \mathbf{M} = \int_\Omega \rho \, \mathbf{N}^T \mathbf{N} \, d\Omega .
\f]

```
bulk = "SmallStrainContinuum"
{
  elements = "DomainElems";
  shape    = { type = "Quad4"; intScheme = "Gauss2*Gauss2"; };
  material = { type = "Hooke"; state = "PLANE_STRAIN"; young = 20.e3; poisson = 0.18; };
};
```

## Total Lagrangian {#totallagrangian}

`TotalLagrangianContinuum` (TotalLagrangianContinuumModel) is for large
strains, with everything referred to the undeformed body
\f$\Omega_0\f$:

\f[
  \int_{\Omega_0} \rho_0 \, \delta\boldsymbol{u} \cdot \ddot{\boldsymbol{u}} \, d\Omega_0
  + \int_{\Omega_0} \delta\boldsymbol{E} : \boldsymbol{S}(\boldsymbol{E}) \, d\Omega_0
  = \delta W_{ext} ,
\f]

\f[
  \boldsymbol{F} = \boldsymbol{I} + \frac{\partial\boldsymbol{u}}{\partial\boldsymbol{X}} , \qquad
  \boldsymbol{E} = \tfrac{1}{2} \left( \boldsymbol{F}^T \boldsymbol{F} - \boldsymbol{I} \right) , \qquad
  \boldsymbol{\sigma} = \frac{1}{J} \, \boldsymbol{F} \boldsymbol{S} \boldsymbol{F}^T , \quad J = \det\boldsymbol{F} .
\f]

The tangent is the sum of a material and a geometric part, with
\f$\delta\boldsymbol{E} = \mathbf{B}_L(\boldsymbol{F}) \, \delta\mathbf{a}\f$:

\f[
  \mathbf{K} = \int_{\Omega_0} \mathbf{B}_L^T \mathbf{D} \mathbf{B}_L \, d\Omega_0 + \mathbf{K}_{geo} , \qquad
  \mathbf{K}_{geo}^{ab} = \boldsymbol{I} \int_{\Omega_0} \nabla_0 N_a \cdot \boldsymbol{S} \, \nabla_0 N_b \, d\Omega_0 .
\f]

It needs a `LARGE_STRAIN` material (see @ref mat_largestrain), in 2D
plane strain or axisymmetric:

```
bulk = "TotalLagrangianContinuum"
{
  elements = "DomainElems";
  shape    = { type = "Triangle3"; intScheme = "Gauss1"; };
  material = { type = "NeoHooke"; state = "PLANE_STRAIN"; lambda = 4.8e3; mu = 8.5e3; };
};
```

## Updated Lagrangian {#hencky}

`TDepUpdatedLagrangianContinuum` (TDepUpdatedLagrangianContinuumModel)
uses the logarithmic (Hencky) strain and the true (Cauchy) stress,
integrated over the current configuration \f$\Omega\f$:

\f[
  \int_{\Omega_0} \rho_0 \, \delta\boldsymbol{u} \cdot \ddot{\boldsymbol{u}} \, d\Omega_0
  + \int_\Omega \nabla\delta\boldsymbol{u} : \boldsymbol{\sigma} \, d\Omega
  = \delta W_{ext} .
\f]

The materials are the `SMALL_STRAIN` ones. With the polar decomposition
of the deformation gradient, the material gets \f$\ln\boldsymbol{U}\f$ in
place of the small strain, and its stress
\f$\hat{\boldsymbol{\sigma}}\f$ is rotated:

\f[
  \boldsymbol{F} = \left( \boldsymbol{I} - \frac{\partial\boldsymbol{u}}{\partial\boldsymbol{x}} \right)^{-1}
    = \boldsymbol{R} \boldsymbol{U} , \qquad
  \ln\boldsymbol{U} = \sum_a \ln\lambda_a \, \boldsymbol{N}_a \otimes \boldsymbol{N}_a , \qquad
  \boldsymbol{\sigma} = \boldsymbol{R} \, \hat{\boldsymbol{\sigma}}(\ln\boldsymbol{U}, T) \, \boldsymbol{R}^T ,
\f]

with \f$\lambda_a\f$ and \f$\boldsymbol{N}_a\f$ the principal stretches and
directions. The history variables (plastic strain, backstress) stay in the
unrotated frame, so the result is objective.

- **Logarithmic split.** Elastic, plastic and thermal strains add up as
  logarithmic strains. The stress-free thermal stretch is exp(ε_th).
- **2D.** Plane strain and axisymmetric; `PLANE_STRESS` is rejected.
- **Mass.** Reference volume times ρ(`tref`), as in `BodyLoad`.
- **Loads.** The load models act on the undeformed geometry.

The tangent has the usual two parts on the current volume; HenckyKinematics
gives the spatial tangent \f$\mathbf{c}\f$:

\f[
  \mathbf{K}^{ab} = \int_\Omega \mathbf{B}_a^T \mathbf{c} \, \mathbf{B}_b \, d\Omega
    + \boldsymbol{I} \int_\Omega \nabla N_a \cdot \boldsymbol{\sigma} \, \nabla N_b \, d\Omega .
\f]

@warning The tangent matrix is not symmetric, because σ and not J σ is a
function of the Hencky strain: the `.pro` file must set
`matrix.symmetric = false`.

Examples: `demo/commercial/solidmech/thermal/rotor67` and `e3blisk`.

## Nodal temperatures {#temperature}

`TDepSmallStrainContinuum` and `TDepUpdatedLagrangianContinuum` read
nodal temperatures from NodeTables in the data file, one table per time:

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
With a material that does not use the temperature, such as `Hooke`,
the tables have no effect and the model gives a warning.

In equations, for \f$t_j \le t \le t_{j+1}\f$ and with the nodal values
\f$T_a^j\f$ of table \f$j\f$:

\f[
  T(\boldsymbol{x}, t) = \sum_a N_a(\boldsymbol{x}) \, T_a(t) , \qquad
  T_a(t) = T_a^j + \frac{t - t_j}{t_{j+1} - t_j} \left( T_a^{j+1} - T_a^j \right) .
\f]

In the data file, a table has one column and a value for every node of
the model:

```
<NodeTable name = "temp0">
  <Section columns = "temp">
    all 20.0;
  </Section>
</NodeTable>
```

How the temperature enters the stress is described in @ref mat_temperature.

## Axisymmetric analysis {#axisymmetric}

The continuum models switch to an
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
  - updated Lagrangian: the hoop stretch is r / R, with r the current
    radius; B gets the row N_a / r and the geometric stiffness the term
    σ_θθ N_a N_b / r².
- **Full ring:** integration weights are multiplied by 2πr (total Lagrangian: 2πR), so
  internal forces, reactions and `Lodi` loads are for the full ring, and
  the mass matrix is the full ring mass.

@note All materials accept `AXISYMMETRIC`. `GradientDamage`,
`SaturatedPorous` and `SaturatedPorousFracture` reject it.
