# Finite element models {#fem}

| Type name | Class | Kinematics | Materials |
|:----------|:------|:-----------|:----------|
| `SmallStrainContinuum` | SmallStrainContinuumModel | small strain, 1D / 2D (incl. axisymmetric) / 3D | `SMALL_STRAIN` |
| `TotalLagrangianContinuum` | TotalLagrangianContinuumModel | large strain, total Lagrangian, 2D (incl. axisymmetric) / 3D | `LARGE_STRAIN` |
| `GradientDamage` | GradientDamageModel | small strain, gradient enhanced damage, 1D / 2D / 3D (not axisymmetric) | `Damage` only |
| `PhaseFracture` | PhaseFractureModel | phase-field fracture; small or large strain, following the material | phase-field materials |
| `TDepSmallStrainContinuum` | TDepSmallStrainContinuumModel | as `SmallStrainContinuum`, plus nodal temperatures | `SMALL_STRAIN` (temperature used by `TDep*` materials) |

Each continuum model checks the material's kinematics when it is
created and rejects materials of the wrong kind. Boundary conditions
and loads are models too: see @ref constraints and @ref loads; the
`Lodi` model is described in @ref output.

All models are combined in a `Multi` model inside a `Matrix` model:

```
model = "Matrix"
{
  matrix.type = "FEM";

  model = "Multi"
  {
    models = [ "bulk", "cons", "lodi" ];

    bulk = "SmallStrainContinuum" { elements = "DomainElems"; shape = { ... }; material = { ... }; };
    cons = "Dirichlet"            { ... };
    lodi = "Lodi"                 { group = "RightNodes"; };
  };
};
```

## Axisymmetric analysis {#axisymmetric}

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

## Gradient damage {#gradient_damage}

`GradientDamage` (Peerlings et al., 1996) adds a nonlocal equivalent
strain DOF `eqv` to every node, solving eqv − c ∇²eqv = ε_eq(ε), and
drives the damage with it. With quadratic elements (Line3, Triangle6,
Quad8) the mid-side `eqv` DOFs are constrained so that `eqv` is
interpolated linearly.

@warning The tangent matrix of `GradientDamage` is not symmetric: the
`.pro` file must set `matrix.symmetric = false`.

## Temperature field {#temperature}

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

## Phase-field fracture {#phasefield}

`PhaseFracture` (PhaseFractureModel) is a monolithic phase-field model:
the unknowns are the displacements and the phase field `phi` (0 intact,
1 broken). The material splits the elastic energy into a degraded part
Ψ⁺ and an undegraded part Ψ⁻ (see @ref materials); irreversibility is
enforced with the history field H = max Ψ⁺.

The kinematics follow the material: a `SMALL_STRAIN` material
(`BourdinPhase`, `AmorPhase`, `MiehePhase`) gives a small strain model,
a `LARGE_STRAIN` material (`NeoHookePhase`, `MooneyRivlinPhase`) a total
Lagrangian model. `state = "AXISYMMETRIC"` selects the axisymmetric
formulation.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `fractureType` | `at1`, `at2`, `czmLinear`, `czmExponential`, `czmCornelissen`, `czmHyperbolic` | — |
| `griffithEnergy` | fracture energy G_c | — |
| `lengthScale` | regularisation length l₀ | — |
| `tensileStrength` | f_t, cohesive (`czm*`) models only | — |
| `residualStiffness` | k, added to g(φ) | 1e-7 |
| `penalty` | γ of the lower bound penalty γ/2 ⟨φ⟩₋² (φ ≥ 0) | automatic; 0 for `at2` |
| `keepOffDiags` | assemble the u-φ coupling blocks (consistent tangent) | false |
| `arcLenMode` | supply the dissipated energy for the arc-length solver | false |

- **`keepOffDiags`.** Without the coupling blocks the matrix is
  symmetric and Newton is a block approximation: use `BFGS` or a
  stepper that reduces the step when it fails. With them the tangent is
  consistent, and the `.pro` file must set `matrix.symmetric = false`.
- **`arcLenMode`.** Needed with `FlexArclen` and `DispArclen` (see
  @ref solvers): the model computes the energy dissipated in a step,
  Δ = ∫ (g(φ₀) − g(φ)) Ψ⁺ dV.
- **Phase-field bounds.** Use the `bounds` option of the nonlinear
  solver to keep `phi` in [0, 1].

The model writes the tables `stress` (Cauchy), `strain` and `history`
(see @ref output).

@warning With the volumetric-deviatoric splits (`AmorPhase`,
`NeoHookePhase`) the shear under a point load also drives the phase
field. Holding `phi = 0` on a small node group around the load point
avoids a spurious crack there (as in
`finitestrain/phasefield/rots3ptBending`).
