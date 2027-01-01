# Finite element models {#fem}

| Type name | Class | Kinematics | Materials |
|:----------|:------|:-----------|:----------|
| `SmallStrainContinuum` | SmallStrainContinuumModel | small strain, 1D / 2D (incl. axisymmetric) / 3D | `SMALL_STRAIN` |
| `TotalLagrangianContinuum` | TotalLagrangianContinuumModel | large strain, total Lagrangian, 2D (incl. axisymmetric) / 3D | `LARGE_STRAIN` |
| `GradientDamage` | GradientDamageModel | small strain, gradient enhanced damage, 1D / 2D / 3D (not axisymmetric) | `Damage` only |
| `PhaseFracture` | PhaseFractureModel | phase-field fracture; small or large strain, following the material | phase-field materials |
| `SaturatedPorous` | SaturatedPorousModel | small strain Biot consolidation (u, p), 1D / 2D / 3D (not axisymmetric) | `SMALL_STRAIN` |
| `SaturatedPorousFracture` | SaturatedPorousFractureModel | small strain hydraulic fracture (u, p, phi), 1D / 2D / 3D (not axisymmetric) | small strain phase-field materials |
| `MoistureFracture` | MoistureFractureModel | desiccation cracking (u, dw, phi); small or large strain, following the material, 1D / 2D (incl. axisymmetric) / 3D | phase-field materials |
| `TDepSmallStrainContinuum` | TDepSmallStrainContinuumModel | as `SmallStrainContinuum`, plus nodal temperatures | `SMALL_STRAIN` (temperature used by `TDep*` materials) |
| `TDepUpdatedLagrangianContinuum` | TDepUpdatedLagrangianContinuumModel | large strain, updated Lagrangian, Hencky strain and Cauchy stress, plus nodal temperatures, 2D (incl. axisymmetric) / 3D | `SMALL_STRAIN` (gets the Hencky strain) |

Each continuum model checks the material's kinematics when it is
created and rejects materials of the wrong kind. Boundary conditions
and loads are models too: see @ref constraints and @ref loads; the
`Lodi` model is described in @ref output.

The large strain models check in every integration point that the
element is not turned inside out (det F > 0, and F_θθ > 0 if
axisymmetric). If it is, they throw an exception, and an adaptive
stepper retries with a smaller step.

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

## Hencky strain and Cauchy stress {#hencky}

`TDepUpdatedLagrangianContinuum` uses the logarithmic (Hencky) strain and
the true (Cauchy) stress, integrated over the current configuration. The materials are the `SMALL_STRAIN`
ones. With F = R U, the material gets ln U in place of the small strain,
and its stress is rotated: σ = R σ̂(ln U, T) Rᵀ. The history variables
(plastic strain, backstress) stay in the unrotated frame, so the result
is objective.

- **Logarithmic split.** Elastic, plastic and thermal strains add up as
  logarithmic strains. The stress-free thermal stretch is exp(ε_th).
- **2D.** Plane strain and axisymmetric; `PLANE_STRESS` is rejected.
- **Mass.** Reference volume times ρ(`tref`), as in `BodyLoad`.
- **Loads.** The load models act on the undeformed geometry.

@warning The tangent matrix is not symmetric, because σ and not J σ is a
function of the Hencky strain: the `.pro` file must set
`matrix.symmetric = false`.

Examples: `demo/commercial/solidmech/thermal/rotor67` and `e3blisk`.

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
  Δ = ∫ (g(φ₀) − g(φ)) Ψ⁺ dV. With more than one fracture model (for
  example one per material), set it in all of them: their energies are
  added.
- **Phase-field bounds.** Use the `bounds` option of the nonlinear
  solver to keep `phi` in [0, 1].

The model writes the tables `stress` (Cauchy), `strain` and `history`
(see @ref output).

@warning With the volumetric-deviatoric splits (`AmorPhase`,
`NeoHookePhase`) the shear under a point load also drives the phase
field. Holding `phi = 0` on a small node group around the load point
avoids a spurious crack there (as in
`finitestrain/phasefield/rots3ptBending`).

## Poromechanics {#poromech}

Both models solve for the displacements `ux`, `uy` (`uz`) and the pore
pressure `p` of a fully saturated porous medium, with backward Euler in
time and the time step `dtime`. The material gives the effective
stress. Both models advance the time `t` by `dtime` at the start of a
step, unless a stepper (`AdaptiveStepping`) or another model already
did, so the time is advanced once per step with any solver. With
quadratic shapes (`Quad8`, `Triangle6`, ...) the pressure
of the mid-side nodes is tied to the corner nodes (Taylor-Hood). A
stepper can change the time step with XActions::SET_STEP_SIZE.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `intrinPerm` | intrinsic permeability κ | 1e-12 |
| `fluidVisc` | dynamic viscosity μ | 8.9e-4 |
| `solidStiff` | bulk modulus of the grains K_s | 1e10 |
| `fluidStiff` | bulk modulus of the fluid K_f | 2e9 |
| `porosity` | porosity n | 0.375 |
| `biotCoeff` | Biot coefficient α | 1 |
| `dtime` | time step | 1 |

`SaturatedPorous` (SaturatedPorousModel) has no gravity; its pressure
equation is multiplied by −Δt, so the tangent is symmetric.

`SaturatedPorousFracture` (SaturatedPorousFractureModel) adds the phase
field `phi` (hydraulic fracturing). The fracture properties
(`fractureType`, `griffithEnergy`, `lengthScale`, `tensileStrength`,
`keepOffDiags`, `arcLenMode`) are those of `PhaseFracture`; besides:

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `permType` | `fixedIsoPerm`, `volStrainPerm`, `tensileStrainPerm`, `interpolatedPerm`, `cubicIsoPerm`, `cubicPerm` | — |
| `fracIntrinPerm`, `fracFluidVisc` | fracture permeability (`interpolatedPerm`; bound of the cubic law with `boundPerm`) | 1e-12, 8.9e-4 |
| `boundPerm` | bound the cubic law permeability | false |
| `fracPorosity` | the porosity grows to 1 for φ > 0.8 | false |
| `gravity`, `rhoSolid`, `rhoFluid` | gravity (−y in 2D) and the densities | true, 2000, 1000 |
| `convexify` | degrade with φ of the last step | false |

`tensileStrainPerm` increases the permeability with the largest principal
strain, if that is positive.

The tangent is unsymmetric. With `arcLenMode = true` it supplies the
dissipated energy and the unit load for `FlexArclen` with
`timeStepBased = true` and the `ConstLoadArclen` model (see
@ref constlstarclen): the fluid injection stays constant and the time
step is the arc-length unknown. It writes the tables `stress`
(degraded effective stress), `strain` and `history`.

`MoistureFracture` (MoistureFractureModel) couples Fick moisture
diffusion, a hygral (shrinkage) strain and phase-field fracture, after
Lan et al. (2024). The unknowns are the displacements, the moisture
change `dw` = w − w0 and `phi`. The moisture equation is uncoupled
from the deformation; the hygral strain ε_w(w) = ∫ α dw acts on all
normal components (also zz in plane strain), with α = 0 below
`residualMoisture`, a linear ramp up to `shrinkCoeff` at
`normalMoisture`, and `shrinkCoeff` above. As in `PhaseFracture`, the
kinematics follow the material (large strain: F = F_e (1 + ε_w) I).
The fracture properties (`fractureType`, `griffithEnergy`,
`lengthScale`, `tensileStrength`, `residualStiffness`, `penalty`,
`keepOffDiags`) are those of `PhaseFracture`; besides:

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `diffusivity` | moisture diffusivity D | — |
| `initMoisture` | initial moisture content w0 | — |
| `shrinkCoeff` | largest shrinkage coefficient α_max | 0 |
| `residualMoisture`, `normalMoisture` | start and end of the ramp of α | −1e30, `residualMoisture` |
| `dtime` | time step (also follows `AdaptiveStepping`) | 1 |
| `samplePoint` | point whose w and φ are stored as `pointW`, `pointPhi` | none |

The tangent is unsymmetric (the u–w block is always assembled). It
writes the tables `stress` (degraded Cauchy stress), `strain`,
`history` and `moisture` (`w`, `alpha`, `ew`), and on each commit the
model variables `meanW` (volume average of w), `pointW` and `pointPhi`
for a `Sample` module. In a parallel run these variables are the same on
all processes: `meanW` is summed over the processes, and the sampled
node (the closest node of all processes) is reported by the process
that owns it.

