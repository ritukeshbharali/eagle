# Fracture models {#fracture}

Two models regularise cracks with an internal length, so that the results
do not depend on the mesh once it resolves that length:

| Type name | Extra unknown | %Material | Kinematics |
|:----------|:--------------|:---------|:-----------|
| `GradientDamage` | nonlocal equivalent strain `eqv` | @ref mat_damage "Damage" | small strain |
| `PhaseFracture` | phase field `phi` | @ref mat_phasefield "phase-field materials" | small or large strain |

Phase-field fracture is also part of the coupled models
`SaturatedPorousFracture` and `MoistureFracture`, see @ref poromech.

## Gradient damage {#gradient_damage}

`GradientDamage` (GradientDamageModel; Peerlings et al., 1996) adds a
nonlocal equivalent strain \f$\bar{\varepsilon}\f$ (`eqv`) to every node
and drives the damage with it:

\f[
  \bar{\varepsilon} - c \, \nabla^2 \bar{\varepsilon} = \varepsilon_{eq}(\boldsymbol{\varepsilon})
  \quad \text{in } \Omega , \qquad
  \nabla\bar{\varepsilon} \cdot \boldsymbol{n} = 0 \quad \text{on } \Gamma ,
\f]

with \f$c\f$ the `lengthScale` of the material (a length squared) and
\f$\varepsilon_{eq}\f$ the local equivalent strain. The weak form is

\f[
  \int_\Omega \delta\boldsymbol{\varepsilon} : \left( 1 - \omega(\kappa) \right) \mathbb{D} : \boldsymbol{\varepsilon} \, d\Omega
  = \delta W_{ext} , \qquad
  \kappa = \max_{\tau \le t} \bar{\varepsilon}(\tau) ,
\f]

\f[
  \int_\Omega \left( \delta\bar{\varepsilon} \, \bar{\varepsilon}
    + c \, \nabla\delta\bar{\varepsilon} \cdot \nabla\bar{\varepsilon} \right) d\Omega
  - \int_\Omega \delta\bar{\varepsilon} \, \varepsilon_{eq}(\boldsymbol{\varepsilon}) \, d\Omega = 0 .
\f]

With quadratic elements (Line3, Triangle6, Quad8) the mid-side `eqv` DOFs
are constrained so that `eqv` is interpolated linearly.

@warning The tangent matrix of `GradientDamage` is not symmetric: the
`.pro` file must set `matrix.symmetric = false`.

## Phase-field fracture {#phasefield}

`PhaseFracture` (PhaseFractureModel) is a monolithic phase-field model:
the unknowns are the displacements and the phase field \f$\phi\f$ (`phi`,
0 intact, 1 broken). The energy is

\f[
  \mathcal{E}(\boldsymbol{u}, \phi) = \int_\Omega \left[
    g(\phi) \, \Psi^+(\boldsymbol{\varepsilon}) + \Psi^-(\boldsymbol{\varepsilon})
    + \frac{G_c}{c_w} \left( \frac{w(\phi)}{l_0} + l_0 \, \vert\nabla\phi\vert^2 \right)
  \right] d\Omega .
\f]

The material splits the elastic energy into the degraded part
\f$\Psi^+\f$ and the undegraded part \f$\Psi^-\f$ (see
@ref mat_phasefield).

### Weak form

\f[
  \int_\Omega \delta\boldsymbol{\varepsilon} :
    \left( g(\phi) \, \boldsymbol{\sigma}^+ + \boldsymbol{\sigma}^- \right) d\Omega = \delta W_{ext} ,
\f]

\f[
  \int_\Omega \delta\phi \left( g'(\phi) \, \mathcal{H}
    + \frac{G_c}{c_w l_0} \, w'(\phi) + \gamma \, \langle\phi\rangle_- \right) d\Omega
  + \int_\Omega \frac{2 G_c l_0}{c_w} \, \nabla\delta\phi \cdot \nabla\phi \, d\Omega = 0 ,
\f]

with \f$\langle\phi\rangle_- = \min(\phi, 0)\f$. Irreversibility is
enforced with the history field, which replaces \f$\Psi^+\f$:

\f[
  \mathcal{H}(t) = \max \left( \Psi_0 , \, \max_{\tau \le t} \Psi^+(\boldsymbol{\varepsilon}(\tau)) \right) .
\f]

### Crack density and degradation {#fracture_types}

`fractureType` selects \f$w(\phi)\f$, \f$c_w\f$ and the parameters of

\f[
  g(\phi) = \frac{(1 - \phi)^p}{(1 - \phi)^p
    + a_1 \phi \left( 1 + a_2 \phi + a_2 a_3 \phi^2 \right)} + k .
\f]

| fractureType | \f$w(\phi)\f$ | \f$c_w\f$ | \f$p\f$ | \f$a_1\f$ | \f$a_2\f$ | \f$a_3\f$ | \f$\Psi_0\f$ |
|:---------------|:--------------|:----------|:--------|:----------|:----------|:----------|:-------------|
| `at1` | \f$\phi\f$ | 8/3 | 2 | 2 | −1/2 | 0 | \f$3 G_c / (16 l_0)\f$ |
| `at2` | \f$\phi^2\f$ | 2 | 2 | 2 | −1/2 | 0 | 0 |
| `czmLinear` | \f$2\phi - \phi^2\f$ | \f$\pi\f$ | 2 | below | −1/2 | 0 | \f$f_t^2 / (2E)\f$ |
| `czmExponential` | \f$2\phi - \phi^2\f$ | \f$\pi\f$ | 2.5 | below | \f$2^{5/3} - 3\f$ | 0 | \f$f_t^2 / (2E)\f$ |
| `czmCornelissen` | \f$2\phi - \phi^2\f$ | \f$\pi\f$ | 2 | below | 1.3868 | 0.6567 | \f$f_t^2 / (2E)\f$ |
| `czmHyperbolic` | \f$2\phi - \phi^2\f$ | \f$\pi\f$ | 4 | below | \f$2^{7/3} - 4.5\f$ | 0 | \f$f_t^2 / (2E)\f$ |

For `at1` and `at2` this is \f$g(\phi) = (1 - \phi)^2 + k\f$. The cohesive
models (`czm...`) use the tensile strength:

\f[
  a_1 = \frac{4 E G_c}{\pi l_0 f_t^2} .
\f]

### Kinematics

The kinematics follow the material: a `SMALL_STRAIN` material
(`BourdinPhase`, `AmorPhase`, `MiehePhase`) gives a small strain model,
a `LARGE_STRAIN` material (`NeoHookePhase`, `MooneyRivlinPhase`) a total
Lagrangian model, with E and S in place of ε and σ.
`state = "AXISYMMETRIC"` selects the axisymmetric formulation.

### Properties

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

The default penalty keeps \f$\phi\f$ above about −TOL (Gerasimov and De
Lorenzis, 2019):

\f[
  \gamma = \frac{8}{3} \, \frac{G_c \, w'(0)}{c_w l_0} \, \frac{27}{64 \, \mathrm{TOL}^2} , \qquad \mathrm{TOL} = 0.01 .
\f]

- **`keepOffDiags`.** Without the coupling blocks the matrix is
  symmetric and Newton is a block approximation: use `BFGS` or a
  stepper that reduces the step when it fails. With them the tangent is
  consistent, and the `.pro` file must set `matrix.symmetric = false`.
- **`arcLenMode`.** Needed with `FlexArclen` and `DispArclen` (see
  @ref arclength): the model computes the energy dissipated in a step,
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
