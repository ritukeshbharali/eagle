# Poromechanics {#poromech}

| Type name | Unknowns | For |
|:----------|:---------|:----|
| `SaturatedPorous` | u, `p` | consolidation |
| `SaturatedPorousFracture` | u, `p`, `phi` | hydraulic fracturing |
| `MoistureFracture` | u, `dw`, `phi` | desiccation cracking |

## Saturated porous media {#saturated}

`SaturatedPorous` and `SaturatedPorousFracture` solve for the
displacements `ux`, `uy` (`uz`) and the pore pressure `p` of a fully
saturated porous medium, with backward Euler in time and the time step
`dtime`. The material gives the effective stress. Both models advance the
time `t` by `dtime` at the start of a step, unless a stepper
(`AdaptiveStepping`) or another model already did, so the time is advanced
once per step with any solver. With quadratic shapes (`Quad8`,
`Triangle6`, ...) the pressure of the mid-side nodes is tied to the corner
nodes (Taylor-Hood). A stepper can change the time step with
XActions::SET_STEP_SIZE.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `intrinPerm` | intrinsic permeability κ | 1e-12 |
| `fluidVisc` | dynamic viscosity μ | 8.9e-4 |
| `solidStiff` | bulk modulus of the grains K_s | 1e10 |
| `fluidStiff` | bulk modulus of the fluid K_f | 2e9 |
| `porosity` | porosity n | 0.375 |
| `biotCoeff` | Biot coefficient α | 1 |
| `dtime` | time step | 1 |

### Consolidation {#consolidation}

`SaturatedPorous` (SaturatedPorousModel) solves the Biot equations without
gravity. With \f$\boldsymbol{u}_0\f$ and \f$p_0\f$ the values of the last
step:

\f[
  \int_\Omega \delta\boldsymbol{\varepsilon} :
    \left( \boldsymbol{\sigma}'(\boldsymbol{\varepsilon}) - \alpha p \boldsymbol{I} \right) d\Omega
  = \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
\f]

\f[
  - \int_\Omega \delta p \left( S (p - p_0)
      + \alpha \, \nabla\cdot(\boldsymbol{u} - \boldsymbol{u}_0) \right) d\Omega
  - \Delta t \int_\Omega \frac{\kappa}{\mu} \nabla\delta p \cdot \nabla p \, d\Omega
  = - \Delta t \int_{\Gamma_q} \delta p \, \bar{q} \, d\Gamma ,
\f]

with the storage coefficient

\f[
  S = \frac{n}{K_f} + \frac{\alpha - n}{K_s} .
\f]

The pressure equation is multiplied by \f$-\Delta t\f$, so the tangent is
symmetric.

### Hydraulic fracturing {#hydrofrac}

`SaturatedPorousFracture` (SaturatedPorousFractureModel) adds the phase
field `phi`:

\f[
  \int_\Omega \delta\boldsymbol{\varepsilon} :
    \left( g(\phi) \, \boldsymbol{\sigma}^+ + \boldsymbol{\sigma}^- - \alpha p \boldsymbol{I} \right) d\Omega
  - \int_\Omega \delta\boldsymbol{u} \cdot \rho \boldsymbol{g} \, d\Omega
  = \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
\f]

\f[
  \int_\Omega \delta p \, \frac{S (p - p_0) + \alpha (\varepsilon_v - \varepsilon_{v,0})}{\Delta t} \, d\Omega
  + \int_\Omega \nabla\delta p \cdot \mathbf{K} \left( \nabla p - \rho_f \boldsymbol{g} \right) d\Omega
  = \int_{\Gamma_q} \delta p \, \bar{q} \, d\Gamma ,
\f]

\f[
  \int_\Omega \delta\phi \left( g'(\phi) \, \mathcal{H} + \frac{G_c}{c_w l_0} w'(\phi) \right) d\Omega
  + \int_\Omega \frac{2 G_c l_0}{c_w} \nabla\delta\phi \cdot \nabla\phi \, d\Omega = 0 ,
\f]

with \f$\varepsilon_v\f$ the volumetric strain and
\f$\rho = n \rho_f + (1 - n) \rho_s\f$. The functions \f$g\f$, \f$w\f$ and
\f$\mathcal{H}\f$ are those of @ref phasefield, without the penalty term.
The fracture properties (`fractureType`, `griffithEnergy`, `lengthScale`,
`tensileStrength`, `keepOffDiags`, `arcLenMode`) are those of
`PhaseFracture`; besides:

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `permType` | `fixedIsoPerm`, `volStrainPerm`, `tensileStrainPerm`, `interpolatedPerm`, `cubicIsoPerm`, `cubicPerm` | — |
| `fracIntrinPerm`, `fracFluidVisc` | fracture permeability (`interpolatedPerm`; bound of the cubic law with `boundPerm`) | 1e-12, 8.9e-4 |
| `boundPerm` | bound the cubic law permeability | false |
| `fracPorosity` | the porosity grows to 1 for φ > 0.8 | false |
| `gravity`, `rhoSolid`, `rhoFluid` | gravity (−y in 2D) and the densities | true, 2000, 1000 |
| `convexify` | degrade with φ of the last step | false |

With `fracPorosity = true`, \f$n(\phi) = n + 25 (\phi - 0.8)^2 (1 - n)\f$
for \f$\phi > 0.8\f$.

`permType` selects the permeability \f$\mathbf{K}\f$, where
\f$\langle x \rangle = \max(x, 0)\f$, \f$\varepsilon_1\f$ is the largest
principal strain, and \f$\kappa_f\f$ and \f$\mu_f\f$ are `fracIntrinPerm`
and `fracFluidVisc`:

| permType | \f$\mathbf{K}\f$ |
|:-----------|:-----------------|
| `fixedIsoPerm` | \f$\frac{\kappa}{\mu} \boldsymbol{I}\f$ |
| `volStrainPerm` | \f$\frac{\kappa}{\mu} \left( 1 + 10^8 \langle \varepsilon_v / 3 \rangle \right) \boldsymbol{I}\f$ |
| `tensileStrainPerm` | \f$\frac{\kappa}{\mu} \left( 1 + 10^7 \langle \varepsilon_1 \rangle \right) \boldsymbol{I}\f$ |
| `interpolatedPerm` | \f$\frac{\kappa}{\mu} \boldsymbol{I} + 25 (\phi - 0.8)^2 \frac{\kappa_f}{\mu_f} \boldsymbol{I}\f$ |
| `cubicIsoPerm` | \f$\frac{\kappa}{\mu} \boldsymbol{I} + 25 (\phi - 0.8)^2 \frac{w_h^2}{12 \mu} \boldsymbol{I}\f$ |
| `cubicPerm` | \f$\frac{\kappa}{\mu} \boldsymbol{I} + 25 (\phi - 0.8)^2 \frac{w_h^2}{12 \mu} \left( \boldsymbol{I} - \boldsymbol{n} \otimes \boldsymbol{n} \right)\f$ |

The second term of the last three is present only for \f$\phi > 0.8\f$. The
cubic law uses the crack normal \f$\boldsymbol{n}\f$ and the opening
\f$w_h\f$, from the strain and the element area (volume in 3D) \f$A_e\f$:

\f[
  \boldsymbol{n} = \frac{\nabla\phi}{\vert\nabla\phi\vert} , \qquad
  w_h = \max \left( \sqrt{A_e} \left( 1 + \boldsymbol{n} \cdot \boldsymbol{\varepsilon} \, \boldsymbol{n} \right) , \,
    \sqrt{120 \, \kappa} \right) .
\f]

With `boundPerm = true`, \f$w_h^2 / (12 \mu)\f$ is at most
\f$\kappa_f / \mu_f\f$.

The tangent is unsymmetric. With `arcLenMode = true` it supplies the
dissipated energy and the unit load for `FlexArclen` with
`timeStepBased = true` and the `ConstLoadArclen` model (see
@ref constlstarclen): the fluid injection stays constant and the time
step is the arc-length unknown. It writes the tables `stress`
(degraded effective stress), `strain` and `history`.

## Moisture and desiccation cracking {#moisture}

`MoistureFracture` (MoistureFractureModel) couples Fick moisture
diffusion, a hygral (shrinkage) strain and phase-field fracture, after
Lan et al. (2024). The unknowns are the displacements, the moisture
change `dw` = w − w0 and `phi`. The moisture equation is uncoupled from
the deformation:

\f[
  \frac{\partial w}{\partial t} = D \, \nabla^2 w .
\f]

A change of moisture gives the hygral strain
\f$\varepsilon_w \boldsymbol{I}\f$, which acts on all normal components
(also zz in plane strain):

\f[
  \varepsilon_w(w) = \int_{w_0}^{w} \alpha(\xi) \, d\xi , \qquad
  \alpha(w) = \alpha_{max} \, \min \left( 1 , \, \max \left( 0 , \, \frac{w - w_{res}}{w_{nor} - w_{res}} \right) \right) ,
\f]

with \f$w_{res}\f$ the `residualMoisture`, \f$w_{nor}\f$ the
`normalMoisture` and \f$\alpha_{max}\f$ the `shrinkCoeff`. As in
`PhaseFracture`, the kinematics follow the material:

\f[
  \boldsymbol{\varepsilon}_e = \boldsymbol{\varepsilon} - \varepsilon_w \boldsymbol{I}
  \;\; \text{(small strain)} , \qquad
  \boldsymbol{F} = (1 + \varepsilon_w) \, \boldsymbol{F}_e
  \;\; \text{(large strain)} .
\f]

The elastic strain gives the stress and the energy \f$\Psi^+\f$ that drives
the phase field. In time, with \f$w_{old}\f$ the moisture of the last step
and \f$\bar{q}\f$ the scaled influx (zero without a load model):

\f[
  \int_\Omega \delta w \, \frac{w - w_{old}}{D \, \Delta t} \, d\Omega
  + \int_\Omega \nabla\delta w \cdot \nabla w \, d\Omega
  = \int_{\Gamma_q} \delta w \, \bar{q} \, d\Gamma .
\f]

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
