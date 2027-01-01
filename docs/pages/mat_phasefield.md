# Phase-field fracture {#mat_phasefield}

These materials split the strain energy into a part that is degraded by
the phase field and a part that is not:

\f[
  \Psi(\boldsymbol{\varepsilon}, \phi) = g(\phi) \, \Psi^+(\boldsymbol{\varepsilon}) + \Psi^-(\boldsymbol{\varepsilon}) , \qquad
  \boldsymbol{\sigma} = g \, \boldsymbol{\sigma}^+ + \boldsymbol{\sigma}^- , \qquad
  \boldsymbol{\sigma}^\pm = \frac{\partial\Psi^\pm}{\partial\boldsymbol{\varepsilon}} .
\f]

\f$\Psi^+\f$ drives the crack. The model supplies \f$g(\phi)\f$ and the
fracture properties, see @ref phasefield. In a continuum model these
materials give the undegraded response (g = 1).

| Type name | Kinematics | Degraded part | Properties |
|:----------|:-----------|:--------------|:-----------|
| `BourdinPhase` | small strain | everything | as `Hooke` |
| `AmorPhase` | small strain | deviatoric, and volumetric in tension | `young`, `poisson` |
| `MiehePhase` | small strain | tensile principal strains | `young`, `poisson` |
| `NeoHookePhase` | large strain | isochoric, and volumetric for J > 1 | `lambda`, `mu` |
| `MooneyRivlinPhase` | large strain | isochoric only | `c1`, `c2`, `kappa` |

All of them also take `state` and `rho`. `PLANE_STRESS` and 1D are only
possible with `BourdinPhase`. Below,
\f$\langle x\rangle_+ = \max(x, 0)\f$ and
\f$\langle x\rangle_- = \min(x, 0)\f$.

```
material = { type = "MiehePhase"; state = "PLANE_STRAIN"; young = 210.e3; poisson = 0.3; };
```

## BourdinPhase {#bourdin}

No split (BourdinPhaseMaterial; Bourdin et al., 2000), so cracks also form
in compression:

\f[
  \Psi^+ = \tfrac{1}{2} \, \boldsymbol{\varepsilon} : \mathbb{D} : \boldsymbol{\varepsilon} , \qquad \Psi^- = 0 .
\f]

## AmorPhase {#amor}

Volumetric-deviatoric split (AmorPhaseMaterial; Amor et al., 2009), with
\f$\boldsymbol{e}\f$ the deviatoric strain:

\f[
  \Psi^+ = \tfrac{1}{2} K \langle\mathrm{tr}\,\boldsymbol{\varepsilon}\rangle_+^2 + G \, \boldsymbol{e} : \boldsymbol{e} , \qquad
  \Psi^- = \tfrac{1}{2} K \langle\mathrm{tr}\,\boldsymbol{\varepsilon}\rangle_-^2 , \qquad
  K = \frac{E}{3 (1 - 2\nu)} , \quad G = \frac{E}{2 (1 + \nu)} .
\f]

## MiehePhase {#miehe}

Spectral split (MiehePhaseMaterial; Miehe et al., 2010), with the principal
strains \f$\varepsilon_a\f$ and directions \f$\boldsymbol{n}_a\f$:

\f[
  \boldsymbol{\varepsilon}^\pm = \sum_{a=1}^{3} \langle\varepsilon_a\rangle_\pm \, \boldsymbol{n}_a \otimes \boldsymbol{n}_a , \qquad
  \Psi^\pm = \tfrac{1}{2} \lambda \langle\mathrm{tr}\,\boldsymbol{\varepsilon}\rangle_\pm^2
    + \mu \, \boldsymbol{\varepsilon}^\pm : \boldsymbol{\varepsilon}^\pm .
\f]

## NeoHookePhase {#neohookephase}

The large strain counterpart of `AmorPhase` (NeoHookePhaseMaterial). The
energy is that of `NeoHooke` (see @ref neohooke), with

\f[
  \Psi_{iso} = \frac{\mu}{2} \left( J^{-2/3} I_1 - 3 \right) , \qquad
  \Psi_{vol} = \frac{\kappa}{2} \left( \ln J \right)^2 , \qquad
  (\Psi^+, \Psi^-) =
  \begin{cases}
    (\Psi_{iso} + \Psi_{vol}, \; 0) & J > 1 \\[2pt]
    (\Psi_{iso}, \; \Psi_{vol})     & J \le 1 .
  \end{cases}
\f]

## MooneyRivlinPhase {#mooneyrivlinphase}

Compressible Mooney-Rivlin (MooneyRivlinPhaseMaterial); the volumetric part
is never degraded:

\f[
  \Psi^+ = c_1 \left( J^{-2/3} I_1 - 3 \right) + c_2 \left( J^{-4/3} I_2 - 3 \right) , \qquad
  \Psi^- = \frac{\kappa}{2} \left( \ln J \right)^2 , \qquad
  I_2 = \tfrac{1}{2} \left( I_1^2 - \mathrm{tr}(\boldsymbol{C}^2) \right) .
\f]

The initial shear modulus is \f$2 (c_1 + c_2)\f$.
