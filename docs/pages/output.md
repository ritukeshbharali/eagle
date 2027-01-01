# Output {#output}

## Load-displacement data {#lodi}

The `Lodi` model (LodiModel) sums the internal force and averages the
displacement of a node group, per DOF type, and stores them as the
vectors `load` and `disp`. For DOF type j and the n nodes a of the group:

\f[
  \mathrm{load}_j = \sum_a f_{int,aj} , \qquad
  \mathrm{disp}_j = \frac{1}{n} \sum_a u_{aj} .
\f]

Sample and Graph modules read them, for
example as `model.model.lodi.disp[0]`:

```
lodi = { type = "Lodi"; group = "RightNodes"; };      // in the Multi model

lodi = "Sample"                                       // in extraModules
{
  file       = "$(CASE_NAME)_lodi.dat";
  dataSets   = [ "model.model.lodi.disp[0]", "model.model.lodi.load[0]" ];
  sampleWhen = "accepted";
};
```

`nodes` (node IDs) can be given in place of `group`.

## Paraview {#paraview}

`Paraview` (ParaviewModule), placed after the solver, writes a `.vtu`
file per step and a `.pvd` collection. In a parallel run each process
writes its own part of the mesh (`<fileName>_p<rank>_<step>.vtu`), and
the `.pvd` file lists the parts of all processes: open that file in
ParaView. The displacement field is always written. Extra fields are
requested with `pointData` (nodal, smoothed) and `cellData` (element
average):

### Tables {#tables}

| Table | SmallStrainContinuum | TotalLagrangianContinuum | GradientDamage |
|:------|:---------------------|:-------------------------|:---------------|
| `stress` | Cauchy stress | Cauchy stress σ = F S Fᵀ / J | Cauchy stress |
| `pk2` | — | 2nd Piola-Kirchhoff stress | — |
| `strain` | small strain | Green-Lagrange strain | small strain |
| `damage` | — | — | damage ω |

Every DOF is written as point data, including `eqv` for GradientDamage.
`TDepSmallStrainContinuum` writes the same tables as
`SmallStrainContinuum`. `TDepUpdatedLagrangianContinuum` writes `stress`
(Cauchy stress), `strain` (Hencky strain ln V) and `temperature`.

`PhaseFracture` writes `stress`, `strain` and `history` (the history
field H). So does `SaturatedPorousFracture`, with the degraded effective
stress; `MoistureFracture` also writes `moisture` (see @ref moisture).

### Input

`printInterval` sets the step interval; only accepted steps
are written.

```
vtk = "Paraview"
{
  fileName      = "$(CASE_NAME)_out";
  elements      = "DomainElems";
  printInterval = 10;
  pointData     = [ "stress" ];
};
```
