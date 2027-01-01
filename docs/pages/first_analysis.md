# First analysis {#first_analysis}

## Run a demo {#run}

An analysis is described by a `.pro` input file and a `.data` file
holding the mesh, the constraints and any tables. The L-shaped panel is a
small linear elastic example:

```sh
cd demo/research/solidmech/smallstrain/elasticity/winklerLPanel/serial
../../../../../../../build/eagle-opt problem.pro
```

It writes:

| File | Contents |
|:-----|:---------|
| `problem_lodi.dat` | displacement and load per step |
| `problem_out.pvd`, `.vtu` | the fields, for ParaView |
| `problem.log` | the log |

## The data file {#data_file}

`problem.data` includes the mesh and fixes the supports:

```
<Include source="problem.mesh"/>

<NodeConstraints>
  uy[BottomNodes] = 0.0;
  ux[BottomNodes] = 0.0;
</NodeConstraints>
```

The mesh file has the nodes, the elements and the named groups
(`BottomNodes`, `LoadNodes`, `DomainElems`) that the rest of the input
refers to. NodeTables, for example with temperatures, also go in the data
file. Comments are written as `<!-- ... -->`.

## The input file {#pro_file}

The `.pro` file is a tree of named blocks `name = { ... };`. The `type` of
a block selects the class; `name = "Type" { ... };` is a short form of
`type = "Type"`. Comments are `//` and `/* ... */`. The main blocks are:

| Block | Purpose |
|:------|:--------|
| `control` | when to stop, e.g. `runWhile = "i < 11"` with `i` the step number |
| `input` | the data file |
| `model` | what is solved: elements, materials, loads, constraints |
| `extraModules` | how it is solved, and the output |

### Model

The `Matrix` model holds the global matrix. Inside it, a `Multi` model
adds up the models named in `models`:

```
model = "Matrix"
{
  matrix.type      = "FEM";
  matrix.symmetric = true;

  model = "Multi"
  {
    models = [ "bulk", "cons", "lodi" ];

    bulk = "SmallStrainContinuum"
    {
      elements = "DomainElems";
      shape    = { type = "Triangle3"; intScheme = "Gauss1"; };
      material = { type = "Hooke"; state = "PLANE_STRAIN"; young = 20.e+3; poisson = 0.18; };
    };

    cons = "Dirichlet"
    {
      nodeGroups = "LoadNodes";
      dofs       = "uy";
      factors    = [ 1.0 ];
      stepSize   = 1.e-3;
    };

    lodi = "Lodi" { group = "LoadNodes"; };
  };
};
```

The order matters: constraint models come after the finite element model.
Some models need `matrix.symmetric = false`, see @ref matrix_symmetry.

### Modules

The modules run in the order of `modules`, so the output comes after the
solver:

```
extraModules =
{
  modules = [ "solver", "lodi", "vtk" ];

  solver = "Nonlin"
  {
    precision   = 1.e-6;
    maxIter     = 5;
    solver.type = "SkylineLU";
  };

  lodi = "Sample"
  {
    file     = "$(CASE_NAME)_lodi.dat";
    dataSets = [ "model.model.lodi.disp[1]", "model.model.lodi.load[1]" ];
  };

  vtk = "Paraview" { fileName = "$(CASE_NAME)_out"; elements = "DomainElems"; };
};
```

## Change it {#first_analysis_next}

| To ... | Change | See |
|:-------|:-------|:----|
| use another material | `bulk.material` | @ref materials |
| allow large strains | `bulk` to `TotalLagrangianContinuum`, with a large strain material | @ref continuum |
| apply a pressure or self-weight | add a model to `models` | @ref loads |
| let the step size adapt | wrap the solver in `AdaptiveStepping` | @ref adaptive_stepping |
| use another linear solver | `solver.solver` | @ref linear_solvers |

A property can also be changed on the command line with `-p`, see
@ref petsc for an example.
