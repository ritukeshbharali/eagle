/* PETSc version of ../serial, for parallel runs.

   The same problem as ../serial, with these changes: SuperLU_DIST (PETSc)
   replaces the built-in linear solver; the mesh partitioning is not
   stored (mpart). It reads ../problem.data, shared with ../serial.

   Build (in build/) with PETSc and MPI, and run on 2 processes:

     make opt PETSC=1 MPI=1
     /usr/bin/mpirun -n 2 ../../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with.
   Expected: the results of ../serial.
*/

/* Gravity dam under self-weight and water pressure, plane strain,
   small strain. Demonstrates the BodyLoad and SurfaceLoad models.

   Units: kN, m, t (tonne), s; stresses in kPa.

   The concrete dam has a vertical upstream face (x = 0), a 6 m wide
   crest at y = 40 m and a 30 m wide base; it sits on a rock block
   (-30 <= x <= 60, -30 <= y <= 0) whose base is fixed.

   Loads (per metre of dam length):
    - self = BodyLoad: the weight of the dam only (the rock weight,
      i.e. the initial geostatic stress, is left out). The density is
      the `rho' of the dam material (2.4 t/m^3), g = 9.81 m/s^2.
    - water = SurfaceLoad: the hydrostatic pressure 9.81 (h - y) kPa
      on the upstream face, with the water level h = 40 t rising from
      0 to the crest over 4 steps (t = 0.25, 0.5, 0.75, 1).

   Check: the base of the rock is the only support, so the Lodi load
   on BottomNodes (the sum of the internal forces there) equals minus
   the total applied load, up to rounding:

     load[0] = - 9.81 h^2 / 2 = -490.5, -1962, -4414.5, -7848  kN/m
     load[1] = 2.4 * 9.81 * 720 = 16951.68 kN/m   (dam area 720 m^2)

   The crest displacement is in the other columns of the Lodi file.
*/

log =
{
  pattern = "*.info";
  file    = "-$(CASE_NAME).log";
};

control =
{
  fgMode   = false;
  pause    = 0.;
  runWhile = "t < 1.0";
};

// Partitioning of the mesh, one block per process (parallel runs only).
// An empty mapFile: do not store the partitioning, nor reuse an old one.
mpart =
{
  mapFile = "";
};

input =
{
  file = "../problem.data";
};

model = "Matrix"
{
  matrix.type = "FEM";
  matrix.symmetric = true;

  model       =  "Multi"
  {
    models = ["dam","rock","self","water","base","crest"];

    // Concrete dam

    dam = "SmallStrainContinuum"
    {
      elements = "DamElems";

      shape =
      {
        type      = "Quad4";
        intScheme = "Gauss2*Gauss2";
      };

      material =
      {
        type     = "Hooke";
        state    = "PLANE_STRAIN";

        young    = 3.0e7;
        poisson  = 0.2;
        rho      = 2.4;
      };
    };

    // Rock foundation (no rho: its weight is not applied)

    rock = "SmallStrainContinuum"
    {
      elements = "RockElems";
      shape    = dam.shape;

      material =
      {
        type     = "Hooke";
        state    = "PLANE_STRAIN";

        young    = 2.0e7;
        poisson  = 0.25;
      };
    };

    // Self-weight of the dam: the density is the dam's `rho'

    self = "BodyLoad"
    {
      elements = "DamElems";
      shape    = dam.shape;
      material = dam.material;
      gravity  = [ 0.0, -9.81 ];
    };

    // Water on the upstream face; the level 40 t rises with time

    water = "SurfaceLoad"
    {
      elements  = "DamElems";
      shape     = dam.shape;
      nodeGroup = "UpstreamNodes";
      pressure  = "9.81 * max ( 0.0, 40.0 * t - y )";
    };

    base =
    {
      type   = "Lodi";
      group  = "BottomNodes";
    };

    crest =
    {
      type   = "Lodi";
      group  = "CrestNodes";
    };
  };
};

extraModules =
{
  modules = ["solver", "lodi", "vtk"];

  solver = "AdaptiveStepping"
  {
    adaptivity = "fixed";
    startIncr  = 0.25;
    timeMax    = 1.0;

    solver = "Nonlin"
    {
      precision = 1.e-8;
      maxIter   = 5;

      solver =
      {
        type       = "PETSc";
        precision  = 1.e-8;
        maxIter    = 1;      // one direct solve, no repeats
        noiseLevel = 0;
        options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
      };
    };
  };

  lodi = "Sample"
  {
    file       = "$(CASE_NAME)_lodi.dat";
    header     = "  t | crest ux | crest uy | base fx | base fy ";
    dataSets   = ["t",
                  "model.model.crest.disp[0]","model.model.crest.disp[1]",
                  "model.model.base.load[0]","model.model.base.load[1]"];
  };

  vtk = "Paraview"
  {
    fileName      = "$(CASE_NAME)_out";
    elements      = "AllElems";
    printInterval = 1;
    pointData     = ["stress","strain"];
  };
};
