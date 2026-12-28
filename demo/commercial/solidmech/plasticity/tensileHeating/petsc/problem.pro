/* PETSc version of ../serial, for parallel runs.

   The same problem as ../serial, with these changes: SuperLU_DIST (PETSc)
   replaces the built-in linear solver; the mesh partitioning is not
   stored (mpart). It reads ../problem.data, shared with ../serial.

   The mesh is one element, which can not be split between processes:
   run it on one process (with more, a process gets no element and the
   model stops with "invalid node rank: 0").

   Build (in build/) with PETSc and MPI, and run on 1 process:

     make opt PETSC=1 MPI=1
     /usr/bin/mpirun -n 1 ../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with.
   Expected: the results of ../serial.
*/

/* MISO: tension at 20, heating at constant strain, tension at 400.

   A unit cube (one Hex8) is in uniaxial stress: symmetry planes
   x = 0, y = 0, z = 0, the face x = 1 is moved by u = 0.01 g(t), and
   the other faces are free. The path is

     t = 0 -> 1 : strain 0     -> 0.01, T = 20
     t = 1 -> 2 : strain 0.01,          T = 20 -> 400
     t = 2 -> 3 : strain 0.01  -> 0.02, T = 400

   MISO: E = 2e5 (T = 20) -> 1.7e5 (T = 400), nu = 0.3, alpha = 0,
   and two hardening curves (plastic strain, stress):

     T = 20  : (0, 250), (0.002, 280), (0.01, 320), (0.05, 360)
     T = 400 : (0, 180), (0.004, 200), (0.02, 215)

   At temperature T the yield stress at the equivalent plastic strain
   p is interpolated linearly in T between the two curves (each curve
   constant after its last point).

   Closed form. The stress is uniaxial, sigma = E(T) (eps - p), and
   while the material yields it solves

     E(T) (eps - p) = sigma_Y(p, T)

   which is linear in p on each segment of the curves. On heating the
   yield stress drops faster than E(T) (eps - p), so the material
   keeps yielding at constant strain and the stress relaxes.

     t     eps     T      p             sigma (= f_x on face x = 1)
     0.50  0.005    20   0.003560976   287.8048780
     1.00  0.010    20   0.008439024   312.1951220
     1.25  0.010   115   0.008516899   285.4970179
     1.50  0.010   210   0.008601829   258.6616791
     2.00  0.010   400   0.008797075   204.4972578
     2.50  0.015   400   0.013769653   209.1590494
     3.00  0.020   400   0.018742230   213.8208410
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
  runWhile = "t < 3.0";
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
    models = ["bulk","disp","lodi"];

    bulk = "TDepSmallStrainContinuum"
    {
      elements = "AllElems";

      shape =
      {
        type      = "Hex8";
        intScheme = "Gauss2*Gauss2*Gauss2";
      };

      tempTableTimes = [ 1.0, 2.0 ];
      tempTables     = [ "cold", "hot" ];

      material =
      {
        type       = "MISO";

        temps      = [ 20.0, 400.0 ];
        young      = [ 2.0e5, 1.7e5 ];
        poisson    = 0.3;
        tref       = 20.0;

        curveTemps = [ 20.0, 400.0 ];
        strainType = "plastic";

        curve0 =
        {
          strain = [ 0.0,   0.002, 0.01,  0.05  ];
          stress = [ 250.0, 280.0, 320.0, 360.0 ];
        };

        curve1 =
        {
          strain = [ 0.0,   0.004, 0.02  ];
          stress = [ 180.0, 200.0, 215.0 ];
        };
      };
    };

    // g(t) = min(t, 1) + max(t - 2, 0)

    disp = "LoadScale"
    {
      scaleFunc = "0.5 * (t + 1 - abs(t - 1)) + 0.5 * (t - 2 + abs(t - 2))";

      model = "Constraints"
      {
        conTable = "disp";
      };
    };

    lodi =
    {
      type   = "Lodi";
      group  = "X1";
    };
  };
};

extraModules =
{
  modules = ["solver", "lodi"];

  solver = "AdaptiveStepping"
  {
    adaptivity = "fixed";
    startIncr  = 0.05;
    timeMax    = 3.0;

    solver = "Nonlin"
    {
      precision = 1.e-10;
      maxIter   = 20;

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
    header     = "  t | u_x | f_x (= sigma) ";
    dataSets   = ["t","model.model.lodi.disp[0]","model.model.lodi.load[0]"];
  };
};
