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

/* MKIN: cyclic tension-compression of a rod at T = 210 (axisymmetric).

   A rod of radius 1 and length 1 (one axisymmetric Quad4) is fixed
   axially at the bottom and its top is moved by u = 0.01 f(t), with
   the triangle wave f = 0 -> 1 -> -1 -> 1 at t = 0, 1, 3, 5. The
   radial surface is free, so the stress is uniaxial and uniform,
   sigma = F / (pi r^2) = F / pi with F the axial force on the top
   (Lodi gives the full ring).

   MKIN: E = 2e5, nu = 0.3, and two curves (total strain, stress):

     T = 20  : (0.00125, 250), (0.005, 300), (0.02, 340)
     T = 400 : (0.0009,  180), (0.005, 220), (0.02, 250)

   At T = 210 the curve is interpolated point by point in plastic
   strain and stress, which gives

     T = 210 : (0.001075, 215), (0.005, 260), (0.02, 295)

   and the material is perfectly plastic after the last point.

   Closed form. The sublayer (Besseling) model follows the Masing
   rule exactly under uniaxial stress: with f(eps) the curve above,
   the first loading is sigma = f(eps), and after a reversal at
   (eps_r, sigma_r) the branch is

     sigma = sigma_r - 2 f((eps_r - eps) / 2)   (unloading),
     sigma = sigma_r + 2 f((eps - eps_r) / 2)   (reloading).

   With an amplitude of 0.01 the loop closes after the first reversal
   (sigma = +-271.67 at eps = +-0.01).

     t     eps       sigma          F = pi sigma
     0.5   0.005    260.0000000    816.8140899
     1.0   0.010    271.6666667    853.4660042
     1.5   0.005   -191.0084926   -600.0708770
     2.0   0.000   -248.3333333   -780.1621756
     3.0  -0.010   -271.6666667   -853.4660042
     4.0   0.000    248.3333333    780.1621756
     5.0   0.010    271.6666667    853.4660042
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
  runWhile = "t < 5.0";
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
        type      = "Quad4";
        intScheme = "Gauss2*Gauss2";
      };

      tempTables = [ "warm" ];

      material =
      {
        type       = "MKIN";
        state      = "AXISYMMETRIC";

        young      = 2.0e5;
        poisson    = 0.3;
        tref       = 20.0;

        curveTemps = [ 20.0, 400.0 ];
        strainType = "total";

        curve0 =
        {
          strain = [ 0.00125, 0.005, 0.02  ];
          stress = [ 250.0,   300.0, 340.0 ];
        };

        curve1 =
        {
          strain = [ 0.0009, 0.005, 0.02  ];
          stress = [ 180.0,  220.0, 250.0 ];
        };
      };
    };

    // f(t): triangle wave 0, 1, -1, 1 at t = 0, 1, 3, 5

    disp = "LoadScale"
    {
      scaleFunc = "abs(abs(t - 1) - 2) - 1";

      model = "Constraints"
      {
        conTable = "disp";
      };
    };

    lodi =
    {
      type   = "Lodi";
      group  = "Top";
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
    timeMax    = 5.0;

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
    header     = "  t | u_z | F (= pi sigma) ";
    dataSets   = ["t","model.model.lodi.disp[0]","model.model.lodi.load[0]"];
  };
};
