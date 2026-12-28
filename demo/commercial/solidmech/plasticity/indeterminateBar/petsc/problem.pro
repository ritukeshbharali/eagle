/* PETSc version of ../serial, for parallel runs.

   The same problem as ../serial, with these changes: SuperLU_DIST (PETSc)
   replaces the built-in linear solver; the mesh partitioning is not
   stored (mpart). It reads ../problem.data, shared with ../serial.

   Build (in build/) with PETSc and MPI, and run on 2 processes:

     make opt PETSC=1 MPI=1
     /usr/bin/mpirun -n 2 ../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with.
   Expected: the results of ../serial.
*/

/* BISO: statically indeterminate bar, displacement cycle at T = 300.

   A bar 0 <= x <= 3 (area 1) is fixed at both ends. The point x = 1
   is moved by delta(t) = 0.006 f(t), with the triangle wave
   f = 0 -> 1 -> -1 -> 0 at t = 0, 1, 3, 4. The left part (length 1)
   has the strain eps1 = delta, the right part (length 2) the strain
   eps2 = -delta / 2. Each part is in uniform uniaxial stress, and the
   force on the load point is P = sigma1 - sigma2.

   The temperature is 300 everywhere. BISO tables on temps = [20, 520]:

     young          : 2.0e5 -> 1.6e5   E(300)   = 177600
     yieldStress    : 250   -> 150     sy(300)  = 194
     tangentModulus : 2.0e4 -> 1.0e4   Et(300)  = 14400

   H = E Et / (E - Et) = 15670.5882. Closed form for each part, exact
   over every monotonic segment of the path (linear isotropic
   hardening, p the accumulated plastic strain):

     sigma = E (eps - ep),   |sigma| <= sy + H p;
     on yielding dp = (|sigma_tr| - sy - H p) / (E + H).

   The left part yields at delta = sy / E = 1.0923e-3 and the right
   part at twice that. On the way back each part is elastic until
   |sigma| = sy + H p: the elastic range grows (isotropic hardening).

     t    delta     sigma1         sigma2         P (= f on x = 1)
     0.5  0.003     221.4702703   -199.8702703    421.3405405
     1.0  0.006     264.6702703   -221.4702703    486.1405405
     2.0  0.000    -308.1507670    228.7561724   -536.9069394
     3.0 -0.006    -394.5507670    271.9561724   -666.5069394
     4.0  0.000     416.9695615   -260.8438276    677.8133891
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
  runWhile = "t < 4.0";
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
        type      = "Line2";
        intScheme = "Gauss1";
      };

      tempTables = [ "hot" ];

      material =
      {
        type           = "BISO";

        temps          = [ 20.0, 520.0 ];
        young          = [ 2.0e5, 1.6e5 ];
        poisson        = 0.0;
        yieldStress    = [ 250.0, 150.0 ];
        tangentModulus = [ 2.0e4, 1.0e4 ];
        tref           = 20.0;
        area           = 1.0;
      };
    };

    // Prescribed displacement: table "disp" times a triangle wave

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
      group  = "Load";
    };
  };
};

extraModules =
{
  modules = ["solver", "lodi"];

  solver = "AdaptiveStepping"
  {
    adaptivity = "fixed";
    startIncr  = 0.125;
    timeMax    = 4.0;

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
    header     = "  t | delta | P ";
    dataSets   = ["t","model.model.lodi.disp[0]","model.model.lodi.load[0]"];
  };
};
