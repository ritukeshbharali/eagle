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

/* Heated bar, 1D, small strain, temperature-dependent material.

   A bar 0 <= x <= 2 (4 Line2 elements, area 1) is fixed at x = 0 and
   free at x = 2. The nodal temperature comes from two NodeTables in
   problem.data (TDepSmallStrainContinuum, `tempTables'):

     t = 0 : T = 20 everywhere          (table temp0)
     t = 1 : T = 20 + 100 x             (table temp1)

   and is interpolated linearly in time in between, so
   T(x, t) = 20 + 100 x t.

   The material (TDepHooke) has tables on temps = [20, 120, 220]:

     young : 1000, 800, 500
     alpha : 1.0e-5, 1.2e-5, 1.5e-5   (secant, tref = 20)

   The thermal strain eps_th = alpha(T) (T - 20) grows faster than
   linearly with T, because alpha increases with T.

   The bar is free to expand, so there is no stress, the Lodi load
   (internal force at x = 2) is zero up to round-off, and E(T) does not
   change the displacement. With one integration point per element
   (Gauss1) the strain of each element is exactly eps_th at its
   midpoint x_m = 0.25, 0.75, 1.25, 1.75, and

     u(2) = sum over elements of 0.5 * alpha(T_m) (T_m - 20).

     t                  : 0.25          0.5           0.75          1
     T(2)               : 70            120           170           220
     u(2)               : 5.328125e-4   1.13125e-3    1.81582031e-3 2.60625e-3
     u(2), alpha = 1e-5 : 5e-4          1e-3          1.5e-3        2e-3

   The last row is the result with a constant alpha = 1e-5, for
   comparison.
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
    models = ["bulk","lodi"];

    bulk = "TDepSmallStrainContinuum"
    {
      elements = "AllElems";

      shape =
      {
        type      = "Line2";
        intScheme = "Gauss1";
      };

      // Nodal temperatures: one NodeTable per time

      tempTableTimes = [ 0.0, 1.0 ];
      tempTables     = [ "temp0", "temp1" ];

      material =
      {
        type     = "TDepHooke";

        temps    = [ 20.0, 120.0, 220.0 ];
        young    = [ 1000.0, 800.0, 500.0 ];
        alpha    = [ 1.0e-5, 1.2e-5, 1.5e-5 ];
        tref     = 20.0;
        area     = 1.0;
      };
    };

    lodi =
    {
      type   = "Lodi";
      group  = "Right";
    };
  };
};

extraModules =
{
  modules = ["solver", "lodi"];

  solver = "AdaptiveStepping"
  {
    adaptivity = "fixed";
    startIncr  = 0.25;
    timeMax    = 1.0;

    solver = "Nonlin"
    {
      precision = 1.e-10;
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
    header     = "  t | u(2) | f(2) ";
    dataSets   = ["t","model.model.lodi.disp[0]","model.model.lodi.load[0]"];
  };
};
