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

/* BKIN: plate held in its plane, heated and cooled again.

   A unit cube (one Hex8) is held in x and y on its side faces and free
   to expand in z. The uniform temperature goes 20 -> 420 -> 20 at
   t = 0, 1, 2. The stress is equibiaxial, sigma_xx = sigma_yy = sigma,
   sigma_zz = 0, and the von Mises stress is |sigma|.

   BKIN: E = 2e5, nu = 0.3, alpha = 1.2e-5, sigma_y = 250,
   E_t = 2000 (H = E E_t / (E - E_t) = 2020.2020).

   Closed form. With the plastic strain eps_p = e (1, 1, -2) and
   linear kinematic hardening (backstress (2/3) H eps_p), the problem
   is exactly the uniaxial bilinear kinematic problem

     sigma = E* (eps* - k),   |sigma - H k| <= sigma_y,

   with E* = E / (2 (1 - nu)) = 142857.14, eps* = -2 alpha (T - 20) and
   k = 2 e. The out-of-plane strain is
   eps_zz = -2 nu sigma / E + alpha (T - 20) - k.

   Heating: elastic until T = 20 + sigma_y / (2 alpha E*) = 92.9, then
   hardening in compression. Cooling: elastic over a stress change of
   2 sigma_y (Bauschinger), then yield in tension. A tensile residual
   stress is left at T = 20.

     t     T     sigma (= f_x on face X1)   eps_zz (= u_z on face Z1)
     0.25   120   -251.2948207              2.5948207e-03
     0.50   220   -256.0756972              6.1756972e-03
     1.00   420   -265.6374502              1.3337450e-02
     1.25   320     77.2196927              1.1108879e-02
     1.50   220    236.9521912              8.1478088e-03
     2.00    20    246.5139442              9.8605578e-04

   For comparison, with type = "BISO" (same data) the elastic range
   on cooling is 2 x 265.64 instead of 2 sigma_y = 500, and the
   residual stress at t = 2 is 277.3527404.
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
  runWhile = "t < 2.0";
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
    models = ["bulk","lodiX","lodiZ"];

    bulk = "TDepSmallStrainContinuum"
    {
      elements = "AllElems";

      shape =
      {
        type      = "Hex8";
        intScheme = "Gauss2*Gauss2*Gauss2";
      };

      tempTableTimes = [ 0.0, 1.0, 2.0 ];
      tempTables     = [ "cold", "hot", "cold" ];

      material =
      {
        type           = "BKIN";

        young          = 2.0e5;
        poisson        = 0.3;
        yieldStress    = 250.0;
        tangentModulus = 2.0e3;
        alpha          = 1.2e-5;
        tref           = 20.0;
      };
    };

    lodiX =
    {
      type   = "Lodi";
      group  = "X1";
    };

    lodiZ =
    {
      type   = "Lodi";
      group  = "Z1";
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
    timeMax    = 2.0;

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
    header     = "  t | f_x (= sigma) | u_z (= eps_zz) ";
    dataSets   = ["t","model.model.lodiX.load[0]","model.model.lodiZ.disp[2]"];
  };
};
