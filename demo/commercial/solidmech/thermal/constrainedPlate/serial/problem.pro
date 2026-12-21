/* Constrained plate, plane stress, temperature-dependent elasticity.

   A unit square plate (2 x 2 Quad4) is held at its edges in the
   normal direction (ux = 0 on the left and right edges, uy = 0 on the
   bottom and top edges) and heated uniformly. The temperature comes
   from two NodeTables in problem.data (TDepSmallStrainContinuum,
   `tempTables'):

     t = 0 : T =  20   (table cold)
     t = 1 : T = 120   (table hot)

   The material (TDepHooke) has E(T) falling linearly from 2e5 at
   T = 20 to 1e5 at T = 120, nu = 0.3, alpha = 1e-5, tref = 20. The
   stress is uniform and equibiaxial,

     sigma_xx = sigma_yy = - E(T) alpha (T - tref) / (1 - nu),

   and the Lodi load (internal force on the right edge, height 1) is
   sigma_xx:

     t         : 0.25      0.5          0.75         1
     T         : 45        70           95           120
     E(T)      : 1.75e5    1.5e5        1.25e5       1e5
     sigma_xx  : -62.5     -107.142857  -133.928571  -142.857143

   The stress at t = 1 is smaller than with E(T = 20) = 2e5 because the
   total form sigma = D(T) (eps - eps_th) uses E at the current
   temperature.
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
        type      = "Quad4";
        intScheme = "Gauss2*Gauss2";
      };

      // Nodal temperatures: one NodeTable per time

      tempTableTimes = [ 0.0, 1.0 ];
      tempTables     = [ "cold", "hot" ];

      material =
      {
        type     = "TDepHooke";
        state    = "PLANE_STRESS";

        temps    = [ 20.0, 120.0 ];
        young    = [ 200000.0, 100000.0 ];
        poisson  = 0.3;
        alpha    = 1.0e-5;
        tref     = 20.0;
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
  modules = ["solver","lodi","vtk"];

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
        type = "SkylineLU";
      };
    };
  };

  lodi = "Sample"
  {
    file       = "$(CASE_NAME)_lodi.dat";
    header     = "  t | ux | fx ";
    dataSets   = ["t","model.model.lodi.disp[0]","model.model.lodi.load[0]"];
  };

  vtk = "Paraview"
  {
    fileName      = "$(CASE_NAME)_out";
    elements      = "AllElems";
    printInterval = 1;
    pointData     = ["stress","strain"];
  };
};
