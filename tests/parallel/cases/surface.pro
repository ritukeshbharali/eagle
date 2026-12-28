/* Elastic tapered bar with a traction on the right end. Checks the
   SurfaceLoad model if some processes have no loaded faces (cross), and
   if the loaded faces are divided over the processes (long). */

log =
{
  pattern = "*.info";
  file    = "-$(CASE_NAME).log";
};

control =
{
  fgMode   = false;
  pause    = 0.;
  runWhile = "i < 3";
};

input.file = "$(CASE_NAME).data";

// Written by check.sh: the elements of each process

mpart.mapFile = "bar.map";

model = "Matrix"
{
  matrix.type      = "FEM";
  matrix.symmetric = true;

  model = "Multi"
  {
    models = ["bulk","cons","lodi"];

    bulk = "SmallStrainContinuum"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Triangle3";
        intScheme = "Gauss1";
      };

      material =
      {
        type    = "Hooke";
        rank    = 2;
        state   = "PLANE_STRAIN";
        young   = 100.0;
        poisson = 0.2;
      };
    };

    cons = "SurfaceLoad"
    {
      elements  = "DomainElems";
      nodeGroup = "RightNodes";
      traction  = [ "1.0 * i", "0.5 * i" ];

      shape = { type = "Triangle3"; intScheme = "Gauss1"; };
    };

    lodi =
    {
      type  = "Lodi";
      group = "RightNodes";
    };
  };
};

extraModules =
{
  modules = ["solver","lodi"];

  solver =
  {
    type      = "Nonlin";
    precision = 1.e-8;

    solver =
    {
      type       = "PETSc";
      prefix     = "";
      precision  = 1.e-10;
      maxIter    = 1;      // one direct solve, no repeats
      noiseLevel = 0;
      options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
    };
  };

  lodi = "Sample"
  {
    file       = "lodi.dat";
    dataSets   = ["model.model.lodi.disp[0]","model.model.lodi.load[0]"];
  };
};
