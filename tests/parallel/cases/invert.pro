/* Neo-Hookean tapered bar, compressed. The first step turns elements of one
   process inside out: all processes must then retry with a smaller step. */

log =
{
  pattern = "*.info";
  file    = "-$(CASE_NAME).log";
};

control =
{
  fgMode   = false;
  pause    = 0.;
  runWhile = "i < 40";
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

    bulk = "TotalLagrangianContinuum"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Triangle3";
        intScheme = "Gauss1";
      };

      material =
      {
        type    = "NeoHooke";
        state   = "PLANE_STRAIN";
        lambda  = 40.0;
        mu      = 40.0;
      };
    };

    cons =
    {
      type       = "Dirichlet";
      nodeGroups = "RightNodes";
      dofs       = "ux";
      factors    = [ -1.5 ];
      stepSize   = 1.0;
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
    type       = "AdaptiveStepping";
    adaptivity = "fixed";
    startIncr  = 1.0;
    minIncr    = 1.e-4;
    reduction  = 0.5;
    timeMax    = 1.0;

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
  };

  lodi = "Sample"
  {
    file       = "lodi.dat";
    dataSets   = ["model.model.lodi.disp[0]","model.model.lodi.load[0]"];
    sampleWhen = "accepted";
  };
};
