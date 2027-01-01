/* Elastic tapered bar. Paraview writes the elements of the right half only
   (group RightHalf, added by check.sh): with a cut across the bar, some
   processes have none of them. */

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

    cons =
    {
      type       = "Dirichlet";
      nodeGroups = "RightNodes";
      dofs       = "ux";
      factors    = [ 1.0 ];
      stepSize   = 1.e-2;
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
  modules = ["solver","lodi","vtk"];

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
    sampleWhen = "accepted";
  };

  vtk = "Paraview"
  {
    fileName  = "out";
    elements  = "RightHalf";
    pointData = ["stress"];
    cellData  = ["strain"];
  };
};
