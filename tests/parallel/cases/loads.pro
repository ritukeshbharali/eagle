/* As arclen.pro, with point loads (a PointLoadModel) on the right end
   instead of a prescribed displacement. `dispIncr` is the increment of
   the load until the solver switches to arc-length control. */

log =
{
  pattern = "*.info";
  file    = "-$(CASE_NAME).log";
};

control =
{
  fgMode   = false;
  pause    = 0.;
  runWhile = "i < 45";
};

input.file = "$(CASE_NAME).data";

// Written by check.sh: the elements of each process

mpart.mapFile = "bar.map";

model = "Matrix"
{
  matrix.type      = "FEM";
  matrix.symmetric = false;

  model = "Multi"
  {
    models = ["bulk","cons","lodi"];

    bulk = "PhaseFracture"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Triangle3";
        intScheme = "Gauss1";
      };

      material =
      {
        type    = "AmorPhase";
        rank    = 2;
        state   = "PLANE_STRAIN";
        young   = 100.0;
        poisson = 0.0;
      };

      fractureType    = "at2";
      griffithEnergy  = 1.0;
      lengthScale     = 0.25;
      tensileStrength = 0.0;
      penalty         = 6500.;
      keepOffDiags    = true;
      arcLenMode      = true;
    };

    cons =
    {
      type      = "DispArclen";
      optIter   = 5;
      dispIncr  = 0.2;
      maxIncr   = 5.e-2;
      minIncr   = 1.e-6;
      swtEnergy = 5.e-3;
      swtIter   = 10;

      constraints =
      {
        nodeGroups = [ "LeftNodes" ];
        dofs       = [ "ux" ];
        loads      = { loadTable = "rightLoad"; };
      };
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
    type = "FlexArclen";

    nonLin =
    {
      precision = 1.e-7;
      maxIter   = 20;
      bounds    = ["b1"];
      b1        = { dofType = "phi"; lowerBound = 0.; upperBound = 1.; };

      solver =
      {
        type       = "PETSc";
        prefix     = "nl_";
        precision  = 1.e-10;
        maxIter    = 1;      // one direct solve, no repeats
        noiseLevel = 0;
        options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
      };
    };

    arcLen =
    {
      deltaCons = false;
      precision = 1.e-7;
      maxIter   = 50;
      model     = none;

      solver =
      {
        type       = "PETSc";
        prefix     = "al_";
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
