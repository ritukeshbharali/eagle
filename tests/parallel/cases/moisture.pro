/* Tapered bar of MoistureFracture: fixed at the left end, it dries
   from the right end and shrinks. Checks the parallel moisture model:
   the mean moisture content summed over the processes, and the moisture
   at a sampled point on the border of the processes (2.5, 0), which
   must be reported once and sent to all processes. The two columns of
   lodi.dat are meanW and pointW. */

log =
{
  pattern = "*.info";
  file    = "-$(CASE_NAME).log";
};

control =
{
  fgMode   = false;
  pause    = 0.;
  runWhile = "i < 4";
};

input.file = "$(CASE_NAME).data";

// Written by check.sh: the elements of each process

mpart.mapFile = "bar.map";

model = "Matrix"
{
  matrix.type = "FEM";

  model = "Multi"
  {
    models = ["soil"];

    soil = "MoistureFracture"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Triangle3";
        intScheme = "Gauss1";
      };

      material =
      {
        type    = "BourdinPhase";
        rank    = 2;
        state   = "PLANE_STRAIN";
        young   = 100.0;
        poisson = 0.2;
      };

      diffusivity      = 1.0;
      initMoisture     = 0.49;
      shrinkCoeff      = 0.04;
      residualMoisture = 0.2;
      normalMoisture   = 0.3;
      dtime            = 0.5;

      fractureType     = "at2";
      griffithEnergy   = 1.e-3;
      lengthScale      = 0.2;
      keepOffDiags     = true;   // consistent tangent: Newton

      samplePoint      = [ 2.5, 0.0 ];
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
    maxIter   = 50;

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
    dataSets   = ["model.model.soil.meanW","model.model.soil.pointW"];
  };
};
