/* Tapered Bar under Tension (TBT), phase-field fracture (AT2),
   FlexArclen and DispArclen, solved with PETSc.

   The same problem as ../serial (shared ../problem.mesh), with SuperLU_DIST as the linear solver instead of
   SkylineLU. The two solvers have their own option prefix. The windows
   (Graph, FemView) are left out, for parallel runs.

   Build (in build/) with PETSc and MPI, and run on 2 processes:

     make opt PETSC=1 MPI=1
     mpirun -n 2 ../../../../../../../build/eagle-mpi-opt problem.pro

   The loaded group (RightNodes) has 6 nodes, which DispArclen needs on
   the same process. They are tied in this folder's problem.data for that purpose
   (../serial/problem.data has no ties).

   Expected (problem_lodi.dat): peak load 5.659 at ux = 0.248.
*/


// Setup log file for the entire simulation

log =
{
  pattern = "*.info";
  file    = "-$(CASE_NAME).log";
};


// 'control' refers to the Control Module. fgMode = false
// indicates that once the runWhile is fulfilled, the
// simulation will terminate. In 'runWhile', 'i' is the step
// number.

control =
{
  fgMode   = false;
  pause    = 0.;
  runWhile = "i < 115";
};


// 'input' refers to the Input Module. 'file' containing
// mesh, initial solution, and constraints are provided.

input =
{
  file = "$(CASE_NAME).data";
};


// 'mpart' partitions the mesh (parallel runs only). An empty mapFile:
// the partition is not written to a file.

mpart.mapFile = "";


// The arc-length solver needs the consistent tangent, so the
// u-phi coupling blocks are assembled (keepOffDiags) and the
// matrix is not symmetric.

model = "Matrix"
{
  matrix.type      = "FEM";
  matrix.symmetric = false;

  model       =  "Multi"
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
        type   = "AmorPhase";
        rank   = 2;
        state  = "PLANE_STRAIN";

        young    = 100.e+0;
        poisson  = 0.0;
      };

      fractureType    = "at2";
      griffithEnergy  = 1.0;
      lengthScale     = 0.25;
      tensileStrength = 0.0;
      penalty         = 6500.;

      keepOffDiags    = true;
      arcLenMode      = true;
    };

    // Displacement control of the right end (dispIncr per step)
    // until the dissipated energy of a step exceeds swtEnergy (or a
    // step takes more than swtIter iterations); then arc-length
    // control with energy increments in [minIncr, maxIncr]. The
    // DispArclen model must come after the bulk model.

    cons =
    {
      type      = "DispArclen";
      optIter   = 5;
      dispIncr  = 1.e-2;
      initDisp  = 0.0;
      maxIncr   = 5.e-3;
      minIncr   = 1.e-6;

      swtEnergy = 5.e-3;
      swtIter   = 10;

      constraints =
      {
        nodeGroups = [ "RightNodes" ];
        dofs       = [ "ux" ];
        loaded     = 0;
      };
    };

    // responsible for load-displacement curves

    lodi =
    {
      type   = "Lodi";
      group  = "RightNodes";
    };

  };
};


// 'extraModules': the FlexArclen solver, and output modules that
// only sample accepted steps.

extraModules =
{
  modules = ["solver","lodi","vtk"];

  solver =
  {
    type = "FlexArclen";

    // displacement control: Newton-Raphson, phi bounded to [0, 1]

    nonLin =
    {
      precision  = 1.e-4;
      maxIter    = 10;
      lineSearch = false;
      bounds     = ["b1"];

      solver =
      {
        type       = "PETSc";
        prefix     = "nl_";
        precision  = 1.e-8;
        maxIter    = 1;      // one direct solve, no repeats
        noiseLevel = 0;
        options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
      };

      b1 =
      {
        dofType    = "phi";
        lowerBound = 0.;
        upperBound = 1.;
      };
    };

    // arc-length control: the arc-length function comes from the
    // main model (bulk and cons), hence model = none

    arcLen =
    {
      deltaCons = false;
      precision = 1.e-4;
      maxIter   = 50;

      solver =
      {
        type       = "PETSc";
        prefix     = "al_";
        precision  = 1.e-8;
        maxIter    = 1;      // one direct solve, no repeats
        noiseLevel = 0;
        options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
      };

      model = none;
    };
  };

  lodi = "Sample"
  {
    file       = "$(CASE_NAME)_lodi.dat";
    header     = "  ux | fx ";
    dataSets   = ["model.model.lodi.disp[0]","model.model.lodi.load[0]"];
    sampleWhen = "accepted";
  };

  vtk = "Paraview"
  {
    fileName      = "$(CASE_NAME)_out";
    elements      = "DomainElems";
    printInterval = 10;
    pointData     = ["stress"];
  };

};
