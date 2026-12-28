/* PETSc version of ../serial, for parallel runs.

   The same problem as ../serial, with these changes: SuperLU_DIST (PETSc)
   replaces the built-in linear solvers, each with its own option
   prefix; the windows (Graph, FemView) are left out; FlexArclen does
   not write flex.stats; the mesh partitioning is not stored (mpart). It
   has its own problem.data: ../problem.data with the loaded nodes
   (RightNodes: 3, 4 and 40 to 43) tied, so that they stay on one
   process when the mesh is partitioned (see "Ties for parallel runs" in
   docs/pages/constraints.md).

   Build (in build/) with PETSc and MPI, and run on 2 processes:

     make opt PETSC=1 MPI=1
     /usr/bin/mpirun -n 2 ../../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with.
   Expected: the results of ../serial.
*/

/* Input file for Tapered Bar under Tension (TBT), finite strain,
   traced with the flexible arc-length solver.

   FE model: PhaseFracture, total Lagrangian (the LARGE_STRAIN
             material selects it), AT2
   Material: NeoHookePhase
   Loading : DispArclen (displacement control, then dissipation based
             arc-length control)
   Solver  : FlexArclen (Nonlin, Arclen), SkylineLU

   Same mesh, fracture parameters and loading as
   ../../../../smallstrain/phasefield/taperBarFlexArclen/serial
   (small strain, AmorPhase). lambda and mu are equivalent to its
   E = 100, nu = 0. The energy split of NeoHookePhase is the finite
   strain counterpart of that of AmorPhase, so the difference between
   the two demos is due to the kinematics and the hyperelastic law.

   Expected results: the crack forms across the narrow (fixed) end, with
   a snap-back after the peak.
   Peak load 5.12 at an end displacement of 0.235 (small strain: 5.66
   at 0.248). It snaps back to 0.126, and the load has dropped to 0.03
   after 111 steps.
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
  runWhile = "i < 151";
};

// Partitioning of the mesh, one block per process (parallel runs only).
// An empty mapFile: do not store the partitioning, nor reuse an old one.
mpart =
{
  mapFile = "";
};


// 'input' refers to the Input Module. 'file' containing
// mesh, initial solution, and constraints are provided.

input =
{
  file = "problem.data";
};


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
        type   = "NeoHookePhase";
        state  = "PLANE_STRAIN";

        lambda = 0.0;
        mu     = 50.0;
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
  modules = ["solver", "lodi", "vtk"];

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

  // FemViewModule, provides a visualisation of the mesh during
  // simulation.


  vtk = "Paraview"
  {
    fileName      = "$(CASE_NAME)_out";
    elements      = "DomainElems";
    printInterval = 10;
    pointData     = ["stress"];
  };

};
