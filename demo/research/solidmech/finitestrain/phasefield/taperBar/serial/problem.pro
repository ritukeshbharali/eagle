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


// 'input' refers to the Input Module. 'file' containing
// mesh, initial solution, and constraints are provided.

input =
{
  file = "../problem.data";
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
  modules = ["solver","graph","lodi","view","vtk"];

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
        type       = "SkylineLU";
        useThreads = true;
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
        type       = "SkylineLU";
        useThreads = true;
      };

      model = none;
    };
  };

  graph =
  {
    type       = "Graph";
    dataSets   = "loadDisp";
    sampleWhen = "accepted";

    loadDisp =
    {
      key   = "Load-displacement curve";
      xData = "model.model.lodi.disp[0]";
      yData = "model.model.lodi.load[0]";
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

  view = "FemView"
  {
    window =
    {
      height = 300;
      width  = 600;
    };

    dataSets = [ "state"];

    state =
    {
      type   = "Vector";
      vector = "state";
    };

    mesh =
    {
      deformation =
      {
        autoScale = false;
        scale     = 1.0;
        dy        = "state[uy]";
        dx        = "state[ux]";
      };

      plugins = "colors";

      colors =
      {
        type = "MeshColorView";
        data = "state[phi]";
      };
    };

    updateWhen = "accepted";
  };

  vtk = "Paraview"
  {
    fileName      = "$(CASE_NAME)_out";
    elements      = "DomainElems";
    printInterval = 10;
    pointData     = ["stress"];
  };

};
