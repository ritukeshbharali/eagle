/* PETSc version of ../serial, for parallel runs.

   The same problem as ../serial, with these changes: SuperLU_DIST (PETSc)
   replaces the built-in linear solvers, each with its own option
   prefix; FlexArclen does not write flex.stats; the mesh partitioning
   is not stored (mpart). It reads ../problem.data, shared with
   ../serial.

   Build (in build/) with PETSc and MPI, and run on 2 processes:

     make opt PETSC=1 MPI=1
     /usr/bin/mpirun -n 2 ../../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with.
   Expected: the results of ../serial.
*/

/* Input file for the Rots notched beam in three-point bending, finite
   strain.

   FE model: PhaseFracture, total Lagrangian (the LARGE_STRAIN
             material selects it), PF-CZM (czmCornelissen)
   Material: NeoHookePhase
   Loading : DispArclen (displacement control, then dissipation based
             arc-length control)
   Solver  : FlexArclen (Nonlin, Arclen), SkylineLU

   Same mesh and fracture parameters as
   ../../../../smallstrain/phasefield/rots3ptBendingFlexArclen/serial
   (small strain, MiehePhase). lambda and mu are equivalent to its
   E = 20e3, nu = 0.18. The strains are small before cracking, so the
   difference in peak load comes mainly from the energy split.

   - NeoHookePhase degrades the volumetric part for J > 1. Otherwise
     the broken material would resist volume increase, and the notch
     crack could not open.
   - The split is volumetric-deviatoric, so the shear under the load
     point would also drive the phase field. phi is held at zero
     within 5 of the load point (loadZone in problem.data).

   Expected results: a crack straight up from the notch, deflected only
   next to loadZone.
   Peak load 14.3 at a deflection of 0.090 (lodi file); the load has
   dropped to 0.39 at 2.34 after the 81 steps. The small strain demo
   peaks at 15.5 (MiehePhase); with AmorPhase and the same loadZone,
   small strain gives 14.3 as well.
*/


// Setup log file for the entire simulation

log =
{
  pattern = "*.info";
  file    = "-$(CASE_NAME).log";
};


// Setup command line options and number of steps to run
// with runWhile, i being step number

control =
{
  fgMode   = false;
  pause    = 0.;
  runWhile = "i < 81";
};

// Partitioning of the mesh, one block per process (parallel runs only).
// An empty mapFile: do not store the partitioning, nor reuse an old one.
mpart =
{
  mapFile = "";
};


// Additional input file that stores constraints
// for the problem

input =
{
  file = "../problem.data";
};


/* Model tree for the the problem. We work with 'Matrix'
   type model of type 'FEM'. In it, we define multi models.
   The "bulk" model is a PhaseFracture FE model, which
   assembles stiffness matrix and internal force, among
   other things. The "bc" model of type DispArclen applies
   the load. The "lodi" model stores the load-displacement
   data of the loaded node (loadNodes).
*/

model = "Matrix"
{
  matrix.type = "FEM";

  // keepOffDiags = true assembles the u-phi coupling blocks, so
  // the tangent is not symmetric

  matrix.symmetric = false;

  model       =  "Multi"
  {
    models = ["bulk","bc","lodi"];

    bulk = "PhaseFracture"
    {
      elements = "domainElems";

      shape =
      {
        type      = "Triangle3";
        intScheme = "Gauss1";
      };

      material =
      {
        type   = "NeoHookePhase";
        state  = "PLANE_STRAIN";

        lambda = 4766.949152542373;
        mu     = 8474.576271186441;
        rho    = 1.0;
      };

      keepOffDiags    = true;
      arcLenMode      = true;
      fractureType    = "czmCornelissen";
      griffithEnergy  = 0.113;
      lengthScale     = 2.5;
      tensileStrength = 2.4;
    };

    bc =
    {
      type = "DispArclen";

      optIter  = 10;
      dispIncr = -1.e-3;
      initDisp = 0.0;
      maxIncr  = 5.e-1;
      minIncr  = 1.e-4;

      swtEnergy = 1.e-4;
      swtIter = 6;

      constraints =
      {
        nodeGroups = [ "loadNodes" ];
        dofs = [ "uy" ];
        loaded = 0;
      };
    };

    // responsible for load-displacement curves

    lodi =
    {
      type   = "Lodi";
      group  = "loadNodes";
    };

  };
};

extraModules =
{
  modules = ["solver", "lodi", "vtk", "sample"];

  solver  =
    {
      type  = "FlexArclen";

      nonLin  =
      {
        maxIter = 10;
        precision = 1.e-4;
        lineSearch  = false;
        bounds  = ["b1"];
        solver  =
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
      arcLen  =
      {
        deltaCons = false;
        maxIter = 50;
        precision = 1.e-4;
        loadScale = 0.00000;
        solver  =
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
      header     = "  uy | fy ";
      dataSets   = ["-model.model.lodi.disp[1]","-model.model.lodi.load[1]"];
      sampleWhen = "accepted";
    };

  vtk = "Paraview"
    {
       fileName      = "$(CASE_NAME)_out";
       elements      = "domainElems";
       printInterval = 10;
       pointData     = ["stress"];
    };

  sample = "Sample"
  {
    // Save load displacement data in file.
    file = "$(CASE_NAME)_iter.dat";
    dataSets = [
                 "i",
                 "solverInfo.iterCount"
               ];
    sampleWhen = "accepted";
  };

};
