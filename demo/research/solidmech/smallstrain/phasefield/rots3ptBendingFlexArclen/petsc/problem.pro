/* Rots notched beam in three-point bending, phase-field fracture
   (PF-CZM), FlexArclen and DispArclen, solved with PETSc.

   The same problem as ../serial (shared ../problem.data and
   ../problem.mesh), with SuperLU_DIST as the linear solver instead of
   SkylineLU. The two solvers have their own option prefix.

   Build (in build/) with PETSc and MPI, and run on 2 processes:

     make opt PETSC=1 MPI=1
     mpirun -n 2 ../../../../../../../build/eagle-mpi-opt problem.pro

   The loaded group is one node. The nodes of a larger group would have to
   be tied in ../problem.data for a parallel run (see
   "Ties for parallel runs" in docs/pages/constraints.md).

   Expected (problem_lodi.dat): peak load 15.522 at uy = 0.1055.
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


// Additional input file that stores constraints
// for the problem

input =
{
  file = "../problem.data";
};


/* Model tree for the the problem. We work with 'Matrix'
   type model of type 'FEM'. In it, we define multi models.
   The "bulk" model is a PhaseFieldDamage FE model, which
   assembles stiffness matrix and internal force, among
   other things. The "cons" model of type Dirichlet enforces
   Dirichlet boundary conditions. The "lodi" model stores
   the load-displacement data for a certain set of nodes 
   (TopNodes in this case).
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
        type   = "MiehePhase";
        rank   = 2;
        state  = "PLANE_STRAIN";

        young    = 20.e+3;
        poisson  = 0.18;
        rho      = 1.0;
      };

      keepOffDiags    = true;
      arcLenMode      = true;
      fractureType    = "czmCornelissen";
      griffithEnergy  = 0.113;
      lengthScale     = 2.5;
      tensileStrength = 2.4;
      //penalty         = 250.;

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
  modules = ["solver","lodi","vtk","sample"];
  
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
    //header = "  0.00000000e+00   0.00000000e+00   0.00000000e+00";
    dataSets = [ 
                 "i", 
                 "solverInfo.iterCount"
                 //"model.model.lodi.load[0]" 
               ];
    sampleWhen = "accepted";           
  };   

};
