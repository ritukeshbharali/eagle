/* 
  Case    : Hydraulic fracturing of a specimen with one crack, linear
            triangles; MPI version of ../serial
  Ref     : Fig 2 in DOI: 10.1007/s10596-015-9532-5
  FE model: SaturatedPorousFracture
  Material: MiehePhase (spectral split phase-field fracture)
  Loading : LineLoad (fluid injection in the crack)
  Implicit: FlexArclen (Nonlin and TSArclen) with ConstLoadArclen
  Solver  : PETSc, SuperLU_DIST (parallel direct solver, non-symmetric)

  The same problem as ../serial, with these changes for parallel
  runs: SuperLU_DIST replaces SkylineLU (each of the three solvers has its
  own option prefix), the FemView window is left out, and FlexArclen
  does not write flex.stats (every process would write the same
  file). It reads ../problem.data (shared with ../serial).

  Build (in build/) with PETSc and MPI, and run on 4 processes:

    make opt PETSC=1 MPI=1
    mpirun -n 4 ../../../../../../../build/eagle-mpi-opt problem.pro

  Use the mpirun of the MPI that eagle was built with (Open MPI:
  /usr/bin/mpirun). With another one (e.g. Intel MPI, put first on
  the PATH by oneAPI's setvars.sh) every process runs the whole
  problem alone: then the Paraview files are only *_p0_* files.

  ConstLoadArclen has no loaded node group, so no ties are needed in
  ../problem.data.

  maxIter = 1 in the PETSc solvers: one direct solve per system, as with
  PARDISO. Otherwise jive repeats the solve until the residual meets
  the precision; in the arc-length steps the matrix is ill-conditioned
  and 1e-8 is not reached, so with the default (2000) each solve was
  repeated up to 2000 times (70 s instead of 1.5 s per step, the same
  result). lenient = true (the default) accepts the solution without
  a warning. SuperLU_DIST does no iterative refinement unless it is
  asked to (add -mat_superlu_dist_iterrefine to options).

  Eagle   : DOFs ux, uy, p, phi; the run stops after 10 steps
            (control.runWhile = "i < 10"); remove that limit for the
            full analysis (falcon: t < 0.15).
*/

// Setup a log file for the entire simulation. For additional
// default options used in the analysis, always check the log.

log =
{
  pattern = "*.info";
  file    = "-$(CASE_NAME).log";
};


// 'control' refers to the Control Module. fgMode = false 
// indicates that once the runWhile is fulfilled, the
// simulation will terminate. If set to true, the user can
// execute 'step 100' to run 100 more steps. In 'runWhile',
// 'i' is the step number. One can also use 't' for time, if
// simulation involves time.

control = 
{
  fgMode   = false;
  pause    = 0.;
  runWhile = "t < 0.1";  // demo: stops after 10 steps
};


// 'input' refers to the Input Module. 'file' containing
// mesh, initial solution, and constraints are provided.

input =
{
  file = "../problem.data";
};


// 'init' refers to the Initialization Module. 'reorder'
// is set to false. The solution 'vectors', current solution
// 'state' is set to 0.0. One can complete ignore this as these
// vectors are initialized with 0.0.

init  =
  {
    reorder = false;
    vectors = [ "state = 0.0"];

  };


// Jive's concept of model and modules are used here. Models 
// perform the actions requested by the modules. We define a
// 'model' of type 'Matrix', the matrix model is of 'type'
// 'FEM'. Multiple sub-models may contribute to the system (
// stiffness) matrix and forces, so we choose 'model' as
// 'multi', within which we define models 'bulk', 'force1',
// and 'bc'. 'bulk' is of type 'SaturatedPorousFracture' and 
// operates on 'DomainElems'. 'shape' functions and integration
// scheme is then defined, along with other model parameters. 
// 'force' uses a LoadScale model defined in Jive in 
// conjunction with a LineLoad model. 'bc' is ConstLoadArclen
// model used to scale the time-step size instead of an external
// load vector. In this model, the line load is never scaled.

model = "Matrix"
{
  matrix.type = "FEM";
  // matrix.symmetric = true;

  model       =  "Multi"
  {
    models = [ "bulk", "force1", "bc"];

    bulk = "SaturatedPorousFracture"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Triangle3";
        intScheme = "Gauss1";
      };

      // Unit [N,m,s]
      
      material =
      {
        type   = "MiehePhase";
        rank   = 2;
        state  = "PLANE_STRAIN";

        young    = 1.e+09;    // 20,000 MPa
        poisson  = 0.2;
      };

      intrinPerm       = 1.e-12;
      fluidVisc        = 0.001;
      fracIntrinPerm   = 1.e-09;  // used as upper bounds
      fracFluidVisc    = 0.001;   // used as upper bounds
      solidStiff       = 1.e+09;
      fluidStiff       = 4.e+07;
      porosity         = 0.3;
      biotCoeff        = 1.0;
      dtime            = 0.001;
      gravity          = false;
      keepOffDiags     = true;
      arcLenMode       = true;


      permType         = "cubicIsoPerm";
      boundPerm        = true;
      fracPorosity     = false;

      rhoSolid         = 2000.;
      rhoFluid         = 1000.;

      fractureType     = "at2";
      griffithEnergy   = 1.;
      lengthScale      = 0.05;
      tensileStrength  = 0.0;

    };

    force1 =  "LoadScale"
    {
       model =
       {
         type     = "LineLoad";
         elements = "InternalElems";
         loads    = [0.0,0.0,1.e-2,0.0];
         shape  =
          {
            type  = "BLine2";
            shapeFuncs  =
            {
              type  = "Linear";
            };
            intScheme = "Gauss1";
          };
       };
    };

    bc =
    {
      type     = "ConstLoadArclen";
      optIter  = 10; //25; //100;
      maxIncr  = 0.2; // 5.0; // 1.e+1; // 16.e+0;
      minIncr  = 1.e-4; // 1.e-4; // 1.e+0;

      swtEnergy = 1.e-7;   // 1.e-4;
      swtIter   = 5;

    };

  };
};


// If you look into the chain module in main.cpp, the last 
// module is 'extraModules'. 'extraModules' allow the user to
// define a chain of modules to be executed at runtime. Here,
// we have added 'solver', 'view', 'vtk' and 'sample' modules.
// These modules would be executed in the order presented. 
// 'solver' module is of type 'FlexArclen', which adaptively 
// switches between Nonlin (Newton-Raphson solver) and 
// tsArcLen, which is the time-step size computing arc-length
// method. For both solvers, the inner linear 'solver', 
// is set to 'SkylineLU' from Jive. 'view' is of type
// FemView, which allows real-time visualization of FE
// solution fields and internal variables. 'vtk' is of type
// Paraview, which allows exporting solution and other fields
// into vtu file for visualization in Paraview, VisIt. 'sample'
// of type Sample module allows to export parameters such as the
// step number (i), time (t) and other variables to text files.

extraModules =
{
  modules = ["solver","vtk","sample"];
  
  solver  =
    {
      type  = "FlexArclen";
      writeStats    = false;  // one file for all processes: off
      timeStepBased = true;
      
      nonLin  =
      {
        maxIter = 25;
        precision = 1.e-4;
        reformIter = 0;
        lineSearch  = false;
        bounds  = ["b1"];
        solver  =
        {
          type       = "PETSc";
          prefix     = "nl_";
          precision  = 1.e-8;
          maxIter    = 1;      // one direct solve, see the header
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
        maxIter   = 25;
        precision = 1.e-4;
        loadScale = 0.001;
        // Not used with timeStepBased = true (tsArcLen is), but
        // FlexArclen sets it up. No PETSc options: PETSc would warn at
        // the end of the run that they were never used.
        solver  =
        {
          type       = "PETSc";
          prefix     = "al_";
          noiseLevel = 0;
        };
        model = none;
      };

      tsArcLen  =
      {
        deltaCons = false;
        maxIter   = 25;
        precision = 1.e-4;
        loadScale = 0.001;
        solver  =
        {
          type       = "PETSc";
          prefix     = "ts_";
          precision  = 1.e-8;
          maxIter    = 1;      // one direct solve, see the header
          noiseLevel = 0;
          options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
        };
        model = none;
      };
    };


  // Paraview Module is used to export solution and other
  // fields. By default, the solution field(s) are included.
  // In addition to that, one can export cellData (averaged
  // over Gauss point) and/or pointData (averaged over nodes).
  // One may also set a printInterval if one does not require
  // printing on every step. Here "DomainElems" is the set of
  // elements used for the export, which is usually the full
  // domain.

  vtk = "Paraview"
    {
       fileName      = "$(CASE_NAME)_out";
       elements      = "DomainElems";
       printInterval = 1;
    };

  // Sample Module is used to export data stored in the global
  // database. Here we export step number (i), time(t), and the
  // nonlinear iterations required to converge (iterCount) for
  // every step upon acceptance of the solution.

  sample = "Sample"
  {
    // Save iteration data in file.
    file = "$(CASE_NAME)_iter.dat";
    dataSets = [ 
                 "i",
                 "t", 
                 "solverInfo.iterCount"
               ];
    sampleWhen = "accepted";           
  }; 
  

};
