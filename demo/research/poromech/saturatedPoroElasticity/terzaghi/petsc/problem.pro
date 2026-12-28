/* PETSc version of ../serial, for parallel runs.

   The same problem as ../serial, with these changes: SuperLU_DIST (PETSc)
   replaces the built-in linear solver; the windows (Graph, FemView) are
   left out; the mesh partitioning is not stored (mpart). It reads
   ../problem.data, shared with ../serial.

   Build (in build/) with PETSc and MPI, and run on 2 processes:

     make opt PETSC=1 MPI=1
     /usr/bin/mpirun -n 2 ../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with.
   Expected: the results of ../serial.
*/

/* 
  Case    : Terzaghi consolidation
  FE model: SaturatedPorous
  Material: Hooke
  Loading : LineLoad (constant top load)
  Implicit: Nonlin
  Solver  : Skyline
  Eagle   : DOFs ux, uy, p; 10 steps of dtime (control.runWhile =
            "i < 10"; the falcon demo ran 1 step).
  Expected: every step converges in 1 iteration (linear problem); the
            residual scale factor drops from 1.6275e+03 to 1.5421e+03
            as the pore pressure dissipates (same as falcon).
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
  runWhile = "i < 10";  // demo: stops after 10 steps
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
  file = "../problem.data";
};


// Jive's concept of model and modules are used here. Models 
// perform the actions requested by the modules. We define a
// 'model' of type 'Matrix', the matrix model is of 'type'
// 'FEM'. Multiple sub-models may contribute to the system (
// stiffness) matrix and forces, so we choose 'model' as
// 'multi', within which we define model 'bulk' and 'force'.
// 'bulk' is of type 'SaturatedPorous' and operates on
// 'DomainElems'. 'shape' functions and integration scheme 
// is then defined, along with other model parameters. 'force'
// uses a LoadScale model defined in Jive in conjunction with
// a LineLoad model.

model = "Matrix"
{
  matrix.type = "FEM";
  matrix.symmetric = true;

  model       =  "Multi"
  {
    models = [ "bulk",  "force"];

    bulk = "SaturatedPorous"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Quad8";
        intScheme = "Gauss2*Gauss2";
      };
      
      material =
      {
        type   = "Hooke";
        rank   = 2;
        state  = "PLANE_STRAIN";

        young    = 1.0e+08;
        poisson  = 0.0;
        rho      = 1.0;
      };

      intrinPerm    = 1.0e-14;
      fluidVisc     = 0.0089;
      solidStiff    = 1.0e+10;
      fluidStiff    = 2.0e+09;
      porosity      = 0.375;
      biotCoeff     = 1.0;
      dtime         = 9.1225;
    };
    

    force =  "LoadScale"
    {
       model =
       {
         type     = "LineLoad";
         elements = "TopElems";
         loads    = [0.0, -1.0e+4, 0.0];   // ux, uy, p
         shape  =
          {
            type  = "BLine3";
            shapeFuncs  =
            {
              type  = "Quadratic";
            };
            intScheme = "Gauss2";
          };
       };
    };  

  };
};

// If you look into the chain module in main.cpp, the last 
// module is 'extraModules'. 'extraModules' allow the user to
// define a chain of modules to be executed at runtime. Here,
// we have added 'solver' and 'view' modules. These
// modules would be executed in the order presented. 'solver'
// modules is of type 'Nonlin', which is the Newton-Raphson
// solver from Jive. It requires an inner linear 'solver', 
// which is set to 'SkylineLU' from Jive. 'view' is of type
// FemView, which allows real-time visualization of FE
// solution fields and internal variables.

extraModules =
{
  modules = ["solver"];
  
  solver = 
  {
      type      = "Nonlin";
      precision = 1.0e-6;    
      maxIter   = 100;

      solver =
      { 
        type       = "PETSc";
        precision  = 1.e-8;
        maxIter    = 1;      // one direct solve, no repeats
        noiseLevel = 0;
        options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
      };
  };

  // FemView for real-time visualization (do not use this on
  // cluster runs). 

};
