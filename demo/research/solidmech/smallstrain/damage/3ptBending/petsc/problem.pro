/* Three-point bending of a beam, gradient damage, solved in parallel
   with PETSc.

   The same problem as ../serial (shared ../problem.data and
   ../problem.mesh), with SuperLU_DIST as the linear solver instead of SparseLU and without the
   graphical windows.

   Build (in build/) with PETSc and MPI, and run on 4 processes:

     make opt PETSC=1 MPI=1
     mpirun -n 4 ../../../../../../../build/eagle-mpi-opt problem.pro

   Expected (problem_lodi.dat, the same for any number of processes):
     peak load 3.0180 at uy = 0.061, and 1.5832 at uy = 0.175
*/

// Setup log file for the entire simulation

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
  runWhile = "i < 175";
};


// 'input' refers to the Input Module. 'file' containing
// mesh, initial solution, and constraints are provided.

input =
{
  // Specify the name of the input data file.
  file = "../problem.data";
};


// Partitioning of the mesh, one block per process (parallel runs only).
// An empty mapFile: do not store the partitioning, nor reuse an old one.

mpart =
{
  mapFile = "";
};


// Jive's concept of model and modules are used here. Models 
// perform the actions requested by the modules. We define a
// 'model' of type 'Matrix', the matrix model is of 'type'
// 'FEM'. Multiple sub-models may contribute to the system (
// stiffness) matrix and forces, so we choose 'model' as
// 'multi', within which we define other models.

model =  "Matrix"
{
  matrix.type = "Sparse";
  model       = "Multi"
  {
    models = [ "all", "load", "lodi"];

    all = "GradientDamage"
    {
      elements  = "bulk";
      // thickness = 50.;

      // Material parameters.

      material = 
      {
	       type        = "Damage";
         rank        = 2;
	       state       = "PLANE_STRESS";   
         young       = 40e3;
         poisson     = 0.2;
         softening   = "exponential1";
	       eqvStrain   = "Mazars";
	       kappaI      = 0.000075;
         alpha       = 0.92;
         beta        = 300.;
         eta         = 10.; // von Mises prop
         lengthScale = 1.0;
      };
      
      // The shape object to be used. This depends on the finite
      // element mesh.

      shape =
      {
	      type      = "Triangle3";
        intScheme = "Gauss1";
      };

    };
 
    load =  "LoadScale"
    {
        scaleFunc = "1e-3 * (i)";
  
        model =
        {
          type     = "Constraints";
          conTable = "load";
        };
    };

    // responsible for load-displacement curves

    lodi =
    {
      type   = "Lodi";
      group  = "disp";
    };
  };
};


// Modules that are run in this order: the solver, the load-displacement
// curve and the output for ParaView.

extraModules =
{
  modules = ["solver", "lodi", "vtk"];

  solver =  "Nonlin"
  {
    precision  = 1.0e-5;
    maxIter    = 100;
    lineSearch = false;

    // Parallel direct solver. The gradient damage tangent is not
    // symmetric, so CG can not be used.

    solver =
    {
      type       = "PETSc";
      precision  = 1.e-8;
      maxIter    = 1;      // one direct solve, no repeats
      noiseLevel = 0;
      options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
    };
  };

  lodi = "Sample"
  {
    file       = "$(CASE_NAME)_lodi.dat";
    header     = "  uy | fy ";
    dataSets   = ["-model.model.lodi.disp[1]","-0.05* model.model.lodi.load[1]"];
  };

  vtk = "Paraview"
  {
    fileName      = "$(CASE_NAME)_out";
    elements      = "bulk";
    printInterval = 25;
    pointData     = ["stress","strain","damage"];
  };
};
