/* Winkler L-shaped panel, linear elastic, solved in parallel with PETSc.

   The same problem as ../serial (shared ../problem.data and
   ../problem.mesh), with conjugate gradients and algebraic multigrid
   (hypre) as the linear solver instead of SkylineLU.

   Build (in build/) with PETSc and MPI, and run on 4 processes:

     make opt PETSC=1 MPI=1
     mpirun -n 4 ../../../../../../../build/eagle-mpi-opt problem.pro

   Do not use mpirun with eagle-opt (built without MPI=1): that
   starts 4 separate serial runs, which overwrite each other's output.
   "Mesh partition summary" in problem.log shows that a run is parallel.

   Expected: about 16 iterations per solve, and the load-displacement
   data of ../serial. The last line of problem_lodi.dat is
     uy = 1.1e-2, fy = 5.65497972
   Open problem_out.pvd in ParaView; it lists the parts of all processes.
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
  runWhile = "i < 11";
};


// Additional input file that stores constraints
// for the problem

input =
{
  file = "../problem.data";
};


// Partitioning of the mesh, one block per process (parallel runs only).
// An empty mapFile: do not store the partitioning, nor reuse an old one.

mpart =
{
  mapFile = "";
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
  matrix.symmetric = true;

  model       =  "Multi"
  {
    models = ["bulk","cons","lodi"];

    bulk = "SmallStrainContinuum"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Triangle3";
        intScheme = "Gauss1";
      };
      
      material =
      {
        type   = "Hooke";
        rank   = 2;
        state  = "PLANE_STRAIN";

        young    = 20.e+3;
        poisson  = 0.18;
        rho      = 0.0;
      };
    };
    
    cons = 
    {
      type       = "Dirichlet";
      nodeGroups = "LoadNodes";
      dofs       = "uy";
      factors    = [ 1.0];
      stepSize   = 1.e-3;

    };

    // responsible for load-displacement curves

    lodi =
    {
      type   = "Lodi";
      group  = "LoadNodes";
    }; 

  };
};

extraModules =
{
  modules = ["solver","lodi","vtk"];
  
  solver = 
  {
      type = "Nonlin";
    
      precision = 1.e-6;
    
      maxIter   = 5;
  
      solver =
      {
        type       = "PETSc";
        precision  = 1.e-10;
        maxIter    = 5000;
        noiseLevel = 1;
        options    = "-ksp_type cg -pc_type hypre";

        // PETSc's own multigrid, or a direct solver (SuperLU_DIST):
        // options = "-ksp_type cg -pc_type gamg";
        // options = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
        // (with SuperLU_DIST, also set maxIter = 1: one direct solve)
      };
  };

  lodi = "Sample"
    {
      file       = "$(CASE_NAME)_lodi.dat";
      header     = "  uy | fy ";
      dataSets   = ["model.model.lodi.disp[1]","model.model.lodi.load[1]"];
    }; 

  vtk = "Paraview"
    {
       fileName      = "$(CASE_NAME)_out";
       elements      = "DomainElems";
       printInterval = 1;
       //cellData      = [];
    };
};
