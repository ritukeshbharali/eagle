/* Winkler L-shaped panel, linear elastic, solved with Apple Accelerate.

   The same problem as ../serial (shared ../problem.data and
   ../problem.mesh), with the sparse Cholesky solver of Accelerate as
   the linear solver instead of SkylineLU.

   Build (in build/) on macOS, and run:

     make opt
     ../../../../../../../build/eagle-opt problem.pro

   Expected: the load-displacement data of ../serial. The last
   line of problem_lodi.dat is
     uy = 1.1e-2, fy = 5.65497972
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
        type           = "AppleAccelerate";
        precision      = 1.e-10;
        factorization  = "Cholesky";   // symmetric positive definite
        matrixOrdering = "metis";

        // For any matrix, also if it is not symmetric:
        // factorization = "LU";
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
