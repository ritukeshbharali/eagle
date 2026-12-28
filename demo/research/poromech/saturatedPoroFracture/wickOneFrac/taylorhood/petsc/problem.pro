/* PETSc version of ../serial, for parallel runs.

   The same problem as ../serial, with these changes: SuperLU_DIST (PETSc)
   replaces the built-in linear solvers, each with its own option
   prefix; the windows (Graph, FemView) are left out; FlexArclen does
   not write flex.stats; the mesh partitioning is not stored (mpart). It
   reads ../problem.data, shared with ../serial.

   Build (in build/) with PETSc and MPI, and run on 2 processes:

     make opt PETSC=1 MPI=1
     /usr/bin/mpirun -n 2 ../../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with.
   Expected: the results of ../serial.
*/

/* 
  Case    : Hydraulic fracturing of a specimen with one crack, Taylor-Hood
            (Triangle6, linear pressure)
  Ref     : Fig 2 in DOI: 10.1007/s10596-015-9532-5
  FE model: SaturatedPorousFracture
  Material: MiehePhase (spectral split phase-field fracture)
  Loading : LineLoad (fluid injection in the crack)
  Implicit: FlexArclen (Nonlin and TSArclen) with ConstLoadArclen
  Solver  : SkylineLU
  Eagle   : DOFs ux, uy, p, phi; the run stops after 10 steps
            (control.runWhile = "i < 10"); remove that limit for the
            full analysis (falcon: t < 0.15).
*/

log =
{
  pattern = "*.info";
  file    = "-$(CASE_NAME).log";
};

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

input =
{
  file = "../problem.data";
};

init  =
  {
    reorder = false;
    vectors = [ "state = 0.0"];

  };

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
        type      = "Triangle6";
        intScheme = "Gauss3";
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
            type  = "BLine3";
            shapeFuncs  =
            {
              type  = "Quadratic";
            };
            intScheme = "Gauss2";
          };
       };
    };

    bc =
    {
      type     = "ConstLoadArclen";
      optIter  = 10;
      maxIncr  = 0.05;
      minIncr  = 1.e-4;

      swtEnergy = 1.e-7;
      swtIter   = 5;

    };

  };
};

extraModules =
{
  modules = ["solver", "vtk", "sample"];
  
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
        maxIter   = 25;
        precision = 1.e-4;
        loadScale = 0.001;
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
          maxIter    = 1;      // one direct solve, no repeats
          noiseLevel = 0;
          options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
        };
        model = none;
      };
    };



  vtk = "Paraview"
    {
       fileName      = "$(CASE_NAME)_out";
       elements      = "DomainElems";
       printInterval = 1;
    };

  // sampleModule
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
