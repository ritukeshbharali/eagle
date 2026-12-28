/* PETSc version of ../serial, for parallel runs.

   The same problem as ../serial, with these changes: SuperLU_DIST (PETSc)
   replaces the built-in linear solver; the mesh partitioning is not
   stored (mpart). It reads ../problem.data, shared with ../serial.

   Build (in build/) with PETSc and MPI, and run on 2 processes:

     make opt PETSC=1 MPI=1
     /usr/bin/mpirun -n 2 ../../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with.
   Expected: the results of ../serial.
*/

/* Thick-walled cylinder (Lame problem), axisymmetric, small strain.

   x is the axial coordinate, y the radius r. The ring section
   100 <= r <= 200 mm, 0 <= x <= 20 mm is fixed axially at the top and
   bottom (no axial strain). The inner surface is pushed out radially
   (u_r = 0.025 mm per step); the outer surface is free.

   Exact solution: u_r = A r + B / r with
     B = (lambda + mu) A b^2 / mu,  A = u_a / (a + (lambda + mu) b^2 / (mu a)).

   The Lodi load is the total radial force on the inner surface (full
   ring, 2 pi r weights), i.e. 2 pi a h p with p the inner pressure.
   Stress columns: xx = axial, yy = rr, zz = hoop, xy = axial-r shear.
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
  runWhile = "i < 4";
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
        type      = "Quad4";
        intScheme = "Gauss2*Gauss2";
      };

      material =
      {
        type     = "Hooke";
        state    = "AXISYMMETRIC";

        young    = 210000.0;
        poisson  = 0.3;
      };
    };

    cons =
    {
      type       = "Dirichlet";
      nodeGroups = "InnerNodes";
      dofs       = "uy";
      factors    = [ 1.0];
      stepSize   = 0.025;
    };

    lodi =
    {
      type   = "Lodi";
      group  = "InnerNodes";
    };
  };
};

extraModules =
{
  modules = ["solver", "lodi", "vtk"];

  solver =
  {
    type      = "Nonlin";
    precision = 1.e-8;
    maxIter   = 5;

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
    header     = "  ur | fr ";
    dataSets   = ["model.model.lodi.disp[1]","model.model.lodi.load[1]"];
  };

  vtk = "Paraview"
  {
    fileName      = "$(CASE_NAME)_out";
    elements      = "DomainElems";
    printInterval = 1;
    pointData     = ["stress","strain"];
  };
};
