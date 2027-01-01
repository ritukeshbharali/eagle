/* NASA Rotor 67, a transonic fan rotor with 22 blades: one sector of the disc
   with one blade, 3D updated Lagrangian with Hencky strain and Cauchy
   stress, thermal expansion (TDepHooke), and its natural frequencies.

   Units: N, mm, t (tonne), s, degrees Celsius; stresses in MPa.

   Geometry and mesh: scripts/meshes/rotor67/rotor67.py, with gmsh: 456 Hex20.
   The blade has the coordinates of NASA TP-2879 (Strazisar et al., 1989),
   Table I, without the fillet at the hub. The report does not give the disc:
   here it is a plain ring with a bore of 50 mm radius.

   z is the rotation axis. The bore is fixed, and PeriodicityConstraints ties
   the two sector faces by a rotation of 360/22 degrees. The report does not
   give the material: here it is the titanium alloy Ti-6Al-4V.

   The coordinates of Table I are those of the blade at the design speed. They
   are used as the undeformed shape.

   Load history:

     t = 0 -> 1   spin-up at 22 degrees to the design speed, 1680 rad/s
                  (16043 rpm)
     t = 1 -> 2   uniform heat-up to 50 degrees at constant speed

   The nodal temperatures are the NodeTables "cold" and "warm" of
   ../temps.data. The centrifugal force acts on the undeformed geometry.

   Expected natural frequencies (Hz) in which all blades move alike (harmonic
   index 0), from the module Modal (SLEPc). See the research demo
   finitestrain/elasticity/rotor67 for a comparison with a reference.

     t       f1        f2        f3
     1     523.37   1197.51   1721.54
     2     523.36   1197.56   1721.76

   Expected, at the node at the blade tip (mm):

     t       ux       uy       uz
     1     0.3599   2.0691  -2.1161
     2     0.4144   2.0606  -2.1230

   The tangent is not symmetric, so matrix.symmetric = false.

   Build (in build/) with a PETSc that has SLEPc, and MPI, and run on one or
   more processes:

     make opt PETSC=1 MPI=1
     mpirun -n 2 ../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with. On one process a build
   without MPI=1 works too.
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
  runWhile = "t < 2.0";
};

// Partitioning of the mesh, one block per process (parallel runs only).
// An empty mapFile: do not store the partitioning, nor reuse an old one.
mpart =
{
  mapFile = "";
};

input =
{
  file = "problem.data";
};

model = "Matrix"
{
  matrix.type = "FEM";
  matrix.symmetric = false;

  // Mass matrix, for the natural frequencies

  matrix2 =
  {
    type      = "FEM";
    symmetric = true;
  };

  model       =  "Multi"
  {
    models = ["bulk","spin","bore","cyclic","tip"];

    // Disc and blade: Cauchy stress linear in the Hencky strain (titanium)

    bulk = "TDepUpdatedLagrangianContinuum"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Hex20";
        intScheme = "Gauss3*Gauss3*Gauss3";
      };

      // Nodal temperatures: cold until t = 1, then linear in t

      tempTableTimes = [ 1.0, 2.0 ];
      tempTables     = [ "cold", "warm" ];

      material =
      {
        type     = "TDepHooke";

        temps    = [ 22., 50. ];
        young    = [ 1.08e5, 1.08e5 ];       // MPa
        poisson  = 0.34;
        alpha    = [ 8.6e-6, 8.6e-6 ];       // secant, from tref
        tref     = 22.;
        rho      = 4.4e-9;                   // t/mm^3
      };
    };

    // Centrifugal force; 1680 rad/s = 16043 rpm

    spin = "BodyLoad"
    {
      elements = "DomainElems";
      shape    = bulk.shape;
      material = bulk.material;
      omega    = "1680. * min( t, 1.0 )";
      center   = [ 0., 0., 0. ];
      axis     = [ 0., 0., 1. ];
    };

    // Bore fixed on a rigid shaft

    bore = "Dirichlet"
    {
      nodeGroups = [ "BoreNodes", "BoreNodes", "BoreNodes" ];
      dofs       = [ "ux", "uy", "uz" ];
      factors    = [ 0., 0., 0. ];
      stepSize   = 0.;
    };

    // Cyclic symmetry; after all other constraints

    cyclic = "PeriodicityConstraints"
    {
      constraints = [ "sector" ];

      sector = "Cyclic"
      {
        slaveNodes  = "UpperNodes";
        masterNodes = "LowerNodes";
        sectors     = 22;
      };
    };

    tip =
    {
      type  = "Lodi";
      group = "TipNode";
    };
  };
};

extraModules =
{
  modules = ["solver","modal","tip","vtk"];

  solver = "AdaptiveStepping"
  {
    adaptivity = "fixed";
    startIncr  = 0.2;
    timeMax    = 2.0;

    solver = "Nonlin"
    {
      precision = 1.e-8;
      maxIter   = 20;

      solver =
      {
        type       = "PETSc";
        precision  = 1.e-8;
        maxIter    = 1;      // one direct solve, no repeats
        noiseLevel = 0;
        options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist";
      };
    };
  };

  // Lowest natural frequencies of the loaded structure

  modal = "Modal"
  {
    count = 3;
    omega = "1680. * min( t, 1.0 )";    // spin softening
    axis  = [ 0., 0., 1. ];
  };

  tip = "Sample"
  {
    file       = "$(CASE_NAME)_tip.dat";
    header     = "  t | omega | ux | uy | uz | f1 | f2 | f3 ";
    dataSets   = ["t","1680. * min( t, 1.0 )",
                  "model.model.tip.disp[0]","model.model.tip.disp[1]",
                  "model.model.tip.disp[2]",
                  "extraModules.modal.freq[0]","extraModules.modal.freq[1]",
                  "extraModules.modal.freq[2]"];
  };

  vtk = "Paraview"
  {
    fileName      = "$(CASE_NAME)_out";
    elements      = "DomainElems";
    printInterval = 1;
    pointData     = ["stress","strain","temperature"];
  };
};
