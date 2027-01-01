/* NASA Rotor 67, a transonic fan rotor with 22 blades: one sector of the disc
   with one blade, large strain linear elasticity (St. Venant-Kirchhoff,
   linear in S and E), 3D total Lagrangian, and its natural frequencies.

   Units: N, mm, t (tonne), s; stresses in MPa.

   Geometry and mesh: scripts/meshes/rotor67/rotor67.py, with gmsh: 456 Hex20.
   The blade has the coordinates of NASA TP-2879 (Strazisar et al., 1989),
   Table I, without the fillet at the hub. The report does not give the disc:
   here it is a plain ring with a bore of 50 mm radius.

   z is the rotation axis. The bore is fixed, and PeriodicityConstraints ties
   the two sector faces by a rotation of 360/22 degrees. The report does not
   give the material: here it is the titanium alloy Ti-6Al-4V.

   The coordinates of Table I are those of the blade at the design speed. They
   are used as the undeformed shape.

   Load: the speed grows from 0 to the design speed, 1680 rad/s (16043 rpm),
   in 5 steps. The first step has 10 rad/s, practically at rest. The
   centrifugal force acts on the undeformed geometry.

   After each step the module Modal (SLEPc) computes the lowest frequencies in
   which all blades move alike (harmonic index 0), with stress stiffening and
   spin softening: the columns `omega' and `f1' to `f3' of the _tip.dat file
   are the Campbell diagram.

   Validation: the blade alone, clamped at the hub, at rest. To run it, use
   DiscNodes in place of BoreNodes, and leave out the model `cyclic'. The
   reference is the finite element model of Polytechnique Montreal, with the
   same material but another description of the blade profiles
   (wiki.lava.polymtl.ca/public/modeles/rotor_67/accueil). In Hz:

                          1st bending   2nd bending   1st torsion
     reference               369.01        993.84       1730.22
     eagle, this mesh        375.54       1029.64       1724.30
     eagle, 1540 Hex20       374.19       1020.97       1721.12

   Expected, for the sector (Hz):

                             f1        f2        f3
     at rest               368.28    993.61   1711.78
     1680 rad/s            524.36   1200.08   1723.63

   and at the last step the displacement of the node at the blade tip:
   ux = 0.3589, uy = 2.0633, uz = -2.1106 mm.

   Build (in build/) with a PETSc that has SLEPc, and MPI, and run on one or
   more processes:

     make opt PETSC=1 MPI=1
     mpirun -n 2 ../../../../../../../build/eagle-mpi-opt problem.pro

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
  runWhile = "i < 6";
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
  matrix.symmetric = true;

  // Mass matrix, for the natural frequencies

  matrix2 =
  {
    type      = "FEM";
    symmetric = true;
  };

  model       =  "Multi"
  {
    models = ["bulk","spin","bore","cyclic","tip"];

    // Disc and blade: linear elastic in S and E (titanium)

    bulk = "TotalLagrangianContinuum"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Hex20";
        intScheme = "Gauss3*Gauss3*Gauss3";
      };

      material =
      {
        type     = "StVenantKirchhoff";

        young    = 1.08e5;     // MPa
        poisson  = 0.34;
        rho      = 4.4e-9;     // t/mm^3
      };
    };

    // Centrifugal force; 1680 rad/s = 16043 rpm

    spin = "BodyLoad"
    {
      elements = "DomainElems";
      shape    = bulk.shape;
      material = bulk.material;
      omega    = "max( 10., 336. * ( i - 1 ) )";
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

  solver =
  {
    type      = "Nonlin";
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

  // Lowest natural frequencies of the loaded structure

  modal = "Modal"
  {
    count = 3;
    omega = "max( 10., 336. * ( i - 1 ) )";    // spin softening
    axis  = [ 0., 0., 1. ];
  };

  tip = "Sample"
  {
    file       = "$(CASE_NAME)_tip.dat";
    header     = "  i | omega | ux | uy | uz | f1 | f2 | f3 ";
    dataSets   = ["i","max( 10., 336. * ( i - 1 ) )",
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
    pointData     = ["stress","pk2","strain"];
  };
};
