/* Turbine blisk (disc and blades in one piece) based on the high-pressure
   turbine of the NASA/Pratt & Whitney Energy Efficient Engine (E3): one of 54
   sectors, 3D updated Lagrangian with Hencky strain and Cauchy stress, two
   temperature-dependent materials (BISO), and its natural frequencies.

   This is a realistic demo, not a validation: see the simplifications.

   Units: N, mm, t (tonne), s, degrees Celsius; stresses in MPa.

   Geometry and mesh: scripts/meshes/e3blisk/e3blisk.py, with gmsh: 8788 Tet10.
   The blade has the coordinates of NASA CR-165608 (1984), Appendix A, and the
   disc the profile of Wehrel et al., ICAS 2024-0272.

   z is the rotation axis. The front face of the hub sits on a flange: fixed
   along the axis and in the tangential direction, free to grow radially.
   PeriodicityConstraints ties the two sector faces by a rotation of 360/54
   degrees.

   Load history:

     t = 0 -> 1   spin-up at 20 degrees to the takeoff speed, 1452 rad/s
                  (13865 rpm)
     t = 1 -> 2   heat-up at constant speed, to 500 (bore) - 557 in the disc,
                  700 at the hub and up to 965 in the blade

   The nodal temperatures are the NodeTables "cold" and "hot" of
   ../temps.data. The centrifugal force acts on the undeformed geometry.

   Simplifications:

     - The blade is solid and isotropic. The real one is hollow and a single
       crystal, in slots of the disc; here the disc and the blade are joined by
       a solid ring.
     - The yield stresses are read from a figure of the ICAS paper (Rene 95 and
       PWA 1484). E and alpha are typical values of nickel superalloys, not
       data of these two; the tangent moduli are assumed.
     - The shape of the temperature in the disc is from the ICAS paper, the
       level from the NASA report. In the blade only the 954 at mid-span is from
       the report.
     - No gas pressure.

   Expected natural frequencies (Hz) in which all blades move alike (harmonic
   index 0), from the module Modal (SLEPc). In the first two the disc takes
   part. A mesh of 14479 elements gives the same within 0.1 %.

     t       f1        f2        f3
     1     689.31   1284.13   2043.49
     2     661.29   1209.72   1810.02

   Expected radial displacement (mm), at the blade tip and at the bore:

     t     tip      bore
     1    0.7784   0.3555
     2    4.3991   0.9402

   For comparison with the sources:

     - Average hoop stress in the disc inside r = 291 mm: 715 at t = 1 and 740
       at t = 2. Published: 796 (NASA report) and 759 (ICAS paper), where the
       disc does not have the ring.
     - Blade alone (disc fixed), cold at full speed: 2044, 3269, 4318 Hz. The
       hollow blade of the report: about 2000, 3000, 3700 Hz (from a figure).

   The largest von Mises stress is at the bore, 1176 at t = 2, 94 % of the
   yield stress at 500 degrees: the nodal stresses stay below yield.

   The tangent is not symmetric, so matrix.symmetric = false.

   Build (in build/) with a PETSc that has SLEPc, and MPI, and run on one or
   more processes (one to two minutes):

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
    models = ["disc","blade","discSpin","bladeSpin","front","cyclic","tip","boreNode"];

    // Disc: Rene 95

    disc = "TDepUpdatedLagrangianContinuum"
    {
      elements = "DiscElems";

      shape =
      {
        type      = "Tet10";
        intScheme = "Gauss4";
      };

      // Nodal temperatures: cold until t = 1, then linear in t

      tempTableTimes = [ 1.0, 2.0 ];
      tempTables     = [ "cold", "hot" ];

      material =
      {
        type           = "BISO";

        temps          = [   20.,    200.,    400.,    600.,    650.,    725. ];
        young          = [ 2.09e5,  2.02e5,  1.93e5,  1.81e5,  1.78e5,  1.72e5 ];  // MPa
        yieldStress    = [ 1306.,   1285.,   1262.,   1230.,   1205.,   1150. ];
        tangentModulus = [ 2.0e3,   2.0e3,   2.0e3,   2.0e3,   2.0e3,   2.0e3 ];
        alpha          = [ 1.20e-5, 1.27e-5, 1.34e-5, 1.41e-5, 1.43e-5, 1.46e-5 ]; // secant
        poisson        = 0.3;
        tref           = 20.;
        rho            = 8.2e-9;                 // t/mm^3
      };
    };

    // Blade: PWA 1484, taken as isotropic, with Young's modulus along the span

    blade = "TDepUpdatedLagrangianContinuum"
    {
      elements       = "BladeElems";
      shape          = disc.shape;
      tempTableTimes = disc.tempTableTimes;
      tempTables     = disc.tempTables;

      material =
      {
        type           = "BISO";

        temps          = [   20.,    450.,    600.,    700.,    800.,    880.,    960.,   1080. ];
        young          = [ 1.27e5,  1.14e5,  1.08e5,  1.04e5,  9.90e4,  9.40e4,  8.80e4,  7.80e4 ];
        yieldStress    = [  945.,    940.,   1000.,   1012.,   1000.,    920.,    730.,    420. ];
        tangentModulus = [ 1.5e3,   1.5e3,   1.5e3,   1.5e3,   1.5e3,   1.5e3,   1.5e3,   1.5e3 ];
        alpha          = [ 1.18e-5, 1.30e-5, 1.35e-5, 1.39e-5, 1.44e-5, 1.49e-5, 1.54e-5, 1.62e-5 ];
        poisson        = 0.3;
        tref           = 20.;
        rho            = 8.95e-9;
      };
    };

    // Centrifugal force; 1452 rad/s = 13865 rpm

    discSpin = "BodyLoad"
    {
      elements = "DiscElems";
      shape    = disc.shape;
      material = disc.material;
      omega    = "1452. * min( t, 1.0 )";
      center   = [ 0., 0., 0. ];
      axis     = [ 0., 0., 1. ];
    };

    bladeSpin = "BodyLoad"
    {
      elements = "BladeElems";
      shape    = disc.shape;
      material = blade.material;
      omega    = discSpin.omega;
      center   = discSpin.center;
      axis     = discSpin.axis;
    };

    // The front face of the hub sits on a flange: fixed along the axis, and in
    // the tangential direction by ../mount.data, but free to grow radially.

    front = "Dirichlet"
    {
      nodeGroups = [ "FrontNodes" ];
      dofs       = [ "uz" ];
      factors    = [ 0. ];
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
        sectors     = 54;
      };
    };

    tip =
    {
      type  = "Lodi";
      group = "TipNode";
    };

    boreNode =
    {
      type  = "Lodi";
      group = "BoreNode";
    };
  };
};

extraModules =
{
  modules = ["solver","modal","tip","vtk"];

  solver = "AdaptiveStepping"
  {
    adaptivity = "fixed";
    startIncr  = 0.125;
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
    omega = "1452. * min( t, 1.0 )";    // spin softening
    axis  = [ 0., 0., 1. ];
  };

  tip = "Sample"
  {
    file       = "$(CASE_NAME)_tip.dat";
    header     = "  t | omega | tip ux | uy | uz | bore ux | f1 | f2 | f3 ";
    dataSets   = ["t","1452. * min( t, 1.0 )",
                  "model.model.tip.disp[0]","model.model.tip.disp[1]",
                  "model.model.tip.disp[2]","model.model.boreNode.disp[0]",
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
