/* PETSc version of ../serial, for parallel runs.

   The same problem as ../serial, with these changes: MUMPS (PETSc)
   replaces SkylineLU, and the mesh partitioning is not stored (mpart).
   It reads ../problem.data, shared with ../serial. No ties are needed:
   there is no arc-length control.

   Build (in build/) with PETSc and MPI, and run on 4 processes:

     make opt PETSC=1 MPI=1
     /usr/bin/mpirun -n 4 ../../../../../../build/eagle-mpi-opt problem.pro

   Use the mpirun of the MPI that eagle was built with (Open MPI:
   /usr/bin/mpirun). With another one (e.g. Intel MPI, put first on the
   PATH by oneAPI's setvars.sh) every process runs the whole problem
   alone: then the Paraview files are only *_p0_* files.

   Expected: the results of ../serial ($(CASE_NAME)_hist.dat agrees to
   the solver tolerance). The mean moisture content is summed over the
   processes, and w and phi at point A are sent to all processes by the
   one that owns the node, so the Sample output is the same as in a
   serial run. Each process writes its part of the mesh to the .vtu
   files (open the .pvd files in ParaView).

   maxIter = 1 in the PETSc solver: one MUMPS solve per system.
*/

/*
  Case    : Desiccation cracking of a soil strip on a serrated metal mold
  Ref     : Fig. 6 in Lan et al. (2024), Computers and Geotechnics 171,
            106373, doi:10.1016/j.compgeo.2024.106373 (experiment:
            Peron et al., 2009, Bioley silt)
  FE model: MoistureFracture (soil: u, dw, phi) and SmallStrainContinuum
            (mold: u)
  Material: BourdinPhase (no split, AT2) / Hooke, plane strain
  Implicit: AdaptiveStepping (dt = 300 s) with BFGS
  Solver  : PETSc, MUMPS (parallel direct solver, non-symmetric)
  Units   : N, mm, s, MPa  (Gc = 0.24 J/m^2 = 0.24e-3 N/mm,
            D = 3e-10 m^2/s = 3e-4 mm^2/s)

  Geometry: soil strip 295 x 12 mm on a 4 mm metal mold with square
            serrations (1 x 1 mm teeth at 2 mm pitch; the paper gives
            only the pitch). The soil starts at w0 = 49 %; w = 5 % on
            its top surface; the mold bottom is fixed.

  Mesh    : ../problem.mesh, 0.5 mm Quad8 (as the paper), written by
              python3 scripts/meshes/peronStrip/makeMesh.py --h 0.5 --order 2
            Soil and mold share the nodes of the serrated interface
            (perfect bond); the paper uses a hard contact with Coulomb
            friction 0.2 instead.

  Run     : stops after 10 steps (control.runWhile, as the other
            poromechanics demos); use runWhile = "t < 84000." for the
            1400 min of Fig. 8.

  Results : on a 1 mm Quad4 mesh (makeMesh.py --h 1.0 --order 1, shape
            Quad4 / Gauss2*Gauss2) the full run takes about 7 minutes:
            the mean moisture content drops from 0.49 to 0.29 at
            1400 min, the phase field grows at the drying top surface,
            and at about 650 min 11 cracks, 21-28 mm apart, cut through
            the strip (paper: about 8 primary cracks, the first at
            200 min). The coupled Newton method diverges in the first
            step (w jumps from 49 % to 5 % on the top surface), and
            Newton with the block diagonal tangent stalls when the
            cracks localize; hence BFGS with line search.

  Output  : $(CASE_NAME)_soil_*.vtu (u, dw, phi, stress, moisture),
            $(CASE_NAME)_mold_*.vtu, and $(CASE_NAME)_hist.dat with t,
            the mean moisture content of the strip (Fig. 9) and w, phi
            at point A (Figs. 14 and 16).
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
  runWhile = "i < 10";
};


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


model = "Matrix"
{
  matrix.type = "FEM";

  model = "Multi"
  {
    models = [ "soil", "mold" ];

    // Soil strip: moisture diffusion, hygral shrinkage, AT2 fracture

    soil = "MoistureFracture"
    {
      elements = "SoilElems";

      shape =
      {
        type      = "Quad8";
        intScheme = "Gauss3*Gauss3";
      };

      material =
      {
        type    = "BourdinPhase";
        rank    = 2;
        state   = "PLANE_STRAIN";

        young   = 4.0;         // MPa
        poisson = 0.30;
      };

      // Moisture: w0 = 49 %, Fick diffusion, shrinkage coefficient of
      // Fig. 7(c): 0 below 20.5 %, linear up to 0.04 at 32 %

      diffusivity      = 3.0e-4;   // mm^2/s
      initMoisture     = 0.49;
      shrinkCoeff      = 0.04;
      residualMoisture = 0.205;
      normalMoisture   = 0.32;

      dtime            = 300.;     // s

      // Phase-field fracture (AT2, Table 1 of the paper)

      fractureType      = "at2";
      griffithEnergy    = 0.24e-3; // N/mm
      lengthScale       = 1.0;     // mm
      residualStiffness = 1.e-6;

      samplePoint       = [ 147.5, 6.0 ];   // point A (Fig. 6)
    };

    // Metal mold: linear elastic

    mold = "SmallStrainContinuum"
    {
      elements = "MoldElems";

      shape    = soil.shape;

      material =
      {
        type    = "Hooke";
        rank    = 2;
        state   = "PLANE_STRAIN";

        young   = 2.0e+5;      // MPa
        poisson = 0.25;
      };
    };
  };
};


extraModules =
{
  modules = [ "solver", "vtkSoil", "vtkMold", "hist" ];

  // dt = 300 s (paper), cut by 0.45 after a failed step and grown back
  // to 300 s

  solver = "AdaptiveStepping"
  {
    adaptivity = "adaptive";
    startIncr  = 300.;
    maxIncr    = 300.;
    minIncr    = 1.;
    reduction  = 0.45;
    optIter    = 50;
    timeMax    = 84000.;

    solver = "BFGS"
    {
      precision  = 1.e-4;
      maxIter    = 500;
      reformIter = 1;
      lineSearch = true;
      bounds     = [ "b1" ];

      b1 =
      {
        dofType    = "phi";
        lowerBound = 0.;
        upperBound = 1.;
      };

      solver =
      {
        type       = "PETSc";
        precision  = 1.e-8;
        maxIter    = 1;      // one direct solve, no repeats
        noiseLevel = 0;
        options    = "-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type mumps";
      };
    };
  };

  vtkSoil = "Paraview"
  {
    fileName      = "$(CASE_NAME)_soil";
    elements      = "SoilElems";
    printInterval = 10;            // every 50 min
    pointData     = [ "stress", "moisture" ];
  };

  vtkMold = "Paraview"
  {
    fileName      = "$(CASE_NAME)_mold";
    elements      = "MoldElems";
    printInterval = 10;
  };

  // Mean moisture content of the strip (Fig. 9) and w, phi at point
  // A (Figs. 14 and 16)

  hist = "Sample"
  {
    file       = "$(CASE_NAME)_hist.dat";
    header     = "  step | t (s) | mean w | w at A | phi at A ";
    dataSets   = [ "i",
                   "t",
                   "model.model.soil.meanW",
                   "model.model.soil.pointW",
                   "model.model.soil.pointPhi" ];
    sampleWhen = "accepted";
  };
};
