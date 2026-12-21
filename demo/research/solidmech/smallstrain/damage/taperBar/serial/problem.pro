/* Tapered bar under tension: gradient enhanced damage.

   Same bar as the phase-field demo (phasefield/taperBar): 5 long, the
   height grows from 0.75 at the clamped left end to 2.5 at the right
   end, which is pulled in x under displacement control. Damage
   localises at the narrow left end. Plane strain, E = 100, nu = 0.

   The nonlocal equivalent strain (dof 'eqv') regularises the
   softening, with gradient parameter c = l^2 (l = 0.25).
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
  runWhile = "i < 51";
};

input =
{
  file = "../problem.data";
};

model = "Matrix"
{
  matrix.type = "FEM";

  // The gradient damage tangent is not symmetric

  matrix.symmetric = false;

  model       =  "Multi"
  {
    models = ["bulk","cons","lodi"];

    bulk = "GradientDamage"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Triangle3";
        intScheme = "Gauss1";
      };

      material =
      {
        type        = "Damage";
        state       = "PLANE_STRAIN";

        young       = 100.0;
        poisson     = 0.0;

        ft          = 3.0;          // kappaI = ft / young

        eqvStrain   = "Mazars";

        softening   = "exponential1";
        alpha       = 0.99;
        beta        = 5.0;

        lengthScale = 0.0625;       // c = l^2, l = 0.25
      };
    };

    cons =
    {
      type       = "Dirichlet";
      nodeGroups = "RightNodes";
      dofs       = "ux";
      factors    = [ 1.0];
      stepSize   = 1.e-2;
    };

    lodi =
    {
      type   = "Lodi";
      group  = "RightNodes";
    };
  };
};

extraModules =
{
  modules = ["solver","lodi","vtk"];

  solver =
  {
    type      = "Nonlin";
    precision = 1.e-6;
    maxIter   = 25;

    solver =
    {
      type       = "SkylineLU";
      lenient    = true;
      useThreads = true;
    };
  };

  lodi = "Sample"
  {
    file       = "$(CASE_NAME)_lodi.dat";
    header     = "  ux | fx ";
    dataSets   = ["model.model.lodi.disp[0]","model.model.lodi.load[0]"];
  };

  vtk = "Paraview"
  {
    fileName      = "$(CASE_NAME)_out";
    elements      = "DomainElems";
    printInterval = 10;
    pointData     = ["stress","damage"];
    cellData      = ["damage"];
  };
};
