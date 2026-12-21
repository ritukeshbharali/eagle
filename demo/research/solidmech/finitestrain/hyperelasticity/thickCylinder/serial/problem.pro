/* Thick-walled cylinder, axisymmetric, total Lagrangian, Neo-Hooke.

   x is the axial coordinate, y the radius R (reference configuration).
   The ring section 100 <= R <= 200 mm, 0 <= x <= 20 mm is fixed
   axially at the top and bottom. The inner surface is pushed out
   radially to r = 150 mm (5 mm per step, 10 steps); the outer surface
   is free. The hoop stretch at the inner surface reaches 1.5.

   The Lodi load is the total radial force on the inner surface (full
   ring, 2 pi R weights). Stress columns: xx = axial, yy = rr,
   zz = hoop, xy = axial-r shear.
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

model = "Matrix"
{
  matrix.type = "FEM";
  matrix.symmetric = true;

  model       =  "Multi"
  {
    models = ["bulk","cons","lodi"];

    bulk = "TotalLagrangianContinuum"
    {
      elements = "DomainElems";

      shape =
      {
        type      = "Quad4";
        intScheme = "Gauss2*Gauss2";
      };

      material =
      {
        type     = "NeoHooke";
        state    = "AXISYMMETRIC";

        lambda   = 4766.949152542373;
        mu       = 8474.576271186441;
      };
    };

    cons =
    {
      type       = "Dirichlet";
      nodeGroups = "InnerNodes";
      dofs       = "uy";
      factors    = [ 1.0];
      stepSize   = 5.0;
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
  modules = ["solver","lodi","vtk"];

  solver =
  {
    type      = "Nonlin";
    precision = 1.e-8;
    maxIter   = 20;

    solver =
    {
      type = "SkylineLU";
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
    pointData     = ["stress","pk2","strain"];
  };
};
