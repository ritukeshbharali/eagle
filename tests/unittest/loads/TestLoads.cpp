/** @file TestLoads.cpp
 *  @brief Unit tests of the load models SurfaceLoad and BodyLoad.
 *
 *  The external force vector of each load is compared with its exact
 *  value on small meshes: resultants (pressure times area, weight,
 *  centrifugal force), the distribution to the nodes, the time
 *  functions, the axisymmetric ring weights and the input checks.
 *
 *  Build and run (see tests/unittest/makefile):
 *    cd tests/unittest/loads
 *    make opt
 *    ./testloads-opt
 *
 *  The program exits with a non-zero status if any check fails.
 *
 *  Updates (when, what and who)
 *     - [17 December 2026] Created. (RB)
 */

#include "TestFixture.h"

#include "util/Constants.h"

using namespace test;

//-----------------------------------------------------------------------
//   helpers
//-----------------------------------------------------------------------

/// Square [0,1] x [y0, y0+1] of two Triangle3:
/// nodes 0 (0,y0), 1 (1,y0), 2 (1,y0+1), 3 (0,y0+1)

static void unitSquare (Fixture& fx, double y0 = 0.0)
{
  fx.addNode({0.0, y0      });
  fx.addNode({1.0, y0      });
  fx.addNode({1.0, y0 + 1.0});
  fx.addNode({0.0, y0 + 1.0});

  fx.addElem({0, 1, 2});
  fx.addElem({0, 2, 3});

  fx.elemGroupAll();
}

/// The `model` block of a load: type, elements and the shape, with a
/// 2-point rule on the element faces (exact for linear tractions on
/// linear edges).

static Properties loadProps

  (Fixture& fx, const char* type, const char* shape,
   const char* faceScheme = "Gauss2")

{
  Properties m = fx.props.makeProps("model");

  m.set("type",     type);
  m.set("elements", "all");

  Properties s = m.makeProps("shape");

  StringVector schemes(2);

  schemes[0] = "Gauss1";
  schemes[1] = faceScheme;

  s.set("type",      shape);
  s.set("intScheme", schemes);

  return m;
}

/// Sum of f over the DOFs of one type: the resultant in a direction.

static double sumDofs (Fixture& fx, const Vector& f, const char* type)
{
  double s = 0.0;

  for (idx_t a = 0; a < fx.nodes.size(); a++)
  {
    s += f[fx.dof(a, type)];
  }

  return s;
}

/// The `material` block of a Hooke material with density 2.

static Properties hookeRho (const Properties& m, const char* state)
{
  Properties mat = m.makeProps("material");

  mat.set("type",    "Hooke");
  mat.set("young",   100.0);
  mat.set("poisson", 0.25);
  mat.set("rho",     2.0);
  mat.set("state",   state);

  return mat;
}

//-----------------------------------------------------------------------
//   main
//-----------------------------------------------------------------------

/// Run all checks; the exit status is non-zero if any check fails.

int main ()
{
  return run([]()
  {
    // -------------------------------------------------------------
    //  SurfaceLoad
    // -------------------------------------------------------------

    block("SurfaceLoad: pressure on an edge", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      fx.nodeGroup("top", {2, 3});

      Properties m = loadProps(fx, "SurfaceLoad", "Triangle3");

      m.set("nodeGroup", "top");
      m.set("pressure",  4.0);

      fx.init();

      Vector f = fx.getExtVector();

      // outward normal +y: t = -p n

      check("resultant y = -p L", sumDofs(fx, f, "uy"), -4.0);
      check("resultant x",        sumDofs(fx, f, "ux"),  0.0);
      check("node 2: -p L / 2",   f[fx.dof(2, "uy")],   -2.0);
      check("node 3: -p L / 2",   f[fx.dof(3, "uy")],   -2.0);
      check("bottom nodes free",
            std::abs(f[fx.dof(0, "uy")]) + std::abs(f[fx.dof(1, "uy")]), 0.0);
    });

    block("SurfaceLoad: shear along s (bottom edge: s = +x)", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      fx.nodeGroup("bottom", {0, 1});

      Properties m = loadProps(fx, "SurfaceLoad", "Triangle3");

      m.set("nodeGroup", "bottom");
      m.set("shear",     3.0);

      fx.init();

      Vector f = fx.getExtVector();

      check("resultant x = tau L", sumDofs(fx, f, "ux"), 3.0);
      check("resultant y",         sumDofs(fx, f, "uy"), 0.0);
    });

    block("SurfaceLoad: traction t_y = x, consistent nodal forces", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      fx.nodeGroup("bottom", {0, 1});

      Properties m = loadProps(fx, "SurfaceLoad", "Triangle3");

      m.set("nodeGroup", "bottom");
      m.set("traction",  strings({"0.0", "x"}));

      fx.init();

      Vector f = fx.getExtVector();

      check("node 0: int (1 - x) x = 1/6", f[fx.dof(0, "uy")], 1.0 / 6.0);
      check("node 1: int x x = 1/3",       f[fx.dof(1, "uy")], 1.0 / 3.0);
      check("no x component",               sumDofs(fx, f, "ux"), 0.0);
    });

    block("SurfaceLoad: closed boundary and internal faces", [&]()
    {
      {
        Fixture fx;

        unitSquare(fx);
        fx.nodeGroup("all", {0, 1, 2, 3});

        Properties m = loadProps(fx, "SurfaceLoad", "Triangle3");

        m.set("nodeGroup", "all");
        m.set("pressure",  5.0);

        fx.init();

        Vector f = fx.getExtVector();

        check("uniform pressure, closed boundary: no resultant",
              std::abs(sumDofs(fx, f, "ux")) + std::abs(sumDofs(fx, f, "uy")),
              0.0, 1.0e-14);
        check("corner node 1: x = -p/2 (right edge)", f[fx.dof(1, "ux")], -2.5);
        check("corner node 1: y = +p/2 (bottom edge)", f[fx.dof(1, "uy")],  2.5);
      }
      {
        // only the diagonal 0-2 has both nodes in the group, and it is
        // shared by the two elements: no face to load

        Fixture fx;

        unitSquare(fx);
        fx.nodeGroup("diag", {0, 2});

        Properties m = loadProps(fx, "SurfaceLoad", "Triangle3");

        m.set("nodeGroup", "diag");
        m.set("pressure",  5.0);

        checkTrue("internal face only: rejected",
                  throws([&]() { fx.init(); fx.getExtVector(); }));
      }
    });

    block("SurfaceLoad: time function and load scale", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      fx.nodeGroup("top", {2, 3});

      Properties m = loadProps(fx, "SurfaceLoad", "Triangle3");

      m.set("nodeGroup", "top");
      m.set("pressure",  "10.0 * t");

      fx.init();

      fx.globdat.set(jive::util::Globdat::TIME, 0.3);

      Vector f = fx.getExtVector();

      check("p(t = 0.3) = 3", sumDofs(fx, f, "uy"), -3.0);

      // the load scale multiplies the force

      using jive::model::Actions;
      using jive::model::ActionParams;

      Vector     g(fx.dofCount());
      Properties params("params");

      g = 0.0;

      params.set(ActionParams::EXT_VECTOR,   g);
      params.set(ActionParams::SCALE_FACTOR, 2.0);

      fx.action(Actions::GET_EXT_VECTOR, params);

      check("scale factor 2", sumDofs(fx, g, "uy"), -6.0);
    });

    block("SurfaceLoad: axisymmetric pressure on r = 2", [&]()
    {
      // x = axial in [0, 1], y = radius in [1, 2]

      Fixture fx;

      unitSquare(fx, 1.0);
      fx.nodeGroup("outer", {2, 3});

      Properties m = loadProps(fx, "SurfaceLoad", "Triangle3");

      m.set("nodeGroup",    "outer");
      m.set("pressure",     3.0);
      m.set("axisymmetric", true);

      fx.init();

      Vector f = fx.getExtVector();

      check("radial resultant = -p 2 pi R L",
            sumDofs(fx, f, "uy"), -3.0 * 2.0 * PI * 2.0);
      check("axial resultant", sumDofs(fx, f, "ux"), 0.0, 1.0e-14);
    });

    block("SurfaceLoad: 3D pressure and shear on a face", [&]()
    {
      auto tet = [](Fixture& fx)
      {
        fx.addNode({0.0, 0.0, 0.0});
        fx.addNode({1.0, 0.0, 0.0});
        fx.addNode({0.0, 1.0, 0.0});
        fx.addNode({0.0, 0.0, 1.0});
        fx.addElem({0, 1, 2, 3});
        fx.elemGroupAll();
        fx.nodeGroup("x0", {0, 2, 3});   // face x = 0, area 1/2
      };

      {
        Fixture fx;

        tet(fx);

        Properties m = loadProps(fx, "SurfaceLoad", "Tet4", "Gauss1");

        m.set("nodeGroup", "x0");
        m.set("pressure",  2.0);

        fx.init();

        Vector f = fx.getExtVector();

        // outward normal -x: t = -p n = +p e_x

        check("resultant x = p A", sumDofs(fx, f, "ux"), 2.0 * 0.5);
        check("resultant y, z",
              std::abs(sumDofs(fx, f, "uy")) + std::abs(sumDofs(fx, f, "uz")),
              0.0, 1.0e-14);
        check("node 1 not loaded", std::abs(f[fx.dof(1, "ux")]), 0.0);
      }
      {
        Fixture fx;

        tet(fx);

        Properties m = loadProps(fx, "SurfaceLoad", "Tet4", "Gauss1");

        m.set("nodeGroup", "x0");
        m.set("shear",     4.0);
        m.set("shearDir",  makeVector({1.0, 0.0, 1.0}));   // projected: +z

        fx.init();

        Vector f = fx.getExtVector();

        check("shear resultant z = tau A", sumDofs(fx, f, "uz"), 4.0 * 0.5);
        check("shear: no x (normal) part", sumDofs(fx, f, "ux"), 0.0, 1.0e-14);
      }
      {
        Fixture fx;

        tet(fx);

        Properties m = loadProps(fx, "SurfaceLoad", "Tet4", "Gauss1");

        m.set("nodeGroup", "x0");
        m.set("shear",     4.0);

        checkTrue("3D shear without shearDir rejected",
                  throws([&]() { fx.init(); }));
      }
    });

    block("SurfaceLoad: input rejection", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      fx.nodeGroup("top", {2, 3});

      loadProps(fx, "SurfaceLoad", "Triangle3").set("nodeGroup", "top");

      checkTrue("no pressure, shear or traction",
                throws([&]() { fx.init(); }));
    });

    // -------------------------------------------------------------
    //  BodyLoad
    // -------------------------------------------------------------

    block("BodyLoad: gravity", [&]()
    {
      Fixture fx;

      unitSquare(fx);

      Properties m = loadProps(fx, "BodyLoad", "Triangle3");

      hookeRho(m, "PLANE_STRAIN");
      m.set("gravity", makeVector({0.0, -10.0}));

      fx.init();

      Vector f = fx.getExtVector();

      // rho g V = 2 * 10 * 1; each triangle gives a third of its weight
      // to each node; nodes 0 and 2 are in both triangles

      check("resultant = rho g V", sumDofs(fx, f, "uy"), -20.0);
      check("node 0 (two triangles)", f[fx.dof(0, "uy")], -20.0 / 3.0);
      check("node 1 (one triangle)",  f[fx.dof(1, "uy")], -10.0 / 3.0);
      check("no x component", sumDofs(fx, f, "ux"), 0.0);
    });

    block("BodyLoad: centrifugal force about the z axis", [&]()
    {
      Fixture fx;

      unitSquare(fx);

      Properties m = loadProps(fx, "BodyLoad", "Triangle3");

      hookeRho(m, "PLANE_STRAIN");
      m.set("omega",  "t");
      m.set("center", makeVector({0.0, 0.0}));

      fx.init();

      fx.globdat.set(jive::util::Globdat::TIME, 2.0);

      Vector f = fx.getExtVector();

      // rho omega^2 int r dV = 2 * 4 * (0.5, 0.5)

      check("resultant x = rho omega^2 x_c V", sumDofs(fx, f, "ux"), 4.0);
      check("resultant y = rho omega^2 y_c V", sumDofs(fx, f, "uy"), 4.0);
    });

    block("BodyLoad: axisymmetric gravity along the axis", [&]()
    {
      Fixture fx;

      unitSquare(fx, 1.0);

      Properties m = loadProps(fx, "BodyLoad", "Triangle3");

      hookeRho(m, "AXISYMMETRIC");
      m.set("gravity", makeVector({10.0, 0.0}));

      fx.init();

      Vector f = fx.getExtVector();

      // rho g 2 pi int r dA, int r dA = 1.5 over r in [1, 2]

      check("resultant = rho g 2 pi r_c A",
            sumDofs(fx, f, "ux"), 2.0 * 10.0 * 2.0 * PI * 1.5);
      check("no radial component", sumDofs(fx, f, "uy"), 0.0);
    });

    block("BodyLoad: input rejection", [&]()
    {
      {
        Fixture fx;

        unitSquare(fx);

        Properties m = loadProps(fx, "BodyLoad", "Triangle3");

        hookeRho(m, "PLANE_STRAIN").set("rho", 0.0);
        m.set("gravity", makeVector({0.0, -10.0}));

        checkTrue("rho = 0", throws([&]() { fx.init(); }));
      }
      {
        Fixture fx;

        unitSquare(fx, 1.0);

        Properties m = loadProps(fx, "BodyLoad", "Triangle3");

        hookeRho(m, "AXISYMMETRIC");
        m.set("gravity", makeVector({0.0, -10.0}));

        checkTrue("axisymmetric, gravity not along the axis",
                  throws([&]() { fx.init(); }));
      }
      {
        Fixture fx;

        unitSquare(fx);

        Properties m = loadProps(fx, "BodyLoad", "Triangle3");

        hookeRho(m, "PLANE_STRAIN");

        checkTrue("neither gravity nor omega", throws([&]() { fx.init(); }));
      }
    });
  });
}
