/** @file TestFem.cpp
 *  @brief Unit tests of the finite element models: SmallStrainContinuum,
 *  TotalLagrangianContinuum, GradientDamage, PhaseFracture,
 *  MoistureFracture, TDepSmallStrainContinuum and
 *  TDepUpdatedLagrangianContinuum.
 *
 *  Each model is built on a small mesh (see TestFixture.h) and checked
 *  with patch tests (homogeneous fields give the exact stress, rigid
 *  body motions give no force), against a reference model, and with
 *  finite differences of the internal force for the tangent matrix.
 *  The arc-length terms of the fracture models must be the same with one
 *  model and with two.
 *
 *  Build and run (see tests/unittest/makefile):
 *    cd tests/unittest/fem
 *    make opt
 *    ./testfem-opt
 *
 *  The program exits with a non-zero status if any check fails.
 *
 *  Updates (when, what and who)
 *     - [17 December 2026] Created. (RB)
 *     - [21 December 2026] MoistureFracture tests. (RB)
 *     - [30 December 2026] TDepUpdatedLagrangianContinuum tests. (RB)
 */

#include <functional>

#include <jem/base/Exception.h>
#include <jem/numeric/algebra/matmul.h>
#include <jive/implict/ArclenActions.h>
#include <jive/model/Actions.h>

#include "TestFixture.h"

#include "materials/research/damage/DamageMaterial.h"
#include "materials/research/Material.h"
#include "util/Constants.h"
#include "util/XNames.h"

using namespace test;

//-----------------------------------------------------------------------
//   meshes
//-----------------------------------------------------------------------

/// Square [x0, x0+1] x [y0, y0+1] of two Triangle3:
/// nodes 0 (x0,y0), 1 (x0+1,y0), 2 (x0+1,y0+1), 3 (x0,y0+1)

static void unitSquare (Fixture& fx, double x0 = 0.0, double y0 = 0.0)
{
  fx.addNode({x0,       y0      });
  fx.addNode({x0 + 1.0, y0      });
  fx.addNode({x0 + 1.0, y0 + 1.0});
  fx.addNode({x0,       y0 + 1.0});

  fx.addElem({0, 1, 2});
  fx.addElem({0, 2, 3});

  fx.elemGroupAll();
}

/// One Tetra4 with nodes 0, e_x, e_y, e_z

static void unitTet (Fixture& fx)
{
  fx.addNode({0.0, 0.0, 0.0});
  fx.addNode({1.0, 0.0, 0.0});
  fx.addNode({0.0, 1.0, 0.0});
  fx.addNode({0.0, 0.0, 1.0});

  fx.addElem({0, 1, 2, 3});

  fx.elemGroupAll();
}

/// The `model` block: type, element group "all" and the shape.

static Properties modelProps

  (Fixture& fx, const char* type, const char* shape,
   const char* scheme = "Gauss1")

{
  Properties m = fx.props.makeProps("model");

  m.set("type",     type);
  m.set("elements", "all");

  Properties s = m.makeProps("shape");

  s.set("type",      shape);
  s.set("intScheme", scheme);

  return m;
}

/// The `material` block of a Hooke material; `state` may be null.

static Properties hooke

  (const Properties& m, double E, double nu, const char* state)

{
  Properties mat = m.makeProps("material");

  mat.set("type",    "Hooke");
  mat.set("young",   E);
  mat.set("poisson", nu);

  if (state)
  {
    mat.set("state", state);
  }

  return mat;
}

/// The `material` block of a NeoHooke material; `state` may be null.

static Properties neoHooke

  (const Properties& m, double lambda, double mu, const char* state)

{
  Properties mat = m.makeProps("material");

  mat.set("type",   "NeoHooke");
  mat.set("lambda", lambda);
  mat.set("mu",     mu);

  if (state)
  {
    mat.set("state", state);
  }

  return mat;
}

//-----------------------------------------------------------------------
//   fields
//-----------------------------------------------------------------------

/// u = H X at every node (displacement gradient H, rank x rank)

static void setHomogeneous (Fixture& fx, const Matrix& H)
{
  static const char* names[3] = { "ux", "uy", "uz" };

  Vector      u    = fx.state();
  const idx_t rank = H.size(0);

  for (idx_t a = 0; a < fx.nodes.size(); a++)
  {
    Vector X(rank);

    fx.nodes.getNodeCoords(X, a);

    for (idx_t i = 0; i < rank; i++)
    {
      double v = 0.0;

      for (idx_t j = 0; j < rank; j++)
      {
        v += H(i, j) * X[j];
      }

      u[fx.dof(a, names[i])] = v;
    }
  }
}

/// The 2 x 2 matrix [a, b; c, d].

static Matrix mat2 (double a, double b, double c, double d)
{
  Matrix H(2, 2);

  H(0, 0) = a; H(0, 1) = b;
  H(1, 0) = c; H(1, 1) = d;

  return H;
}

/// Rotation by th minus the identity: u = (R - I) X

static Matrix rotation2 (double th)
{
  return mat2(std::cos(th) - 1.0, -std::sin(th),
              std::sin(th),        std::cos(th) - 1.0);
}

/// A list with one column name.

static StringVector col1 (const char* name)
{
  StringVector c(1);

  c[0] = name;

  return c;
}

/// Names of the 2D Voigt components: xx, yy, zz, xy.

static StringVector cols4 ()
{
  StringVector c(4);

  c[0] = "xx"; c[1] = "yy"; c[2] = "zz"; c[3] = "xy";

  return c;
}

/// Names of the 3D Voigt components: xx, yy, zz, xy, yz, zx.

static StringVector cols6 ()
{
  StringVector c(6);

  c[0] = "xx"; c[1] = "yy"; c[2] = "zz";
  c[3] = "xy"; c[4] = "yz"; c[5] = "zx";

  return c;
}

/// Largest difference between every row of a table and a vector

static double rowError (const Matrix& t, const Vector& ref)
{
  double err = 0.0;

  for (idx_t i = 0; i < t.size(0); i++)
  {
    for (idx_t j = 0; j < t.size(1); j++)
    {
      err = std::max(err, std::abs(t(i, j) - ref[j]));
    }
  }

  return err;
}

/// Largest entry of K - K^T, relative to the largest entry of K.

static double asymmetry (const Matrix& K)
{
  double err = 0.0;

  for (idx_t i = 0; i < K.size(0); i++)
  {
    for (idx_t j = 0; j < K.size(1); j++)
    {
      err = std::max(err, std::abs(K(i, j) - K(j, i)));
    }
  }

  return err / maxAbs(K);
}

/// Entries of the displacement dofs: the sub-matrix K(udofs, udofs)

static Matrix dispBlock (Fixture& fx, const Matrix& K, idx_t rank)
{
  static const char* names[3] = { "ux", "uy", "uz" };

  const idx_t nn = fx.nodes.size();

  IdxVector idofs(nn * rank);

  for (idx_t a = 0; a < nn; a++)
  {
    for (idx_t i = 0; i < rank; i++)
    {
      idofs[a * rank + i] = fx.dof(a, names[i]);
    }
  }

  Matrix B(idofs.size(), idofs.size());

  for (idx_t i = 0; i < idofs.size(); i++)
  {
    for (idx_t j = 0; j < idofs.size(); j++)
    {
      B(i, j) = K(idofs[i], idofs[j]);
    }
  }

  return B;
}

/// Largest entry of a - b, relative to the largest entry of b.

static double relDiff (const Matrix& a, const Matrix& b)
{
  return maxAbs(Matrix(a - b)) / maxAbs(b);
}

//-----------------------------------------------------------------------
//   main
//-----------------------------------------------------------------------

/// Run all checks; the exit status is non-zero if any check fails.

int main ()
{
  return run([]()
  {
    const double E  = 100.0;
    const double nu = 0.25;
    const double la = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));   // 40
    const double mu = E / (2.0 * (1.0 + nu));                     // 40

    // -------------------------------------------------------------
    //  SmallStrainContinuum
    // -------------------------------------------------------------

    block("SmallStrainContinuum: plane strain patch test", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      hooke(modelProps(fx, "SmallStrainContinuum", "Triangle3"),
            E, nu, "PLANE_STRAIN");
      fx.init();

      check("dof count", fx.dofCount(), 8);

      const double exx = 1.0e-3, eyy = -2.0e-4, gxy = 5.0e-4;

      setHomogeneous(fx, mat2(exx, gxy, 0.0, eyy));

      Vector sig = makeVector({ (la + 2.0 * mu) * exx + la * eyy,
                                la * exx + (la + 2.0 * mu) * eyy,
                                la * (exx + eyy),
                                mu * gxy });

      check("nodal stress = D eps",
            rowError(fx.getTable("stress", cols4()), sig), 0.0, 1.0e-12);
      check("element stress = D eps",
            rowError(fx.getTable("stress", cols4(), false), sig), 0.0, 1.0e-12);
      check("nodal strain",
            rowError(fx.getTable("strain", cols4()),
                     makeVector({exx, eyy, 0.0, gxy})), 0.0, 1.0e-15);

      Matrix K;
      Vector f;

      fx.getMatrix(K, f);

      Vector Ku = jem::numeric::matmul(K, fx.state());

      check("K u = f_int (linear)", maxAbs(Vector(Ku - f)), 0.0, 1.0e-12);
      check("K symmetric", asymmetry(K), 0.0, 1.0e-14);

      // f_int = boundary tractions: right edge x = 1 carries sig_xx

      check("right edge force x",
            f[fx.dof(1, "ux")] + f[fx.dof(2, "ux")], sig[0], 1.0e-12);
      check("top edge force y",
            f[fx.dof(2, "uy")] + f[fx.dof(3, "uy")], sig[1], 1.0e-12);
      check("tangent (FD)", fx.tangentError(), 0.0, 1.0e-6);
    });

    block("SmallStrainContinuum: rigid body motions give no force", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      hooke(modelProps(fx, "SmallStrainContinuum", "Triangle3"),
            E, nu, "PLANE_STRAIN");
      fx.init();

      Vector u = fx.state();

      for (idx_t a = 0; a < 4; a++)
      {
        u[fx.dof(a, "ux")] = 0.3;
        u[fx.dof(a, "uy")] = -0.1;
      }

      check("translation", maxAbs(fx.getIntVector()), 0.0, 1.0e-12);

      setHomogeneous(fx, mat2(0.0, -1.0e-3, 1.0e-3, 0.0));
      check("infinitesimal rotation", maxAbs(fx.getIntVector()), 0.0, 1.0e-12);
    });

    block("SmallStrainContinuum: 3D hydrostatic strain", [&]()
    {
      Fixture fx;

      unitTet(fx);
      hooke(modelProps(fx, "SmallStrainContinuum", "Tet4"),
            E, nu, nullptr);
      fx.init();

      check("dof count", fx.dofCount(), 12);

      Matrix H(3, 3);

      H = 0.0;
      H(0, 0) = H(1, 1) = H(2, 2) = 1.0e-3;

      Vector u = fx.state();

      for (idx_t a = 0; a < 4; a++)
      {
        Vector X(3);

        fx.nodes.getNodeCoords(X, a);

        for (idx_t i = 0; i < 3; i++)
        {
          u[fx.dof(a, i == 0 ? "ux" : (i == 1 ? "uy" : "uz"))] = 1.0e-3 * X[i];
        }
      }

      const double p = E / (1.0 - 2.0 * nu) * 1.0e-3;   // 3 K eps

      check("sigma = 3 K eps (diagonal), no shear",
            rowError(fx.getTable("stress", cols6()),
                     makeVector({p, p, p, 0.0, 0.0, 0.0})), 0.0, 1.0e-12);
      check("tangent (FD)", fx.tangentError(), 0.0, 1.0e-6);
    });

    block("SmallStrainContinuum: 1D bar", [&]()
    {
      Fixture fx;

      fx.addNode({0.0});
      fx.addNode({2.0});
      fx.addElem({0, 1});
      fx.elemGroupAll();

      Properties mat = hooke(modelProps(fx, "SmallStrainContinuum", "Line2"),
                             E, 0.0, nullptr);

      mat.set("area", 3.0);

      fx.init();

      fx.state()[fx.dof(1, "ux")] = 0.01;

      Vector f = fx.getIntVector();

      check("end force = E A u / L", f[fx.dof(1, "ux")], E * 3.0 * 0.01 / 2.0);
      check("force balance", f[0] + f[1], 0.0, 1.0e-14);
    });

    block("SmallStrainContinuum: axisymmetric, u_r = c r", [&]()
    {
      // x = axial, y = radius in [1, 2]

      Fixture fx;

      unitSquare(fx, 0.0, 1.0);
      hooke(modelProps(fx, "SmallStrainContinuum", "Triangle3"),
            E, nu, "AXISYMMETRIC");
      fx.init();

      const double c = 1.0e-3;

      setHomogeneous(fx, mat2(0.0, 0.0, 0.0, c));

      // eps = [0, c, c (hoop), 0]

      Vector sig = makeVector({ 2.0 * la * c,
                                2.0 * (la + mu) * c,
                                2.0 * (la + mu) * c,
                                0.0 });

      check("element stress (zz = hoop)",
            rowError(fx.getTable("stress", cols4(), false), sig), 0.0, 1.0e-12);

      // Axial force on the end x = 1: sig_zz times the ring area

      Vector f = fx.getIntVector();

      check("axial end force = sigma_axial pi (R2^2 - R1^2)",
            f[fx.dof(1, "ux")] + f[fx.dof(2, "ux")],
            sig[0] * PI * (4.0 - 1.0), 1.0e-12);
      check("tangent (FD)", fx.tangentError(), 0.0, 1.0e-6);
    });

    // -------------------------------------------------------------
    //  TotalLagrangianContinuum
    // -------------------------------------------------------------

    block("TotalLagrangianContinuum: rigid rotation by 60 degrees", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      neoHooke(modelProps(fx, "TotalLagrangianContinuum", "Triangle3"),
               la, mu, "PLANE_STRAIN");
      fx.init();

      setHomogeneous(fx, rotation2(PI / 3.0));

      check("no internal force", maxAbs(fx.getIntVector()), 0.0, 1.0e-12);
      check("no stress", maxAbs(fx.getTable("stress", cols4())), 0.0, 1.0e-12);
    });

    block("TotalLagrangianContinuum: uniaxial stretch, plane strain", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      neoHooke(modelProps(fx, "TotalLagrangianContinuum", "Triangle3"),
               la, mu, "PLANE_STRAIN");
      fx.init();

      const double s = 1.2;

      setHomogeneous(fx, mat2(s - 1.0, 0.0, 0.0, 0.0));

      // C = diag(s^2, 1, 1), J = s, I1 = s^2 + 2
      // S = mu J^(-2/3) (I - I1/3 C^-1) + kappa ln(J) C^-1

      const double kap = la + 2.0 * mu / 3.0;
      const double J   = s;
      const double I1  = s * s + 2.0;
      const double mj  = mu * std::pow(J, -2.0 / 3.0);
      const double Sxx = mj * (1.0 - I1 / 3.0 / (s * s)) + kap * std::log(J) / (s * s);
      const double Syy = mj * (1.0 - I1 / 3.0) + kap * std::log(J);

      check("pk2 table",
            rowError(fx.getTable("pk2", cols4()),
                     makeVector({Sxx, Syy, Syy, 0.0})), 0.0, 1.0e-10);
      check("Cauchy table: sigma = F S F^T / J",
            rowError(fx.getTable("stress", cols4()),
                     makeVector({s * s * Sxx / J, Syy / J, Syy / J, 0.0})),
            0.0, 1.0e-10);
      check("strain table: Green-Lagrange",
            rowError(fx.getTable("strain", cols4()),
                     makeVector({0.5 * (s * s - 1.0), 0.0, 0.0, 0.0})),
            0.0, 1.0e-14);

      // Equilibrium: right edge force = first Piola P_xx = s S_xx

      Vector f = fx.getIntVector();

      check("right edge force = P_xx (reference area 1)",
            f[fx.dof(1, "ux")] + f[fx.dof(2, "ux")], s * Sxx, 1.0e-10);
    });

    block("TotalLagrangianContinuum: small strain limit = SmallStrainContinuum", [&]()
    {
      Fixture fs, fl;

      unitSquare(fs);
      unitSquare(fl);
      hooke   (modelProps(fs, "SmallStrainContinuum",     "Triangle3"), E, nu, "PLANE_STRAIN");
      neoHooke(modelProps(fl, "TotalLagrangianContinuum", "Triangle3"), la, mu, "PLANE_STRAIN");
      fs.init();
      fl.init();

      Matrix Ks, Kl;
      Vector f;

      fs.getMatrix(Ks, f);
      fl.getMatrix(Kl, f);

      check("K at u = 0", relDiff(Kl, Ks), 0.0, 1.0e-12);

      setHomogeneous(fs, mat2(1.0e-7, 2.0e-7, -1.0e-7, 3.0e-7));
      setHomogeneous(fl, mat2(1.0e-7, 2.0e-7, -1.0e-7, 3.0e-7));

      Vector a = fs.getIntVector();
      Vector b = fl.getIntVector();

      check("f_int for strains of 1e-7", maxAbs(Vector(a - b)) / maxAbs(a), 0.0, 1.0e-5);
    });

    block("TotalLagrangianContinuum: tangent at large deformation (FD)", [&]()
    {
      {
        Fixture fx;

        unitSquare(fx);
        neoHooke(modelProps(fx, "TotalLagrangianContinuum", "Triangle3"),
                 la, mu, "PLANE_STRAIN");
        fx.init();

        setHomogeneous(fx, mat2(0.15, 0.3, -0.1, -0.2));
        fx.state()[fx.dof(2, "ux")] += 0.05;

        check("2D, relative error", fx.tangentError(), 0.0, 1.0e-6);
      }
      {
        Fixture fx;

        unitSquare(fx, 0.0, 1.0);
        neoHooke(modelProps(fx, "TotalLagrangianContinuum", "Triangle3"),
                 la, mu, "AXISYMMETRIC");
        fx.init();

        setHomogeneous(fx, mat2(0.1, 0.05, 0.2, 0.15));

        check("axisymmetric, relative error", fx.tangentError(), 0.0, 1.0e-6);
      }
      {
        Fixture fx;

        unitTet(fx);
        neoHooke(modelProps(fx, "TotalLagrangianContinuum", "Tet4"),
                 la, mu, nullptr);
        fx.init();

        Vector u = fx.state();

        for (idx_t i = 0; i < u.size(); i++)
        {
          u[i] = 0.1 * std::sin(1.7 * (double) i + 0.4);
        }

        check("3D, relative error", fx.tangentError(), 0.0, 1.0e-6);
      }
    });

    block("TotalLagrangianContinuum: small strain material rejected", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      hooke(modelProps(fx, "TotalLagrangianContinuum", "Triangle3"),
            E, nu, "PLANE_STRAIN");

      checkTrue("Hooke rejected", throws([&]() { fx.init(); }));
    });

    block("SmallStrainContinuum: large strain material rejected", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      neoHooke(modelProps(fx, "SmallStrainContinuum", "Triangle3"),
               la, mu, "PLANE_STRAIN");

      checkTrue("NeoHooke rejected", throws([&]() { fx.init(); }));
    });

    // -------------------------------------------------------------
    //  GradientDamage
    // -------------------------------------------------------------

    // Damage material: Mazars equivalent strain, exponential
    // softening, kappa_I = 1e-3

    auto damageProps = [](const Properties& mat)
    {
      mat.set("type",        "Damage");
      mat.set("state",       "PLANE_STRAIN");
      mat.set("young",       1000.0);
      mat.set("poisson",     0.0);
      mat.set("kappaI",      1.0e-3);
      mat.set("eqvStrain",   "Mazars");
      mat.set("softening",   "exponential1");
      mat.set("alpha",       0.99);
      mat.set("beta",        100.0);
      mat.set("lengthScale", 0.1);
    };

    // u = e x, eqv = e at every node: a homogeneous solution

    auto setDamageState = [](Fixture& fx, double e)
    {
      setHomogeneous(fx, mat2(e, 0.0, 0.0, 0.0));

      for (idx_t a = 0; a < 4; a++)
      {
        fx.state()[fx.dof(a, "eqv")] = e;
      }
    };

    block("GradientDamage: dofs, homogeneous state, elastic stiffness", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      damageProps(modelProps(fx, "GradientDamage", "Triangle3")
                  .makeProps("material"));
      fx.init();

      check("dof count (ux, uy, eqv)", fx.dofCount(), 12);

      setDamageState(fx, 5.0e-4);

      Vector f = fx.getIntVector();

      double fe = 0.0;

      for (idx_t a = 0; a < 4; a++)
      {
        fe = std::max(fe, std::abs(f[fx.dof(a, "eqv")]));
      }

      check("eqv residual = 0 for eqv = eps_eq", fe, 0.0, 1.0e-12);
      check("no damage below kappa_I",
            maxAbs(fx.getTable("damage", col1("damage"))), 0.0);

      // Below the threshold the displacement block is elastic

      Fixture fh;

      unitSquare(fh);
      hooke(modelProps(fh, "SmallStrainContinuum", "Triangle3"),
            1000.0, 0.0, "PLANE_STRAIN");
      fh.init();

      Matrix K, Kh;
      Vector g;

      fx.getMatrix(K, g);
      fh.getMatrix(Kh, g);

      check("K_uu = elastic K", relDiff(dispBlock(fx, K, 2), Kh), 0.0, 1.0e-12);
      check("tangent below threshold (FD)", fx.tangentError(1.0e-9), 0.0, 1.0e-6);
    });

    block("GradientDamage: damaged state", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      Properties mat = modelProps(fx, "GradientDamage", "Triangle3")
                       .makeProps("material");
      damageProps(mat);
      fx.init();

      const double e = 3.0e-3;

      setDamageState(fx, e);

      // The tables show the material state of the last assembly (in a
      // run: the converged solution), so assemble first

      fx.getIntVector();

      // Damage table against the softening law of the material

      Properties gd, cf;
      Properties pr = Properties("p");

      pr.set("mat", mat);

      Ref<DamageMaterial> dm = jem::dynamicCast<DamageMaterial>(
        newMaterial(2, "mat", cf, pr, gd));

      dm->configure(mat, gd);

      const double omega = dm->damageEvolution(e);

      check("damage = omega(kappa = eqv)",
            rowError(fx.getTable("damage", col1("damage"), false),
                     makeVector({omega})), 0.0, 1.0e-12);
      check("stress = (1 - omega) E eps",
            fx.getTable("stress", cols4(), false)(0, 0),
            (1.0 - omega) * 1000.0 * e);
      check("tangent while loading (FD)", fx.tangentError(1.0e-9), 0.0, 1.0e-5);

      // Unloading after commit keeps the damage

      fx.action(jive::model::Actions::COMMIT);

      setDamageState(fx, 0.5 * e);
      fx.getIntVector();

      check("damage kept after unloading",
            fx.getTable("damage", col1("damage"), false)(0, 0), omega);

      // Cancel restores the committed history

      setDamageState(fx, 2.0 * e);
      fx.getIntVector();
      fx.action(jive::model::Actions::CANCEL);
      setDamageState(fx, 0.5 * e);
      fx.getIntVector();

      check("damage after cancel",
            fx.getTable("damage", col1("damage"), false)(0, 0), omega);
    });

    // -------------------------------------------------------------
    //  PhaseFracture
    // -------------------------------------------------------------

    auto phaseProps = [](Fixture& fx, const char* mat, bool offDiags)
    {
      Properties m = modelProps(fx, "PhaseFracture", "Triangle3");

      m.set("fractureType",   "at2");
      m.set("griffithEnergy", 1.0);
      m.set("lengthScale",    0.5);
      m.set("keepOffDiags",   offDiags);

      Properties p = m.makeProps("material");

      p.set("type",  mat);
      p.set("state", "PLANE_STRAIN");

      if (String(mat) == "NeoHookePhase")
      {
        p.set("lambda", 40.0);
        p.set("mu",     40.0);
      }
      else
      {
        p.set("young",   100.0);
        p.set("poisson", 0.25);
      }

      return m;
    };

    block("PhaseFracture: intact material = SmallStrainContinuum", [&]()
    {
      Fixture fx, fh;

      unitSquare(fx);
      unitSquare(fh);
      phaseProps(fx, "AmorPhase", false);
      hooke(modelProps(fh, "SmallStrainContinuum", "Triangle3"),
            100.0, 0.25, "PLANE_STRAIN");
      fx.init();
      fh.init();

      check("dof count (ux, uy, phi)", fx.dofCount(), 12);

      // tension: g(0) = 1 + k, with k = 1e-7

      setHomogeneous(fx, mat2(1.0e-2, 0.0, 0.0, 5.0e-3));

      Matrix K, Kh;
      Vector f;

      fx.getMatrix(K, f);
      fh.getMatrix(Kh, f);

      check("K_uu", relDiff(dispBlock(fx, K, 2), Kh), 0.0, 1.0e-6);
      check("symmetric without off-diagonal blocks", asymmetry(K), 0.0, 1.0e-14);

      double coupling = 0.0;

      for (idx_t a = 0; a < 4; a++)
      {
        for (idx_t b = 0; b < 4; b++)
        {
          coupling = std::max(coupling,
                              std::abs(K(fx.dof(a, "ux"), fx.dof(b, "phi"))));
        }
      }

      check("no u-phi block", coupling, 0.0);
    });

    block("PhaseFracture: consistent tangent with keepOffDiags (FD)", [&]()
    {
      const char* mats[3] = { "AmorPhase", "MiehePhase", "NeoHookePhase" };

      for (const char* type : mats)
      {
        Fixture fx;

        unitSquare(fx);
        phaseProps(fx, type, true);
        fx.init();

        const bool large = (String(type) == "NeoHookePhase");

        setHomogeneous(fx, large ? mat2(0.2, 0.05, 0.1, -0.05)
                                 : mat2(1.0e-2, 2.0e-3, 0.0, -3.0e-3));

        Vector u = fx.state();

        u[fx.dof(0, "phi")] = 0.1;
        u[fx.dof(1, "phi")] = 0.3;
        u[fx.dof(2, "phi")] = 0.2;
        u[fx.dof(3, "phi")] = 0.05;

        check(std::string(type) + ", relative error",
              fx.tangentError(1.0e-8), 0.0, 1.0e-5);
      }
    });

    block("PhaseFracture: NeoHookePhase, rigid rotation", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      phaseProps(fx, "NeoHookePhase", true);
      fx.init();

      setHomogeneous(fx, rotation2(1.0));

      check("no internal force", maxAbs(fx.getIntVector()), 0.0, 1.0e-12);
    });

    block("PhaseFracture: history (irreversibility)", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      phaseProps(fx, "AmorPhase", true);
      fx.init();

      auto phiForce = [&]()
      {
        Vector f = fx.getIntVector();
        double s = 0.0;

        for (idx_t a = 0; a < 4; a++)
        {
          s += f[fx.dof(a, "phi")];
        }

        return s;
      };

      setHomogeneous(fx, mat2(1.0e-2, 0.0, 0.0, 0.0));

      // phi = 0, at2: f_phi = int N g'(0) H = -2 int N Psi+

      const double psi = 0.5 * (la + 2.0 * mu) * 1.0e-4;
      const double f1  = phiForce();

      check("f_phi = -2 Psi+ (area 1)", f1, -2.0 * psi, 1.0e-10);

      fx.action(jive::model::Actions::COMMIT);

      setHomogeneous(fx, mat2(0.0, 0.0, 0.0, 0.0));
      check("history kept after unloading", phiForce(), f1);
      check("history table",
            fx.getTable("history", col1("history"), false)(0, 0), psi);

      setHomogeneous(fx, mat2(2.0e-2, 0.0, 0.0, 0.0));
      check("history grows when loading", phiForce(), 4.0 * f1);

      fx.action(jive::model::Actions::CANCEL);
      setHomogeneous(fx, mat2(0.0, 0.0, 0.0, 0.0));
      check("cancel restores the history", phiForce(), f1);
    });

    // -------------------------------------------------------------
    //  SaturatedPorousFracture
    // -------------------------------------------------------------

    // kappa / mu = 1e-9, kappa_f / mu_f = 1e-6

    auto porousProps = [](Fixture& fx, const char* permType, bool bound)
    {
      Properties m = modelProps(fx, "SaturatedPorousFracture", "Triangle3");

      m.set("fractureType",    "at2");
      m.set("griffithEnergy",  1.0);
      m.set("lengthScale",     0.5);
      m.set("tensileStrength", 1.0);
      m.set("keepOffDiags",    true);
      m.set("gravity",         false);
      m.set("dtime",           1.0);
      m.set("intrinPerm",      1.0e-12);
      m.set("fluidVisc",       1.0e-3);
      m.set("fracIntrinPerm",  1.0e-9);
      m.set("fracFluidVisc",   1.0e-3);
      m.set("permType",        permType);
      m.set("boundPerm",       bound);

      Properties mat = m.makeProps("material");

      mat.set("type",    "AmorPhase");
      mat.set("state",   "PLANE_STRAIN");
      mat.set("young",   100.0);
      mat.set("poisson", 0.25);

      return m;
    };

    // The average permeability of the unit square, for a homogeneous
    // displacement gradient H and phi = phi0 + dphi x: the flow at the
    // nodes for a pressure gradient e_j gives column j. Nothing changes
    // in the step, so there is no storage.

    auto permeability = [&](const char* permType, bool bound,
                            const Matrix& H, double phi0, double dphi)
    {
      Matrix  K(2, 2);

      for (idx_t j = 0; j < 2; j++)
      {
        Fixture  fx;

        unitSquare(fx);
        porousProps(fx, permType, bound);
        fx.init();
        setHomogeneous(fx, H);

        Vector  x(2);

        for (idx_t a = 0; a < 4; a++)
        {
          fx.nodes.getNodeCoords(x, a);

          fx.state()[fx.dof(a, "p")]   = x[j];
          fx.state()[fx.dof(a, "phi")] = phi0 + dphi * x[0];
        }

        fx.oldState() = fx.state();

        Vector  f = fx.getIntVector();

        for (idx_t i = 0; i < 2; i++)
        {
          K(i, j) = 0.0;

          for (idx_t a = 0; a < 4; a++)
          {
            fx.nodes.getNodeCoords(x, a);

            K(i, j) += x[i] * f[fx.dof(a, "p")];
          }
        }
      }

      return K;
    };

    block("SaturatedPorousFracture: cubic law, with and without a bound", [&]()
    {
      // The crack normal is x. The integration points are at x = 2/3 and
      // x = 1/3, in triangles with area 1/2.

      const double kb = 1.0e-9;
      const double kf = 1.0e-6;
      const double w2 = 0.5;      // opening^2 = area, without strain
      const double kc = w2 / (12.0 * 1.0e-3);

      auto fac = [](double phi) { return 25.0 * (phi - 0.8) * (phi - 0.8); };

      const double g    = 0.5 * (fac(0.85 + 0.2 / 3.0) + fac(0.85 + 0.1 / 3.0));
      const Matrix zero = mat2(0.0, 0.0, 0.0, 0.0);

      for (const bool bound : { true, false })
      {
        const double k   = bound ? kf : kc;
        const Matrix iso = permeability("cubicIsoPerm", bound, zero, 0.85, 0.1);
        const Matrix ani = permeability("cubicPerm",    bound, zero, 0.85, 0.1);

        System::out() << (bound ? "  boundPerm = true\n"
                                : "  boundPerm = false\n");

        check("cubicIsoPerm: K_xx / K", iso(0, 0) / (kb + g * k), 1.0, 1.0e-10);
        check("cubicIsoPerm: K_yy / K", iso(1, 1) / (kb + g * k), 1.0, 1.0e-10);
        check("cubicPerm: along the crack, K_yy / K",
              ani(1, 1) / (kb + g * k), 1.0, 1.0e-10);

        // Normal to the crack only the bulk; round-off relative to K_yy

        check("cubicPerm: normal to the crack, (K_xx - K_bulk) / K_yy",
              (ani(0, 0) - kb) / ani(1, 1), 0.0, 1.0e-10);
        checkTrue("cubicPerm: K_xx > 0", ! bound || ani(0, 0) > 0.0);
      }
    });

    block("SaturatedPorousFracture: tensileStrainPerm, plane strain", [&]()
    {
      // K = (1 + 1e7 e) K_bulk, with e the largest principal strain if it
      // is positive

      auto ratio = [&](const Matrix& H)
      {
        const Matrix K = permeability("tensileStrainPerm", false, H, 0.0, 0.0);

        check("isotropic", K(1, 1) / K(0, 0), 1.0, 1.0e-10);

        return K(0, 0) / 1.0e-9;
      };

      const double e = 1.0e-3;

      check("no strain",        ratio(mat2(0., 0., 0., 0.)), 1.0, 1.0e-10);
      check("tension in x",     ratio(mat2(e, 0., 0., 0.)), 1.0 + 1.0e7 * e, 1.0e-10);
      check("tension and compression",
            ratio(mat2(-e, 0., 0., 0.5 * e)), 1.0 + 0.5e7 * e, 1.0e-10);
      check("shear: gamma / 2", ratio(mat2(0., e, 0., 0.)), 1.0 + 0.5e7 * e, 1.0e-10);
      check("tension in x and y",
            ratio(mat2(e, 0., 0., 0.1 * e)), 1.0 + 1.0e7 * e, 1.0e-10);
      check("compression",      ratio(mat2(-e, 0., 0., -e)), 1.0, 1.0e-10);
    });

    block("SaturatedPorousFracture: tensileStrainPerm, 1D", [&]()
    {
      for (const double e : { 1.0e-3, -1.0e-3 })
      {
        Fixture  fx;

        fx.addNode({0.0});
        fx.addNode({1.0});
        fx.addElem({0, 1});
        fx.elemGroupAll();

        Properties m   = porousProps(fx, "tensileStrainPerm", false);
        Properties mat = m.getProps("material");

        m.getProps("shape").set("type", "Line2");
        mat.set("type",    "BourdinPhase");
        mat.set("poisson", 0.0);
        mat.erase("state");

        fx.init();

        fx.state()                   = 0.0;
        fx.state()[fx.dof(1, "ux")]  = e;
        fx.state()[fx.dof(1, "p")]   = 1.0;
        fx.oldState()                = fx.state();

        check(e > 0.0 ? "tension" : "compression",
              fx.getIntVector()[fx.dof(1, "p")] / 1.0e-9,
              e > 0.0 ? 1.0 + 1.0e7 * e : 1.0, 1.0e-10);
      }
    });

    block("SaturatedPorousFracture: phase field above one", [&]()
    {
      // As for phi = 1, the stiffness is only the residual one

      for (const char* type : { "at1", "at2", "czmLinear", "czmExponential",
                                "czmCornelissen", "czmHyperbolic" })
      {
        Matrix  K[2];
        double  sum = 0.0;

        for (int i = 0; i < 2; i++)
        {
          Fixture  fx;
          Vector   f;
          Matrix   A;

          unitSquare(fx);
          porousProps(fx, "fixedIsoPerm", false).set("fractureType", type);
          fx.init();
          setHomogeneous(fx, mat2(1.0e-2, 0.0, 0.0, 0.0));

          for (idx_t a = 0; a < 4; a++)
          {
            fx.state()[fx.dof(a, "phi")] = (i == 0) ? 1.0 : 1.3;
          }

          fx.oldState() = fx.state();
          fx.getMatrix(A, f);

          K[i].ref(dispBlock(fx, A, 2));

          // maxAbs would skip a NaN

          for (idx_t j = 0; j < f.size(); j++)
          {
            sum += f[j];

            for (idx_t k = 0; k < f.size(); k++)
            {
              sum += A(j, k);
            }
          }
        }

        const std::string name = type;

        checkTrue((name + ": no NaN").c_str(), std::isfinite(sum));
        check((name + ": stiffness as for phi = 1").c_str(),
              std::isfinite(sum) ? relDiff(K[1], K[0]) : 1.0, 0.0, 1.0e-6);
      }
    });

    block("PhaseFracture, SaturatedPorousFracture: one or two models", [&]()
    {
      using jive::implict::ArclenActions;
      using jive::implict::ArclenParams;
      using jive::model::Actions;

      // The energy and its derivative for the arc-length solver must not
      // depend on the number of models over which the elements are divided

      for (int porous = 0; porous < 2; porous++)
      {
        Vector     jac[2], load[2];
        double     diss[2], assem[2] = { 0., 0. };
        const int  typeCount = porous ? 4 : 3;
        const char* types[4] = { "ux", "uy", "phi", "p" };

        for (int two = 0; two < 2; two++)
        {
          Fixture fx;

          unitSquare(fx);
          fx.elemGroup("first",  makeIdx({0}));
          fx.elemGroup("second", makeIdx({1}));

          Properties m = fx.props.makeProps("model");

          m.set("type", "Multi");
          m.set("models", two ? strings({"b0", "b1"}) : strings({"b0"}));

          for (int k = 0; k <= two; k++)
          {
            Properties b   = m.makeProps(k ? "b1" : "b0");
            Properties sh  = b.makeProps("shape");
            Properties mat = b.makeProps("material");

            b.set("type", porous ? "SaturatedPorousFracture" : "PhaseFracture");
            b.set("elements", ! two ? "all" : (k ? "second" : "first"));
            b.set("fractureType",   "at2");
            b.set("griffithEnergy", 1.0);
            b.set("lengthScale",    0.5);
            b.set("keepOffDiags",   true);
            b.set("arcLenMode",     true);

            if (porous)
            {
              b.set("permType", "fixedIsoPerm");
              b.set("dtime",    0.1);
            }

            sh .set("type",      "Triangle3");
            sh .set("intScheme", "Gauss1");
            mat.set("type",      "AmorPhase");
            mat.set("state",     "PLANE_STRAIN");
            mat.set("young",     100.0);
            mat.set("poisson",   0.25);
          }

          fx.init();

          const idx_t  n = fx.dofCount();
          Vector       u  = fx.state();
          Vector       u0 = fx.oldState();

          for (int a = 0; a < 4; a++)
          {
            u [fx.dof(a, "ux")]  = 0.02 * a * a;
            u [fx.dof(a, "uy")]  = 0.01 * a;
            u [fx.dof(a, "phi")] = 0.1 + 0.1 * a;
            u0[fx.dof(a, "phi")] = 0.05 * a;

            if (porous)
            {
              u[fx.dof(a, "p")] = 1.0 + a;
            }
          }

          fx.getIntVector();

          if (porous)
          {
            fx.globdat.get(assem[two], XProps::FE_DISSIPATION);
          }

          // Two evaluations, as in two iterations: the solver sets the
          // vectors to zero, and uses the same parameters

          Properties params("params");
          Vector     j(n), f(n);

          params.set(ArclenParams::JACOBIAN10, j);
          params.set(ArclenParams::UNIT_LOAD,  f);
          fx.globdat.set("iiter", (idx_t) 1);

          for (int iter = 0; iter < 2; iter++)
          {
            j = 0.0;
            f = 0.0;

            fx.action(ArclenActions::GET_ARC_FUNC,  params);
            fx.action(ArclenActions::GET_UNIT_LOAD, params);
          }

          fx.globdat.get(diss[two], XProps::FE_DISSIPATION);

          // The DOF numbers can differ: sort by node and type

          jac [two].resize(4 * typeCount);
          load[two].resize(4 * typeCount);

          for (int a = 0; a < 4; a++)
          {
            for (int t = 0; t < typeCount; t++)
            {
              jac [two][typeCount * a + t] = j[fx.dof(a, types[t])];
              load[two][typeCount * a + t] = f[fx.dof(a, types[t])];
            }
          }
        }

        System::out() << (porous ? "  SaturatedPorousFracture\n"
                                 : "  PhaseFracture\n");
        checkTrue("energy dissipated", diss[0] > 0.0);
        check("dissipation", diss[1], diss[0], 1.0e-12);
        check("derivative",
              maxAbs(Vector(jac[1] - jac[0])) / maxAbs(jac[0]), 0.0, 1.0e-12);

        if (porous)
        {
          check("dissipation, assembly", assem[1], assem[0], 1.0e-12);
          checkTrue("unit load", maxAbs(load[0]) > 0.0);
          check("unit load, difference",
                maxAbs(Vector(load[1] - load[0])) / maxAbs(load[0]),
                0.0, 1.0e-12);
        }
      }
    });

    block("PhaseFracture: input rejection", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      Properties m = phaseProps(fx, "AmorPhase", false);

      m.set("fractureType", "czmLinear");   // needs tensileStrength

      checkTrue("cohesive model without tensileStrength",
                throws([&]() { fx.init(); }));

      Fixture fh;

      unitSquare(fh);
      hooke(modelProps(fh, "PhaseFracture", "Triangle3"), E, nu, "PLANE_STRAIN");
      fh.props.getProps("model").set("fractureType",   "at2");
      fh.props.getProps("model").set("griffithEnergy", 1.0);
      fh.props.getProps("model").set("lengthScale",    0.5);

      checkTrue("non phase-field material", throws([&]() { fh.init(); }));
    });

    // -------------------------------------------------------------
    //  MoistureFracture
    // -------------------------------------------------------------

    // w0 = 0.49; alpha: 0 below 0.2, ramp up to 0.04 at 0.4, then 0.04

    auto moistProps = [](Fixture& fx, const char* mat, const char* shape,
                         bool offDiags, const char* state)
    {
      Properties m = modelProps(fx, "MoistureFracture", shape);

      m.set("diffusivity",      0.5);
      m.set("initMoisture",     0.49);
      m.set("shrinkCoeff",      0.04);
      m.set("residualMoisture", 0.2);
      m.set("normalMoisture",   0.4);
      m.set("dtime",            2.0);
      m.set("fractureType",     "at2");
      m.set("griffithEnergy",   1.0);
      m.set("lengthScale",      0.5);
      m.set("keepOffDiags",     offDiags);

      Properties p = m.makeProps("material");

      p.set("type", mat);

      if (state)
      {
        p.set("state", state);
      }

      if (String(mat) == "NeoHookePhase")
      {
        p.set("lambda", 40.0);
        p.set("mu",     40.0);
      }
      else
      {
        p.set("young",   100.0);
        p.set("poisson", 0.25);
      }

      return m;
    };

    // the same moisture change in every node

    auto setMoisture = [](Fixture& fx, double dw)
    {
      Vector u = fx.state();

      for (idx_t a = 0; a < fx.nodes.size(); a++)
      {
        u[fx.dof(a, "dw")] = dw;
      }
    };

    block("MoistureFracture: free shrinkage gives no stress", [&]()
    {
      // dw = -0.19: w = 0.30 on the ramp,
      // eps_w = -(0.04 * 0.09 + 0.5 * (0.02 + 0.04) * 0.1) = -0.0066

      const double ew = -(0.04 * 0.09 + 0.5 * (0.02 + 0.04) * 0.1);

      const char* mats[2] = { "BourdinPhase", "NeoHookePhase" };

      for (const char* type : mats)
      {
        Fixture fx;

        unitTet(fx);
        moistProps(fx, type, "Tet4", false, nullptr);
        fx.init();

        check("dof count (ux, uy, uz, dw, phi)", fx.dofCount(), 20);

        setMoisture(fx, -0.19);

        check(std::string(type) + ": hygral strain (moisture table)",
              fx.getTable("moisture", col1("ew"), false)(0, 0), ew, 1.0e-14);

        // small strain u = eps_w X; large strain F = (1 + eps_w) I

        Matrix H(3, 3);

        H = 0.0;

        for (int i = 0; i < 3; i++)
        {
          H(i, i) = ew;
        }

        setHomogeneous(fx, H);

        Vector f = fx.getIntVector();
        double fu = 0.0;

        for (idx_t a = 0; a < 4; a++)
        {
          fu = std::max(fu, std::abs(f[fx.dof(a, "ux")]));
          fu = std::max(fu, std::abs(f[fx.dof(a, "uy")]));
          fu = std::max(fu, std::abs(f[fx.dof(a, "uz")]));
        }

        check(std::string(type) + ": no force on u", fu, 0.0, 1.0e-12);
        check(std::string(type) + ": no stress",
              maxAbs(fx.getTable("stress", cols6(), false)), 0.0, 1.0e-10);

        // held at u = 0: hydrostatic tension -3 K eps_w (small strain)

        if (String(type) == "BourdinPhase")
        {
          Matrix Z(3, 3);

          Z = 0.0;

          setHomogeneous(fx, Z);

          const double K = 100.0 / (3.0 * (1.0 - 2.0 * 0.25));
          const double p = -3.0 * K * ew * (1.0 + 1.0e-7);

          check("held: hydrostatic stress",
                rowError(fx.getTable("stress", cols6(), false),
                         makeVector({p, p, p, 0.0, 0.0, 0.0})), 0.0, 1.0e-10);
        }
      }
    });

    block("MoistureFracture: consistent tangent with keepOffDiags (FD)", [&]()
    {
      const char* mats[3] = { "BourdinPhase", "AmorPhase", "NeoHookePhase" };

      for (const char* type : mats)
      {
        Fixture fx;

        unitSquare(fx);
        moistProps(fx, type, "Triangle3", true, "PLANE_STRAIN");
        fx.init();

        const bool large = (String(type) == "NeoHookePhase");

        setHomogeneous(fx, large ? mat2(0.2, 0.05, 0.1, -0.05)
                                 : mat2(1.0e-2, 2.0e-3, 0.0, -3.0e-3));

        Vector u = fx.state();

        // moisture on the ramp and above it, phase field in (0, 1)

        u[fx.dof(0, "dw")]  = -0.20;
        u[fx.dof(1, "dw")]  = -0.15;
        u[fx.dof(2, "dw")]  = -0.02;
        u[fx.dof(3, "dw")]  = -0.17;

        u[fx.dof(0, "phi")] = 0.1;
        u[fx.dof(1, "phi")] = 0.3;
        u[fx.dof(2, "phi")] = 0.2;
        u[fx.dof(3, "phi")] = 0.05;

        check(std::string(type) + ", relative error",
              fx.tangentError(1.0e-8), 0.0, 1.0e-5);
      }
    });

    block("MoistureFracture: axisymmetric tangent (FD)", [&]()
    {
      const char* mats[2] = { "BourdinPhase", "NeoHookePhase" };

      for (const char* type : mats)
      {
        Fixture fx;

        unitSquare(fx, 0.0, 1.0);    // y = r in [1, 2]
        moistProps(fx, type, "Triangle3", true, "AXISYMMETRIC");
        fx.init();

        const bool large = (String(type) == "NeoHookePhase");

        setHomogeneous(fx, large ? mat2(0.1, 0.05, 0.02, 0.08)
                                 : mat2(1.0e-2, 2.0e-3, 0.0, 3.0e-3));

        Vector u = fx.state();

        u[fx.dof(0, "dw")]  = -0.20;
        u[fx.dof(1, "dw")]  = -0.15;
        u[fx.dof(2, "dw")]  = -0.02;
        u[fx.dof(3, "dw")]  = -0.17;

        u[fx.dof(0, "phi")] = 0.1;
        u[fx.dof(1, "phi")] = 0.3;
        u[fx.dof(2, "phi")] = 0.2;
        u[fx.dof(3, "phi")] = 0.05;

        check(std::string(type) + ", relative error",
              fx.tangentError(1.0e-8), 0.0, 1.0e-5);
      }
    });

    block("MoistureFracture: moisture equation and time", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      moistProps(fx, "BourdinPhase", "Triangle3", false, "PLANE_STRAIN");
      fx.init();

      // uniform dw: f_w = int N dw / (D dt), sum = area dw / (D dt)

      setMoisture(fx, -0.1);

      Vector f = fx.getIntVector();
      double s = 0.0;

      for (idx_t a = 0; a < 4; a++)
      {
        s += f[fx.dof(a, "dw")];
      }

      check("f_w = dw / (D dt) (area 1)", s, -0.1 / (0.5 * 2.0), 1.0e-12);

      check("moisture table: w",
            fx.getTable("moisture", col1("w"), false)(0, 0), 0.39, 1.0e-14);
      check("moisture table: alpha on the ramp",
            fx.getTable("moisture", col1("alpha"), false)(0, 0),
            0.04 * 0.19 / 0.2, 1.0e-14);

      // the model advances the time by dtime

      double t = 0.0;

      fx.action(jive::model::Actions::INIT);
      fx.action(jive::model::Actions::ADVANCE);
      fx.globdat.get(t, jive::util::Globdat::TIME);

      check("time advanced by dtime", t, 2.0);

      fx.action(jive::model::Actions::COMMIT);

      Properties vars = jive::util::Globdat::getVariables("model", fx.globdat);
      double     meanW = 0.0;

      vars.get(meanW, "meanW");

      check("meanW", meanW, 0.39, 1.0e-14);
    });

    // -------------------------------------------------------------
    //  Large strain models: inverted elements
    // -------------------------------------------------------------

    block("large strain models: inverted elements are rejected", [&]()
    {
      // E = (F^T F - 1) / 2 is the same for F and for its mirror image:
      // an inverted element can only be seen from det(F)

      typedef std::function<void (Fixture&, const char*)>  Setup;

      auto rejected = [](Fixture& fx)
      {
        // an Exception, so that a stepper retries with a smaller step

        try
        {
          fx.getIntVector();
        }
        catch (const jem::Exception&)
        {
          return true;
        }

        return false;
      };

      const Setup setups[3] =
      {
        [&](Fixture& fx, const char* state)
        {
          neoHooke(modelProps(fx, "TotalLagrangianContinuum", "Triangle3"),
                   la, mu, state);
        },
        [&](Fixture& fx, const char* state)
        {
          phaseProps(fx, "NeoHookePhase", true)
            .getProps("material").set("state", state);
        },
        [&](Fixture& fx, const char* state)
        {
          moistProps(fx, "NeoHookePhase", "Triangle3", true, state);
        }
      };

      const char* names[3] = { "TotalLagrangianContinuum", "PhaseFracture",
                               "MoistureFracture" };

      for (int k = 0; k < 3; k++)
      {
        System::out() << "  " << names[k] << "\n";

        Fixture fx;

        unitSquare(fx);
        setups[k](fx, "PLANE_STRAIN");
        fx.init();

        setHomogeneous(fx, mat2(-2.0, 0.0, 0.0, 0.0));
        checkTrue("mirrored element", rejected(fx));

        setHomogeneous(fx, mat2(-1.0, 0.0, 0.0, 0.0));
        checkTrue("element without volume", rejected(fx));

        setHomogeneous(fx, mat2(-0.9, 0.0, 0.0, 0.0));
        checkTrue("90 % compression accepted", ! rejected(fx));

        setHomogeneous(fx, rotation2(PI));
        checkTrue("rotation by 180 degrees accepted", ! rejected(fx));

        // Axisymmetric: F_tt = 1 + u_r / R < 0, with det(F_2D) = 1

        Fixture fa;

        unitSquare(fa, 0.0, 1.0);
        setups[k](fa, "AXISYMMETRIC");
        fa.init();

        for (idx_t a = 0; a < 4; a++)
        {
          fa.state()[fa.dof(a, "uy")] = -3.0;
        }

        checkTrue("ring through the axis", rejected(fa));
      }

      Fixture f3;

      unitTet(f3);
      neoHooke(modelProps(f3, "TotalLagrangianContinuum", "Tet4"),
               la, mu, nullptr);
      f3.init();
      f3.state() = 0.0;
      f3.state()[f3.dof(3, "uz")] = -2.0;

      checkTrue("mirrored tetrahedron", rejected(f3));
    });

    // -------------------------------------------------------------
    //  TDepSmallStrainContinuum
    // -------------------------------------------------------------

    auto tdepProps = [](Fixture& fx, const char* shape)
    {
      Properties m   = modelProps(fx, "TDepSmallStrainContinuum", shape);
      Properties mat = m.makeProps("material");

      mat.set("type",    "TDepHooke");
      mat.set("young",   100.0);
      mat.set("poisson", 0.25);
      mat.set("alpha",   1.0e-5);
      mat.set("tref",    20.0);

      return m;
    };

    block("TDepSmallStrainContinuum: without tables = SmallStrainContinuum", [&]()
    {
      Fixture fx, fh;

      unitTet(fx);
      unitTet(fh);
      tdepProps(fx, "Tet4");
      hooke(modelProps(fh, "SmallStrainContinuum", "Tet4"), 100.0, 0.25, nullptr);
      fx.init();
      fh.init();

      Matrix K, Kh;
      Vector f, fh0;

      fx.getMatrix(K, f);
      fh.getMatrix(Kh, fh0);

      check("K", relDiff(K, Kh), 0.0, 1.0e-12);
      check("no force at u = 0", maxAbs(f), 0.0);
    });

    block("TDepSmallStrainContinuum: uniform heating from a NodeTable", [&]()
    {
      Fixture fx;

      unitTet(fx);

      Ref<jive::util::DenseTable> table =
        jem::newInstance<jive::util::DenseTable>("temp", fx.nodes.getData());

      const idx_t jc = table->addColumn("T");

      for (idx_t a = 0; a < 4; a++)
      {
        table->setValue(a, jc, 120.0);
      }

      table->store("temp", fx.globdat);

      tdepProps(fx, "Tet4").set("tempTables", col1("temp"));
      fx.init();

      const double eth = 1.0e-5 * 100.0;

      // held: sigma = -E alpha dT / (1 - 2 nu) on the diagonal

      const double p = -100.0 * eth / (1.0 - 2.0 * 0.25);

      check("held: thermal stress",
            rowError(fx.getTable("stress", cols6(), false),
                     makeVector({p, p, p, 0.0, 0.0, 0.0})), 0.0, 1.0e-12);

      // free expansion u = alpha dT X: no stress, no force

      Vector u = fx.state();

      for (idx_t a = 0; a < 4; a++)
      {
        Vector X(3);

        fx.nodes.getNodeCoords(X, a);

        u[fx.dof(a, "ux")] = eth * X[0];
        u[fx.dof(a, "uy")] = eth * X[1];
        u[fx.dof(a, "uz")] = eth * X[2];
      }

      check("free expansion: no force", maxAbs(fx.getIntVector()), 0.0, 1.0e-14);
      check("free expansion: no stress",
            maxAbs(fx.getTable("stress", cols6(), false)), 0.0, 1.0e-12);
    });

    block("TDepSmallStrainContinuum: table input rejection", [&]()
    {
      Fixture fx;

      unitTet(fx);
      tdepProps(fx, "Tet4").set("tempTables", col1("missing"));

      checkTrue("missing table", throws([&]() { fx.init(); }));
    });

    // -------------------------------------------------------------
    //  TDepUpdatedLagrangianContinuum
    // -------------------------------------------------------------

    // Model with a TDepHooke material, E(T) and alpha, tref = 20

    auto hencky = [](Fixture& fx, const char* shape, const char* state)
    {
      Properties m   = modelProps(fx, "TDepUpdatedLagrangianContinuum", shape);
      Properties mat = m.makeProps("material");

      mat.set("type",    "TDepHooke");
      mat.set("temps",   makeVector({20.0, 220.0}));
      mat.set("young",   makeVector({100.0, 60.0}));
      mat.set("poisson", 0.25);
      mat.set("alpha",   1.0e-4);
      mat.set("tref",    20.0);

      if (state)
      {
        mat.set("state", state);
      }

      return m;
    };

    // Nodal temperatures T = t0 + dt * (node index), in the table "temp"

    auto setTemps = [](Fixture& fx, const Properties& m, double t0, double dt)
    {
      Ref<jive::util::DenseTable> table =
        jem::newInstance<jive::util::DenseTable>("temp", fx.nodes.getData());

      const idx_t jc = table->addColumn("T");

      for (idx_t a = 0; a < fx.nodes.size(); a++)
      {
        table->setValue(a, jc, t0 + dt * (double) a);
      }

      table->store("temp", fx.globdat);
      m.set("tempTables", col1("temp"));
    };

    block("TDepUpdatedLagrangianContinuum: rotation and free expansion", [&]()
    {
      Fixture fx;

      unitTet(fx);
      setTemps(fx, hencky(fx, "Tet4", nullptr), 220.0, 0.0);
      fx.init();

      // u = (exp(eth) R - I) X, R a rotation by 60 degrees about z

      const double s = std::exp(1.0e-4 * 200.0);
      const double c = 0.5, d = std::sqrt(0.75);

      Matrix H(3, 3);

      H       = 0.0;
      H(0, 0) = H(1, 1) = s * c - 1.0;
      H(0, 1) = -s * d;
      H(1, 0) =  s * d;
      H(2, 2) = s - 1.0;

      setHomogeneous(fx, H);

      check("no force",  maxAbs(fx.getIntVector()), 0.0, 1.0e-12);
      check("no stress", maxAbs(fx.getTable("stress", cols6())), 0.0, 1.0e-12);
      check("ln V = eth I",
            rowError(fx.getTable("strain", cols6()),
                     makeVector({0.02, 0.02, 0.02, 0.0, 0.0, 0.0})), 0.0, 1.0e-13);
      check("temperature table",
            rowError(fx.getTable("temperature", col1("temp")),
                     makeVector({220.0})), 0.0, 1.0e-10);
    });

    block("TDepUpdatedLagrangianContinuum: hot uniaxial stretch, rotated", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      setTemps(fx, hencky(fx, "Triangle3", "PLANE_STRAIN"), 120.0, 0.0);
      fx.init();

      // Stretch 1.5 in x: sigma = D(T) (ln U - eth), E(120) = 80

      const double l2 = 80.0 * 0.25 / (1.25 * 0.5);
      const double m2 = 80.0 / 2.5;
      const double h  = std::log(1.5);
      const double e  = 1.0e-2;
      const double sx = l2 * (h - 3.0 * e) + 2.0 * m2 * (h - e);
      const double sy = l2 * (h - 3.0 * e) - 2.0 * m2 * e;

      setHomogeneous(fx, mat2(0.5, 0.0, 0.0, 0.0));

      check("Cauchy stress", rowError(fx.getTable("stress", cols4()),
                             makeVector({sx, sy, sy, 0.0})), 0.0, 1.0e-12);

      Vector f = fx.getIntVector();

      check("right edge: sigma_xx times area 1",
            f[fx.dof(1, "ux")] + f[fx.dof(2, "ux")], sx, 1.0e-12);
      check("top edge: sigma_yy times area 1.5",
            f[fx.dof(2, "uy")] + f[fx.dof(3, "uy")], 1.5 * sy, 1.0e-12);

      // Then rotate by 90 degrees: x -> y, y -> -x

      setHomogeneous(fx, mat2(-1.0, -1.0, 1.5, -1.0));

      check("stress rotates along", rowError(fx.getTable("stress", cols4()),
                             makeVector({sy, sx, sy, 0.0})), 0.0, 1.0e-12);
      check("ln V rotates along", rowError(fx.getTable("strain", cols4()),
                             makeVector({0.0, h, 0.0, 0.0})), 0.0, 1.0e-13);
    });

    block("TDepUpdatedLagrangianContinuum: small strain limit", [&]()
    {
      Fixture fl, fs;

      unitTet(fl);
      unitTet(fs);
      setTemps(fl, hencky(fl, "Tet4", nullptr), 20.0, 1.0e-4);

      Properties m = hencky(fs, "Tet4", nullptr);

      m.set("type", "TDepSmallStrainContinuum");
      setTemps(fs, m, 20.0, 1.0e-4);
      fl.init();
      fs.init();

      for (idx_t i = 0; i < fl.dofCount(); i++)
      {
        fl.state()[i] = fs.state()[i] = 1.0e-7 * std::sin(1.7 * (double) i);
      }

      Vector a = fl.getIntVector();
      Vector b = fs.getIntVector();

      check("f_int for strains of 1e-7",
            maxAbs(Vector(a - b)) / maxAbs(b), 0.0, 1.0e-5);
    });

    block("TDepUpdatedLagrangianContinuum: tangent (FD), hot", [&]()
    {
      {
        Fixture fx;

        unitSquare(fx);
        setTemps(fx, hencky(fx, "Triangle3", "PLANE_STRAIN"), 50.0, 40.0);
        fx.init();
        setHomogeneous(fx, mat2(0.15, 0.3, -0.1, -0.2));
        fx.state()[fx.dof(2, "ux")] += 0.05;

        check("2D", fx.tangentError(), 0.0, 1.0e-6);
      }
      {
        Fixture fx;

        unitSquare(fx, 0.0, 1.0);
        setTemps(fx, hencky(fx, "Triangle3", "AXISYMMETRIC"), 50.0, 40.0);
        fx.init();
        setHomogeneous(fx, mat2(0.1, 0.05, 0.2, 0.15));

        check("axisymmetric", fx.tangentError(), 0.0, 1.0e-6);
      }
      {
        Fixture fx;

        unitTet(fx);
        setTemps(fx, hencky(fx, "Tet4", nullptr), 50.0, 40.0);
        fx.init();

        check("3D, u = 0 (equal stretches)", fx.tangentError(), 0.0, 1.0e-6);

        for (idx_t i = 0; i < fx.dofCount(); i++)
        {
          fx.state()[i] = 0.2 * std::sin(1.7 * (double) i + 0.4);
        }

        check("3D, large strain", fx.tangentError(), 0.0, 1.0e-6);
      }
    });

    block("TDepUpdatedLagrangianContinuum: plasticity (BKIN)", [&]()
    {
      Fixture fx;

      unitTet(fx);

      Properties m   = modelProps(fx, "TDepUpdatedLagrangianContinuum", "Tet4");
      Properties mat = m.makeProps("material");

      mat.set("type",           "BKIN");
      mat.set("young",          100.0);
      mat.set("poisson",        0.25);
      mat.set("yieldStress",    1.0);
      mat.set("tangentModulus", 10.0);

      fx.init();

      // Yield under a stretch with shear, and commit

      Matrix H(3, 3);

      H       = 0.0;
      H(0, 0) = 0.2;
      H(0, 1) = 0.1;
      H(2, 2) = -0.05;

      setHomogeneous(fx, H);
      check("tangent while yielding (FD)", fx.tangentError(), 0.0, 1.0e-6);

      Matrix s0 = fx.getTable("stress", cols6());

      fx.action(jive::model::Actions::COMMIT);
      fx.oldState() = fx.state();

      // A rotation by 90 degrees about z after yielding only rotates
      // the stress, with its backstress: F -> Q F

      Matrix G(3, 3);

      G       = 0.0;
      G(0, 0) = -1.0;
      G(1, 0) = 1.2;
      G(1, 1) = 0.1 - 1.0;
      G(0, 1) = -1.0;
      G(2, 2) = -0.05;

      setHomogeneous(fx, G);

      check("stress after rotation",
            rowError(fx.getTable("stress", cols6()),
                     makeVector({ s0(0, 1), s0(0, 0), s0(0, 2),
                                 -s0(0, 3), s0(0, 5), -s0(0, 4)})), 0.0, 1.0e-10);

      // Reversed load in the rotated state

      G(1, 0) = 1.0;
      setHomogeneous(fx, G);
      check("tangent on reversed yielding (FD)", fx.tangentError(), 0.0, 1.0e-6);
    });

    block("TDep models: CANCEL restores the history of the material", [&]()
    {
      for (const char* type : { "TDepSmallStrainContinuum",
                                "TDepUpdatedLagrangianContinuum" })
      {
        Fixture fx;

        unitTet(fx);

        Properties mat = modelProps(fx, type, "Tet4").makeProps("material");

        mat.set("type",           "BKIN");
        mat.set("young",          100.0);
        mat.set("poisson",        0.25);
        mat.set("yieldStress",    1.0);
        mat.set("tangentModulus", 10.0);

        fx.init();

        Matrix H(3, 3);

        // An elastic state

        H       = 0.0;
        H(0, 0) = 0.005;

        setHomogeneous(fx, H);

        Vector f0 = fx.getIntVector().clone();

        // A step far beyond yielding fails. The commit makes a history
        // that is left behind visible.

        H(0, 0) = 0.2;

        setHomogeneous(fx, H);

        const double fmax = maxAbs(fx.getIntVector());

        fx.action(jive::model::Actions::CANCEL);
        fx.action(jive::model::Actions::COMMIT);

        H(0, 0) = 0.005;

        setHomogeneous(fx, H);

        System::out() << "  " << type << "\n";
        // elastic: 40 times the first force; the volumetric part, 55 % of
        // it, does not yield

        checkTrue("the failed step yields", fmax < 0.8 * 40.0 * maxAbs(f0));
        check("force after the failed step",
              maxAbs(Vector(fx.getIntVector() - f0)) / maxAbs(f0),
              0.0, 1.0e-10);
      }
    });

    block("TDepUpdatedLagrangianContinuum: mass, input and inversion", [&]()
    {
      Fixture fx;

      unitSquare(fx);
      hencky(fx, "Triangle3", "PLANE_STRAIN")
        .getProps("material").set("rho", 2.0);
      fx.init();

      // The mass is the reference one, also after a stretch: rho = 2 on
      // a unit square, for each of the two directions

      setHomogeneous(fx, mat2(0.5, 0.0, 0.0, 0.2));

      Ref<jive::algebra::FlexMatrixBuilder> mb =
        jem::newInstance<jive::algebra::FlexMatrixBuilder>("mb");
      Properties params("params");
      Matrix     M(8, 8);

      mb->setToZero();
      params.set(jive::model::ActionParams::MATRIX2, mb);
      fx.action(jive::model::Actions::GET_MATRIX2, params);

      M = 0.0;
      mb->getBlock(M, makeIdx({0, 1, 2, 3, 4, 5, 6, 7}),
                      makeIdx({0, 1, 2, 3, 4, 5, 6, 7}));

      double mass = 0.0;

      for (idx_t i = 0; i < 8; i++)
      {
        for (idx_t j = 0; j < 8; j++)
        {
          mass += M(i, j);
        }
      }

      check("total mass", mass, 4.0, 1.0e-12);

      setHomogeneous(fx, mat2(-2.0, 0.0, 0.0, 0.0));
      checkTrue("inverted element", throws([&]() { fx.getIntVector(); }));

      Fixture fn, fp;

      unitSquare(fn);
      neoHooke(modelProps(fn, "TDepUpdatedLagrangianContinuum", "Triangle3"),
               la, mu, "PLANE_STRAIN");
      checkTrue("NeoHooke rejected", throws([&]() { fn.init(); }));

      unitSquare(fp);
      hencky(fp, "Triangle3", "PLANE_STRESS");
      checkTrue("plane stress rejected", throws([&]() { fp.init(); }));
    });
  });
}
