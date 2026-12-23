/** @file TestFem.cpp
 *  @brief Unit tests of the finite element models: SmallStrainContinuum,
 *  TotalLagrangianContinuum, GradientDamage, PhaseFracture,
 *  MoistureFracture and TDepSmallStrainContinuum.
 *
 *  Each model is built on a small mesh (see TestFixture.h) and checked
 *  with patch tests (homogeneous fields give the exact stress, rigid
 *  body motions give no force), against a reference model, and with
 *  finite differences of the internal force for the tangent matrix.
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
 */

#include <jem/numeric/algebra/matmul.h>

#include "TestFixture.h"

#include "materials/research/damage/DamageMaterial.h"
#include "materials/research/Material.h"
#include "util/Constants.h"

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
  });
}
