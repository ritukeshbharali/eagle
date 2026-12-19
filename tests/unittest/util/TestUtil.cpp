/** @file TestUtil.cpp
 *  @brief Unit tests of the utilities in src/util: Constants,
 *  MathUtils, TensorUtils, TupleUtils, Invariants, ShapeUtils
 *  (B-matrices, finite strain kinematics, axisymmetric helpers),
 *  TableUtils and XNames.
 *
 *  Build and run (see tests/unittest/makefile):
 *    cd tests/unittest/util
 *    make opt
 *    ./testutil-opt
 *
 *  The program exits with a non-zero status if any check fails.
 *
 *  Updates (when, what and who)
 *     - [17 December 2026] Created. (RB)
 */

#include <jem/numeric/algebra/matmul.h>
#include <jive/fem/XNodeSet.h>
#include <jive/model/Actions.h>
#include <jive/util/DenseTable.h>

#include "TestUtils.h"

#include "util/Constants.h"
#include "util/Invariants.h"
#include "util/MathUtils.h"
#include "util/ShapeUtils.h"
#include "util/TableUtils.h"
#include "util/TensorUtils.h"
#include "util/TupleUtils.h"
#include "util/XNames.h"

using namespace test;
using jem::numeric::matmul;

//-----------------------------------------------------------------------
//   helpers
//-----------------------------------------------------------------------

/// Gradients of the linear triangle (0,0), (1,0), (0,1):
/// N1 = 1 - x - y, N2 = x, N3 = y

static Matrix triGrads ()
{
  Matrix g(2, 3);

  g(0, 0) = -1.0; g(0, 1) = 1.0; g(0, 2) = 0.0;
  g(1, 0) = -1.0; g(1, 1) = 0.0; g(1, 2) = 1.0;

  return g;
}

/// Gradients of the linear tetrahedron 0, e_x, e_y, e_z

static Matrix tetGrads ()
{
  Matrix g(3, 4);

  g = 0.0;

  for (idx_t i = 0; i < 3; i++)
  {
    g(i, 0)     = -1.0;
    g(i, i + 1) =  1.0;
  }

  return g;
}

/// A non-trivial element displacement vector of size n

static Vector someDisp (idx_t n, double scale)
{
  Vector u(n);

  for (idx_t i = 0; i < n; i++)
  {
    u[i] = scale * std::sin(1.7 * (double) i + 0.4);
  }

  return u;
}

/// Green-Lagrange strain (Voigt, engineering shear) of the element

static Vector glStrain (const Vector& u, const Matrix& g)
{
  const idx_t rank = g.size(0);

  Matrix F(rank, rank);
  Vector E(STRAIN_COUNTS[rank]);

  getDeformationGradient(F, u, g);
  getGreenLagrangeStrain(E, F);

  return E;
}

/// Relative error of B_L(F) against central differences of E(u)

static double bmatLinError (const Vector& u0, const Matrix& g)
{
  const idx_t rank = g.size(0);
  const idx_t n    = u0.size();
  const idx_t sc   = STRAIN_COUNTS[rank];
  const double h   = 1.0e-7;

  Matrix F(rank, rank);
  Matrix b(sc, n);
  Vector u(n);

  getDeformationGradient(F, u0, g);
  getBMatrixLinFunc((int) rank)(b, F, g);

  double err = 0.0;

  for (idx_t j = 0; j < n; j++)
  {
    u = u0; u[j] += h;
    Vector ep = glStrain(u, g);

    u = u0; u[j] -= h;
    Vector em = glStrain(u, g);

    for (idx_t i = 0; i < sc; i++)
    {
      err = std::max(err, std::abs((ep[i] - em[i]) / (2.0 * h) - b(i, j)));
    }
  }

  return err / maxAbs(b);
}

/// Relative error of the geometric stiffness against central
/// differences of B_L(u)^T S at constant S.

static double geomStiffError (const Vector& u0, const Matrix& g,
                              const Vector& S)
{
  const idx_t rank = g.size(0);
  const idx_t n    = u0.size();
  const idx_t sc   = STRAIN_COUNTS[rank];
  const double h   = 1.0e-7;

  Matrix F(rank, rank);
  Matrix b(sc, n);
  Matrix K(n, n);
  Vector u(n), fp(n), fm(n);

  K = 0.0;
  addGeomNonlinElemMat(K, S, g, 1.0);

  double err = 0.0;

  for (idx_t j = 0; j < n; j++)
  {
    u = u0; u[j] += h;
    getDeformationGradient(F, u, g);
    getBMatrixLinFunc((int) rank)(b, F, g);
    fp = matmul(b.transpose(), S);

    u = u0; u[j] -= h;
    getDeformationGradient(F, u, g);
    getBMatrixLinFunc((int) rank)(b, F, g);
    fm = matmul(b.transpose(), S);

    for (idx_t i = 0; i < n; i++)
    {
      err = std::max(err, std::abs((fp[i] - fm[i]) / (2.0 * h) - K(i, j)));
    }
  }

  return err / maxAbs(K);
}

/// Invariants with finite difference gradients: relative error of
/// get(..) against d(I)/ds_k, s in 3D Voigt (tensor shear). The shear
/// entries of the gradient are d/d(s_ij) of the symmetric tensor, i.e.
/// the derivative with s_ij = s_ji changed together.

template <class Get, class Grad>
static double invariantGradError (const Vector& s0, Get get, Grad grad)
{
  const double h = 1.0e-6;

  Invariants inv(s0, false);
  Vec6       gr = grad(inv);

  double err = 0.0;
  double ref = 1.0e-30;

  for (idx_t k = 0; k < 6; k++)
  {
    Vector s(6);

    s = s0; s[k] += h;
    Invariants ip(s, false);
    const double fp = get(ip);

    s = s0; s[k] -= h;
    Invariants im(s, false);
    const double fm = get(im);

    const double fd = (fp - fm) / (2.0 * h);

    err = std::max(err, std::abs(fd - gr[k]));
    ref = std::max(ref, std::abs(gr[k]));
  }

  return err / ref;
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
    //  Constants
    // -------------------------------------------------------------

    block("Constants", [&]()
    {
      check("STRAIN_COUNTS[1]", STRAIN_COUNTS[1], 1);
      check("STRAIN_COUNTS[2]", STRAIN_COUNTS[2], 4);
      check("STRAIN_COUNTS[3]", STRAIN_COUNTS[3], 6);
      check("PI", PI, std::acos(-1.0), 1.0e-15);
      check("ONE_THIRD + TWO_THIRD", ONE_THIRD + TWO_THIRD, 1.0, 1.0e-15);
      check("RAD_240 = 2 RAD_120", RAD_240, 2.0 * RAD_120, 1.0e-15);
    });

    // -------------------------------------------------------------
    //  MathUtils
    // -------------------------------------------------------------

    block("MathUtils: Macaulay, Heaviside, sign", [&]()
    {
      check("<2>+",  macaulayP( 2.0), 2.0);
      check("<-2>+", macaulayP(-2.0), 0.0);
      check("<2>-",  macaulayN( 2.0), 0.0);
      check("<-2>-", macaulayN(-2.0), -2.0);
      check("H(0.5)",  heavisideP( 0.5), 1.0);
      check("H(-0.5)", heavisideP(-0.5), 0.0);
      check("H(-x), x = 0.5",  heavisideN( 0.5), 0.0);
      check("H(-x), x = -0.5", heavisideN(-0.5), 1.0);
      check("sign(3)",  sign( 3.0),  1.0);
      check("sign(-3)", sign(-3.0), -1.0);
      check("sign(0)",  sign( 0.0),  0.0);
    });

    block("MathUtils: linear and quadratic equations", [&]()
    {
      double x;

      solveLinearEqn(x, 2.0, -6.0);
      check("2x - 6 = 0", x, 3.0);

      Vector r;

      solveQuadEqn(r, 1.0, -3.0, 2.0);
      check("x^2 - 3x + 2: two roots", r.size(), 2);
      check("x^2 - 3x + 2: sum",     r[0] + r[1], 3.0);
      check("x^2 - 3x + 2: product", r[0] * r[1], 2.0);

      solveQuadEqn(r, 0.0, 2.0, -4.0);
      check("a = 0: one root", r.size(), 1);
      check("a = 0: root", r[0], 2.0);

      checkTrue("complex roots rejected",
                throws([&]() { solveQuadEqn(r, 1.0, 0.0, 1.0); }));
    });

    block("MathUtils: solveCubicEqn", [&]()
    {
      Vec3 roots;

      // (x - 2)^3, a triple root (hydrostatic tensor)

      check("triple root: count",
            (double) solveCubicEqn(roots, 1.0, -6.0, 12.0, -8.0), 3.0);
      check("triple root 0", roots[0], 2.0);
      check("triple root 1", roots[1], 2.0);
      check("triple root 2", roots[2], 2.0);

      solveCubicEqn(roots, 1.0, 0.0, 0.0, 0.0);
      check("zero tensor: root 0", roots[0], 0.0);

      solveCubicEqn(roots, 1.0, -6.0, 11.0, -6.0);
      check("roots 1, 2, 3: sum",     roots[0] + roots[1] + roots[2], 6.0);
      check("roots 1, 2, 3: product", roots[0] * roots[1] * roots[2], 6.0);
    });

    // -------------------------------------------------------------
    //  TensorUtils
    // -------------------------------------------------------------

    using namespace tensorUtils;

    Matrix A(3, 3), B(3, 3);

    A(0, 0) = 1.0; A(0, 1) = 2.0; A(0, 2) = 3.0;
    A(1, 0) = 4.0; A(1, 1) = 5.0; A(1, 2) = 6.0;
    A(2, 0) = 7.0; A(2, 1) = 8.0; A(2, 2) = 10.0;

    B = A.transpose();
    B(0, 0) = -1.0;

    block("TensorUtils: products and identities", [&]()
    {
      check("trace", trace(A), 16.0);

      double ref = 0.0;

      for (idx_t i = 0; i < 3; i++)
      {
        for (idx_t j = 0; j < 3; j++)
        {
          ref += A(i, j) * B(i, j);
        }
      }

      check("doubleDot(A, B) = A_ij B_ij", doubleDot(A, B), ref);

      Matrix ab = otimes(makeVector({1.0, 2.0, 3.0}), makeVector({4.0, 5.0, 6.0}));

      check("otimes(a, b)(1, 2) = a_1 b_2", ab(1, 2), 12.0);

      Quadix C = otimes(A, B);

      check("otimes(A, B)_0121 = A_01 B_21", C(0, 1, 2, 1), A(0, 1) * B(2, 1));
      check("otimesu(A, B)_0121 = A_02 B_11",
            otimesu(A, B)(0, 1, 2, 1), A(0, 2) * B(1, 1));
      check("otimesl(A, B)_0121 = A_01 B_12",
            otimesl(A, B)(0, 1, 2, 1), A(0, 1) * B(1, 2));

      // (a (x) b) : B = a (B : b)

      Matrix CB = doubleDot(C, B);

      check("doubleDot(A (x) B, B) = A (B : B)",
            CB(1, 2), A(1, 2) * doubleDot(B, B));

      Matrix I = getI2(3);

      check("getI2: delta", I(0, 0) + I(1, 1) + I(2, 2) + I(0, 1), 3.0);

      // I4sym : A = sym(A), I4dev : A = dev(sym(A))

      Matrix sA = doubleDot(getSymI4(3), A);
      Matrix dA = doubleDot(getSymI4Dev(3), A);

      check("getSymI4 : A = sym(A), 01", sA(0, 1), 0.5 * (A(0, 1) + A(1, 0)));
      check("getSymI4 : A = sym(A), 00", sA(0, 0), A(0, 0));
      check("getSymI4Dev : A, trace 0", trace(dA), 0.0, 1.0e-12);
      check("getSymI4Dev : A, 00", dA(0, 0), A(0, 0) - trace(A) / 3.0);
      check("getSymI4Dev : A, 12", dA(1, 2), 0.5 * (A(1, 2) + A(2, 1)));

      Matrix M = tensor2voigt(getSymI4(3), 6);

      check("tensor2voigt(I4sym): M(0,0)", M(0, 0), 1.0);
      check("tensor2voigt(I4sym): M(3,3)", M(3, 3), 0.5);
      check("tensor2voigt(I4sym): M(3,4)", M(3, 4), 0.0);
    });

    block("TensorUtils: Voigt conversions", [&]()
    {
      Matrix S(3, 3);

      S(0, 0) = 1.0; S(1, 1) = 2.0; S(2, 2) = 3.0;
      S(0, 1) = S(1, 0) = 0.4;
      S(1, 2) = S(2, 1) = 0.5;
      S(0, 2) = S(2, 0) = 0.6;

      Vector e6 = tensor2voigtStrain(S, 6);
      Vector s6 = tensor2voigtStress(S, 6);

      check("strain: engineering xy", e6[3], 0.8);
      check("strain: engineering yz", e6[4], 1.0);
      check("strain: engineering zx", e6[5], 1.2);
      check("stress: tensor xy",      s6[3], 0.4);
      check("stress: tensor zx",      s6[5], 0.6);

      Matrix Se = voigt2tensorStrain(e6);
      Matrix Ss = voigt2tensorStress(s6);

      check("strain round trip", maxAbs(Matrix(Se - S)), 0.0, 1.0e-14);
      check("stress round trip", maxAbs(Matrix(Ss - S)), 0.0, 1.0e-14);

      // 2D: [xx, yy, zz, xy]

      Vector e4 = makeVector({1.0, 2.0, 3.0, 0.8});
      Matrix T4 = voigt2tensorRankStrain(e4);

      check("2D strain tensor size", T4.size(0), 2);
      check("2D strain tensor xy", T4(0, 1), 0.4);

      Matrix T3 = voigt2tensorStrain(e4);

      check("2D strain to 3x3: zz", T3(2, 2), 3.0);
      check("2D stress keeps zz", tensor2voigtStress(S, 4)[2], 3.0);

      Vector half = engng2tensorial(e6);

      check("engng2tensorial xy", half[3], 0.4);
      check("engng2tensorial xx", half[0], 1.0);

      Vector s4 = fill2Dstress(s6);
      Vector f6 = fill3Dstress(s4);

      check("fill2Dstress size", s4.size(), 4);
      check("fill3Dstress: yz = 0", f6[4], 0.0);
      check("fill3Dstress: xy kept", f6[3], 0.4);
    });

    // -------------------------------------------------------------
    //  TupleUtils
    // -------------------------------------------------------------

    block("TupleUtils: conversions and products", [&]()
    {
      Vector v  = makeVector({1.0, -2.0, 3.0, 0.5, -0.25, 2.0});
      Vector w  = makeVector({0.3, 0.1, -1.0, 2.0, 0.7, -0.4});
      Matrix m6(6, 6);

      for (idx_t i = 0; i < 6; i++)
      {
        for (idx_t j = 0; j < 6; j++)
        {
          m6(i, j) = std::cos(1.0 + i + 2.0 * j);
        }
      }

      Vec6 t = v6_to_t6(v);
      Vector back(6);

      t6_to_v6(back, t);
      check("v6 -> t6 -> v6", maxAbs(Vector(back - v)), 0.0);

      Vector b4(4);

      t6_to_v4(b4, t);
      check("t6 -> v4", b4[3], 0.5);

      Mat6 tt;

      m6_to_tt6(tt, m6);

      Matrix mback(6, 6);

      tt6_to_m6(mback, tt);
      check("m6 -> tt6 -> m6", maxAbs(Matrix(mback - m6)), 0.0);

      Vector mv = matmul(m6, v);
      Vec6   r1 = tmatmul(m6, t);
      Vec6   r2 = tmatmul(tt, t);

      Vector vm = matmul(m6.transpose(), v);
      Vec6   r3 = tmatmul(t, m6);
      Vec6   r4 = tmatmul(t, tt);

      double e1 = 0.0, e2 = 0.0;

      for (idx_t i = 0; i < 6; i++)
      {
        e1 = std::max(e1, std::abs(r1[i] - mv[i]) + std::abs(r2[i] - mv[i]));
        e2 = std::max(e2, std::abs(r3[i] - vm[i]) + std::abs(r4[i] - vm[i]));
      }

      check("tmatmul(mat, t) = mat v",   e1, 0.0, 1.0e-12);
      check("tmatmul(t, mat) = mat^T v", e2, 0.0, 1.0e-12);

      Mat6 o = tmatmul(t, v6_to_t6(w));

      check("tmatmul(t0, t1) = t0 t1^T", o(2, 4), v[2] * w[4]);

      Matrix mm = matmul(m6, m6);
      Mat6   p1 = tmatmul(tt, m6);
      Mat6   p2 = tmatmul(m6, tt);
      Mat6   p3 = tmatmul(tt, tt);

      double e3 = 0.0;

      for (idx_t i = 0; i < 6; i++)
      {
        for (idx_t j = 0; j < 6; j++)
        {
          e3 = std::max(e3, std::abs(p1(i, j) - mm(i, j)) +
                            std::abs(p2(i, j) - mm(i, j)) +
                            std::abs(p3(i, j) - mm(i, j)));
        }
      }

      check("tmatmul of matrices", e3, 0.0, 1.0e-12);
      check("tdot(v, t)", tdot(w, t), jem::dot(w, v));
      check("tdot(t, v)", tdot(t, w), jem::dot(w, v));
    });

    // -------------------------------------------------------------
    //  Invariants
    // -------------------------------------------------------------

    block("Invariants: values", [&]()
    {
      // s = [xx, yy, zz, xy, yz, zx] (tensor shear)

      Vector s = makeVector({3.0, -1.0, 2.0, 0.5, -0.4, 0.7});

      Matrix T = tensorUtils::voigt2tensorStress(s);

      double I2 = 0.5 * (trace(T) * trace(T) - trace(Matrix(matmul(T, T))));
      double I3 = T(0, 0) * (T(1, 1) * T(2, 2) - T(1, 2) * T(2, 1))
                - T(0, 1) * (T(1, 0) * T(2, 2) - T(1, 2) * T(2, 0))
                + T(0, 2) * (T(1, 0) * T(2, 1) - T(1, 1) * T(2, 0));

      Invariants inv(s, false);

      check("I1", inv.getI1(), 4.0);
      check("I2", inv.getI2(), I2);
      check("I3", inv.getI3(), I3);
      check("J2 = I1^2/3 - I2", inv.getJ2(), 16.0 / 3.0 - I2);

      Vec3 p = inv.getPrincipalValues();

      check("principal values: sum",     p[0] + p[1] + p[2], 4.0, 1.0e-9);
      check("principal values: product", p[0] * p[1] * p[2], I3, 1.0e-9);

      // engineering strain input: shear halved

      Vector e = makeVector({3.0, -1.0, 2.0, 1.0, -0.8, 1.4});
      Invariants ie(e, true);

      check("isStrain: I2 as tensor", ie.getI2(), I2);

      // 2D input (zz kept)

      Invariants i2(makeVector({1.0, 2.0, 3.0, 0.0}), false);
      Vec3 p2 = i2.getPrincipalValues();

      check("2D diagonal: I3", i2.getI3(), 6.0);
      check("2D diagonal: largest principal",
            std::max(p2[0], std::max(p2[1], p2[2])), 3.0, 1.0e-9);
    });

    block("Invariants: gradients (FD)", [&]()
    {
      Vector s = makeVector({3.0, -1.0, 2.0, 0.5, -0.4, 0.7});

      // The Voigt gradients are with respect to the 6 independent
      // components; the shear entries are derivatives at s_ij = s_ji.

      check("dI1/ds", invariantGradError(s,
              [](Invariants& i) { return i.getI1(); },
              [](Invariants& i) { return i.getGradI1(); }), 0.0, 1.0e-6);
      check("dI2/ds", invariantGradError(s,
              [](Invariants& i) { return i.getI2(); },
              [](Invariants& i) { return i.getGradI2(); }), 0.0, 1.0e-6);
      check("dI3/ds", invariantGradError(s,
              [](Invariants& i) { return i.getI3(); },
              [](Invariants& i) { return i.getGradI3(); }), 0.0, 1.0e-6);
      check("dJ2/ds", invariantGradError(s,
              [](Invariants& i) { return i.getJ2(); },
              [](Invariants& i) { return i.getGradJ2(); }), 0.0, 1.0e-6);
    });

    // -------------------------------------------------------------
    //  ShapeUtils: small strain matrices
    // -------------------------------------------------------------

    const Matrix gTri = triGrads();
    const Matrix gTet = tetGrads();

    block("ShapeUtils: B and N matrices", [&]()
    {
      Matrix b(4, 6);

      getShapeGradsFunc(2)(b, gTri);

      // eps = B u for u_x = 0.1 x + 0.3 y, u_y = 0.2 y - 0.05 x

      Vector u(6);

      u[0] = 0.0;  u[1] = 0.0;        // node (0,0)
      u[2] = 0.1;  u[3] = -0.05;      // node (1,0)
      u[4] = 0.3;  u[5] = 0.2;        // node (0,1)

      Vector eps = matmul(b, u);

      check("2D B: eps_xx", eps[0], 0.1);
      check("2D B: eps_yy", eps[1], 0.2);
      check("2D B: eps_zz", eps[2], 0.0);
      check("2D B: gamma_xy", eps[3], 0.25);

      Matrix b3(6, 12);

      getShapeGradsFunc(3)(b3, gTet);

      Vector u3(12);

      u3 = 0.0;
      u3[3 * 1 + 0] = 0.01;          // u_x = 0.01 x
      u3[3 * 3 + 1] = 0.02;          // u_y = 0.02 z

      Vector e3 = matmul(b3, u3);

      check("3D B: eps_xx", e3[0], 0.01);
      check("3D B: gamma_yz", e3[4], 0.02);
      check("3D B: others", std::abs(e3[1]) + std::abs(e3[2]) +
                            std::abs(e3[3]) + std::abs(e3[5]), 0.0);

      Matrix g1(1, 2);

      g1(0, 0) = -0.5; g1(0, 1) = 0.5;

      Matrix b1(1, 2);

      getShapeGradsFunc(1)(b1, g1);
      check("1D B", b1(0, 1), 0.5);

      Matrix N(2, 6);

      getShapeFunc(2)(N, makeVector({0.2, 0.3, 0.5}));

      Vector un = matmul(N, u);

      check("2D N: u_x", un[0], 0.3 * 0.1 + 0.5 * 0.3);
      check("2D N: u_y", un[1], 0.3 * -0.05 + 0.5 * 0.2);
      check("2D N: N(1,0)", N(1, 0), 0.0);
    });

    // -------------------------------------------------------------
    //  ShapeUtils: finite strain kinematics
    // -------------------------------------------------------------

    block("ShapeUtils: simple shear u_x = 0.3 Y, F and Green-Lagrange E", [&]()
    {
      const double gam = 0.3;

      Vector u(6);
      Matrix F(2, 2);
      Vector E(4);

      u    = 0.0;
      u[4] = gam;   // node (0,1): u_x = gam

      getDeformationGradient(F, u, gTri);
      getGreenLagrangeStrain(E, F);

      check("F_xx", F(0, 0), 1.0);
      check("F_xy", F(0, 1), gam);
      check("F_yx", F(1, 0), 0.0);
      check("F_yy", F(1, 1), 1.0);
      check("E_xx", E[0], 0.0);
      check("E_yy", E[1], 0.5 * gam * gam);
      check("E_zz", E[2], 0.0);
      check("2 E_xy", E[3], gam);

      Matrix Et(2, 2);

      getGreenLagrangeStrain(Et, F);
      check("tensor E_xy", Et(0, 1), 0.5 * gam);
    });

    block("ShapeUtils: rigid rotation gives E = 0", [&]()
    {
      const double th = 0.7;

      // node positions after a rotation by th: u = (R - I) X

      Vector u(6);
      Matrix X(2, 3);

      X(0, 0) = 0.0; X(1, 0) = 0.0;
      X(0, 1) = 1.0; X(1, 1) = 0.0;
      X(0, 2) = 0.0; X(1, 2) = 1.0;

      for (idx_t a = 0; a < 3; a++)
      {
        u[2 * a]     = std::cos(th) * X(0, a) - std::sin(th) * X(1, a) - X(0, a);
        u[2 * a + 1] = std::sin(th) * X(0, a) + std::cos(th) * X(1, a) - X(1, a);
      }

      check("|E|", maxAbs(glStrain(u, gTri)), 0.0, 1.0e-14);
    });

    block("ShapeUtils: B_L = dE/du (FD)", [&]()
    {
      check("2D, relative error", bmatLinError(someDisp(6, 0.1), gTri), 0.0, 1.0e-6);
      check("3D, relative error", bmatLinError(someDisp(12, 0.1), gTet), 0.0, 1.0e-6);
    });

    block("ShapeUtils: geometric stiffness = d(B_L^T S)/du at constant S (FD)", [&]()
    {
      check("2D, relative error",
            geomStiffError(someDisp(6, 0.1), gTri,
                           makeVector({3.0, -1.0, 2.0, 0.7})), 0.0, 1.0e-6);
      check("3D, relative error",
            geomStiffError(someDisp(12, 0.1), gTet,
                           makeVector({3.0, -1.0, 2.0, 0.7, 0.4, -0.2})),
            0.0, 1.0e-6);
    });

    block("ShapeUtils: first Piola and Cauchy stress", [&]()
    {
      Matrix F(3, 3), S(3, 3), P(3, 3);
      Vector sv = makeVector({10.0, 20.0, 30.0, 5.0, -2.0, 3.0});

      F = 0.0;
      F(0, 0) = 1.2; F(1, 1) = 0.9; F(2, 2) = 1.1;
      F(0, 1) = 0.1; F(1, 2) = -0.2;

      S = tensorUtils::voigt2tensorStress(sv);

      getFirstPiolaStress(P, F, S);

      Matrix FS = matmul(F, S);

      check("P = F S (tensor)", maxAbs(Matrix(P - FS)), 0.0, 1.0e-12);

      getFirstPiolaStress(P, F, sv);
      check("P = F S (Voigt)", maxAbs(Matrix(P - FS)), 0.0, 1.0e-12);

      // sigma = F S F^T / J

      const double J = F(0, 0) * (F(1, 1) * F(2, 2) - F(1, 2) * F(2, 1))
                     - F(0, 1) * (F(1, 0) * F(2, 2) - F(1, 2) * F(2, 0))
                     + F(0, 2) * (F(1, 0) * F(2, 1) - F(1, 1) * F(2, 0));

      Matrix sig = matmul(FS, F.transpose());

      sig /= J;

      Vector c(6);

      getCauchyStress(c, F, S);

      check("Cauchy xx", c[0], sig(0, 0));
      check("Cauchy yz", c[4], sig(1, 2));

      getCauchyStress(c, F, sv);
      check("Cauchy xy (Voigt input)", c[3], sig(0, 1));
    });

    // -------------------------------------------------------------
    //  ShapeUtils: axisymmetric helpers
    // -------------------------------------------------------------

    block("ShapeUtils: axisymmetric weights, hoop row, hoop stretch", [&]()
    {
      // two-node "element" at y = 1 and y = 3, one point at the middle

      Matrix coords(2, 2), sfuncs(2, 1);
      Vector w(1), r;

      coords       = 0.0;
      coords(1, 0) = 1.0;
      coords(1, 1) = 3.0;
      sfuncs       = 0.5;
      w            = 0.25;

      getIntegrationRadii(r, coords, sfuncs);
      check("integration radius", r[0], 2.0);

      getAxiWeights(r, w, coords, sfuncs);

      check("radius", r[0], 2.0);
      check("ring weight 2 pi r w", w[0], 2.0 * PI * 2.0 * 0.25);

      checkTrue("r <= 0 rejected", throws([&]()
      {
        coords(1, 0) = -3.0;
        w            = 1.0;
        getAxiWeights(r, w, coords, sfuncs);
      }));

      // small strain hoop strain of u_r = c r is c

      Vector n(2), u(4), eps(4);
      Matrix b(4, 4);

      n    = 0.5;
      u    = 0.0;
      u[1] = 1.0e-3 * 1.0;   // node at r = 1 (u_r = u_y)
      u[3] = 1.0e-3 * 3.0;   // node at r = 3
      b    = 0.0;

      setHoopRow(b, n, 1.0 / 2.0);
      eps = matmul(b, u);

      check("eps_tt = u_r / r", eps[2], 1.0e-3);
      check("hoop stretch", getHoopStretch(u, n, 2.0), 1.0 + 1.0e-3);

      // hoop geometric stiffness: k(2a+1, 2b+1) = w S_tt n_a n_b / R^2

      Matrix k(4, 4);

      k = 0.0;
      addAxiGeomNonlinElemMat(k, 8.0, n, 2.0, 0.5);

      check("hoop geometric stiffness", k(1, 3), 0.5 * 8.0 * 0.25 / 4.0);
      check("hoop geometric stiffness, axial dofs", k(0, 0) + k(0, 1), 0.0);
    });

    block("ShapeUtils: axisymmetric Cauchy stress with hoop stretch", [&]()
    {
      Matrix F2(2, 2), F3(3, 3);
      Vector S4 = makeVector({10.0, 20.0, 30.0, 5.0});
      Vector S6 = makeVector({10.0, 20.0, 30.0, 5.0, 0.0, 0.0});
      Vector s4(4), s6(6);

      F2 = 0.0; F2(0, 0) = 1.2; F2(1, 1) = 0.9; F2(0, 1) = 0.1;
      F3 = 0.0; F3(0, 0) = 1.2; F3(1, 1) = 0.9; F3(0, 1) = 0.1; F3(2, 2) = 1.3;

      getCauchyStress(s4, F2, S4, 1.3);
      getCauchyStress(s6, F3, S6);

      check("sigma_xx", s4[0], s6[0]);
      check("sigma_yy", s4[1], s6[1]);
      check("sigma_tt", s4[2], s6[2]);
      check("sigma_xy", s4[3], s6[3]);
    });

    // -------------------------------------------------------------
    //  TableUtils
    // -------------------------------------------------------------

    block("TableUtils: matrixFromTable", [&]()
    {
      jive::fem::XNodeSet nodes = jive::fem::newXNodeSet();

      for (idx_t i = 0; i < 3; i++)
      {
        nodes.addNode(makeVector({(double) i, 0.0}));
      }

      Ref<jive::util::DenseTable> t =
        jem::newInstance<jive::util::DenseTable>("t", nodes.getData());

      const idx_t ja = t->addColumn("a");
      const idx_t jb = t->addColumn("b");

      for (idx_t i = 0; i < 3; i++)
      {
        t->setValue(i, ja, 1.5 * (double) i);
      }

      t->setValue(2, jb, 7.6);

      StringVector cols(2);

      cols[0] = "b";
      cols[1] = "a";

      Matrix m;

      matrixFromTable(m, *t, cols);

      check("matrix: size", m.size(0) * 10 + m.size(1), 32.0);
      check("matrix: column order", m(2, 1), 3.0);
      check("matrix: unset entries are 0", m(0, 0), 0.0);
      check("matrix: b", m(2, 0), 7.6);

      // The other versions need every entry set

      t->setValue(0, jb, 0.2);
      t->setValue(1, jb, 1.4);

      Vector v;

      matrixFromTable(v, *t, "a");
      check("vector", v[1], 1.5);

      jive::IntMatrix im;

      matrixFromTable(im, *t, "a b");
      check("int matrix: rounded", im(2, 1), 8.0);
      check("int matrix: rounded down", im(1, 1), 1.0);
      check("int matrix: first column", im(1, 0), 2.0);

      jive::IntVector iv;

      matrixFromTable(iv, *t, "b");
      check("int vector: truncated", iv[2], 7.0);
    });

    // -------------------------------------------------------------
    //  XNames
    // -------------------------------------------------------------

    block("XNames", [&]()
    {
      checkTrue("XActions::CHECK_COMMIT differs from jive's",
                String(XActions::CHECK_COMMIT) !=
                String(jive::model::Actions::CHECK_COMMIT));
      checkTrue("XProps::ACCEPTED = var.accepted",
                String(XProps::ACCEPTED) == "var.accepted");
      checkTrue("XProps::STEP_SIZE", String(XProps::STEP_SIZE) == "stepSize");
    });
  });
}
