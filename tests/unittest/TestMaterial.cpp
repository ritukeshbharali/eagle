/** @file TestMaterial.cpp
 *  @brief Unit tests for the materials (Hooke, TDepHooke, BISO, MISO,
 *  BKIN, MKIN, NeoHooke, Damage, the phase-field materials) and math
 *  utilities.
 *
 *  Build and run:
 *    jive30
 *    cd tests/unittest
 *    make opt
 *    ./testmaterial-opt
 *
 *  The program exits with a non-zero status if any check fails.
 */

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <string>

#include <jem/base/Error.h>
#include <jem/base/Exception.h>
#include <jem/base/System.h>
#include <jem/base/Tuple.h>
#include <jem/numeric/algebra/matmul.h>
#include <jem/util/Properties.h>
#include <jive/Array.h>

#include "materials/commercial/elasticity/TDepHookeMaterial.h"
#include "materials/commercial/plasticity/IsoHardeningMaterial.h"
#include "materials/research/damage/DamageMaterial.h"
#include "materials/research/Material.h"
#include "materials/research/phasefield/PhaseFractureMaterial.h"
#include "util/Constants.h"
#include "util/MathUtils.h"
#include "util/ShapeUtils.h"
#include "util/TensorUtils.h"

using namespace jem;
using jem::util::Properties;
using jem::numeric::matmul;
using jive::Matrix;
using jive::Vector;

static int failures = 0;

//-----------------------------------------------------------------------
//   check
//-----------------------------------------------------------------------

static void check

  (const char* what, double value, double expected, double tol = 1.0e-9)

{
  const bool ok = std::abs(value - expected) <= tol * (1.0 + std::abs(expected));

  System::out() << (ok ? "  [ OK ] " : "  [FAIL] ") << what
                << " = " << value << " (expected " << expected << ")\n";

  if (! ok)
  {
    failures++;
  }
}

//-----------------------------------------------------------------------
//   makeHooke
//-----------------------------------------------------------------------

static Ref<Material> makeHooke

  (idx_t rank, double young, double poisson, const char* state)

{
  Properties globdat;
  Properties props;
  Properties conf;

  Properties matProps = props.makeProps("mat");

  matProps.set("type",    "Hooke");
  matProps.set("young",   young);
  matProps.set("poisson", poisson);

  if (state)
  {
    matProps.set("state", state);
  }

  Ref<Material> mat = newMaterial(rank, "mat", conf, props, globdat);

  mat->configure(matProps, globdat);

  return mat;
}

//-----------------------------------------------------------------------
//   makeTDepHooke
//-----------------------------------------------------------------------

// Creates a TDepHooke material from a block filled in by the caller
// (the type is set here).

static Ref<Material> makeTDepHooke

  (idx_t rank, const Properties& matProps)

{
  Properties globdat;
  Properties props;
  Properties conf;

  props.set("mat", matProps);
  matProps.set("type", "TDepHooke");

  Ref<Material> mat = newMaterial(rank, "mat", conf, props, globdat);

  mat->configure(matProps, globdat);

  return mat;
}

//-----------------------------------------------------------------------
//   tdepUpdate
//-----------------------------------------------------------------------

// Stress for the strain `strain' at temperature T (temp0 = temp = T).

static Vector tdepUpdate

  (const Ref<Material>& mat, const Vector& strain, double T,
   Matrix* stiffOut = nullptr)

{
  const idx_t n = strain.size();

  Vector stress(n);
  Matrix stiff(n, n);
  Vector strain0(n);

  strain0 = 0.0;

  mat->update(stress, stiff, strain0, strain, 0.0, 1.0, T, T, 0);

  if (stiffOut)
  {
    stiffOut->ref(stiff);
  }

  return stress;
}

//-----------------------------------------------------------------------
//   maxDiff
//-----------------------------------------------------------------------

static double maxDiff

  (const Matrix& a, const Matrix& b)

{
  double d = 0.0;

  for (idx_t i = 0; i < a.size(0); i++)
  {
    for (idx_t j = 0; j < a.size(1); j++)
    {
      d = std::max(d, std::abs(a(i, j) - b(i, j)));
    }
  }

  return d;
}

//-----------------------------------------------------------------------
//   makePlastic
//-----------------------------------------------------------------------

// Creates and configures a plasticity material of the given type with
// one material point.

static Ref<Material> makePlastic

  (idx_t rank, const char* type, const Properties& matProps)

{
  Properties globdat;
  Properties props;
  Properties conf;

  props.set("mat", matProps);
  matProps.set("type", type);

  Ref<Material> mat = newMaterial(rank, "mat", conf, props, globdat);

  mat->allocPoints(1);
  mat->configure(matProps, globdat);

  return mat;
}

//-----------------------------------------------------------------------
//   Uniaxial
//-----------------------------------------------------------------------

// Drives one material point in uniaxial stress: 3D with eps_yy and
// eps_zz solved from sigma_yy = sigma_zz = 0 (Newton with the material
// tangent), or 1D. Every step is committed.

struct Uniaxial
{
  Ref<Material> mat;
  idx_t         n;
  Vector        eps0;
  double        temp0;
  int           maxIter;

  Uniaxial (const Ref<Material>& m, double T0 = 20.0) :
    mat(m), n(m->strainCount()), eps0(m->strainCount()), temp0(T0),
    maxIter(0)
  {
    eps0 = 0.0;
  }

  // Go to axial strain ex at temperature T in nsub equal sub-steps;
  // returns sigma_xx.

  double go (double ex, double T, int nsub = 10)
  {
    const double exStart = eps0[0];
    const double tStart  = temp0;
    double       sxx     = 0.0;

    for (int k = 1; k <= nsub; k++)
    {
      const double a = (double) k / nsub;

      sxx = step(exStart + a * (ex - exStart),
                 tStart  + a * (T  - tStart));
    }

    return sxx;
  }

  double step (double ex, double T)
  {
    Vector eps(eps0.clone());
    Vector sig(n);
    Matrix d(n, n);

    eps[0] = ex;

    for (int it = 0; it < 50; it++)
    {
      mat->update(sig, d, eps0, eps, 0.0, 1.0, temp0, T, 0);

      maxIter = std::max(maxIter, it);

      if (n == 1 ||
          (std::abs(sig[1]) < 1.0e-10 && std::abs(sig[2]) < 1.0e-10))
      {
        break;
      }

      // 2 x 2 Newton update of eps_yy, eps_zz

      const double a11 = d(1, 1), a12 = d(1, 2);
      const double a21 = d(2, 1), a22 = d(2, 2);
      const double det = a11 * a22 - a12 * a21;

      eps[1] -= ( a22 * sig[1] - a12 * sig[2]) / det;
      eps[2] -= (-a21 * sig[1] + a11 * sig[2]) / det;
    }

    mat->commit();

    eps0  = eps;
    temp0 = T;

    return sig[0];
  }
};

//-----------------------------------------------------------------------
//   plasticTangentFD
//-----------------------------------------------------------------------

// Central-difference check of the tangent at strain `eps', starting
// from the committed state (strain eps0). Returns the largest error
// relative to the largest tangent entry.

static double plasticTangentFD

  (const Ref<Material>& mat, const Vector& eps0, const Vector& eps,
   double T0, double T)

{
  const idx_t  n = eps.size();
  const double h = 1.0e-8;

  Vector s(n), sp(n), sm(n);
  Matrix d(n, n), dd(n, n);

  mat->update(s, d, eps0, eps, 0.0, 1.0, T0, T, 0);

  Matrix d0(d.clone());
  double err = 0.0, big = 0.0;

  for (idx_t j = 0; j < n; j++)
  {
    Vector ep(eps.clone()), em(eps.clone());

    ep[j] += h;
    em[j] -= h;

    mat->update(sp, dd, eps0, ep, 0.0, 1.0, T0, T, 0);
    mat->update(sm, dd, eps0, em, 0.0, 1.0, T0, T, 0);

    for (idx_t i = 0; i < n; i++)
    {
      err = std::max(err, std::abs((sp[i] - sm[i]) / (2.0 * h) - d0(i, j)));
      big = std::max(big, std::abs(d0(i, j)));
    }
  }

  return err / big;
}

//-----------------------------------------------------------------------
//   makeNeoHooke
//-----------------------------------------------------------------------

static Ref<Material> makeNeoHooke

  (idx_t rank, double lambda, double mu, const char* state = nullptr)

{
  Properties globdat;
  Properties props;
  Properties conf;

  Properties matProps = props.makeProps("mat");

  matProps.set("type",   "NeoHooke");
  matProps.set("lambda", lambda);
  matProps.set("mu",     mu);

  if (state)
  {
    matProps.set("state", state);
  }

  Ref<Material> mat = newMaterial(rank, "mat", conf, props, globdat);

  mat->configure(matProps, globdat);

  return mat;
}

//-----------------------------------------------------------------------
//   evaluate
//-----------------------------------------------------------------------

static void evaluate

  (Vector& stress, Matrix& stiff, const Ref<Material>& mat,
   const Vector& strain)

{
  Vector strain0(strain.size());

  strain0 = 0.0;

  mat->update(stress, stiff, strain0, strain, 0.0, 1.0, 0.0, 0.0, 0);
}

//-----------------------------------------------------------------------
//   rejects
//-----------------------------------------------------------------------

// Returns true if creating + configuring the material throws.

static bool rejects

  (idx_t rank, const char* type, const char* state)

{
  Properties globdat;
  Properties props;
  Properties conf;

  Properties matProps = props.makeProps("mat");

  // Valid elastic constants, so that only the type and the state
  // decide whether the material is rejected

  matProps.set("type",    type);
  matProps.set("young",   1000.0);
  matProps.set("poisson", 0.25);
  matProps.set("lambda",  400.0);
  matProps.set("mu",      400.0);

  if (state)
  {
    matProps.set("state", state);
  }

  try
  {
    Ref<Material> mat = newMaterial(rank, "mat", conf, props, globdat);
    mat->configure(matProps, globdat);
  }
  catch (const jem::Exception&)
  {
    return true;
  }

  return false;
}

//-----------------------------------------------------------------------
//   checkTangentFD
//-----------------------------------------------------------------------

// Compares the tangent with central differences of the stress.
// Returns the largest error relative to the largest tangent entry.

static double checkTangentFD

  (const Ref<Material>& mat, const Vector& strain, const double h = 1.0e-6)

{
  const idx_t n = strain.size();

  Vector stress(n), sp(n), sm(n);
  Matrix stiff(n, n), dummy(n, n);
  Vector e(n);

  evaluate(stress, stiff, mat, strain);

  double maxErr = 0.0;
  double maxVal = 0.0;

  for (idx_t j = 0; j < n; j++)
  {
    e = strain; e[j] += h;
    evaluate(sp, dummy, mat, e);

    e = strain; e[j] -= h;
    evaluate(sm, dummy, mat, e);

    for (idx_t i = 0; i < n; i++)
    {
      const double fd = (sp[i] - sm[i]) / (2.0 * h);

      maxErr = std::max(maxErr, std::abs(fd - stiff(i, j)));
      maxVal = std::max(maxVal, std::abs(stiff(i, j)));
    }
  }

  return maxErr / maxVal;
}

//-----------------------------------------------------------------------
//   makeDamage
//-----------------------------------------------------------------------

// Damage material with young = 30000, poisson = 0.2, kappaI = 1e-4 and
// one material point. All softening parameters are set; each law only
// reads the ones it needs.

static Ref<DamageMaterial> makeDamage

  (idx_t rank, const char* state, const char* eqv, const char* softening)

{
  Properties globdat;
  Properties props;
  Properties conf;

  Properties matProps = props.makeProps("mat");

  matProps.set("type",      "Damage");
  matProps.set("young",     30000.0);
  matProps.set("poisson",   0.2);
  matProps.set("kappaI",    1.0e-4);
  matProps.set("kappaC",    1.0e-3);
  matProps.set("kappaP",    3.0e-4);
  matProps.set("alpha",     0.9);
  matProps.set("beta",      2000.0);

  // power uses alpha and beta as exponents

  if (String(softening) == "power")
  {
    matProps.set("alpha", 2.0);
    matProps.set("beta",  1.0);
  }
  matProps.set("b",         5000.0);
  matProps.set("s",         1.5);
  matProps.set("eta",       10.0);
  matProps.set("eqvStrain", eqv);
  matProps.set("softening", softening);

  if (state)
  {
    matProps.set("state", state);
  }

  Ref<Material> mat = newMaterial(rank, "mat", conf, props, globdat);

  mat->configure(matProps, globdat);
  mat->allocPoints(1);

  return dynamicCast<DamageMaterial>(mat);
}

//-----------------------------------------------------------------------
//   checkEqvFD
//-----------------------------------------------------------------------

// Compares d eps_eq / d eps with central differences. Returns the
// largest error relative to the largest derivative.

static double checkEqvFD

  (const Ref<DamageMaterial>& mat, const Vector& strain)

{
  const idx_t  n = strain.size();
  const double h = 1.0e-9;

  Vector d = mat->getdEpsBardEps(strain);
  Vector e(n);

  double maxErr = 0.0;
  double maxVal = 0.0;

  for (idx_t j = 0; j < n; j++)
  {
    e = strain; e[j] += h;
    const double ep = mat->getEquiStrain(e);

    e = strain; e[j] -= h;
    const double em = mat->getEquiStrain(e);

    maxErr = std::max(maxErr, std::abs((ep - em) / (2.0 * h) - d[j]));
    maxVal = std::max(maxVal, std::abs(d[j]));
  }

  return maxErr / maxVal;
}

//-----------------------------------------------------------------------
//   makePhase
//-----------------------------------------------------------------------

// Phase-field material. young/poisson are used by the small strain
// types, lambda/mu by NeoHookePhase, c1/c2/kappa by MooneyRivlinPhase.

static Ref<PhaseFractureMaterial> makePhase

  (idx_t rank, const char* type, const char* state = nullptr,
   double c2 = 150.0)

{
  Properties globdat;
  Properties props;
  Properties conf;

  Properties matProps = props.makeProps("mat");

  matProps.set("type",    type);
  matProps.set("young",   1000.0);
  matProps.set("poisson", 0.25);
  matProps.set("lambda",  400.0);
  matProps.set("mu",      400.0);
  matProps.set("c1",      100.0);
  matProps.set("c2",      c2);
  matProps.set("kappa",   2000.0);

  if (state)
  {
    matProps.set("state", state);
  }

  Ref<Material> mat = newMaterial(rank, "mat", conf, props, globdat);

  mat->configure(matProps, globdat);

  return dynamicCast<PhaseFractureMaterial>(mat);
}

//-----------------------------------------------------------------------
//   checkSplitFD
//-----------------------------------------------------------------------

// Central difference checks of the split update:
//   err[0]: dPsi+/deps   vs stressP
//   err[1]: dstressP/deps vs stiffP
//   err[2]: dstressN/deps vs stiffN
// err[0] is relative to the largest entry of stressP, err[1] and err[2]
// to the largest entry of stiffP and stiffN.

static void checkSplitFD

  (double err[3], const Ref<PhaseFractureMaterial>& mat,
   const Vector& strain, const double h)

{
  const idx_t n = strain.size();

  Vector sP(n), sN(n), pP(n), pN(n), mP(n), mN(n), e(n);
  Matrix dP(n, n), dN(n, n), dummy1(n, n), dummy2(n, n);

  mat->updateSplit(sP, sN, dP, dN, strain, 0);

  double maxErr[3] = { 0.0, 0.0, 0.0 };
  double maxVal[3] = { 1.0e-30, 1.0e-30, 1.0e-30 };

  for (idx_t j = 0; j < n; j++)
  {
    e = strain; e[j] += h;
    const double psiP = mat->updateSplit(pP, pN, dummy1, dummy2, e, 0);

    e = strain; e[j] -= h;
    const double psiM = mat->updateSplit(mP, mN, dummy1, dummy2, e, 0);

    const double fd = (psiP - psiM) / (2.0 * h);

    maxErr[0] = std::max(maxErr[0], std::abs(fd - sP[j]));
    maxVal[0] = std::max(maxVal[0], std::abs(sP[j]));

    for (idx_t i = 0; i < n; i++)
    {
      const double fdP = (pP[i] - mP[i]) / (2.0 * h);
      const double fdN = (pN[i] - mN[i]) / (2.0 * h);

      maxErr[1] = std::max(maxErr[1], std::abs(fdP - dP(i, j)));
      maxVal[1] = std::max(maxVal[1], std::abs(dP(i, j)));
      maxErr[2] = std::max(maxErr[2], std::abs(fdN - dN(i, j)));
      maxVal[2] = std::max(maxVal[2], std::abs(dN(i, j)));
    }
  }

  // The tangent errors are relative to the larger of the two tangents
  // (one of them vanishes in pure tension or compression)

  const double dMax = std::max(maxVal[1], maxVal[2]);

  err[0] = maxErr[0] / maxVal[0];
  err[1] = maxErr[1] / dMax;
  err[2] = maxErr[2] / dMax;
}

//-----------------------------------------------------------------------
//   makeVector
//-----------------------------------------------------------------------

static Vector makeVector

  (std::initializer_list<double> values)

{
  Vector v((idx_t) values.size());
  idx_t  i = 0;

  for (double x : values)
  {
    v[i++] = x;
  }

  return v;
}

//-----------------------------------------------------------------------
//   uniaxial
//-----------------------------------------------------------------------

// Apply eps_xx = 1e-3 and return the stress vector.

static Vector uniaxial

  (const Ref<Material>& mat, idx_t strCount)

{
  Vector stress(strCount);
  Matrix stiff(strCount, strCount);
  Vector strain0(strCount);
  Vector strain(strCount);

  strain0   = 0.0;
  strain    = 0.0;
  strain[0] = 1.0e-3;

  mat->update(stress, stiff, strain0, strain, 0.0, 1.0, 0.0, 0.0, 0);

  return stress;
}

//-----------------------------------------------------------------------
//   tlElement
//-----------------------------------------------------------------------

// Total Lagrangian element response with one integration point of
// weight 1, using the same ShapeUtils routines and steps as
// TotalLagrangianContinuumModel::getMatrix_:
//   f = B_L^T S,   K = B_L^T D B_L + K_geo

static void tlElement

  (Vector& force, Matrix& K, const Ref<Material>& mat,
   const Vector& disp, const Matrix& g,
   const Vector* axiN = nullptr, double axiR = 0.0)

{
  const idx_t rank = g.size(0);
  const idx_t n    = disp.size();
  const idx_t sc   = (rank == 2) ? 4 : 6;

  Matrix f(rank, rank);
  Vector strain(sc), stress(sc);
  Matrix D(sc, sc), b(sc, n);

  getDeformationGradient(f, disp, g);
  getGreenLagrangeStrain(strain, f);
  getBMatrixLinFunc(rank)(b, f, g);

  // Axisymmetric terms, as in TotalLagrangianContinuumModel

  double ftt = 1.0;

  if (axiN)
  {
    ftt       = getHoopStretch(disp, *axiN, axiR);
    strain[2] = 0.5 * (ftt * ftt - 1.0);

    setHoopRow(b, *axiN, ftt / axiR);
  }

  evaluate(stress, D, mat, strain);

  force = matmul(b.transpose(), stress);
  K     = matmul(b.transpose(), matmul(D, b));

  addGeomNonlinElemMat(K, stress, g, 1.0);

  if (axiN)
  {
    addAxiGeomNonlinElemMat(K, stress[2], *axiN, axiR, 1.0);
  }
}

//-----------------------------------------------------------------------
//   checkElementFD
//-----------------------------------------------------------------------

// Relative error between K and central differences of the force.

static double checkElementFD

  (const Ref<Material>& mat, const Vector& disp, const Matrix& g,
   const Vector* axiN = nullptr, double axiR = 0.0)

{
  const idx_t  n = disp.size();
  const double h = 1.0e-7;

  Vector force(n), fp(n), fm(n), u(n);
  Matrix K(n, n), dummy(n, n);

  tlElement(force, K, mat, disp, g, axiN, axiR);

  double maxErr = 0.0;
  double maxVal = 0.0;

  for (idx_t j = 0; j < n; j++)
  {
    u = disp; u[j] += h;
    tlElement(fp, dummy, mat, u, g, axiN, axiR);

    u = disp; u[j] -= h;
    tlElement(fm, dummy, mat, u, g, axiN, axiR);

    for (idx_t i = 0; i < n; i++)
    {
      const double fd = (fp[i] - fm[i]) / (2.0 * h);

      maxErr = std::max(maxErr, std::abs(fd - K(i, j)));
      maxVal = std::max(maxVal, std::abs(K(i, j)));
    }
  }

  return maxErr / maxVal;
}

//-----------------------------------------------------------------------
//   main
//-----------------------------------------------------------------------

int main()
{
  const double E   = 1000.0;
  const double nu  = 0.25;
  const double eps = 1.0e-3;

  try
  {
    System::out() << "HookeMaterial, 3D\n";
    {
      Vector s = uniaxial(makeHooke(3, E, nu, nullptr), 6);
      const double a = E / ((1.0 + nu) * (1.0 - 2.0 * nu));

      check("sigma_xx", s[0], a * (1.0 - nu) * eps);
      check("sigma_yy", s[1], a * nu * eps);
      check("sigma_zz", s[2], a * nu * eps);
    }

    System::out() << "HookeMaterial, plane strain\n";
    {
      Vector s = uniaxial(makeHooke(2, E, nu, "PLANE_STRAIN"), 4);
      const double a = E / ((1.0 + nu) * (1.0 - 2.0 * nu));

      check("sigma_xx", s[0], a * (1.0 - nu) * eps);
      check("sigma_yy", s[1], a * nu * eps);
      check("sigma_zz", s[2], a * nu * eps);
    }

    System::out() << "HookeMaterial, plane stress\n";
    {
      Vector s = uniaxial(makeHooke(2, E, nu, "PLANE_STRESS"), 4);
      const double a = E / (1.0 - nu * nu);

      check("sigma_xx", s[0], a * eps);
      check("sigma_yy", s[1], a * nu * eps);
      check("sigma_zz", s[2], 0.0);
    }

    System::out() << "HookeMaterial, 1D\n";
    {
      Vector s = uniaxial(makeHooke(1, E, 0.0, nullptr), 1);

      check("sigma_xx", s[0], E * eps);
    }

    // ---------------------------------------------------------------
    //  TDepHookeMaterial
    // ---------------------------------------------------------------

    System::out() << "TDepHookeMaterial: constant tables equal Hooke\n";
    {
      const char* states[] = { "PLANE_STRAIN", "PLANE_STRESS",
                               "AXISYMMETRIC"
                             };

      for (idx_t rank = 1; rank <= 3; rank++)
      {
        for (int k = 0; k < (rank == 2 ? 3 : 1); k++)
        {
          const char*  state = rank == 2 ? states[k] : nullptr;
          const double myNu  = rank == 1 ? 0.0 : nu;
          const idx_t  n     = STRAIN_COUNTS[rank];

          Properties p;

          p.set("young",   E);
          p.set("poisson", myNu);

          if (state)
          {
            p.set("state", state);
          }

          Ref<Material> tm = makeTDepHooke(rank, p);
          Ref<Material> hm = makeHooke(rank, E, myNu, state);

          Vector strain(n);
          Matrix dT, dH;

          for (idx_t i = 0; i < n; i++)
          {
            strain[i] = 1.0e-3 * (i + 1);
          }

          Vector sT = tdepUpdate(tm, strain, 300.0, &dT);
          Vector sH = tdepUpdate(hm, strain, 0.0,   &dH);

          std::string what = "rank " + std::to_string(rank) + " " +
                             (state ? state : "") + " |D - D_Hooke|";

          check(what.c_str(), maxDiff(dT, dH), 0.0, 1.0e-12);
        }
      }
    }

    // Table: E = 1000, 800, 500 and nu = 0.25, 0.3, 0.3 at T = 0, 100, 200

    Properties tab;

    tab.set("temps",   makeVector({ 0.0, 100.0, 200.0 }));
    tab.set("young",   makeVector({ 1000.0, 800.0, 500.0 }));
    tab.set("poisson", makeVector({ 0.25, 0.3, 0.3 }));

    auto sxx3D = [&](double e, double v)
    {
      return e * (1.0 - v) / ((1.0 + v) * (1.0 - 2.0 * v)) * eps;
    };

    System::out() << "TDepHookeMaterial: interpolation in T, 3D\n";
    {
      Ref<Material> m = makeTDepHooke(3, tab.clone());
      Vector strain(6);

      strain    = 0.0;
      strain[0] = eps;

      check("sigma_xx at T = 150",  tdepUpdate(m, strain, 150.0)[0],
            sxx3D(650.0, 0.3));
      check("sigma_xx at T = 50",   tdepUpdate(m, strain, 50.0)[0],
            sxx3D(900.0, 0.275));
      check("sigma_xx at T = 500 (constant above)",
            tdepUpdate(m, strain, 500.0)[0], sxx3D(500.0, 0.3));
      check("sigma_xx at T = -40 (constant below)",
            tdepUpdate(m, strain, -40.0)[0], sxx3D(1000.0, 0.25));
      check("sigma_xx at T = 50 again (cache)",
            tdepUpdate(m, strain, 50.0)[0], sxx3D(900.0, 0.275));
    }

    System::out() << "TDepHookeMaterial: clone has its own cache\n";
    {
      Ref<Material> m = makeTDepHooke(3, tab.clone());
      Vector strain(6);

      strain    = 0.0;
      strain[0] = eps;

      tdepUpdate(m, strain, 50.0);

      Ref<Material> c = m->clone();

      check("clone at T = 150", tdepUpdate(c, strain, 150.0)[0],
            sxx3D(650.0, 0.3));
      check("original at T = 50", tdepUpdate(m, strain, 50.0)[0],
            sxx3D(900.0, 0.275));
    }

    System::out() << "TDepHookeMaterial: thermal strain\n";
    {
      const double alpha = 1.0e-5;
      const double dT    = 100.0;

      Properties p;

      p.set("young",   E);
      p.set("poisson", nu);
      p.set("alpha",   alpha);
      p.set("tref",    20.0);

      // Fully constrained

      Ref<Material> m3 = makeTDepHooke(3, p.clone());
      Vector z6(6);

      z6 = 0.0;

      Vector s = tdepUpdate(m3, z6, 20.0 + dT);

      check("3D constrained sigma_xx", s[0],
            -E * alpha * dT / (1.0 - 2.0 * nu));
      check("3D constrained sigma_xy", s[3], 0.0);

      Properties ps = p.clone();

      ps.set("state", "PLANE_STRESS");

      Ref<Material> m2 = makeTDepHooke(2, ps);
      Vector z4(4);

      z4 = 0.0;
      s  = tdepUpdate(m2, z4, 20.0 + dT);

      check("plane stress constrained sigma_xx", s[0],
            -E * alpha * dT / (1.0 - nu));
      check("plane stress sigma_zz", s[2], 0.0);

      Properties p1 = p.clone();

      p1.set("poisson", 0.0);
      p1.set("area",    2.0);

      Ref<Material> m1 = makeTDepHooke(1, p1);
      Vector z1(1);

      z1 = 0.0;

      check("1D constrained force", tdepUpdate(m1, z1, 20.0 + dT)[0],
            -E * 2.0 * alpha * dT);

      // Free expansion with E(T): no stress

      Properties pt = tab.clone();

      pt.set("alpha", alpha);
      pt.set("tref",  20.0);
      pt.set("state", "AXISYMMETRIC");

      Ref<Material> ma = makeTDepHooke(2, pt);
      Vector free(4);

      free    = alpha * (150.0 - 20.0);
      free[3] = 0.0;
      s       = tdepUpdate(ma, free, 150.0);

      check("axisymmetric free expansion |sigma|",
            std::max(std::max(std::abs(s[0]), std::abs(s[1])),
                     std::max(std::abs(s[2]), std::abs(s[3]))),
            0.0, 1.0e-12);
    }

    System::out() << "TDepHookeMaterial: getConfig round trip\n";
    {
      Properties pt = tab.clone();

      pt.set("alpha", 1.0e-5);
      pt.set("rho",   makeVector({ 7.8, 7.7, 7.6 }));

      Ref<Material> m = makeTDepHooke(3, pt);
      Properties    conf;
      Properties    globdat;

      m->getConfig(conf, globdat);

      Ref<Material> r = makeTDepHooke(3, conf);
      Ref<TDepHookeMaterial> tm = dynamicCast<TDepHookeMaterial>(m);
      Ref<TDepHookeMaterial> tr = dynamicCast<TDepHookeMaterial>(r);

      check("|D(150) - D'(150)|",
            maxDiff(tm->getStiffMat(150.0), tr->getStiffMat(150.0)),
            0.0, 1.0e-12);
      check("rho(150)", tr->getDensity(150.0), 7.65);
      check("eps_th(150)", tr->thermalStrain(150.0),
            tm->thermalStrain(150.0));
      check("isTempDependent", tr->isTempDependent() ? 1.0 : 0.0, 1.0);
    }

    System::out() << "TDepHookeMaterial: input rejection\n";
    {
      auto rejected = [](const Properties& p)
      {
        try
        {
          makeTDepHooke(3, p);
        }
        catch (const jem::Exception&)
        {
          return 1.0;
        }

        return 0.0;
      };

      Properties p1 = tab.clone();

      p1.set("poisson", makeVector({ 0.25, 0.4, 0.5 }));
      check("poisson 0.5 in table rejected", rejected(p1), 1.0);

      Properties p2 = tab.clone();

      p2.set("young", makeVector({ 1000.0, 800.0 }));
      check("table length mismatch rejected", rejected(p2), 1.0);

      Properties p3 = tab.clone();

      p3.set("temps", makeVector({ 0.0, 100.0, 100.0 }));
      check("non-increasing temps rejected", rejected(p3), 1.0);

      Properties p4;

      p4.set("young", 0.0);
      check("young = 0 rejected", rejected(p4), 1.0);
    }

    // ---------------------------------------------------------------
    //  Plasticity: BISO, MISO, BKIN, MKIN
    // ---------------------------------------------------------------

    const double Ep  = 2.0e5;
    const double nuP = 0.3;

    // MISO curves (plastic strain): T = 20 and T = 400

    auto misoProps = [&]()
    {
      Properties p;

      p.set("temps",      makeVector({ 20.0, 400.0 }));
      p.set("young",      makeVector({ 2.0e5, 1.7e5 }));
      p.set("poisson",    nuP);
      p.set("curveTemps", makeVector({ 20.0, 400.0 }));

      Properties c0 = p.makeProps("curve0");
      Properties c1 = p.makeProps("curve1");

      c0.set("strain", makeVector({ 0.0, 0.002, 0.01, 0.05 }));
      c0.set("stress", makeVector({ 250.0, 280.0, 320.0, 360.0 }));
      c1.set("strain", makeVector({ 0.0, 0.004, 0.02 }));
      c1.set("stress", makeVector({ 180.0, 200.0, 215.0 }));

      return p;
    };

    System::out() << "MISO: uniaxial curve, 3D and 1D\n";
    {
      const double pk[] = { 0.002, 0.01, 0.05, 0.06 };
      const double sk[] = { 280.0, 320.0, 360.0, 360.0 };

      for (idx_t rank : { 3, 1 })
      {
        Properties p = misoProps();

        if (rank == 1)
        {
          p.set("poisson", 0.0);
        }

        Uniaxial u(makePlastic(rank, "MISO", p));

        for (int k = 0; k < 4; k++)
        {
          std::string what = "rank " + std::to_string(rank) +
                             ", sigma at eps_p = " +
                             std::to_string(pk[k]);

          check(what.c_str(),
                u.go(pk[k] + sk[k] / Ep, 20.0), sk[k], 1.0e-9);
        }
      }
    }

    System::out() << "MISO: curve between two temperatures (T = 210)\n";
    {
      // sigma_y(0.01, 210) = (320 + 205.625) / 2, E(210) = 1.85e5

      const double sy = 0.5 * (320.0 + 205.625);
      Uniaxial     u(makePlastic(3, "MISO", misoProps()), 210.0);

      check("sigma at eps_p = 0.01", u.go(0.01 + sy / 1.85e5, 210.0),
            sy, 1.0e-9);
    }

    // Bilinear data

    auto bilinear = [&]()
    {
      Properties p;

      p.set("young",          Ep);
      p.set("poisson",        nuP);
      p.set("yieldStress",    250.0);
      p.set("tangentModulus", 2000.0);

      return p;
    };

    System::out() << "BISO and BKIN: monotonic and reversed, 3D\n";
    {
      Uniaxial ui(makePlastic(3, "BISO", bilinear()));
      Uniaxial uk(makePlastic(3, "BKIN", bilinear()));

      // sigma = 250 + 2000 (eps - 250 / E) after yield

      check("BISO sigma at eps = 0.01", ui.go(0.01, 20.0), 267.5);
      check("BKIN sigma at eps = 0.01", uk.go(0.01, 20.0), 267.5);

      // Reverse to eps = 0: BISO yields again at -267.5 (still
      // elastic at eps = 0.01 - 2 * 267.5 / E + 1e-5); BKIN yields
      // after a stress change of 2 sigma_y = 500.

      const double eRev = 0.01 - 2.0 * 267.5 / Ep;

      check("BISO elastic until -267.5",
            ui.go(eRev + 1.0e-5, 20.0), -267.5 + Ep * 1.0e-5);
      check("BKIN sigma at eps = 0", uk.go(0.0, 20.0),
            267.5 - 500.0 - 2000.0 * (0.01 - 500.0 / Ep));
    }

    // MKIN curve (total strain): slopes E, 13333, 2667, then 0

    auto mkinProps = [&](bool twoTemps)
    {
      Properties p;

      p.set("young",      Ep);
      p.set("poisson",    nuP);
      p.set("strainType", "total");

      Properties c0 = p.makeProps("curve0");

      c0.set("strain", makeVector({ 0.00125, 0.005, 0.02 }));
      c0.set("stress", makeVector({ 250.0, 300.0, 340.0 }));

      if (twoTemps)
      {
        p.set("curveTemps", makeVector({ 20.0, 400.0 }));

        Properties c1 = p.makeProps("curve1");

        c1.set("strain", makeVector({ 0.0009, 0.005, 0.02 }));
        c1.set("stress", makeVector({ 180.0, 220.0, 250.0 }));
      }

      return p;
    };

    System::out() << "MKIN: curve and Masing reversal, 3D and 1D\n";
    {
      for (idx_t rank : { 3, 1 })
      {
        Properties p = mkinProps(false);

        if (rank == 1)
        {
          p.set("poisson", 0.0);
        }

        Uniaxial u(makePlastic(rank, "MKIN", p));
        std::string r = "rank " + std::to_string(rank);

        check((r + ", sigma at eps = 0.005").c_str(),
              u.go(0.005, 20.0), 300.0);
        check((r + ", sigma at eps = 0.02").c_str(),
              u.go(0.02, 20.0), 340.0);

        // Reversed: delta sigma = 2 f(delta eps / 2); at
        // delta eps = 0.01, f(0.005) = 300

        check((r + ", reversed to eps = 0.01").c_str(),
              u.go(0.01, 20.0), 340.0 - 600.0);
      }
    }

    System::out() << "MKIN: curve between two temperatures (T = 210)\n";
    {
      // Point 2 at T = 210: eps_p = (0.0035 + 0.0039) / 2,
      // sigma = 260, eps = 0.0037 + 260 / E = 0.005

      Uniaxial u(makePlastic(3, "MKIN", mkinProps(true)), 210.0);

      check("sigma at eps = 0.005", u.go(0.005, 210.0), 260.0);
    }

    System::out() << "Plasticity: consistent tangent (FD)\n";
    {
      const char* types[] = { "BISO", "MISO", "BKIN", "MKIN" };

      for (const char* type : types)
      {
        for (idx_t rank : { 3, 2 })
        {
          Properties p;

          if      (type[0] == 'B')
          {
            p = bilinear();
          }
          else if (type[1] == 'I')
          {
            p = misoProps();
          }
          else
          {
            p = mkinProps(true);
          }

          if (rank == 2)
          {
            p.set("state", "PLANE_STRAIN");
          }

          Ref<Material> m = makePlastic(rank, type, p);
          const idx_t   n = m->strainCount();

          // Committed plastic state, then a multiaxial step

          Vector e0(n), e1(n), s(n);
          Matrix d(n, n);

          e0    = 0.0;
          e0[0] = 0.004;
          e0[1] = -0.001;

          Vector z(n);

          z = 0.0;
          m->update(s, d, z, e0, 0.0, 1.0, 100.0, 100.0, 0);
          m->commit();

          for (idx_t i = 0; i < n; i++)
          {
            e1[i] = e0[i] + 1.0e-3 * (0.7 - 0.3 * i);
          }

          std::string what = std::string(type) + " rank " +
                             std::to_string(rank) + " FD error";

          check(what.c_str(),
                plasticTangentFD(m, e0, e1, 100.0, 150.0), 0.0, 1.0e-5);
        }
      }
    }

    System::out() << "Plasticity: plane strain equals 3D with eps_zz = 0\n";
    {
      Ref<Material> m2, m3;
      Properties    p2 = mkinProps(false);

      p2.set("state", "PLANE_STRAIN");

      m2 = makePlastic(2, "MKIN", p2);
      m3 = makePlastic(3, "MKIN", mkinProps(false));

      Vector e2 = makeVector({ 0.006, -0.002, 0.0, 0.004 });
      Vector e3 = makeVector({ 0.006, -0.002, 0.0, 0.004, 0.0, 0.0 });
      Vector z2(4), z3(6), s2(4), s3(6);
      Matrix d2(4, 4), d3(6, 6);

      z2 = 0.0;
      z3 = 0.0;

      m2->update(s2, d2, z2, e2, 0.0, 1.0, 20.0, 20.0, 0);
      m3->update(s3, d3, z3, e3, 0.0, 1.0, 20.0, 20.0, 0);

      double diff = 0.0;

      for (int i = 0; i < 4; i++)
      {
        diff = std::max(diff, std::abs(s2[i] - s3[i]));
      }

      check("|sigma_2D - sigma_3D|", diff, 0.0, 1.0e-10);
    }

    System::out() << "BISO: heating at constant strain (1D)\n";
    {
      // sigma_y 250 -> 180 from T = 20 to 400, E 2e5 -> 1.7e5

      Properties p = bilinear();

      p.set("temps",       makeVector({ 20.0, 400.0 }));
      p.set("young",       makeVector({ 2.0e5, 1.7e5 }));
      p.set("poisson",     0.0);
      p.set("yieldStress", makeVector({ 250.0, 180.0 }));

      Uniaxial u(makePlastic(1, "BISO", p));

      const double s1 = u.go(0.005, 20.0);
      const double pp = 0.005 - s1 / 2.0e5;

      check("sigma at eps = 0.005, T = 20", s1,
            250.0 + 2000.0 * (0.005 - 250.0 / 2.0e5));

      const double e2  = 1.7e5;
      const double h2  = e2 * 2000.0 / (e2 - 2000.0);
      const double sTr = e2 * (0.005 - pp);
      const double dg  = (sTr - 180.0 - h2 * pp) / (e2 + h2);

      check("sigma after heating to T = 400", u.step(0.005, 400.0),
            sTr - e2 * dg);
    }

    System::out() << "BKIN: constrained heating (1D)\n";
    {
      Properties p = bilinear();

      p.set("poisson", 0.0);
      p.set("alpha",   1.0e-5);
      p.set("tref",    20.0);

      Uniaxial u(makePlastic(1, "BKIN", p));

      // sigma_tr = -E alpha dT = -400 at T = 220

      const double h  = Ep * 2000.0 / (Ep - 2000.0);
      const double dg = (400.0 - 250.0) / (Ep + h);

      check("sigma at T = 220", u.go(0.0, 220.0, 1),
            -(250.0 + h * dg));
    }

    System::out() << "Plasticity: clone has its own history\n";
    {
      Ref<Material> m = makePlastic(1, "BISO", bilinear());
      Ref<Material> c = m->clone();
      Uniaxial      u(c);

      u.go(0.01, 20.0);

      check("clone eps_p_eq > 0",
            dynamicCast<IsoHardeningMaterial>(c)->getEqPlasticStrain(0) > 0.0
            ? 1.0 : 0.0, 1.0);
      check("original eps_p_eq",
            dynamicCast<IsoHardeningMaterial>(m)->getEqPlasticStrain(0),
            0.0);
    }

    System::out() << "Plasticity: input rejection\n";
    {
      auto rejected = [](idx_t rank, const char* type, const Properties& p)
      {
        try
        {
          makePlastic(rank, type, p);
        }
        catch (const jem::Exception&)
        {
          return 1.0;
        }

        return 0.0;
      };

      Properties p1 = mkinProps(false);

      p1.getProps("curve0").set("stress",
                                makeVector({ 250.0, 260.0, 340.0 }));
      check("MKIN increasing slope rejected", rejected(3, "MKIN", p1), 1.0);

      Properties p2 = mkinProps(true);

      p2.getProps("curve1").set("strain", makeVector({ 0.0009, 0.02 }));
      p2.getProps("curve1").set("stress", makeVector({ 180.0, 250.0 }));
      check("MKIN unequal point counts rejected",
            rejected(3, "MKIN", p2), 1.0);

      Properties p3 = mkinProps(false);

      p3.getProps("curve0").set("strain",
                                makeVector({ 0.002, 0.005, 0.02 }));
      check("total strain off the elastic line rejected",
            rejected(3, "MKIN", p3), 1.0);

      Properties p4 = bilinear();

      p4.set("tangentModulus", 2.0e5);
      check("BISO tangent >= E rejected", rejected(3, "BISO", p4), 1.0);

      Properties p5 = bilinear();

      p5.set("state", "PLANE_STRESS");
      check("PLANE_STRESS rejected", rejected(2, "BKIN", p5), 1.0);

      Properties p6 = misoProps();

      p6.getProps("curve0").set("stress",
                                makeVector({ 250.0, 280.0, 270.0, 360.0 }));
      check("MISO decreasing stress rejected",
            rejected(3, "MISO", p6), 1.0);

      Properties p7 = misoProps();

      p7.erase("curve1");
      check("MISO missing curve rejected", rejected(3, "MISO", p7), 1.0);
    }

    System::out() << "Material rank must match mesh rank\n";
    {
      Properties globdat;
      Properties props;
      Properties conf;
      Properties matProps = props.makeProps("mat");

      matProps.set("type", "Hooke");
      matProps.set("rank", 3);

      bool thrown = false;

      try
      {
        newMaterial(2, "mat", conf, props, globdat);
      }
      catch (const jem::Exception&)
      {
        thrown = true;
      }

      check("rank mismatch rejected", thrown ? 1.0 : 0.0, 1.0);
    }

    // ---------------------------------------------------------------
    //  Kinematics and input checks
    // ---------------------------------------------------------------

    System::out() << "Kinematics flags\n";
    {
      check("Hooke is SMALL_STRAIN",
            makeHooke(3, E, nu, nullptr)->getKinematics()
            == Material::SMALL_STRAIN ? 1.0 : 0.0, 1.0);
      check("NeoHooke is LARGE_STRAIN",
            makeNeoHooke(3, 1.0, 1.0)->getKinematics()
            == Material::LARGE_STRAIN ? 1.0 : 0.0, 1.0);
    }

    System::out() << "Unsupported input is rejected\n";
    {
      check("NeoHooke, PLANE_STRESS", rejects(2, "NeoHooke", "PLANE_STRESS") ? 1.0 : 0.0, 1.0);
      check("NeoHooke, 1D mesh",      rejects(1, "NeoHooke", nullptr)        ? 1.0 : 0.0, 1.0);
      check("Hooke, AXISYMMETRIC accepted",    rejects(2, "Hooke",    "AXISYMMETRIC") ? 1.0 : 0.0, 0.0);
      check("NeoHooke, AXISYMMETRIC accepted", rejects(2, "NeoHooke", "AXISYMMETRIC") ? 1.0 : 0.0, 0.0);
      check("bad state name",         rejects(2, "Hooke",    "PLANE_FOO")    ? 1.0 : 0.0, 1.0);
      check("unknown type",           rejects(2, "Foo",      nullptr)        ? 1.0 : 0.0, 1.0);
    }

    // ---------------------------------------------------------------
    //  NeoHooke (Green-Lagrange in, 2nd Piola-Kirchhoff out)
    // ---------------------------------------------------------------

    const double lam = 1.2e4;
    const double mu  = 8.0e3;

    System::out() << "NeoHooke, zero strain: S = 0, D = linear elastic\n";
    {
      Vector s(6);
      Matrix D(6, 6);
      Vector z(6);

      z = 0.0;
      evaluate(s, D, makeNeoHooke(3, lam, mu), z);

      check("S_xx",   s[0],   0.0);
      check("D(0,0)", D(0,0), lam + 2.0 * mu);
      check("D(0,1)", D(0,1), lam);
      check("D(3,3)", D(3,3), mu);
      check("D(0,3)", D(0,3), 0.0);
    }

    System::out() << "NeoHooke vs Hooke in the small strain limit (2D plane strain)\n";
    {
      const double Eh  = mu * (3.0 * lam + 2.0 * mu) / (lam + mu);
      const double nuh = lam / (2.0 * (lam + mu));

      Vector e(4);
      Vector sN(4), sH(4);
      Matrix DN(4, 4), DH(4, 4);

      e    = 0.0;
      e[0] = 1.0e-7;
      e[1] = -3.0e-8;
      e[3] = 2.0e-8;

      evaluate(sN, DN, makeNeoHooke(2, lam, mu), e);
      evaluate(sH, DH, makeHooke(2, Eh, nuh, "PLANE_STRAIN"), e);

      for (idx_t i = 0; i < 4; i++)
      {
        check(i == 0 ? "S_xx vs sigma_xx" :
              i == 1 ? "S_yy vs sigma_yy" :
              i == 2 ? "S_zz vs sigma_zz" : "S_xy vs sigma_xy",
              sN[i], sH[i], 1.0e-5);
      }
    }

    System::out() << "NeoHooke, pure dilation (stretch a = 1.1)\n";
    {
      // C = a^2 I  =>  S_dev = 0,  S = kappa ln(a^3) / a^2 I

      const double a     = 1.1;
      const double kappa = lam + 2.0 * mu / 3.0;
      const double Sref  = kappa * std::log(a * a * a) / (a * a);

      Vector e(6), s(6);
      Matrix D(6, 6);

      e    = 0.0;
      e[0] = e[1] = e[2] = 0.5 * (a * a - 1.0);

      evaluate(s, D, makeNeoHooke(3, lam, mu), e);

      check("S_xx", s[0], Sref);
      check("S_zz", s[2], Sref);
      check("S_xy", s[3], 0.0);
    }

    System::out() << "NeoHooke, tangent vs finite differences\n";
    {
      Vector e3(6);

      e3[0] = 0.12; e3[1] = -0.05; e3[2] = 0.03;
      e3[3] = 0.08; e3[4] = -0.04; e3[5] = 0.06;

      check("3D, relative error", checkTangentFD(makeNeoHooke(3, lam, mu), e3),
            0.0, 1.0e-6);

      Vector e2(4);

      e2[0] = 0.15; e2[1] = -0.08; e2[2] = 0.0; e2[3] = 0.1;

      check("2D, relative error", checkTangentFD(makeNeoHooke(2, lam, mu), e2),
            0.0, 1.0e-6);
    }

    // ---------------------------------------------------------------
    //  Total Lagrangian kinematics (ShapeUtils)
    // ---------------------------------------------------------------

    // Linear triangle with nodes (0,0), (1,0), (0,1):
    // N1 = 1 - x - y, N2 = x, N3 = y

    Matrix gTri(2, 3);

    gTri(0, 0) = -1.0; gTri(0, 1) = 1.0; gTri(0, 2) = 0.0;
    gTri(1, 0) = -1.0; gTri(1, 1) = 0.0; gTri(1, 2) = 1.0;

    System::out() << "Simple shear u_x = 0.3 Y: F and Green-Lagrange E\n";
    {
      const double gam = 0.3;

      Vector u(6);
      Matrix F(2, 2);
      Vector E(4);

      u    = 0.0;
      u[4] = gam;   // node 3 (0,1): u_x = gam

      getDeformationGradient(F, u, gTri);
      getGreenLagrangeStrain(E, F);

      check("F_xx", F(0,0), 1.0);
      check("F_xy", F(0,1), gam);
      check("F_yx", F(1,0), 0.0);
      check("F_yy", F(1,1), 1.0);
      check("E_xx",  E[0], 0.0);
      check("E_yy",  E[1], 0.5 * gam * gam);
      check("E_zz",  E[2], 0.0);
      check("2 E_xy", E[3], gam);
    }

    System::out() << "TL element: K = dF_int/du (finite differences)\n";
    {
      Vector u2(6);

      u2[0] = 0.02; u2[1] = -0.05; u2[2] = 0.15;
      u2[3] = 0.04; u2[4] = -0.10; u2[5] = 0.12;

      check("Triangle3, relative error",
            checkElementFD(makeNeoHooke(2, lam, mu), u2, gTri), 0.0, 1.0e-6);

      // Axisymmetric: same element with its centroid at radius 1.5

      Vector nc(3);

      nc = 1.0 / 3.0;

      check("Triangle3, axisymmetric, relative error",
            checkElementFD(makeNeoHooke(2, lam, mu, "AXISYMMETRIC"), u2, gTri, &nc, 1.5),
            0.0, 1.0e-6);

      // Linear tetrahedron with nodes 0, e_x, e_y, e_z

      Matrix gTet(3, 4);

      gTet = 0.0;

      for (idx_t i = 0; i < 3; i++)
      {
        gTet(i, 0)     = -1.0;
        gTet(i, i + 1) =  1.0;
      }

      Vector u3(12);

      for (idx_t i = 0; i < 12; i++)
      {
        u3[i] = 0.03 * std::sin(1.7 * (double) i + 0.4);
      }

      check("Tetra4, relative error",
            checkElementFD(makeNeoHooke(3, lam, mu), u3, gTet), 0.0, 1.0e-6);
    }

    // ---------------------------------------------------------------
    //  Math utilities
    // ---------------------------------------------------------------

    System::out() << "solveCubicEqn, triple root (hydrostatic tensor)\n";
    {
      // (x - 2)^3 = x^3 - 6x^2 + 12x - 8

      Tuple<double, 3> roots;
      const idx_t n = solveCubicEqn(roots, 1.0, -6.0, 12.0, -8.0);

      check("root count", (double) n, 3.0);
      check("root 0", roots[0], 2.0);
      check("root 1", roots[1], 2.0);
      check("root 2", roots[2], 2.0);
    }

    System::out() << "solveCubicEqn, zero tensor\n";
    {
      Tuple<double, 3> roots;
      solveCubicEqn(roots, 1.0, 0.0, 0.0, 0.0);

      check("root 0", roots[0], 0.0);
    }

    System::out() << "solveCubicEqn, distinct roots 1, 2, 3\n";
    {
      Tuple<double, 3> roots;
      solveCubicEqn(roots, 1.0, -6.0, 11.0, -6.0);

      const double sum = roots[0] + roots[1] + roots[2];
      const double prd = roots[0] * roots[1] * roots[2];

      check("sum of roots", sum, 6.0);
      check("product of roots", prd, 6.0);
    }

    System::out() << "tensor2voigtStress keeps zz in 2D\n";
    {
      Matrix A(3, 3);

      A       = 0.0;
      A(2, 2) = 5.0;

      Vector c = tensorUtils::tensor2voigtStress(A, 4);

      check("sigma_zz", c[2], 5.0);
    }

    System::out() << "tensor2voigt (3D) of the symmetric identity\n";
    {
      Matrix M = tensorUtils::tensor2voigt(tensorUtils::getSymI4(3), 6);

      check("M(3,3)", M(3, 3), 0.5);
      check("M(3,4)", M(3, 4), 0.0);
      check("M(3,5)", M(3, 5), 0.0);
    }
    // ---------------------------------------------------------------
    //  DamageMaterial
    // ---------------------------------------------------------------

    System::out() << "Damage: equivalent strain values\n";
    {
      Ref<DamageMaterial> maz = makeDamage(2, "PLANE_STRAIN", "Mazars", "linear1");

      // pure shear gamma = 2e-3: principal strains +-1e-3

      check("Mazars, pure shear", maz->getEquiStrain(makeVector({0.0, 0.0, 0.0, 2.0e-3})), 1.0e-3);
      check("Mazars, compression only",
            maz->getEquiStrain(makeVector({-1.0e-3, -2.0e-3, 0.0, 0.0})), 0.0);
      check("Mazars, biaxial tension",
            maz->getEquiStrain(makeVector({3.0e-4, 4.0e-4, 0.0, 0.0})), 5.0e-4);

      // plane stress: eps_zz = -nu/(1-nu) (eps_xx + eps_yy) > 0 here

      Ref<DamageMaterial> mps = makeDamage(2, "PLANE_STRESS", "Mazars", "linear1");
      const double ezz = 0.25 * 3.0e-3;

      check("Mazars, plane stress eps_zz",
            mps->getEquiStrain(makeVector({-1.0e-3, -2.0e-3, 0.0, 0.0})), ezz);

      // von Mises with eta = 1, uniaxial stress (1D): eps_eq = eps

      Properties globdat, props, conf;
      Properties mp = props.makeProps("mat");

      mp.set("type", "Damage"); mp.set("young", 1000.0); mp.set("poisson", 0.3);
      mp.set("kappaI", 1.0e-4); mp.set("eqvStrain", "vonMises"); mp.set("eta", 1.0);
      mp.set("softening", "perfect");

      Ref<Material> m1 = newMaterial(1, "mat", conf, props, globdat);
      m1->configure(mp, globdat);

      check("vonMises (eta = 1), 1D",
            dynamicCast<DamageMaterial>(m1)->getEquiStrain(makeVector({2.0e-3})), 2.0e-3);
    }

    System::out() << "Damage: d eps_eq / d eps against finite differences\n";
    {
      const char* eqvs[3] = { "Mazars", "vonMises", "Energy" };

      Vector e1 = makeVector({1.0e-3});
      Vector e2 = makeVector({1.0e-3, -2.0e-4, 0.0, 4.0e-4});
      Vector e3 = makeVector({1.0e-3, -2.0e-4, 3.0e-4, 4.0e-4, -1.0e-4, 2.0e-4});
      Vector er = makeVector({1.0e-3, 1.0e-3, -2.0e-4, 0.0, 0.0, 0.0});

      for (int k = 0; k < 3; k++)
      {
        const std::string name = eqvs[k];

        check((name + ", 1D").c_str(),
              checkEqvFD(makeDamage(1, nullptr, eqvs[k], "linear1"), e1), 0.0, 1.0e-5);
        check((name + ", 2D plane strain").c_str(),
              checkEqvFD(makeDamage(2, "PLANE_STRAIN", eqvs[k], "linear1"), e2), 0.0, 1.0e-5);
        check((name + ", 2D plane stress").c_str(),
              checkEqvFD(makeDamage(2, "PLANE_STRESS", eqvs[k], "linear1"), e2), 0.0, 1.0e-5);
        check((name + ", 3D").c_str(),
              checkEqvFD(makeDamage(3, nullptr, eqvs[k], "linear1"), e3), 0.0, 1.0e-5);
        check((name + ", 3D repeated principal strains").c_str(),
              checkEqvFD(makeDamage(3, nullptr, eqvs[k], "linear1"), er), 0.0, 1.0e-5);
      }
    }

    System::out() << "Damage: d omega / d kappa against finite differences\n";
    {
      const char* laws[10] = { "perfect", "linear1", "linear2", "exponential1",
                               "exponential2", "power", "hyperbolic",
                               "expoEnergy", "polynomial", "multilinear"
                             };

      // kappaI = 1e-4, kappaP = 3e-4, kappaC = 1e-3

      const double kappas[3] = { 1.5e-4, 2.5e-4, 6.0e-4 };
      const double h         = 1.0e-10;

      for (int i = 0; i < 10; i++)
      {
        Ref<DamageMaterial> mat = makeDamage(2, nullptr, "Mazars", laws[i]);

        double maxErr = 0.0;

        for (int j = 0; j < 3; j++)
        {
          const double k  = kappas[j];
          const double fd = (mat->damageEvolution(k + h) -
                             mat->damageEvolution(k - h)) / (2.0 * h);
          const double an = mat->getdOmegadKappa(k);

          // a zero derivative would make this check vacuous

          maxErr = (an > 0.0)
                   ? std::max(maxErr, std::abs(fd - an) / an)
                   : 1.0;
        }

        check(laws[i], maxErr, 0.0, 1.0e-5);
      }

      Ref<DamageMaterial> ml = makeDamage(2, nullptr, "Mazars", "multilinear");

      check("multilinear, continuous at kappaP",
            ml->damageEvolution(3.0e-4 + 1.0e-12), ml->damageEvolution(3.0e-4 - 1.0e-12), 1.0e-6);
      check("multilinear, stress plateau = ft",
            (1.0 - ml->damageEvolution(2.0e-4)) * 2.0e-4, 1.0e-4);

      Ref<DamageMaterial> po = makeDamage(2, nullptr, "Mazars", "polynomial");

      check("polynomial, capped past kappaC", po->damageEvolution(2.0e-3),
            DamageMaterial::CRITICAL_DAMAGE);
      check("no damage below kappaI", po->damageEvolution(0.5e-4), 0.0);
    }

    System::out() << "Damage: local consistent tangent against finite differences\n";
    {
      Vector e2 = makeVector({3.0e-4, -5.0e-5, 0.0, 1.0e-4});
      Vector e3 = makeVector({3.0e-4, -5.0e-5, 1.0e-4, 1.0e-4, -2.0e-5, 5.0e-5});

      check("Mazars, exponential2, plane strain",
            checkTangentFD(makeDamage(2, "PLANE_STRAIN", "Mazars", "exponential2"), e2, 1.0e-9),
            0.0, 1.0e-5);
      check("vonMises, linear1, plane stress",
            checkTangentFD(makeDamage(2, "PLANE_STRESS", "vonMises", "linear1"), e2, 1.0e-9),
            0.0, 1.0e-5);
      check("Mazars, polynomial, 3D",
            checkTangentFD(makeDamage(3, nullptr, "Mazars", "polynomial"), e3, 1.0e-9),
            0.0, 1.0e-5);
    }

    System::out() << "Damage: history (commit, unloading, cancel)\n";
    {
      Ref<DamageMaterial> mat = makeDamage(2, "PLANE_STRAIN", "Mazars", "linear1");

      Vector stress(4);
      Matrix stiff(4, 4);

      evaluate(stress, stiff, mat, makeVector({5.0e-4, 0.0, 0.0, 0.0}));

      check("loading", mat->isLoading(0) ? 1.0 : 0.0, 1.0);

      mat->commit();

      const double omega = mat->giveOmega(0);

      check("kappa after commit", mat->giveHistory(0), 5.0e-4);
      check("omega (linear1)", omega, 1.0e-3 * 4.0e-4 / (5.0e-4 * 9.0e-4));

      // unloading: secant stiffness with the committed damage

      Matrix D = mat->giveElasticMatrix();

      evaluate(stress, stiff, mat, makeVector({2.0e-4, 0.0, 0.0, 0.0}));

      check("unloading", mat->isLoading(0) ? 1.0 : 0.0, 0.0);
      check("unloading stress", stress[0], (1.0 - omega) * D(0, 0) * 2.0e-4);
      check("unloading kappa", mat->giveHistory(0), 5.0e-4);

      // further loading, then cancel

      evaluate(stress, stiff, mat, makeVector({8.0e-4, 0.0, 0.0, 0.0}));

      check("kappa while loading", mat->giveHistory(0), 8.0e-4);

      mat->cancel();

      check("kappa after cancel", mat->giveHistory(0), 5.0e-4);

      // the clone has its own history

      Ref<DamageMaterial> cl = dynamicCast<DamageMaterial>(mat->clone());

      evaluate(stress, stiff, mat, makeVector({9.0e-4, 0.0, 0.0, 0.0}));

      check("clone history unchanged", cl->giveHistory(0), 5.0e-4);

      // nonlocal update: kappa driven by the given equivalent strain

      Ref<DamageMaterial> nl = makeDamage(2, "PLANE_STRAIN", "Mazars", "linear1");

      nl->updateNonlocal(stress, stiff, makeVector({1.0e-5, 0.0, 0.0, 0.0}), 5.0e-4, 0);

      check("nonlocal kappa", nl->giveHistory(0), 5.0e-4);
      check("nonlocal secant", stiff(0, 0), (1.0 - omega) * D(0, 0));
    }

    System::out() << "Damage: invalid input is rejected\n";
    {
      auto rejectsDamage = [](const char* key, const char* value, double kc)
      {
        Properties globdat, props, conf;
        Properties mp = props.makeProps("mat");

        mp.set("type", "Damage"); mp.set("young", 1000.0); mp.set("poisson", 0.2);
        mp.set("kappaI", 1.0e-4); mp.set("kappaC", kc);
        mp.set("eqvStrain", "Mazars"); mp.set("softening", "linear1");
        mp.set(key, value);

        try
        {
          Ref<Material> m = newMaterial(2, "mat", conf, props, globdat);
          m->configure(mp, globdat);
        }
        catch (const jem::Exception&)
        {
          return true;
        }

        return false;
      };

      check("valid input accepted", rejectsDamage("softening", "linear1", 1.0e-3) ? 1.0 : 0.0, 0.0);
      check("kappaC <= kappaI",     rejectsDamage("softening", "linear1", 1.0e-5) ? 1.0 : 0.0, 1.0);
      check("unknown softening",    rejectsDamage("softening", "foo",     1.0e-3) ? 1.0 : 0.0, 1.0);
      check("unknown eqvStrain",    rejectsDamage("eqvStrain", "foo",     1.0e-3) ? 1.0 : 0.0, 1.0);
      check("Damage, AXISYMMETRIC accepted", rejectsDamage("state", "AXISYMMETRIC", 1.0e-3) ? 1.0 : 0.0, 0.0);
    }
    // ---------------------------------------------------------------
    //  Axisymmetric utilities
    // ---------------------------------------------------------------

    System::out() << "Axisymmetric: weights, hoop row, hoop stretch\n";
    {
      // two-node "element" at y = 1 and y = 3, one point at the middle

      Matrix coords(2, 2), sfuncs(2, 1);
      Vector w(1), r;

      coords       = 0.0;
      coords(1, 0) = 1.0;
      coords(1, 1) = 3.0;
      sfuncs       = 0.5;
      w            = 0.25;

      getAxiWeights(r, w, coords, sfuncs);

      check("radius", r[0], 2.0);
      check("ring weight 2 pi r w", w[0], 2.0 * PI * 2.0 * 0.25);

      bool thrown = false;

      try
      {
        coords(1, 0) = -3.0;
        w            = 1.0;
        getAxiWeights(r, w, coords, sfuncs);
      }
      catch (const jem::Throwable&)
      {
        thrown = true;
      }

      check("r <= 0 rejected", thrown ? 1.0 : 0.0, 1.0);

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
    }

    System::out() << "Axisymmetric: Cauchy stress with hoop stretch\n";
    {
      // F = diag(1.2, 0.9, 1.3) and some S; compare with 3D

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
    }

    // -------------------------------------------------------------
    //  Phase-field materials
    // -------------------------------------------------------------

    System::out() << "Phase-field materials: split derivatives (FD)\n";
    {
      struct Case
      {
        const char* type;
        idx_t       rank;
        const char* state;
        double      h;
      };

      const Case cases[] =
      {
        { "BourdinPhase",      2, "PLANE_STRAIN", 1.0e-7 },
        { "BourdinPhase",      3, nullptr,        1.0e-7 },
        { "AmorPhase",         2, "PLANE_STRAIN", 1.0e-7 },
        { "AmorPhase",         3, nullptr,        1.0e-7 },
        { "MiehePhase",        2, "AXISYMMETRIC", 1.0e-7 },
        { "MiehePhase",        3, nullptr,        1.0e-7 },
        { "NeoHookePhase",     2, "PLANE_STRAIN", 1.0e-6 },
        { "NeoHookePhase",     3, nullptr,        1.0e-6 },
        { "MooneyRivlinPhase", 2, "AXISYMMETRIC", 1.0e-6 },
        { "MooneyRivlinPhase", 3, nullptr,        1.0e-6 }
      };

      for (const Case& c : cases)
      {
        Ref<PhaseFractureMaterial> mat = makePhase(c.rank, c.type, c.state);

        const bool   large = mat->isLargeStrain();
        const double s     = large ? 0.1 : 1.0e-3;

        // tension dominated, compression dominated and mixed
        // strains (distinct principal strains, none zero)

        Vector strains[3];

        if (c.rank == 2)
        {
          strains[0].ref(makeVector({ 1.0,  0.3,  0.2,  0.5}));
          strains[1].ref(makeVector({-1.0, -0.4, -0.3,  0.2}));
          strains[2].ref(makeVector({ 0.8, -0.6,  0.1,  0.7}));
        }
        else
        {
          strains[0].ref(makeVector({ 1.0,  0.3,  0.2,  0.5,  0.1, -0.2}));
          strains[1].ref(makeVector({-1.0, -0.4, -0.3,  0.2, -0.1,  0.15}));
          strains[2].ref(makeVector({ 0.8, -0.6,  0.1,  0.7,  0.3, -0.25}));
        }

        const char* names[3] = { "tension", "compression", "mixed" };

        for (int k = 0; k < 3; k++)
        {
          Vector eps(strains[k].size());
          double err[3];

          eps = s * strains[k];

          checkSplitFD(err, mat, eps, c.h * s);

          const std::string what = std::string(c.type) + " " +
                                   std::to_string(c.rank) + "D " + names[k];

          check((what + ": dPsi+/deps = stressP").c_str(), err[0], 0.0, 1.0e-5);
          check((what + ": dstressP/deps = stiffP").c_str(), err[1], 0.0, 1.0e-5);

          if (std::string(c.type) != "BourdinPhase")
          {
            check((what + ": dstressN/deps = stiffN").c_str(), err[2], 0.0, 1.0e-5);
          }

          // undegraded update: tangent consistent with stress

          check((what + ": update tangent").c_str(),
                checkTangentFD(staticCast<Material>(mat), eps, c.h * s),
                0.0, 1.0e-5);
        }
      }
    }

    System::out() << "Phase-field materials: splits add up to the elastic response\n";
    {
      // small strain: sigma+ + sigma- = D eps, Psi+ + Psi- = 1/2 eps.D.eps

      const char* types[3] = { "BourdinPhase", "AmorPhase", "MiehePhase" };

      Ref<Material> hooke = makeHooke(3, 1000.0, 0.25, nullptr);

      Vector eps = makeVector({ 8.0e-4, -6.0e-4, 1.0e-4, 7.0e-4, 3.0e-4, -2.5e-4});
      Vector sH(6), sP(6), sN(6);
      Matrix dH(6, 6), dP(6, 6), dN(6, 6);

      evaluate(sH, dH, hooke, eps);

      for (const char* type : types)
      {
        Ref<PhaseFractureMaterial> mat = makePhase(3, type);

        mat->updateSplit(sP, sN, dP, dN, eps, 0);

        double err = 0.0;

        for (idx_t i = 0; i < 6; i++)
        {
          err = std::max(err, std::abs(sP[i] + sN[i] - sH[i]));
        }

        check((std::string(type) + ": |sigma+ + sigma- - D eps|").c_str(),
              err / max(abs(sH)), 0.0, 1.0e-12);
      }
    }

    System::out() << "Phase-field materials: Psi+ in pure tension and compression\n";
    {
      // E = 1000, nu = 0.25: K = 666.67, G = 400, lambda = 400

      const double K = 1000.0 / (3.0 * 0.5);
      const double G = 400.0;

      Vector sP(6), sN(6);
      Matrix dP(6, 6), dN(6, 6);

      Vector hydro = makeVector({ 1.0e-3,  1.0e-3,  1.0e-3, 0.0, 0.0, 0.0});
      Vector comp  = makeVector({-1.0e-3, -2.0e-3, -0.5e-3, 0.0, 0.0, 0.0});

      Ref<PhaseFractureMaterial> amor  = makePhase(3, "AmorPhase");
      Ref<PhaseFractureMaterial> miehe = makePhase(3, "MiehePhase");

      // hydrostatic tension: all energy is positive

      check("Amor  hydrostatic tension Psi+",
            amor ->updateSplit(sP, sN, dP, dN, hydro, 0), 0.5 * K * 9.0e-6);
      check("Miehe hydrostatic tension Psi+",
            miehe->updateSplit(sP, sN, dP, dN, hydro, 0), 0.5 * K * 9.0e-6);

      // compression: Amor keeps the deviatoric energy, Miehe none

      const double tr  = -3.5e-3;
      double       dev = 0.0;

      for (int i = 0; i < 3; i++)
      {
        dev += (comp[i] - tr / 3.0) * (comp[i] - tr / 3.0);
      }

      check("Amor  compression Psi+ = G dev:dev",
            amor ->updateSplit(sP, sN, dP, dN, comp, 0), G * dev);
      check("Miehe compression Psi+ = 0",
            miehe->updateSplit(sP, sN, dP, dN, comp, 0), 0.0, 1.0e-12);
      check("Miehe compression |sigma+| = 0", max(abs(sP)), 0.0, 1.0e-12);
    }

    System::out() << "Phase-field materials: NeoHookePhase volumetric split\n";
    {
      Ref<PhaseFractureMaterial> mat = makePhase(2, "NeoHookePhase", "PLANE_STRAIN");

      const double mu  = 400.0;
      const double kap = 400.0 + 2.0 / 3.0 * mu;

      Vector sP(4), sN(4), s(4);
      Matrix dP(4, 4), dN(4, 4), d(4, 4);

      // J > 1: the whole response is degraded

      Vector eps  = makeVector({ 0.1,  0.03,  0.02, 0.05});

      double detC = (1.2 * 1.06 - 0.05 * 0.05) * 1.04;
      double lnJ  = 0.5 * std::log(detC);
      double iso  = 0.5 * mu * (std::pow(detC, -1.0 / 3.0) * 3.3 - 3.0);

      double psi  = mat->updateSplit(sP, sN, dP, dN, eps, 0);

      evaluate(s, d, makeNeoHooke(2, 400.0, mu), eps);

      check("J > 1: Psi+ = Psi_dev + Psi_vol",
            psi, iso + 0.5 * kap * lnJ * lnJ);
      check("J > 1: stressN = 0, stiffN = 0",
            max(abs(sN)) + max(abs(dN)), 0.0, 1.0e-12);
      check("J > 1: stressP, stiffP = NeoHooke",
            (max(abs(sP - s)) + max(abs(dP - d))) / max(abs(d)), 0.0, 1.0e-12);

      // J < 1: the volumetric part is not degraded

      eps  = makeVector({-0.1, -0.04, -0.03, 0.02});

      detC = (0.8 * 0.92 - 0.02 * 0.02) * 0.94;
      lnJ  = 0.5 * std::log(detC);
      iso  = 0.5 * mu * (std::pow(detC, -1.0 / 3.0) * 2.66 - 3.0);

      psi  = mat->updateSplit(sP, sN, dP, dN, eps, 0);

      check("J < 1: Psi+ = Psi_dev", psi, iso);
      check("J < 1: stressN_zz = kappa ln(J) / C_zz", sN[2], kap * lnJ / 0.94);
    }

    System::out() << "Phase-field materials: degraded update\n";
    {
      const char* types[5] = { "BourdinPhase", "AmorPhase", "MiehePhase",
                               "NeoHookePhase", "MooneyRivlinPhase"
                             };

      for (const char* type : types)
      {
        Ref<PhaseFractureMaterial> mat = makePhase(3, type);

        const double s   = mat->isLargeStrain() ? 0.1 : 1.0e-3;
        Vector       eps = makeVector({ 0.8, -0.6, 0.1, 0.7, 0.3, -0.25});

        eps *= s;

        Vector sP(6), sN(6), st(6), stP(6);
        Matrix dP(6, 6), dN(6, 6), d(6, 6);

        const double psi  = mat->updateSplit(sP, sN, dP, dN, eps, 0);
        const double psi2 = mat->updateDegraded(st, d, stP, eps, 0.3, 0);

        double err = 0.0;

        for (idx_t i = 0; i < 6; i++)
        {
          err = std::max(err, std::abs(st[i] - 0.3 * sP[i] - sN[i]));
          err = std::max(err, std::abs(stP[i] - sP[i]));

          for (idx_t j = 0; j < 6; j++)
          {
            err = std::max(err, std::abs(d(i, j) - 0.3 * dP(i, j) - dN(i, j)));
          }
        }

        check((std::string(type) + ": g sigma+ + sigma-, g D+ + D-").c_str(),
              err, 0.0, 1.0e-12);
        check((std::string(type) + ": Psi+ unchanged by g").c_str(), psi2, psi);
      }
    }

    System::out() << "Phase-field materials: undegraded = parent model\n";
    {
      Vector eps2 = makeVector({1.0e-3, -4.0e-4, 0.0, 6.0e-4});
      Vector eps3 = makeVector({0.08, -0.06, 0.01, 0.07, 0.03, -0.025});
      Vector s1(4), s2(4), t1(6), t2(6);
      Matrix d1(4, 4), d2(4, 4), e1(6, 6), e2(6, 6);

      // Bourdin = Hooke (plane stress)

      evaluate(s1, d1, makeHooke(2, 1000.0, 0.25, "PLANE_STRESS"), eps2);
      evaluate(s2, d2, staticCast<Material>(
                 makePhase(2, "BourdinPhase", "PLANE_STRESS")), eps2);

      check("BourdinPhase = Hooke (plane stress)",
            max(abs(s1 - s2)) + max(abs(d1 - d2)), 0.0, 1.0e-12);

      // NeoHookePhase = NeoHooke

      evaluate(t1, e1, makeNeoHooke(3, 400.0, 400.0), eps3);
      evaluate(t2, e2, staticCast<Material>(makePhase(3, "NeoHookePhase")), eps3);

      check("NeoHookePhase = NeoHooke",
            (max(abs(t1 - t2)) + max(abs(e1 - e2))) / max(abs(e1)), 0.0, 1.0e-12);

      // MooneyRivlin with c2 = 0: Neo-Hooke with mu = 2 c1 = 200,
      // kappa = 2000 -> lambda = kappa - 2/3 mu

      Ref<PhaseFractureMaterial> mr = makePhase(3, "MooneyRivlinPhase", nullptr, 0.0);

      evaluate(t1, e1, makeNeoHooke(3, 2000.0 - 400.0 / 3.0, 200.0), eps3);
      evaluate(t2, e2, staticCast<Material>(mr), eps3);

      check("MooneyRivlinPhase (c2 = 0) = NeoHooke",
            (max(abs(t1 - t2)) + max(abs(e1 - e2))) / max(abs(e1)), 0.0, 1.0e-12);

      // small strain limit of Mooney-Rivlin: shear modulus 2 (c1 + c2)

      Ref<PhaseFractureMaterial> mr2 = makePhase(3, "MooneyRivlinPhase");

      Vector z(6);
      Matrix dP(6, 6), dN(6, 6);

      z = 0.0;
      mr2->updateSplit(t1, t2, dP, dN, z, 0);

      check("MooneyRivlin initial shear modulus", dP(3, 3) + dN(3, 3), 500.0);
      check("MooneyRivlin getYoung",
            mr2->getYoung(), 9.0 * 2000.0 * 500.0 / (6000.0 + 500.0));
      check("NeoHookePhase getYoung",
            makePhase(3, "NeoHookePhase")->getYoung(), 400.0 * 2000.0 / 800.0);
      check("AmorPhase getYoung", makePhase(3, "AmorPhase")->getYoung(), 1000.0);
    }

    System::out() << "Phase-field materials: input rejection\n";
    {
      check("AmorPhase PLANE_STRESS rejected",
            rejects(2, "AmorPhase", "PLANE_STRESS") ? 1.0 : 0.0, 1.0);
      check("MiehePhase PLANE_STRESS rejected",
            rejects(2, "MiehePhase", "PLANE_STRESS") ? 1.0 : 0.0, 1.0);
      check("NeoHookePhase PLANE_STRESS rejected",
            rejects(2, "NeoHookePhase", "PLANE_STRESS") ? 1.0 : 0.0, 1.0);
      check("AmorPhase 1D rejected",
            rejects(1, "AmorPhase", nullptr) ? 1.0 : 0.0, 1.0);
      check("BourdinPhase PLANE_STRESS accepted",
            rejects(2, "BourdinPhase", "PLANE_STRESS") ? 1.0 : 0.0, 0.0);
      check("BourdinPhase 1D accepted",
            rejects(1, "BourdinPhase", nullptr) ? 1.0 : 0.0, 0.0);
      check("MiehePhase AXISYMMETRIC accepted",
            rejects(2, "MiehePhase", "AXISYMMETRIC") ? 1.0 : 0.0, 0.0);
    }
  }
  catch (const jem::Throwable& ex)
  {
    System::out() << "  [FAIL] unexpected exception: "
                  << ex.what() << "\n";
    failures++;
  }

  System::out() << "\n" << failures << " failure(s)\n";

  return failures == 0 ? 0 : 1;
}
