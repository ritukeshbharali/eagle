/*
 *  Copyright (C) 2007 TU Delft. All rights reserved.
 *
 *  This class implemens the isotropic elastic-damage material
 *  This represents the material at a point in space.
 *  It is implemented in such a way that can be used for any
 *  discretisation methods, say finite elements, EFG and so on.
 *
 *  Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  Date: 30 November 2007
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file DamageMaterial.cpp
 *  @brief Isotropic damage material model.
 *
 *  Original Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  Date: 30 November 2007
 *
 *  Updates (when, what and who)
 *     - [21 February 2024] Integrated old damage laws,
 *     linear1, linear2, and new polynomial and multilinear.
 *     Removed Rankine type equivalent strain measure. (RB)
 *     - [03 December 2026] Ported from falcon to the eagle Material
 *     interface; see DamageMaterial.h. (RB)
 */

#include <algorithm>
#include <cmath>

#include <jem/base/Array.h>
#include <jem/base/Error.h>
#include <jem/base/Tuple.h>
#include <jem/base/limits.h>
#include <jem/numeric/algebra/EigenUtils.h>
#include <jem/numeric/algebra/matmul.h>
#include <jem/numeric/algebra/utilities.h>
#include <jem/util/Properties.h>

#include "materials/research/damage/DamageMaterial.h"
#include "util/Constants.h"

using namespace jem;

using jem::numeric::matmul;
using jem::numeric::EigenUtils;

//=======================================================================
//   softening laws (file-local)
//=======================================================================

// Each law returns omega(K) for K >= Ki (zero below), and its
// derivative. Ki = kappaI, Kc = kappaC, Kp = kappaP.

namespace
{
double perfect(double Ki, double K)
{
  return (K < Ki) ? 0.0 : 1.0 - Ki / K;
}

double dPerfect(double Ki, double K)
{
  return (K < Ki) ? 0.0 : Ki / (K * K);
}

double linear1(double Ki, double Kc, double K)
{
  if (K < Ki)  return 0.0;
  if (K >= Kc) return 1.0;

  return Kc * (K - Ki) / (K * (Kc - Ki));
}

double dLinear1(double Ki, double Kc, double K)
{
  return (K < Ki || K >= Kc) ? 0.0 : (Ki * Kc) / ((Kc - Ki) * K * K);
}

double linear2(double Ki, double Kc, double K)
{
  if (K < Ki)  return 0.0;
  if (K >= Kc) return 1.0;

  return (K - Ki) / (Kc - Ki);
}

double dLinear2(double Ki, double Kc, double K)
{
  return (K < Ki || K >= Kc) ? 0.0 : 1.0 / (Kc - Ki);
}

double exponential1(double Ki, double alpha, double beta, double K)
{
  if (K < Ki) return 0.0;

  return 1.0 - (Ki / K) * (1.0 - alpha + alpha * std::exp(-beta * (K - Ki)));
}

double dExponential1(double Ki, double alpha, double beta, double K)
{
  if (K < Ki) return 0.0;

  const double c = alpha * std::exp(-beta * (K - Ki));

  return (Ki / (K * K)) * (1.0 - alpha + c) + beta * (Ki / K) * c;
}

double exponential2(double Ki, double Kc, double K)
{
  if (K < Ki) return 0.0;

  return 1.0 - (Ki / K) * std::exp((Ki - K) / (Kc - Ki));
}

double dExponential2(double Ki, double Kc, double K)
{
  if (K < Ki) return 0.0;

  const double c = std::exp((Ki - K) / (Kc - Ki));
  const double d = Ki / (K * K);

  return d * c + d * K * c / (Kc - Ki);
}

double power(double Ki, double Kc, double alpha, double beta, double K)
{
  if (K < Ki)  return 0.0;
  if (K >= Kc) return 1.0;

  return 1.0 - std::pow(Ki / K, beta) * std::pow((Kc - K) / (Kc - Ki), alpha);
}

double dPower(double Ki, double Kc, double alpha, double beta, double K)
{
  if (K < Ki || K >= Kc) return 0.0;

  const double a = Ki / K;
  const double b = 1.0 / (Kc - Ki);
  const double c = (Kc - K) * b;
  const double d = std::pow(a, beta  - 1.0);
  const double e = std::pow(c, alpha - 1.0);

  return d * e * ((a / K) * beta * c + a * alpha * b);
}

double hyperbolic(double Ki, double b, double K)
{
  if (K < Ki) return 0.0;

  return 1.0 - 1.0 / (1.0 + b * (K - Ki));
}

double dHyperbolic(double Ki, double b, double K)
{
  if (K < Ki) return 0.0;

  const double d = 1.0 + b * (K - Ki);

  return b / (d * d);
}

double expoEnergy(double Ki, double Kc, double s, double K)
{
  if (K < Ki) return 0.0;

  return 1.0 - std::exp(-std::pow((K - Ki) / Kc, s));
}

double dExpoEnergy(double Ki, double Kc, double s, double K)
{
  if (K <= Ki) return 0.0;

  const double x = (K - Ki) / Kc;

  return std::exp(-std::pow(x, s)) * std::pow(x, s - 1.0) * s / Kc;
}

// Polynomial (COMSOL): stress follows Ki (1 - 3a^2 + 2a^3), which
// decays smoothly from ft at Ki to zero at Kc.

double polynomial(double Ki, double Kc, double K)
{
  if (K < Ki)  return 0.0;
  if (K >= Kc) return 1.0;

  const double a = (K - Ki) / (Kc - Ki);

  return 1.0 - (Ki / K) * (1.0 - 3.0 * a * a + 2.0 * a * a * a);
}

double dPolynomial(double Ki, double Kc, double K)
{
  if (K < Ki || K >= Kc) return 0.0;

  const double a  = (K - Ki) / (Kc - Ki);
  const double g  = 1.0 - 3.0 * a * a + 2.0 * a * a * a;
  const double dg = (6.0 * a * a - 6.0 * a) / (Kc - Ki);

  return (Ki / (K * K)) * g - (Ki / K) * dg;
}

// Multilinear: the stress stays at ft (perfect softening) up to Kp
// and then drops linearly to zero at Kc.

double multilinear(double Ki, double Kp, double Kc, double K)
{
  if (K < Ki)  return 0.0;
  if (K <= Kp) return 1.0 - Ki / K;
  if (K >= Kc) return 1.0;

  return 1.0 - (Ki / K) * (Kc - K) / (Kc - Kp);
}

double dMultilinear(double Ki, double Kp, double Kc, double K)
{
  if (K < Ki || K >= Kc) return 0.0;
  if (K <= Kp)           return Ki / (K * K);

  return Ki * Kc / (K * K * (Kc - Kp));
}
}

//=======================================================================
//   class DamageMaterial
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  DamageMaterial::SOFTENING_PROP  = "softening";
const char*  DamageMaterial::EQUISTRAIN_PROP = "eqvStrain";
const char*  DamageMaterial::KAPPAI_PROP     = "kappaI";
const char*  DamageMaterial::KAPPAP_PROP     = "kappaP";
const char*  DamageMaterial::KAPPAC_PROP     = "kappaC";
const char*  DamageMaterial::TENSILE_PROP    = "ft";
const char*  DamageMaterial::ALPHA_PROP      = "alpha";
const char*  DamageMaterial::BETA_PROP       = "beta";
const char*  DamageMaterial::ETA_PROP        = "eta";
const char*  DamageMaterial::B_PROP          = "b";
const char*  DamageMaterial::S_PROP          = "s";
const char*  DamageMaterial::LENGTH_PROP     = "lengthScale";

const double DamageMaterial::CRITICAL_DAMAGE = 0.999;

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

DamageMaterial::DamageMaterial

  (const idx_t rank, const Properties& globdat)

    : Material(rank, globdat, SMALL_STRAIN)

{
  softening_  = Linear1;
  equiStrain_ = VonMises;

  kappaI_     = 0.0;
  kappaP_     = 0.0;
  kappaC_     = 0.0;
  alpha_      = 0.0;
  beta_       = 0.0;
  b_          = 0.0;
  s_          = 0.0;
  eta_        = 1.0;
  c_          = 0.0;

  elasticMat_ = newInstance<HookeMaterial>(rank, globdat);

  updateConfig();
}

DamageMaterial::~DamageMaterial()
{}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void DamageMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  Material   ::configure(props, globdat);
  elasticMat_->configure(props, globdat);

  // Damage threshold: kappaI, or the tensile strength ft

  if (! props.find(kappaI_, KAPPAI_PROP, 0.0, maxOf(kappaI_)))
  {
    double ft = 0.0;

    props.get(ft, TENSILE_PROP, 0.0, maxOf(ft));

    kappaI_ = ft / elasticMat_->getYoung();
  }

  props.find(c_, LENGTH_PROP, 0.0, maxOf(c_));

  // Softening law and its parameters

  String softening;

  props.get(softening, SOFTENING_PROP);

  // kappaC must exceed kappaI for the laws that use it

  auto getKappaC = [&]()
  {
    props.get(kappaC_, KAPPAC_PROP, 0.0, maxOf(kappaC_));

    if (kappaC_ <= kappaI_)
    {
      props.propertyError(
        KAPPAC_PROP,
        String::format("kappaC (%g) must be larger than kappaI (%g)",
                       kappaC_, kappaI_)
      );
    }
  };

  if      (softening == "perfect")
  {
    softening_ = Perfect;
  }
  else if (softening == "linear1")
  {
    softening_ = Linear1;
    getKappaC();
  }
  else if (softening == "linear2")
  {
    softening_ = Linear2;
    getKappaC();
  }
  else if (softening == "exponential1")
  {
    softening_ = Exponential1;
    props.get(alpha_, ALPHA_PROP, 0.0, 1.0);
    props.get(beta_,  BETA_PROP,  0.0, maxOf(beta_));
  }
  else if (softening == "exponential2")
  {
    softening_ = Exponential2;
    getKappaC();
  }
  else if (softening == "power")
  {
    softening_ = Power;
    getKappaC();
    props.get(alpha_, ALPHA_PROP, 0.0, maxOf(alpha_));
    props.get(beta_,  BETA_PROP,  0.0, maxOf(beta_));
  }
  else if (softening == "hyperbolic")
  {
    softening_ = Hyperbolic;
    props.get(b_, B_PROP, 0.0, maxOf(b_));
  }
  else if (softening == "expoEnergy")
  {
    softening_ = ExpoEnergy;
    props.get(kappaC_, KAPPAC_PROP, 0.0, maxOf(kappaC_));
    props.get(s_,      S_PROP,      0.0, maxOf(s_));

    if (kappaC_ <= 0.0)
    {
      props.propertyError(KAPPAC_PROP, "kappaC must be positive");
    }
  }
  else if (softening == "polynomial")
  {
    softening_ = Polynomial;
    getKappaC();
  }
  else if (softening == "multilinear")
  {
    softening_ = Multilinear;
    props.get(kappaP_, KAPPAP_PROP, kappaI_, maxOf(kappaP_));
    props.get(kappaC_, KAPPAC_PROP, 0.0,     maxOf(kappaC_));

    if (kappaC_ <= kappaP_)
    {
      props.propertyError(
        KAPPAC_PROP,
        String::format("kappaC (%g) must be larger than kappaP (%g)",
                       kappaC_, kappaP_)
      );
    }
  }
  else
  {
    props.propertyError(
      SOFTENING_PROP,
      "invalid softening law: " + softening +
      " (should be perfect, linear1, linear2, exponential1, "
      "exponential2, power, hyperbolic, expoEnergy, polynomial "
      "or multilinear)"
    );
  }

  // Equivalent strain

  String equiStrain;

  props.get(equiStrain, EQUISTRAIN_PROP);

  if      (equiStrain == "vonMises")
  {
    equiStrain_ = VonMises;
    props.get(eta_, ETA_PROP, 0.0, maxOf(eta_));

    if (eta_ <= 0.0)
    {
      props.propertyError(ETA_PROP, "eta must be positive");
    }
  }
  else if (equiStrain == "Mazars")
  {
    equiStrain_ = Mazars;
  }
  else if (equiStrain == "Energy")
  {
    equiStrain_ = StrainEnergy;
  }
  else
  {
    props.propertyError(
      EQUISTRAIN_PROP,
      "invalid equivalent strain: " + equiStrain +
      " (should be Mazars, vonMises or Energy)"
    );
  }

  updateConfig();
}

//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void DamageMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  elasticMat_->getConfig(conf, globdat);

  conf.set(SOFTENING_PROP,  softeningName_(softening_));
  conf.set(EQUISTRAIN_PROP, equiStrainName_(equiStrain_));
  conf.set(KAPPAI_PROP,     kappaI_);

  switch (softening_)
  {
  case Linear1:
  case Linear2:
  case Exponential2:
  case Polynomial:
    conf.set(KAPPAC_PROP, kappaC_);
    break;

  case Exponential1:
    conf.set(ALPHA_PROP, alpha_);
    conf.set(BETA_PROP,  beta_);
    break;

  case Power:
    conf.set(KAPPAC_PROP, kappaC_);
    conf.set(ALPHA_PROP,  alpha_);
    conf.set(BETA_PROP,   beta_);
    break;

  case Hyperbolic:
    conf.set(B_PROP, b_);
    break;

  case ExpoEnergy:
    conf.set(KAPPAC_PROP, kappaC_);
    conf.set(S_PROP,      s_);
    break;

  case Multilinear:
    conf.set(KAPPAP_PROP, kappaP_);
    conf.set(KAPPAC_PROP, kappaC_);
    break;

  default:
    break;
  }

  if (equiStrain_ == VonMises)
  {
    conf.set(ETA_PROP, eta_);
  }

  conf.set(LENGTH_PROP, c_);
}

//-----------------------------------------------------------------------
//   updateConfig
//-----------------------------------------------------------------------

void DamageMaterial::updateConfig()

{
  elasticMat_->updateConfig();

  const idx_t  n  = STRAIN_COUNTS[rank_];
  const double nu = elasticMat_->getPoisson();

  elasticMod_.ref(elasticMat_->getStiffMat().clone());

  vonMisesEqv_.init(eta_, nu);

  // Map from the strain vector to the 3D strain vector
  // {xx, yy, zz, gxy, gyz, gzx}

  toFull_.resize(6, n);
  toFull_ = 0.0;

  if (rank_ == 1)
  {
    // uniaxial stress: lateral strains -nu eps_xx

    toFull_(0, 0) =  1.0;
    toFull_(1, 0) = -nu;
    toFull_(2, 0) = -nu;
  }
  else if (rank_ == 2)
  {
    toFull_(0, 0) = 1.0;
    toFull_(1, 1) = 1.0;
    toFull_(3, 3) = 1.0;

    if (elasticMat_->getState() == PlaneStress)
    {
      // eps_zz = -nu/(1-nu) (eps_xx + eps_yy)

      toFull_(2, 0) = toFull_(2, 1) = -nu / (1.0 - nu);
    }
    else
    {
      toFull_(2, 2) = 1.0;
    }
  }
  else
  {
    for (idx_t i = 0; i < 6; i++)
    {
      toFull_(i, i) = 1.0;
    }
  }
}

//-----------------------------------------------------------------------
//   update (local damage)
//-----------------------------------------------------------------------

void DamageMaterial::update

  (Vector&       stress,
   Matrix&       stiff,
   const Vector& strain0,
   const Vector& strain,
   const double& time0,
   const double& time,
   const double& temp0,
   const double& temp,
   const idx_t   ipoint)

{
  const double kappa = updateHistory_(getEquiStrain(strain), ipoint);
  const double omega = damageEvolution(kappa);

  Vector       effStress(strain.size());

  matmul(effStress, elasticMod_, strain);

  stress = (1.0 - omega) * effStress;
  stiff  = (1.0 - omega) * elasticMod_;

  // Consistent tangent: - domega/dkappa (D eps) (x) d eps_eq / d eps

  if (loading_[ipoint])
  {
    stiff -= getdOmegadKappa(kappa) *
             matmul(effStress, getdEpsBardEps(strain));
  }
}

//-----------------------------------------------------------------------
//   updateNonlocal
//-----------------------------------------------------------------------

void DamageMaterial::updateNonlocal

  (Vector&       stress,
   Matrix&       stiff,
   const Vector& strain,
   const double  eqvStrain,
   const idx_t   ipoint)

{
  const double kappa = updateHistory_(eqvStrain, ipoint);
  const double omega = damageEvolution(kappa);

  // Secant stiffness only; the coupling terms of the tangent are
  // added by the finite element model.

  stiff = (1.0 - omega) * elasticMod_;

  matmul(stress, stiff, strain);
}

//-----------------------------------------------------------------------
//   updateHistory_
//-----------------------------------------------------------------------

double DamageMaterial::updateHistory_

  (const double eqvStrain,
   const idx_t  ipoint)

{
  const double kappa0 = kappa0_[ipoint];
  const double f      = eqvStrain - kappa0;

  double kappa;
  bool   load;

  if (f == 0.0)
  {
    // At the start of a step (the converged state), keep the
    // loading state of the last step.

    kappa = kappa0;
    load  = loading0_[ipoint];
  }
  else if (f > 0.0)
  {
    kappa = eqvStrain;
    load  = (kappa >= kappaI_);
  }
  else
  {
    kappa = kappa0;
    load  = false;
  }

  kappa_  [ipoint] = kappa;
  loading_[ipoint] = load;

  return kappa;
}

//-----------------------------------------------------------------------
//   allocPoints, pointCount
//-----------------------------------------------------------------------

void DamageMaterial::allocPoints

  (const idx_t npoints)

{
  kappa0_  .resize(npoints);
  kappa_   .resize(npoints);
  loading0_.resize(npoints);
  loading_ .resize(npoints);

  kappa0_   = 0.0;
  kappa_    = 0.0;
  loading0_ = false;
  loading_  = false;
}

idx_t DamageMaterial::pointCount() const

{
  return kappa_.size();
}

//-----------------------------------------------------------------------
//   commit, cancel
//-----------------------------------------------------------------------

void DamageMaterial::commit()

{
  // Copy (not swap): the current values stay valid for output after
  // the commit.

  kappa0_   = kappa_;
  loading0_ = loading_;
}

void DamageMaterial::cancel()

{
  kappa_   = kappa0_;
  loading_ = loading0_;
}

//-----------------------------------------------------------------------
//   isLoading, wasLoading
//-----------------------------------------------------------------------

bool DamageMaterial::isLoading

  (const idx_t ipoint) const

{
  return loading_[ipoint];
}

bool DamageMaterial::wasLoading

  (const idx_t ipoint) const

{
  return loading0_[ipoint];
}

//-----------------------------------------------------------------------
//  clone
//-----------------------------------------------------------------------

Ref<Material> DamageMaterial::clone() const

{
  Ref<DamageMaterial> mat = newInstance<DamageMaterial>(*this);

  // The copy constructor shares the arrays; give the clone its own.

  mat->elasticMat_ = dynamicCast<HookeMaterial>(elasticMat_->clone());
  mat->elasticMod_.ref(elasticMod_.clone());
  mat->toFull_    .ref(toFull_    .clone());
  mat->kappa0_    .ref(kappa0_    .clone());
  mat->kappa_     .ref(kappa_     .clone());
  mat->loading0_  .ref(loading0_  .clone());
  mat->loading_   .ref(loading_   .clone());

  return mat;
}

//-----------------------------------------------------------------------
//   giveHistory, giveOmega, giveElasticMatrix
//-----------------------------------------------------------------------

double DamageMaterial::giveHistory

  (const idx_t ipoint) const

{
  return kappa_[ipoint];
}

double DamageMaterial::giveOmega

  (const idx_t ipoint) const

{
  return damageEvolution(kappa_[ipoint]);
}

Vector DamageMaterial::giveOmega() const

{
  const idx_t n = kappa_.size();

  Vector omega(n);

  for (idx_t i = 0; i < n; i++)
  {
    omega[i] = damageEvolution(kappa_[i]);
  }

  return omega;
}

Matrix DamageMaterial::giveElasticMatrix() const

{
  return elasticMod_;
}

//-----------------------------------------------------------------------
//   getEquiStrain, getdEpsBardEps
//-----------------------------------------------------------------------

double DamageMaterial::getEquiStrain

  (const Vector& strain) const

{
  if (equiStrain_ == StrainEnergy)
  {
    return 0.5 * dot(strain, matmul(elasticMod_, strain));
  }

  Vector e6(6);

  matmul(e6, toFull_, strain);

  return equiStrain3D_(e6, nullptr);
}

Vector DamageMaterial::getdEpsBardEps

  (const Vector& strain) const

{
  Vector ret(strain.size());

  if (equiStrain_ == StrainEnergy)
  {
    matmul(ret, elasticMod_, strain);
    return ret;
  }

  Vector e6(6);
  Vector deq6(6);

  matmul(e6, toFull_, strain);

  equiStrain3D_(e6, &deq6);

  // chain rule: d eq / d strain = toFull^T d eq / d e6

  matmul(ret, toFull_.transpose(), deq6);

  return ret;
}

//-----------------------------------------------------------------------
//   equiStrain3D_
//-----------------------------------------------------------------------

// e6 = {xx, yy, zz, gxy, gyz, gzx} with engineering shear. The
// derivative is with respect to these six components; for a shear
// component d/dg_ij equals the tensor component of d/d eps.

double DamageMaterial::equiStrain3D_

  (const Vector& e6,
   Vector*       deq) const

{
  if (equiStrain_ == VonMises)
  {
    const double I1 = e6[0] + e6[1] + e6[2];
    const double m  = I1 / 3.0;

    // deviator (tensor components)

    Vector s(6);

    s[0] = e6[0] - m;
    s[1] = e6[1] - m;
    s[2] = e6[2] - m;
    s[3] = 0.5 * e6[3];
    s[4] = 0.5 * e6[4];
    s[5] = 0.5 * e6[5];

    const double J2 = 0.5 * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2])
                      + s[3] * s[3] + s[4] * s[4] + s[5] * s[5];

    if (deq)
    {
      Vector dI1(6);

      dI1    = 0.0;
      dI1[0] = dI1[1] = dI1[2] = 1.0;

      // dJ2/de6 = deviator (tensor components)

      *deq = vonMisesEqv_(dI1, s, I1, J2);
    }

    return vonMisesEqv_(I1, J2);
  }

  // Mazars: sqrt of the sum of the squared positive principal
  // strains, i.e. the norm of the positive part <eps> of the strain
  // tensor. Its derivative is <eps> / eq, which is also valid for
  // repeated principal strains.

  Tuple<double, 3, 3> eps;
  Tuple<double, 3, 3> evecs;
  Tuple<double, 3>    evals;

  eps(0, 0) = e6[0];
  eps(1, 1) = e6[1];
  eps(2, 2) = e6[2];
  eps(0, 1) = eps(1, 0) = 0.5 * e6[3];
  eps(1, 2) = eps(2, 1) = 0.5 * e6[4];
  eps(2, 0) = eps(0, 2) = 0.5 * e6[5];

  EigenUtils::symSolve(evals, evecs, eps);

  double eq = 0.0;

  for (int k = 0; k < 3; k++)
  {
    const double x = std::max(evals[k], 0.0);

    eq += x * x;
  }

  eq = std::sqrt(eq);

  if (deq)
  {
    *deq = 0.0;

    if (eq > 0.0)
    {
      // positive part of the strain tensor (eigenvectors are the
      // columns of evecs)

      Tuple<double, 3, 3> pos;

      pos = 0.0;

      for (int k = 0; k < 3; k++)
      {
        const double x = std::max(evals[k], 0.0);

        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++)
          {
            pos(i, j) += x * evecs(i, k) * evecs(j, k);
          }
      }

      (*deq)[0] = pos(0, 0) / eq;
      (*deq)[1] = pos(1, 1) / eq;
      (*deq)[2] = pos(2, 2) / eq;
      (*deq)[3] = pos(0, 1) / eq;
      (*deq)[4] = pos(1, 2) / eq;
      (*deq)[5] = pos(2, 0) / eq;
    }
  }

  return eq;
}

//-----------------------------------------------------------------------
//   damageEvolution, getdOmegadKappa
//-----------------------------------------------------------------------

double DamageMaterial::damageEvolution

  (const double k) const

{
  double omega = 0.0;

  switch (softening_)
  {
  case Perfect:
    omega = perfect(kappaI_, k);
    break;

  case Linear1:
    omega = linear1(kappaI_, kappaC_, k);
    break;

  case Linear2:
    omega = linear2(kappaI_, kappaC_, k);
    break;

  case Exponential1:
    omega = exponential1(kappaI_, alpha_, beta_, k);
    break;

  case Exponential2:
    omega = exponential2(kappaI_, kappaC_, k);
    break;

  case Power:
    omega = power(kappaI_, kappaC_, alpha_, beta_, k);
    break;

  case Hyperbolic:
    omega = hyperbolic(kappaI_, b_, k);
    break;

  case ExpoEnergy:
    omega = expoEnergy(kappaI_, kappaC_, s_, k);
    break;

  case Polynomial:
    omega = polynomial(kappaI_, kappaC_, k);
    break;

  case Multilinear:
    omega = multilinear(kappaI_, kappaP_, kappaC_, k);
    break;
  }

  return std::min(omega, CRITICAL_DAMAGE);
}

double DamageMaterial::getdOmegadKappa

  (const double k) const

{
  // Zero where omega is capped at CRITICAL_DAMAGE

  if (k < kappaI_ || damageEvolution(k) >= CRITICAL_DAMAGE)
  {
    return 0.0;
  }

  switch (softening_)
  {
  case Perfect:
    return dPerfect(kappaI_, k);

  case Linear1:
    return dLinear1(kappaI_, kappaC_, k);

  case Linear2:
    return dLinear2(kappaI_, kappaC_, k);

  case Exponential1:
    return dExponential1(kappaI_, alpha_, beta_, k);

  case Exponential2:
    return dExponential2(kappaI_, kappaC_, k);

  case Power:
    return dPower(kappaI_, kappaC_, alpha_, beta_, k);

  case Hyperbolic:
    return dHyperbolic(kappaI_, b_, k);

  case ExpoEnergy:
    return dExpoEnergy(kappaI_, kappaC_, s_, k);

  case Polynomial:
    return dPolynomial(kappaI_, kappaC_, k);

  case Multilinear:
    return dMultilinear(kappaI_, kappaP_, kappaC_, k);
  }

  return 0.0;
}

//-----------------------------------------------------------------------
//   softeningName_, equiStrainName_
//-----------------------------------------------------------------------

const char* DamageMaterial::softeningName_

  (const SofteningLaw law)

{
  switch (law)
  {
  case Perfect:      return "perfect";
  case Linear1:      return "linear1";
  case Linear2:      return "linear2";
  case Exponential1: return "exponential1";
  case Exponential2: return "exponential2";
  case Power:        return "power";
  case Hyperbolic:   return "hyperbolic";
  case ExpoEnergy:   return "expoEnergy";
  case Polynomial:   return "polynomial";
  case Multilinear:  return "multilinear";
  }

  return "";
}

const char* DamageMaterial::equiStrainName_

  (const EquiStrainDef def)

{
  switch (def)
  {
  case Mazars:       return "Mazars";
  case VonMises:     return "vonMises";
  case StrainEnergy: return "Energy";
  }

  return "";
}
