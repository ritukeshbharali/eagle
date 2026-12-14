/** @file MiehePhaseMaterial.cpp
 *  @brief Phase-field fracture material with the Miehe spectral split.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 05 August 2022
 *
 *  Updates (when, what and who)
 *     - [09 December 2022] Added Setters and a function updateConfig
 *       to update private members. (RB)
 *     - [05 December 2026] Ported from falcon; see
 *       MiehePhaseMaterial.h. (RB)
 */

#include <cmath>

#include <jem/base/Array.h>
#include <jem/base/limits.h>
#include <jem/numeric/algebra/EigenUtils.h>
#include <jem/util/Properties.h>

#include "materials/research/phasefield/MiehePhaseMaterial.h"
#include "util/Constants.h"
#include "util/MathUtils.h"
#include "util/TensorUtils.h"

using namespace jem;
using namespace tensorUtils;

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* MiehePhaseMaterial::YOUNG_PROP   = "young";
const char* MiehePhaseMaterial::POISSON_PROP = "poisson";

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

MiehePhaseMaterial::MiehePhaseMaterial

  (const idx_t rank, const Properties& globdat)

    : PhaseFractureMaterial(rank, globdat, SMALL_STRAIN)

{
  JEM_PRECHECK(rank == 2 || rank == 3);

  young_   = 1.0;
  poisson_ = 0.0;

  I2_.resize(3, 3);
  I2_ = 0.0;

  for (idx_t i = 0; i < 3; i++)
  {
    I2_(i, i) = 1.0;
  }

  I4_.resize(3, 3, 3, 3);
  I4_ = getSymI4(3);

  updateConfig();
}


MiehePhaseMaterial::~MiehePhaseMaterial()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void MiehePhaseMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  Material::configure(props, globdat);

  props.get(young_,   YOUNG_PROP,   0.0, maxOf(young_));
  props.get(poisson_, POISSON_PROP, -0.9999999, 0.4999999);

  rejectPlaneStress_(props, "MiehePhase");

  updateConfig();
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void MiehePhaseMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  Material::getConfig(conf, globdat);

  conf.set(YOUNG_PROP,   young_);
  conf.set(POISSON_PROP, poisson_);
}


//-----------------------------------------------------------------------
//   updateConfig
//-----------------------------------------------------------------------

void MiehePhaseMaterial::updateConfig()
{
  mu_     = young_ / (2.0 * (1.0 + poisson_));
  lambda_ = young_ * poisson_ / ((1.0 + poisson_) * (1.0 - 2.0 * poisson_));
}


//-----------------------------------------------------------------------
//   updateSplit
//-----------------------------------------------------------------------

double MiehePhaseMaterial::updateSplit

  (Vector&       stressP,
   Vector&       stressN,
   Matrix&       stiffP,
   Matrix&       stiffN,
   const Vector& strain,
   const idx_t   ipoint)

{
  const int n = (int) STRAIN_COUNTS[rank_];

  // Strain tensor (3x3; in 2D eps_zz is slot 2 of the vector)

  Matrix epsT = voigt2tensorStrain(strain);

  // Positive projection P+ = d eps+ / d eps, and P- = I4 - P+

  Quadix posProj(3, 3, 3, 3);
  Quadix negProj(3, 3, 3, 3);

  getPosProj_(posProj, epsT);

  negProj = I4_ - posProj;

  // Positive and negative strains. eps+ is homogeneous of degree one
  // in eps, so eps+ = P+ : eps.

  Matrix epsP = doubleDot(posProj, epsT);
  Matrix epsN(3, 3);

  epsN = epsT - epsP;

  const double tr  = trace(epsT);
  const double trP = macaulayP(tr);
  const double trN = macaulayN(tr);

  // Stresses sigma+- = lambda \<tr eps\>+- I + 2 mu eps+-

  Matrix sigP(3, 3);
  Matrix sigN(3, 3);

  sigP = (lambda_ * trP) * I2_ + (2.0 * mu_) * epsP;
  sigN = (lambda_ * trN) * I2_ + (2.0 * mu_) * epsN;

  stressP = tensor2voigtStress(sigP, n);
  stressN = tensor2voigtStress(sigN, n);

  // Tangents D+- = lambda H(+-tr) I (x) I + 2 mu P+-

  const double hP = (tr > 0.0) ? 1.0 : 0.0;   // as in AmorPhase
  const double hN = 1.0 - hP;

  Quadix II = otimes(I2_, I2_);
  Quadix jac(3, 3, 3, 3);

  jac    = (2.0 * mu_) * posProj + (lambda_ * hP) * II;
  stiffP = tensor2voigt(jac, n);

  jac    = (2.0 * mu_) * negProj + (lambda_ * hN) * II;
  stiffN = tensor2voigt(jac, n);

  return 0.5 * lambda_ * trP * trP + mu_ * doubleDot(epsP, epsP);
}


//-----------------------------------------------------------------------
//   clone
//-----------------------------------------------------------------------

Ref<Material> MiehePhaseMaterial::clone() const
{
  return newInstance<MiehePhaseMaterial>(*this);
}


//-----------------------------------------------------------------------
//   getPosProj_
//-----------------------------------------------------------------------

/** With eps = sum e_a M_a, M_a = n_a (x) n_a:
 *
 *    P+ = sum_a H(e_a) M_a (x) M_a
 *       + sum_{a<b} 1/2 theta_ab (G_ab + G_ba),
 *
 *    theta_ab = (\<e_a\>+ - \<e_b\>+) / (e_a - e_b)   (H(e_a) if e_a = e_b)
 *    G_ab     = M_a (x)u M_b + M_a (x)l M_b
 */

void MiehePhaseMaterial::getPosProj_

  (Quadix&       posProj,
   const Matrix& strain) const

{
  using jem::numeric::EigenUtils;

  Matrix  evecs(3, 3);
  Vector  evals(3);
  Vector  epos(3);
  Vector  hpos(3);
  Matrix  work(3, 3);

  Matrix  Ma(3, 3);
  Matrix  Mb(3, 3);

  work = strain;

  EigenUtils::symSolve(evals, evecs, work);

  for (int a = 0; a < 3; a++)
  {
    epos[a] = macaulayP(evals[a]);
    hpos[a] = (evals[a] > 0.0) ? 1.0 : 0.0;
  }

  posProj = 0.0;

  for (int a = 0; a < 3; a++)
  {
    Ma       = otimes(evecs(ALL, a), evecs(ALL, a));
    posProj += hpos[a] * otimes(Ma, Ma);
  }

  for (int a = 0; a < 3; a++)
  {
    for (int b = 0; b < a; b++)
    {
      double theta;

      if (std::fabs(evals[a] - evals[b]) <= 1.0e-13)
      {
        theta = 0.5 * (hpos[a] + hpos[b]);
      }
      else
      {
        theta = (epos[a] - epos[b]) / (evals[a] - evals[b]);
      }

      Ma = otimes(evecs(ALL, a), evecs(ALL, a));
      Mb = otimes(evecs(ALL, b), evecs(ALL, b));

      posProj += (0.5 * theta) *
                 (otimesu(Ma, Mb) + otimesl(Ma, Mb) +
                  otimesu(Mb, Ma) + otimesl(Mb, Ma));
    }
  }
}
