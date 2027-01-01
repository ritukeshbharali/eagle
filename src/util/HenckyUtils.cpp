/** @file HenckyUtils.cpp
 *  @brief Kinematics of the logarithmic (Hencky) strain.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [30 December 2026] First version. (RB)
 */

#include <cmath>

#include <jem/base/Exception.h>
#include <jem/base/String.h>
#include <jem/numeric/algebra/EigenUtils.h>

#include "util/HenckyUtils.h"

using jem::String;

//=======================================================================
//   local data and functions
//=======================================================================

namespace
{

typedef double Tensor[3][3];

/// Tensor indices of the Voigt components xx, yy, zz, xy, yz, zx.
const int VI[6] = { 0, 1, 2, 0, 1, 2 };
const int VJ[6] = { 0, 1, 2, 1, 2, 0 };

/// c = q a q^T
void rotate ( Tensor c, const Tensor q, const Tensor a )
{
  Tensor t;

  for ( int i = 0; i < 3; i++ )
  {
    for ( int j = 0; j < 3; j++ )
    {
      t[i][j] = q[i][0] * a[0][j] + q[i][1] * a[1][j] + q[i][2] * a[2][j];
    }
  }

  for ( int i = 0; i < 3; i++ )
  {
    for ( int j = 0; j < 3; j++ )
    {
      c[i][j] = t[i][0] * q[j][0] + t[i][1] * q[j][1] + t[i][2] * q[j][2];
    }
  }
}

/// Tensor of a Voigt vector; `shear` scales the shear components.
void toTensor ( Tensor a, const Vector& v, const double shear )
{
  for ( int i = 0; i < 3; i++ )
  {
    for ( int j = 0; j < 3; j++ )
    {
      a[i][j] = 0.0;
    }
  }

  for ( int k = 0; k < (int) v.size(); k++ )
  {
    a[VI[k]][VJ[k]] = a[VJ[k]][VI[k]] = (k < 3 ? 1.0 : shear) * v[k];
  }
}

/// Voigt vector of a symmetric tensor; `shear` scales the shear components.
void toVoigt ( const Vector& v, const Tensor a, const double shear )
{
  for ( int k = 0; k < (int) v.size(); k++ )
  {
    v[k] = (k < 3 ? 1.0 : shear) * a[VI[k]][VJ[k]];
  }
}

/// Voigt strain of sum_a ln(lambda_a) q_a x q_a, q_a the columns of q.
void logStrain ( const Vector& v, const double* lambda, const Tensor q )
{
  Tensor h = { { 0.0 } };
  Tensor e;

  for ( int a = 0; a < 3; a++ )
  {
    h[a][a] = std::log ( lambda[a] );
  }

  rotate  ( e, q, h );
  toVoigt ( v, e, 2.0 );
}

} // namespace

//=======================================================================
//   class HenckyKinematics
//=======================================================================

//-----------------------------------------------------------------------
//   constructor
//-----------------------------------------------------------------------

HenckyKinematics::HenckyKinematics () : J_ ( 1.0 )
{
  for ( int i = 0; i < 3; i++ )
  {
    lambda_[i] = 1.0;

    for ( int j = 0; j < 3; j++ )
    {
      N_[i][j] = n_[i][j] = R_[i][j] = (i == j) ? 1.0 : 0.0;
    }
  }
}

//-----------------------------------------------------------------------
//   setDefGrad
//-----------------------------------------------------------------------

void HenckyKinematics::setDefGrad

  ( const Matrix&  F,
    const double   f33 )

{
  using jem::numeric::EigenUtils;

  const int rank = (int) F.size(0);

  JEM_PRECHECK ( rank == 2 || rank == 3 );

  Tensor f = { { 0.0 } };

  f[2][2] = f33;

  for ( int i = 0; i < rank; i++ )
  {
    for ( int j = 0; j < rank; j++ )
    {
      f[i][j] = F(i,j);
    }
  }

  J_ = f[0][0] * (f[1][1] * f[2][2] - f[1][2] * f[2][1])
     - f[0][1] * (f[1][0] * f[2][2] - f[1][2] * f[2][0])
     + f[0][2] * (f[1][0] * f[2][1] - f[1][1] * f[2][0]);

  // Also catches NaN

  if ( ! (J_ > 0.0) )
  {
    throw jem::Exception (
      JEM_FUNC,
      String::format ( "det F = %g; an element is turned inside out", J_ )
    );
  }

  // Principal stretches and directions from C = F^T F

  Mat3 C;
  Mat3 evecs;
  Vec3 evals;

  for ( int i = 0; i < 3; i++ )
  {
    for ( int j = 0; j < 3; j++ )
    {
      C(i,j) = f[0][i] * f[0][j] + f[1][i] * f[1][j] + f[2][i] * f[2][j];
    }
  }

  EigenUtils::symSolve ( evals, evecs, C );

  for ( int a = 0; a < 3; a++ )
  {
    lambda_[a] = std::sqrt ( evals[a] );

    for ( int i = 0; i < 3; i++ )
    {
      N_[i][a] = evecs(i,a);
    }
  }

  // n_a = F N_a / lambda_a and R = sum_a n_a x N_a

  for ( int i = 0; i < 3; i++ )
  {
    for ( int a = 0; a < 3; a++ )
    {
      n_[i][a] = ( f[i][0] * N_[0][a] +
                   f[i][1] * N_[1][a] +
                   f[i][2] * N_[2][a] ) / lambda_[a];
    }
  }

  for ( int i = 0; i < 3; i++ )
  {
    for ( int j = 0; j < 3; j++ )
    {
      R_[i][j] = n_[i][0] * N_[j][0] +
                 n_[i][1] * N_[j][1] +
                 n_[i][2] * N_[j][2];
    }
  }
}

//-----------------------------------------------------------------------
//   getMaterialStrain, getSpatialStrain
//-----------------------------------------------------------------------

void HenckyKinematics::getMaterialStrain

  ( const Vector&  strain ) const

{
  logStrain ( strain, lambda_, N_ );
}

void HenckyKinematics::getSpatialStrain

  ( const Vector&  strain ) const

{
  logStrain ( strain, lambda_, n_ );
}

//-----------------------------------------------------------------------
//   rotateStress
//-----------------------------------------------------------------------

void HenckyKinematics::rotateStress

  ( const Vector&  sigma,
    const Vector&  sigHat ) const

{
  Tensor s, t;

  toTensor ( s, sigHat, 1.0 );
  rotate   ( t, R_, s );
  toVoigt  ( sigma, t, 1.0 );
}

//-----------------------------------------------------------------------
//   getSpatialTangent
//-----------------------------------------------------------------------

void HenckyKinematics::getSpatialTangent

  ( const Matrix&  c,
    const Vector&  sigma,
    const Matrix&  dHat ) const

{
  const int n = (int) sigma.size();

  Tensor  g;    // d(ln U)   = g * d in the principal frame
  Tensor  w;    // dR R^T    = w * d in the principal frame
  Tensor  s;

  for ( int a = 0; a < 3; a++ )
  {
    for ( int b = 0; b < 3; b++ )
    {
      const double la = lambda_[a];
      const double lb = lambda_[b];

      // (ln la^2 - ln lb^2) / (la^2 - lb^2), also for la -> lb

      const double x = (la - lb) * (la + lb) / (lb * lb);
      const double q = std::fabs(x) < 1.0e-8 ? 1.0 - 0.5 * x
                                             : std::log1p(x) / x;

      g[a][b] = q * la / lb;
      w[a][b] = (lb - la) / (la + lb);
    }
  }

  toTensor ( s, sigma, 1.0 );

  // Column k of c is the response to a unit Voigt strain rate k

  for ( int k = 0; k < n; k++ )
  {
    const int  p = VI[k];
    const int  r = VJ[k];

    Tensor  d = { { 0.0 } };
    Tensor  h, o, t, dh, om, ds;

    d[p][r] += 0.5;
    d[r][p] += 0.5;

    // d in the principal frame: n^T d n

    for ( int a = 0; a < 3; a++ )
    {
      for ( int b = 0; b < 3; b++ )
      {
        const double dab = 0.5 * (n_[p][a] * n_[r][b] + n_[r][a] * n_[p][b]);

        h[a][b] = g[a][b] * dab;
        o[a][b] = w[a][b] * dab;
      }
    }

    rotate ( dh, N_, h );
    rotate ( om, n_, o );

    // Rate of the material stress, rotated: R (dHat : d ln U) R^T

    double  dhv[6];

    for ( int j = 0; j < n; j++ )
    {
      dhv[j] = (j < 3 ? 1.0 : 2.0) * dh[VI[j]][VJ[j]];
    }

    for ( int i = 0; i < 3; i++ )
    {
      for ( int j = 0; j < 3; j++ )
      {
        t[i][j] = 0.0;
      }
    }

    for ( int i = 0; i < n; i++ )
    {
      double v = 0.0;

      for ( int j = 0; j < n; j++ )
      {
        v += dHat(i,j) * dhv[j];
      }

      t[VI[i]][VJ[i]] = t[VJ[i]][VI[i]] = v;
    }

    rotate ( ds, R_, t );

    const double tr = (k < 3) ? 1.0 : 0.0;

    for ( int i = 0; i < n; i++ )
    {
      const int  ii = VI[i];
      const int  jj = VJ[i];

      double v = ds[ii][jj] + tr * s[ii][jj];

      for ( int m = 0; m < 3; m++ )
      {
        v += (om[ii][m] - d[ii][m]) * s[m][jj]
           - s[ii][m] * (om[m][jj] + d[m][jj]);
      }

      c(i,k) = v;
    }
  }
}
