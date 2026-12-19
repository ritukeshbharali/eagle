/** @file TestUtils.h
 *  @brief Shared helpers of the eagle unit test programs.
 *
 *  - check(), checkTrue(), throws(): report one check and count the
 *    failures; finish() prints the count and returns the exit status.
 *  - makeVector(): a jive Vector from a list of numbers.
 *
 *  TestFixture.h adds the mesh and model fixture for the tests of
 *  models and modules.
 *
 *  Header only.
 *
 *  Updates (when, what and who)
 *     - [17 December 2026] Created. (RB)
 */

#ifndef EAGLE_TEST_UTILS_H
#define EAGLE_TEST_UTILS_H

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <string>

#include <jem/base/Error.h>
#include <jem/base/Exception.h>
#include <jem/base/System.h>
#include <jem/util/Properties.h>
#include <jive/Array.h>

namespace test
{

using jem::idx_t;
using jem::Ref;
using jem::String;
using jem::System;
using jem::util::Properties;
using jive::IdxVector;
using jive::Matrix;
using jive::Vector;
using jive::StringVector;

//-----------------------------------------------------------------------
//   checks
//-----------------------------------------------------------------------

/// Number of failed checks of the program.

inline int& failures()
{
  static int count = 0;

  return count;
}

/// Passes if |value - expected| <= tol (1 + |expected|).

inline void check

  (const std::string& what, double value, double expected,
   double tol = 1.0e-9)

{
  const bool ok = std::abs(value - expected) <= tol * (1.0 + std::abs(expected));

  System::out() << (ok ? "  [ OK ] " : "  [FAIL] ") << what.c_str()
                << " = " << value << " (expected " << expected << ")\n";

  if (! ok)
  {
    failures()++;
  }
}

/// Passes if ok is true.

inline void checkTrue (const std::string& what, bool ok)
{
  System::out() << (ok ? "  [ OK ] " : "  [FAIL] ") << what.c_str() << "\n";

  if (! ok)
  {
    failures()++;
  }
}

/// True if f() throws a jem exception.

template <class F>
inline bool throws (F f)
{
  try
  {
    f();
  }
  catch (const jem::Throwable&)
  {
    return true;
  }

  return false;
}

/// Print a title above a set of checks.

inline void section (const char* title)
{
  System::out() << title << "\n";
}

/// Run one group of checks; an unexpected exception is a failure of
/// the group, and the next groups still run.

template <class F>
inline void block (const char* title, F f)
{
  System::out() << title << "\n";

  try
  {
    f();
  }
  catch (const jem::Throwable& ex)
  {
    System::out() << "  [FAIL] unexpected exception: "
                  << ex.name() << ": " << ex.what() << "\n";
    failures()++;
  }
}

/// Print the failure count; the exit status of main().

inline int finish ()
{
  System::out() << "\n" << failures() << " failure(s)\n";

  return failures() == 0 ? 0 : 1;
}

/// Run the tests in f, turning an unexpected exception into a failure.

template <class F>
inline int run (F f)
{
  try
  {
    f();
  }
  catch (const jem::Throwable& ex)
  {
    System::out() << "  [FAIL] unexpected exception: "
                  << ex.name() << ": " << ex.what() << "\n";
    failures()++;
  }

  return finish();
}

//-----------------------------------------------------------------------
//   arrays
//-----------------------------------------------------------------------

/// A Vector from a list of numbers.

inline Vector makeVector (std::initializer_list<double> values)
{
  Vector v((idx_t) values.size());
  idx_t  i = 0;

  for (double x : values)
  {
    v[i++] = x;
  }

  return v;
}

/// An IdxVector from a list of numbers.

inline IdxVector makeIdx (std::initializer_list<idx_t> values)
{
  IdxVector v((idx_t) values.size());
  idx_t     i = 0;

  for (idx_t x : values)
  {
    v[i++] = x;
  }

  return v;
}

/// A StringVector from a list of strings.

inline StringVector strings (std::initializer_list<const char*> values)
{
  StringVector v((idx_t) values.size());
  idx_t        i = 0;

  for (const char* s : values)
  {
    v[i++] = s;
  }

  return v;
}

/// Largest absolute entry (0 for an empty array).

inline double maxAbs (const Vector& v)
{
  double m = 0.0;

  for (idx_t i = 0; i < v.size(); i++)
  {
    m = std::max(m, std::abs(v[i]));
  }

  return m;
}

/// Largest absolute entry of a matrix.

inline double maxAbs (const Matrix& a)
{
  double m = 0.0;

  for (idx_t j = 0; j < a.size(1); j++)
  {
    for (idx_t i = 0; i < a.size(0); i++)
    {
      m = std::max(m, std::abs(a(i, j)));
    }
  }

  return m;
}

} // namespace test

#endif
