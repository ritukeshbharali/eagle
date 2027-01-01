/*
 *  Some basic functions common to most FE models and
 *  post-processing operations are implemented. Almost
 *  all functions are built on top of codes by written
 *  by Vinh Phu Nguyen and Frans van der Meer.
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file TableUtils.h
 *  @brief Helpers that copy the columns of a jive Table into
 *         matrices and vectors.
 *
 *  Built on top of code written by Vinh Phu Nguyen and Frans van der
 *  Meer.
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#ifndef TABLE_UTILS_H
#define TABLE_UTILS_H

#include <jem/base/Array.h>
#include <jem/base/Tuple.h>
#include <jem/base/String.h>
#include <jem/base/Ref.h>

#include <jive/Array.h>
#include <jive/util/Table.h>

#include <functional>
#include <string>
#include <vector>
#include <map>

namespace jem
{
namespace util
{
class Properties;
}

namespace io
{
class PrintWriter;
}
}

using jem::Ref;
using jive::Vector;
using jive::Matrix;
using jive::Cubix;
using jive::IntVector;
using jive::IntMatrix;
using jem::Tuple;
using jem::String;
using jem::util::Properties;
using jem::io::PrintWriter;
using jive::util::Table;
using jive::StringVector;
using jem::idx_t;


/**
 * @brief 2D formulation.
 *
 * @deprecated Not used. Materials use Material::ProblemType.
 */
enum ProblemType
{
  PlaneStrain,
  PlaneStress,
  AxiSymmetric
};

// -----------------------------------------------------------------------
//   create matrix from table
// -----------------------------------------------------------------------

/**
 * @brief Copy columns of a table into a matrix.
 *
 * Row i of @p mat holds row i of the table; entries that are not set
 * in the table are zero.
 *
 * @param mat       Matrix (output), resized to rowCount x colNames.size()
 * @param t         Source table
 * @param colNames  Names of the columns to copy, in order
 */
void  matrixFromTable

  ( Matrix&                       mat,
    const Table&                  t,
    const StringVector&           colNames );

/**
 * @brief Copy columns of a table into an integer matrix, rounding
 *        each value to the nearest integer.
 *
 * @param mat   Matrix (output), resized to rowCount x number of columns
 * @param t     Source table
 * @param cols  Names of the columns to copy, separated by spaces
 */
void  matrixFromTable

  ( IntMatrix&                    mat,
    const Table&                  t,
    const String&                 cols );

/**
 * @brief Copy one column of a table into a vector.
 *
 * @param vec  Vector (output), resized to the row count of @p t
 * @param t    Source table
 * @param col  Name of the column
 */
void matrixFromTable

  ( Vector&                       vec,
    const Table&                  t,
    const String&                 col );

/**
 * @brief Copy one column of a table into an integer vector, truncating
 *        each value.
 *
 * @param vec  Vector (output), resized to the row count of @p t
 * @param t    Source table
 * @param col  Name of the column
 */
void matrixFromTable

  ( IntVector&                    vec,
    const Table&                  t,
    const String&                 col );

#endif

