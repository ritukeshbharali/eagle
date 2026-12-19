/** @file ParallelUtils.h
 *  @brief Helper for vectors that are assembled by the elements of each
 *         process separately.
 *
 *  Updates (when, what and who)
 *     - [19 December 2026] Created. (RB)
 */

#ifndef PARALLEL_UTILS_H
#define PARALLEL_UTILS_H

#include <jem/util/Properties.h>
#include <jive/Array.h>
#include <jive/mp/BorderSet.h>
#include <jive/mp/VectorExchanger.h>
#include <jive/util/DofSpace.h>

/**
 * @brief Add the contributions of all processes to the shared DOFs.
 *
 * jive does this for the internal and external force vectors only. No
 * effect in a serial run. All processes must call it.
 *
 * @param[in,out] vec      vector with a value for each local DOF
 * @param[in]     dofs     DOF space
 * @param[in]     globdat  global data
 */

inline void exchangeBorders

  (const jive::Vector&                    vec,
   const jem::Ref<jive::util::DofSpace>&  dofs,
   const jem::util::Properties&           globdat)

{
  if (jive::mp::BorderSet::hasBorders(dofs->getItems(), globdat))
  {
    jive::mp::VectorExchanger::get(dofs, globdat)->exchange(vec);
  }
}

#endif
