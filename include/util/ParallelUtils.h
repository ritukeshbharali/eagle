/** @file ParallelUtils.h
 *  @brief Helpers for vectors that are assembled by the elements of each
 *         process separately, and for errors in only some processes.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [19 December 2026] Created. (RB)
 *     - [31 December 2026] runOnAll added. (RB)
 */

#ifndef PARALLEL_UTILS_H
#define PARALLEL_UTILS_H

#include <exception>

#include <jem/base/Exception.h>
#include <jem/mp/Context.h>
#include <jem/mp/utilities.h>
#include <jem/util/Properties.h>
#include <jive/Array.h>
#include <jive/mp/BorderSet.h>
#include <jive/mp/Globdat.h>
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

/**
 * @brief Run f() on all processes; an exception in one of them becomes an
 *        exception in all of them.
 *
 * Use it for the element loops: an element or material can reject the state
 * (jem::Exception), and the stepper then retries with a smaller step. This
 * only works if all processes do so. In the process where f() fails, its
 * own exception is thrown again.
 *
 * All processes must call it, and f() must not communicate.
 *
 * @param[in] globdat  global data
 * @param[in] f        function without arguments
 * @throws jem::Exception if f() throws one in any process
 */

template <class F>
inline void runOnAll

  (const jem::util::Properties&  globdat,
   const F&                      f)

{
  jem::Ref<jem::mp::Context>  mpx = jive::mp::Globdat::getMPContext(globdat);

  std::exception_ptr          error;

  if (mpx->size() == 1)
  {
    f();
    return;
  }

  try
  {
    f();
  }
  catch (const jem::Exception&)
  {
    error = std::current_exception();
  }

  const int  failed = jem::mp::allmax(*mpx, error ? mpx->myRank() : -1);

  if (error)
  {
    std::rethrow_exception(error);
  }

  if (failed >= 0)
  {
    throw jem::Exception(
      JEM_FUNC,
      jem::String::format("process %d has rejected the state", failed)
    );
  }
}

#endif
