/** @file DissipationUtils.h
 *  @brief Dissipated energy of the step, shared by the fracture models and
 *         the arc-length models.
 *
 *  A run can have more than one fracture model. Each of them stores its own
 *  part; the sum is available in globdat as XProps::FE_DISSIPATION.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [31 December 2026] Created. (RB)
 */

#ifndef DISSIPATION_UTILS_H
#define DISSIPATION_UTILS_H

#include <map>

#include <jem/base/Object.h>
#include <jem/util/Properties.h>

#include "util/XNames.h"

//-----------------------------------------------------------------------
//   class DissipationParts
//-----------------------------------------------------------------------

/// The energy dissipated in the step, for each model (by its address).

class DissipationParts : public jem::Object
{
 public:

  std::map<const void*, double>  parts;  ///< Last value of each model
};

//-----------------------------------------------------------------------
//   storeDissipation
//-----------------------------------------------------------------------

/**
 * @brief Store the part of one model, and update XProps::FE_DISSIPATION.
 *
 * The sum is complete once all models have stored their part. A new value
 * of a model replaces its old one.
 *
 * @param[in] globdat  global data
 * @param[in] model    the model (`this`)
 * @param[in] value    its dissipated energy, summed over all processes
 */

inline void storeDissipation

  (const jem::util::Properties&  globdat,
   const void*                   model,
   const double                  value)

{
  jem::Ref<DissipationParts>  store;
  double                      sum = 0.0;

  if (! globdat.find(store, XProps::FE_DISSIPATION_PARTS))
  {
    store = jem::newInstance<DissipationParts>();

    globdat.set(XProps::FE_DISSIPATION_PARTS, store);
  }

  store->parts[model] = value;

  for (const auto& part : store->parts)
  {
    sum += part.second;
  }

  globdat.set(XProps::FE_DISSIPATION, sum);
}

//-----------------------------------------------------------------------
//   eraseDissipation
//-----------------------------------------------------------------------

/// Remove the dissipated energy of all models from globdat.

inline void eraseDissipation (const jem::util::Properties& globdat)
{
  globdat.erase(XProps::FE_DISSIPATION);
  globdat.erase(XProps::FE_DISSIPATION_PARTS);
}

#endif
