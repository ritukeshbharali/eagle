/** @file XNames.h
 *  @brief Extra property and action names, shared by the modules and
 *         models of eagle.
 *
 *  The strings are defined in XNames.cpp.
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#ifndef XNAMES_H
#define XNAMES_H

//-----------------------------------------------------------------------
//   class XProps (eXtended Property Names)
//-----------------------------------------------------------------------

/**
 * @brief Property names not present in the jive library.
 *
 * Entries marked "unused" come from falcon and are not referenced in
 * eagle.
 */

class XProps
{
 public:

  static const char*    ACCEPTED;      ///< "var.accepted": globdat flag; false if the last step was not accepted (output modules skip it)
  static const char*    ADAPT_HOW;     ///< "adaptHow": "reduce" or "increase", sent with XActions::ADAPT_STEP (FlexArclenModule)
  static const char*    ADAPT_FROM;    ///< "adaptFrom": largest step tried, from which to increase (FlexArclenModule)
  static const char*    ALLOW_TMP;     ///< "allowTmp": the model allows temporary displacement control (FlexArclenModule)
  static const char*    ARCLEN;        ///< "arcLen": arc-length increment (unused)
  static const char*    ARCLEN_0;      ///< "arcLen0": previous arc-length increment (unused)
  static const char*    INCR_DISSIPATION; ///< "incrDissipation": incremental dissipation (unused)
  static const char*    DISSIPATION_FORCE; ///< "dissipationForce": dissipation force vector, reset by FlexArclenModule
  static const char*    FE_DISSIPATION; ///< "feDissipation": energy dissipated in the step, the sum of all fracture models (read by the arc-length models; see DissipationUtils.h)
  static const char*    FE_DISSIPATION_PARTS; ///< "feDissipationParts": the part of each fracture model (see DissipationUtils.h)
  static const char*    FE_UNIT_LOAD;  ///< "feUnitLoad": unit load vector from the FE model (read by DispArclenModel; no eagle model sets it)
  static const char*    LINE_SEARCH_TOL; ///< "lineSearchTol": line search tolerance (BFGSModule)
  static const char*    LOAD_SCALE_0;  ///< "loadScale0": previous load scale (unused)
  static const char*    MAX_RES_INCR;  ///< "maxResIncr": maximum residual increase (BFGSModule)
  static const char*    N_CONTINUES;   ///< "nContinues": continues in this step, sent with XActions::CONTINUE
  static const char*    REFORM_ITER;   ///< "reformIter": iterations between matrix updates (BFGSModule)
  static const char*    STEP_SIZE;     ///< "stepSize": new step size, sent with XActions::SET_STEP_SIZE
  static const char*    STEP_SIZE_0;   ///< "stepSize0": last committed step size, sent with XActions::SET_STEP_SIZE

};

//-----------------------------------------------------------------------
//   class XActions (eXtended Actions)
//-----------------------------------------------------------------------

/**
 * @brief Action names (and action parameters) not present in the jive
 *        library.
 *
 * Entries marked "unused" come from falcon and are not referenced in
 * eagle.
 */

class XActions
{
 public:

  static const char*    ACCEPT;        ///< "accept": parameter of CHECK_COMMIT; false asks to continue the step
  static const char*    ADAPT_STEP;    ///< "adaptStep": adapt the step size (FlexArclenModule -> DispArclenModel)
  static const char*    ASSEM_INCR_DISS; ///< "assemIncrDiss" (unused)
  static const char*    BE_CAREFUL;    ///< "beCareful": ask the models for careful mode (FlexArclenModule)
  static const char*    CHANGE_COUNT;  ///< "changeCount": parameter of CHECK_COMMIT (FlexArclenModule)
  static const char*    CHECK_BOUNDS;  ///< "checkBounds": parameter of CHECK_COMMIT (FlexArclenModule, DispArclenModel)
  static const char*    CHECK_COMMIT;  ///< "checkCommit": steppers ask the models whether to commit a converged step. Not the same string as jive's Actions::CHECK_COMMIT
  static const char*    CONTINUE;      ///< "continue": steppers repeat a converged but not accepted step
  static const char*    CONVERGED;     ///< "converged" (unused)
  static const char*    DISCARD;       ///< "discard": parameter of CHECK_COMMIT; true asks to cancel the step
  static const char*    DO_SWITCH;     ///< "doSwitch": parameter of CHECK_COMMIT, "please" or "ifAccept" (DispArclenModel)
  static const char*    DONE;          ///< "done": result of ADAPT_STEP and STOP_ARCLEN (DispArclenModel)
  static const char*    DONE_INCR_DISS; ///< "doneIncrDiss" (unused)
  static const char*    GET_ARCLEN;    ///< "getArcLen" (unused)
  static const char*    GET_DISS_FORCE; ///< "getDissForce": sent by FlexArclenModule (no eagle model answers)
  static const char*    GET_STEP_SIZE; ///< "getStepSize": current step size (DispArclenModel)
  static const char*    REDUCED;       ///< "reduced" (unused)
  static const char*    REDUCE_STEP;   ///< "reduceStep" (unused)
  static const char*    SET_ARCLEN;    ///< "setArcLen" (unused)
  static const char*    SET_TAYLOR_HOOD; ///< "setTaylorHood" (unused)
  static const char*    SET_STEP_SIZE; ///< "setStepSize": steppers send the new step size to the models (DirichletModel)
  static const char*    STOP_ARCLEN;   ///< "stopArcLen": answered by DispArclenModel
  static const char*    STOP_CAREFUL;  ///< "stopCareful": end careful mode (FlexArclenModule)
  static const char*    STORE_LOADSCALE; ///< "storeLoadScale" (unused)
  static const char*    TEMPORARY;     ///< "temporary": parameter of TO_DISP (FlexArclenModule, DispArclenModel)
  static const char*    TERMINATE;     ///< "terminate": parameter of CHECK_COMMIT; "sure" stops the run
  static const char*    TO_ARCLEN;     ///< "toArcLen": switch to arc-length control (FlexArclenModule -> DispArclenModel)
  static const char*    TO_BFGS;       ///< "toBFGS" (unused)
  static const char*    TO_DISP;       ///< "toDisp": switch to displacement control (FlexArclenModule -> DispArclenModel)
  static const char*    TO_NONLIN;     ///< "toNonlin" (unused)

};

#endif
