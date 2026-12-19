/** @file TestConstraints.cpp
 *  @brief Unit tests of the constraint models Dirichlet and DispArclen.
 *
 *  The models are combined with a SmallStrainContinuum model (which
 *  creates the DOFs) in a Multi model. The constraints they set are read
 *  back from jive's Constraints object and checked through the
 *  sequence of actions a solver sends: GET_CONSTRAINTS, ADVANCE,
 *  COMMIT, CANCEL, the step size actions and, for DispArclen, the switch
 *  between displacement and arc-length control.
 *
 *  Build and run (see tests/unittest/makefile):
 *    cd tests/unittest/constraints
 *    make opt
 *    ./testconstraints-opt
 *
 *  The program exits with a non-zero status if any check fails.
 *
 *  Updates (when, what and who)
 *     - [17 December 2026] Created. (RB)
 */

#include <jem/base/array/utilities.h>
#include <jive/util/Constraints.h>
#include <jive/implict/ArclenActions.h>
#include <jive/implict/SolverInfo.h>

#include "TestFixture.h"

#include "util/XNames.h"

using namespace test;

using jive::util::Constraints;
using jive::model::Actions;
using jive::model::ActionParams;
using jive::implict::ArclenActions;
using jive::implict::ArclenParams;
using jive::implict::SolverInfo;

//-----------------------------------------------------------------------
//   helpers
//-----------------------------------------------------------------------

/// Unit square of two Triangle3, nodes 0 (0,0), 1 (1,0), 2 (1,1),
/// 3 (0,1); groups left = {0, 3}, right = {1, 2}, bottom = {0, 1}.
/// The model: Multi of an elastic bulk model and `cons`, which is
/// returned to be filled in.

static Properties setup (Fixture& fx, const char* type)
{
  fx.addNode({0.0, 0.0});
  fx.addNode({1.0, 0.0});
  fx.addNode({1.0, 1.0});
  fx.addNode({0.0, 1.0});

  fx.addElem({0, 1, 2});
  fx.addElem({0, 2, 3});

  fx.elemGroupAll();
  fx.nodeGroup("left",   {0, 3});
  fx.nodeGroup("right",  {1, 2});
  fx.nodeGroup("bottom", {0, 1});

  Properties m = fx.props.makeProps("model");

  m.set("type",   "Multi");
  m.set("models", strings({"bulk", "cons"}));

  Properties b = m.makeProps("bulk");

  b.set("type",     "SmallStrainContinuum");
  b.set("elements", "all");

  Properties s = b.makeProps("shape");

  s.set("type",      "Triangle3");
  s.set("intScheme", "Gauss1");

  Properties mat = b.makeProps("material");

  mat.set("type",    "Hooke");
  mat.set("young",   100.0);
  mat.set("poisson", 0.0);
  mat.set("state",   "PLANE_STRESS");

  Properties c = m.makeProps("cons");

  c.set("type", type);

  return c;
}

/// The constraints of the DOFs of the model.

static Ref<Constraints> constraints (Fixture& fx)
{
  return Constraints::get(fx.dofs, fx.globdat);
}

/// The prescribed value of a DOF; NaN if it is not constrained, or
/// constrained to other DOFs.

static double rvalue (Fixture& fx, idx_t idof)
{
  Ref<Constraints> cons = constraints(fx);

  if (! cons->isSlaveDof(idof) || cons->masterDofCount(idof) > 0)
  {
    return std::nan("");
  }

  return cons->getRvalue(idof);
}

/// True if the DOF is not constrained.

static bool isFree (Fixture& fx, idx_t idof)
{
  return ! constraints(fx)->isSlaveDof(idof);
}

/// Send the action SET_STEP_SIZE with step size dt.

static void setStepSize (Fixture& fx, double dt)
{
  Properties params("params");

  params.set(XProps::STEP_SIZE, dt);

  fx.action(XActions::SET_STEP_SIZE, params);
}

/// The step size returned by the action GET_STEP_SIZE.

static double getStepSize (Fixture& fx)
{
  Properties params("params");
  double     dt = -1.0;

  fx.action(XActions::GET_STEP_SIZE, params);
  params.get(dt, XProps::STEP_SIZE);

  return dt;
}

/// One accepted step: ADVANCE, GET_CONSTRAINTS (and a solution u),
/// CHECK_COMMIT, COMMIT. Returns the CHECK_COMMIT parameters.

static Properties step (Fixture& fx, double ux, idx_t iter = 1)
{
  fx.globdat.set(XProps::ACCEPTED, true);
  fx.action(Actions::ADVANCE);
  fx.action(Actions::GET_CONSTRAINTS);

  // a simple solution: u_x = ux x

  Vector u = fx.state();

  u = 0.0;

  for (idx_t a = 0; a < 4; a++)
  {
    Vector X(2);

    fx.nodes.getNodeCoords(X, a);
    u[fx.dof(a, "ux")] = ux * X[0];
  }

  fx.getIntVector();   // the load scale is stored from f_int

  Properties params("params");

  params.set(SolverInfo::ITER_COUNT, iter);

  fx.action(XActions::CHECK_COMMIT, params);
  fx.action(Actions::COMMIT);

  Vector u0 = fx.oldState();

  u0 = u;

  return params;
}

//-----------------------------------------------------------------------
//   main
//-----------------------------------------------------------------------

/// Run all checks; the exit status is non-zero if any check fails.

int main ()
{
  return run([]()
  {
    // -------------------------------------------------------------
    //  Dirichlet
    // -------------------------------------------------------------

    auto dirichlet = [](Fixture& fx)
    {
      Properties c = setup(fx, "Dirichlet");

      c.set("nodeGroups", strings({"left", "bottom", "right"}));
      c.set("dofs",       strings({"ux",   "uy",     "ux"}));
      c.set("factors",    makeVector({0.0, 0.0, 2.0}));
      c.set("stepSize",   0.1);

      fx.init();
    };

    block("Dirichlet: values = factor * total", [&]()
    {
      Fixture fx;

      dirichlet(fx);

      fx.action(Actions::GET_CONSTRAINTS);

      check("before the first step: 0", rvalue(fx, fx.dof(1, "ux")), 0.0);
      check("left ux fixed",            rvalue(fx, fx.dof(0, "ux")), 0.0);
      check("bottom uy fixed",          rvalue(fx, fx.dof(1, "uy")), 0.0);
      checkTrue("node 2 uy free",       isFree(fx, fx.dof(2, "uy")));
      check("constrained dofs", (double) constraints(fx)->slaveDofCount(), 6.0);

      fx.globdat.set(XProps::ACCEPTED, true);
      fx.action(Actions::ADVANCE);
      fx.action(Actions::GET_CONSTRAINTS);

      check("step 1: 2 * 0.1", rvalue(fx, fx.dof(1, "ux")), 0.2);
      check("step 1: node 2",  rvalue(fx, fx.dof(2, "ux")), 0.2);
      check("step 1: factor 0", rvalue(fx, fx.dof(3, "ux")), 0.0);

      // a repeated ADVANCE without COMMIT (a rejected step) starts from
      // the committed total again

      fx.action(Actions::ADVANCE);
      fx.action(Actions::GET_CONSTRAINTS);

      check("advance again without commit", rvalue(fx, fx.dof(1, "ux")), 0.2);

      fx.action(Actions::COMMIT);
      fx.action(Actions::ADVANCE);
      fx.action(Actions::GET_CONSTRAINTS);

      check("step 2 after commit", rvalue(fx, fx.dof(1, "ux")), 0.4);
    });

    block("Dirichlet: SET_STEP_SIZE", [&]()
    {
      Fixture fx;

      dirichlet(fx);

      fx.globdat.set(XProps::ACCEPTED, true);
      fx.action(Actions::ADVANCE);
      fx.action(Actions::COMMIT);

      setStepSize(fx, 0.025);

      fx.action(Actions::ADVANCE);
      fx.action(Actions::GET_CONSTRAINTS);

      check("total = 0.1 + 0.025", rvalue(fx, fx.dof(1, "ux")), 2.0 * 0.125);
    });

    block("Dirichlet: input rejection", [&]()
    {
      {
        Fixture fx;

        Properties c = setup(fx, "Dirichlet");

        c.set("nodeGroups", strings({"left", "right"}));
        c.set("dofs",       strings({"ux"}));
        c.set("factors",    makeVector({0.0, 1.0}));

        checkTrue("dofs length != nodeGroups length",
                  throws([&]() { fx.init(); }));
      }
      {
        Fixture fx;

        Properties c = setup(fx, "Dirichlet");

        c.set("nodeGroups", strings({"left"}));
        c.set("dofs",       strings({"ux"}));
        c.set("factors",    makeVector({0.0, 1.0}));

        checkTrue("factors length != nodeGroups length",
                  throws([&]() { fx.init(); }));
      }
      {
        Fixture fx;

        Properties c = setup(fx, "Dirichlet");

        c.set("nodeGroups", strings({"left"}));
        c.set("dofs",       strings({"phi"}));
        c.set("factors",    makeVector({0.0}));

        fx.init();

        checkTrue("unknown dof type",
                  throws([&]() { fx.action(Actions::GET_CONSTRAINTS); }));
      }
    });

    // -------------------------------------------------------------
    //  DispArclen
    // -------------------------------------------------------------

    auto dispArclen = [](Fixture& fx, double maxDisp = 1.0e3,
                         double minDispIncr = 0.01)
    {
      Properties c = setup(fx, "DispArclen");

      if (minDispIncr > 0.0)
      {
        c.set("minDispIncr", minDispIncr);
      }

      c.set("dispIncr",  0.1);
      c.set("initDisp",  0.0);
      c.set("minIncr",   1.0e-4);
      c.set("maxIncr",   1.0e-2);
      c.set("swtEnergy", 1.0e-3);
      c.set("optIter",   4);
      c.set("maxDisp",   maxDisp);

      Properties bc = c.makeProps("constraints");

      bc.set("nodeGroups", strings({"left", "bottom", "right"}));
      bc.set("dofs",       strings({"ux",   "uy",     "ux"}));
      bc.set("loaded",     2);

      fx.init();
    };

    block("DispArclen: displacement control", [&]()
    {
      Fixture fx;

      dispArclen(fx);

      check("fixed at INIT: left ux", rvalue(fx, fx.dof(3, "ux")), 0.0);
      check("fixed at INIT: bottom uy", rvalue(fx, fx.dof(1, "uy")), 0.0);
      checkTrue("loaded dof free until GET_CONSTRAINTS",
                isFree(fx, fx.dof(2, "ux")));

      fx.action(Actions::GET_CONSTRAINTS);

      check("initDisp", rvalue(fx, fx.dof(2, "ux")), 0.0);
      check("step size = dispIncr", getStepSize(fx), 0.1);

      fx.globdat.set(XProps::ACCEPTED, true);
      fx.action(Actions::ADVANCE);
      fx.action(Actions::GET_CONSTRAINTS);

      check("step 1: both loaded nodes",
            rvalue(fx, fx.dof(1, "ux")) + rvalue(fx, fx.dof(2, "ux")), 0.2);

      // a rejected step: ADVANCE does nothing; the value stays

      fx.globdat.set(XProps::ACCEPTED, false);
      fx.action(Actions::ADVANCE);
      fx.action(Actions::GET_CONSTRAINTS);

      check("not accepted: value kept", rvalue(fx, fx.dof(1, "ux")), 0.1);

      // the unit load: 1 on the master (first) node of the loaded group

      Vector     f(fx.dofCount());
      Properties params("params");

      f = 0.0;
      params.set(ArclenParams::UNIT_LOAD, f);
      fx.action(ArclenActions::GET_UNIT_LOAD, params);

      check("unit load on node 1 ux", f[fx.dof(1, "ux")], 1.0);
      check("unit load sum",          jem::sum(f),             1.0);
    });

    block("DispArclen: load scale, steps and released energy", [&]()
    {
      Fixture fx;

      dispArclen(fx);

      fx.action(Actions::GET_CONSTRAINTS);

      // u_x = 0.1 x: E eps = 10, force 10 on the right edge (unit area)

      Properties p = step(fx, 0.1);

      // load scale = f_int on the loaded dofs; ext vector = scale times
      // the unit load

      Vector fext = fx.getExtVector();

      check("f_ext = loadScale e_master", fext[fx.dof(1, "ux")], 10.0);
      check("f_ext elsewhere", jem::sum(fext), 10.0);

      Properties diss("params");

      fx.action("GET_DISSIPATION", diss);

      double d = -1.0;

      diss.get(d, "cons");

      check("elastic: no dissipation", d, 0.0, 1.0e-12);
      checkTrue("elastic: no switch request", ! p.contains(XActions::DO_SWITCH));

      step(fx, 0.2);

      fx.action(Actions::ADVANCE);
      fx.action(Actions::GET_CONSTRAINTS);

      check("step 3 from the committed value", rvalue(fx, fx.dof(1, "ux")), 0.3);

      // more iterations than optIter reduce the next increment:
      // 0.1 * 0.5^((8 - 4) / 4) = 0.05

      Fixture fy;

      dispArclen(fy);
      fy.action(Actions::GET_CONSTRAINTS);
      step(fy, 0.1, 8);

      check("increment halved after 8 iterations", getStepSize(fy), 0.05);

      // without minDispIncr (default: |dispIncr|) the increment is reset

      Fixture fz;

      dispArclen(fz, 1.0e3, -1.0);
      fz.action(Actions::GET_CONSTRAINTS);
      step(fz, 0.1, 8);

      check("default minDispIncr: increment kept", getStepSize(fz), 0.1);

      setStepSize(fy, 0.02);
      check("SET_STEP_SIZE", getStepSize(fy), 0.02);

      fy.globdat.set(XProps::ACCEPTED, true);
      fy.action(Actions::ADVANCE);
      fy.action(Actions::GET_CONSTRAINTS);

      check("next value with the new increment", rvalue(fy, fy.dof(2, "ux")), 0.12);
    });

    block("DispArclen: switch to arc-length control and back", [&]()
    {
      Fixture fx;

      dispArclen(fx);

      fx.action(Actions::GET_CONSTRAINTS);
      step(fx, 0.1);

      Properties params("params");

      fx.action(XActions::TO_ARCLEN, params);

      Ref<Constraints> cons = constraints(fx);

      const idx_t m = fx.dof(1, "ux");
      const idx_t s = fx.dof(2, "ux");

      checkTrue("master dof free", isFree(fx, m));
      checkTrue("other loaded dof tied", cons->isSlaveDof(s));

      IdxVector jdofs(4);
      Vector    coeffs(4);
      double    rv = -1.0;

      const idx_t nm = cons->getConstraint(rv, jdofs, coeffs, s);

      check("tied to one master", (double) nm, 1.0);
      check("master dof", (double) jdofs[0], (double) m);
      check("coefficient 1", coeffs[0], 1.0);
      check("no rhs", rv, 0.0);
      check("arc length clipped to minIncr", getStepSize(fx), 1.0e-4);

      double old = -1.0;

      params.get(old, "OldLoadScale");
      check("OldLoadScale = committed load", old, 10.0);

      // GET_CONSTRAINTS does not prescribe the loaded dofs any more

      fx.action(Actions::GET_CONSTRAINTS);
      checkTrue("master still free", isFree(fx, m));

      setStepSize(fx, 5.0e-3);
      check("SET_STEP_SIZE sets the arc length", getStepSize(fx), 5.0e-3);

      // back to displacement control after an accepted step

      fx.globdat.set(XProps::ACCEPTED, true);
      fx.action(XActions::TO_DISP, params);

      checkTrue("tie removed", isFree(fx, s));

      fx.action(Actions::ADVANCE);
      fx.action(Actions::GET_CONSTRAINTS);

      check("displacement control again", rvalue(fx, s), 0.2);
      check("step size = dispIncr", getStepSize(fx), 0.1);
    });

    block("DispArclen: maxDisp terminates", [&]()
    {
      Fixture fx;

      dispArclen(fx, 0.15);
      fx.action(Actions::GET_CONSTRAINTS);

      Properties p1 = step(fx, 0.1);
      Properties p2 = step(fx, 0.2);

      checkTrue("step 1 (0.1): continue", ! p1.contains(XActions::TERMINATE));
      checkTrue("step 2 (0.2): terminate",  p2.contains(XActions::TERMINATE));
    });

    block("DispArclen: input rejection", [&]()
    {
      {
        Fixture fx;

        Properties c = setup(fx, "DispArclen");
        Properties bc = c.makeProps("constraints");

        bc.set("nodeGroups", strings({"left"}));
        bc.set("dofs",       strings({"ux"}));
        bc.set("loaded",     0);

        checkTrue("no dispIncr", throws([&]() { fx.init(); }));
      }
      {
        Fixture fx;

        Properties c = setup(fx, "DispArclen");
        Properties bc = c.makeProps("constraints");

        c.set("dispIncr", 0.1);
        bc.set("nodeGroups", strings({"left", "right"}));
        bc.set("dofs",       strings({"ux", "ux"}));

        checkTrue("no loaded group and no loads", throws([&]() { fx.init(); }));
      }
    });
  });
}
