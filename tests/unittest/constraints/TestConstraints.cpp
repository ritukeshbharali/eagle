/** @file TestConstraints.cpp
 *  @brief Unit tests of the constraint models Dirichlet, DispArclen and
 *         PeriodicityConstraints.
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
 *     - [29 December 2026] PeriodicityConstraints. (RB)
 */

#include <functional>

#include <jem/base/array/utilities.h>
#include <jem/util/Event.h>
#include <jive/util/Constraints.h>
#include <jive/implict/ArclenActions.h>
#include <jive/implict/SolverInfo.h>
#include <jive/implict/SolverModule.h>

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
//   helpers for PeriodicityConstraints
//-----------------------------------------------------------------------

/// The equation u_a - (h0 u_b0 + h1 u_b1 + ...) for the current
/// constraints and arbitrary values of the free DOFs: the value of L.

static double jumpOf

  (Fixture& fx, idx_t a, std::initializer_list<idx_t> b,
   std::initializer_list<double> h)

{
  Vector u(fx.dofCount());

  for (idx_t i = 0; i < u.size(); i++)
  {
    u[i] = std::sin(1.0 + 7.0 * (double) i);
  }

  evalSlaveDofs(u, *constraints(fx), 1.0);

  double r  = u[a];
  auto   hk = h.begin();

  for (idx_t j : b)
  {
    r -= *hk++ * u[j];
  }

  return r;
}

/// True if no DOF is both a slave and a master.

static bool isReduced (Fixture& fx)
{
  Ref<Constraints> cons = constraints(fx);

  for (idx_t i = 0; i < fx.dofCount(); i++)
  {
    if (cons->isSlaveDof(i) && cons->isMasterDof(i))
    {
      return false;
    }
  }

  return true;
}

/// Fill in one constraint block of a PeriodicityConstraints model.

static Properties tie

  (const Properties& symm, const char* name, const char* type,
   const char* slaves, const char* masters)

{
  Properties t = symm.makeProps(name);

  t.set("type",        type);
  t.set("slaveNodes",  slaves);
  t.set("masterNodes", masters);

  return t;
}

/// Unit square (see setup) with x- and y-periodic ties; top = {3, 2}.

static Properties periodicSquare

  (Fixture& fx, StringVector jumpX, StringVector jumpY)

{
  Properties c = setup(fx, "PeriodicityConstraints");

  fx.nodeGroup("top", {2, 3});

  c.set("constraints", strings({"lr", "bt"}));
  tie(c, "lr", "Periodic", "right", "left")  .set("L", jumpX);
  tie(c, "bt", "Periodic", "top",   "bottom").set("L", jumpY);

  return c;
}

/// Annulus 1 <= r <= 2 of `count` sectors of 60 degrees (6: closed ring),
/// spinning about the origin. The mesh has the period of a sector, but is
/// not axisymmetric. Node: layer * columns + column. One sector is tied by
/// a `Cyclic` constraint. The inner nodes are fixed.

static void spinSector (Fixture& fx, idx_t count)
{
  const double pi        = std::acos(-1.0);
  const double offset[3] = { 0.0, 10.0, 35.0 };
  const idx_t  layers    = 3;
  const bool   closed    = (count == 6);
  const idx_t  spans     = 3 * count;
  const idx_t  columns   = spans + (closed ? 0 : 1);

  for (idx_t i = 0; i < layers; i++)
  {
    for (idx_t j = 0; j < columns; j++)
    {
      const double phi = (60.0 * (double) (j / 3) + offset[j % 3]) * pi / 180.0;
      const double r   = 1.0 + 0.5 * (double) i;

      fx.addNode({r * std::cos(phi), r * std::sin(phi)});
    }
  }

  for (idx_t i = 0; i + 1 < layers; i++)
  {
    for (idx_t j = 0; j < spans; j++)
    {
      const idx_t a = i * columns + j;
      const idx_t b = i * columns + (j + 1) % columns;

      fx.addElem({a, a + columns, b + columns});
      fx.addElem({a, b + columns, b});
    }
  }

  fx.elemGroupAll();

  Properties m = fx.props.makeProps("model");

  m.set("type", "Matrix");
  m.makeProps("matrix").set("type", "FEM");
  m.getProps ("matrix").set("symmetric", true);

  Properties multi = m.makeProps("model");

  multi.set("type",   "Multi");
  multi.set("models", closed ? strings({"bulk", "spin"})
                             : strings({"bulk", "spin", "symm"}));

  for (const char* name : {"bulk", "spin"})
  {
    Properties b = multi.makeProps(name);

    b.set("elements", "all");

    Properties s = b.makeProps("shape");

    s.set("type",      "Triangle3");
    s.set("intScheme", "Gauss1");

    Properties mat = b.makeProps("material");

    mat.set("type",    "Hooke");
    mat.set("young",   100.0);
    mat.set("poisson", 0.3);
    mat.set("rho",     1.0);
    mat.set("state",   "PLANE_STRESS");
  }

  multi.getProps("bulk").set("type", "SmallStrainContinuum");
  multi.getProps("spin").set("type", "BodyLoad");
  multi.getProps("spin").set("omega", 2.0);

  if (! closed)
  {
    fx.nodeGroup("lower", {0, columns, 2 * columns});
    fx.nodeGroup("upper", {spans, columns + spans, 2 * columns + spans});

    Properties c = multi.makeProps("symm");

    c.set("type",        "PeriodicityConstraints");
    c.set("constraints", strings({"sector"}));
    tie(c, "sector", "Cyclic", "upper", "lower").set("angle", 60.0 * count);
  }

  fx.init();

  for (idx_t j = 0; j < columns; j++)
  {
    constraints(fx)->addConstraint(fx.dof(j, "ux"), 0.0);
    constraints(fx)->addConstraint(fx.dof(j, "uy"), 0.0);
  }

}

/// A Nonlin solver module, ready to run.

static Ref<jive::implict::SolverModule> newSolver (Fixture& fx)
{
  Properties s = fx.props.makeProps("solver");

  s.set("type",      "Nonlin");
  s.set("precision", 1.0e-10);
  s.makeProps("solver").set("type", "SparseLU");

  Ref<jive::implict::SolverModule> mod = jive::implict::newSolverModule(
    "solver", fx.conf, fx.props, fx.globdat);

  mod->configure(fx.props, fx.globdat);
  mod->init(fx.conf, fx.props, fx.globdat);

  return mod;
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

    block("DispArclen: no old dissipation after a switch back", [&]()
    {
      Fixture fx;

      dispArclen(fx, 0.5);     // swtEnergy

      fx.action(Actions::GET_CONSTRAINTS);
      step(fx, 0.1);

      Properties params("params");

      // Under arc-length control the FE model stores the dissipation

      fx.action(XActions::TO_ARCLEN, params);
      fx.globdat.set(XProps::FE_DISSIPATION, 0.7);
      fx.globdat.set(XProps::ACCEPTED, true);
      fx.action(XActions::TO_DISP, params);

      fx.action(Actions::ADVANCE);
      fx.action(Actions::GET_CONSTRAINTS);

      // The material is elastic: this step dissipates nothing

      Properties p = step(fx, 0.2);
      Properties diss("params");
      double     d = -1.0;

      fx.action("GET_DISSIPATION", diss);
      diss.get(d, "cons");

      check("elastic step: no dissipation", d, 0.0, 1.0e-12);
      checkTrue("no switch request", ! p.contains(XActions::DO_SWITCH));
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

    block("PeriodicityConstraints: periodic cell, corners and time", [&]()
    {
      Fixture fx;

      // macro strain xx = 0.1 i, shear: u_x = 0.02 y

      periodicSquare(fx, strings({"0.1 * i", "0."}), strings({"0.02", "0."}));
      fx.init();

      constraints(fx)->addConstraint(fx.dof(0, "ux"), 0.0);
      constraints(fx)->addConstraint(fx.dof(0, "uy"), 0.0);

      for (idx_t i = 1; i <= 2; i++)
      {
        fx.globdat.set(jive::util::Globdat::TIME_STEP, i);
        fx.action(Actions::GET_CONSTRAINTS);

        const double e = 0.1 * (double) i;

        // the four corners are one node: all values are known

        check("u_x(1)", rvalue(fx, fx.dof(1, "ux")), e);
        check("u_x(2)", rvalue(fx, fx.dof(2, "ux")), e + 0.02);
        check("u_x(3)", rvalue(fx, fx.dof(3, "ux")), 0.02);
        check("u_y(2)", rvalue(fx, fx.dof(2, "uy")), 0.0);
        check("fixed node kept", rvalue(fx, fx.dof(0, "ux")), 0.0);
      }

      // without the fixed node: one free node

      Fixture fy;

      periodicSquare(fy, strings({"0.1", "0."}), strings({"0.02", "0."}));
      fy.init();
      fy.action(Actions::GET_CONSTRAINTS);

      check("6 slaves", (double) constraints(fy)->slaveDofCount(), 6.0);
      checkTrue("no chains", isReduced(fy));
      check("L of 2 and 3", jumpOf(fy, fy.dof(2, "ux"), {fy.dof(3, "ux")}, {1.0}), 0.1);
      check("L of 2 and 1", jumpOf(fy, fy.dof(2, "ux"), {fy.dof(1, "ux")}, {1.0}), 0.02);

      // contradiction: node 1 can not have two values

      Fixture fz;

      periodicSquare(fz, strings({"0.1", "0."}), strings({"0.02", "0."}));
      fz.init();
      constraints(fz)->addConstraint(fz.dof(0, "ux"), 0.0);
      constraints(fz)->addConstraint(fz.dof(1, "ux"), 0.2);

      checkTrue("contradictory values",
                throws([&]() { fz.action(Actions::GET_CONSTRAINTS); }));
    });

    block("PeriodicityConstraints: structure kept if only L changes", [&]()
    {
      Fixture fx;

      periodicSquare(fx, strings({"0.1 * i", "0."}), strings({"0.", "0."}));
      fx.init();
      fx.globdat.set(jive::util::Globdat::TIME_STEP, 1);
      fx.action(Actions::GET_CONSTRAINTS);

      int structs = 0;

      struct Counter : public jem::Object
      {
        int*  count;
        void  add () { ++*count; }
      };

      Ref<Counter> counter = jem::newInstance<Counter>();

      counter->count = &structs;

      Ref<Constraints> cons = constraints(fx);

      connect(cons->newStructEvent, counter.get(), &Counter::add);
      cons->resetEvents();

      fx.globdat.set(jive::util::Globdat::TIME_STEP, 2);
      fx.action(Actions::GET_CONSTRAINTS);

      check("new L", jumpOf(fx, fx.dof(1, "ux"), {fx.dof(0, "ux")}, {1.0}), 0.2);
      check("structure events", (double) structs, 0.0);

      // (the counter works)

      cons->addConstraint(fx.dof(0, "ux"), 0.0);
      checkTrue("event after a new constraint", structs > 0);
    });

    block("PeriodicityConstraints: prescribed slaves and masters", [&]()
    {
      // u_right = u_left + 0.3; a Dirichlet model prescribes the slaves

      Fixture fx;

      Properties c = setup(fx, "PeriodicityConstraints");
      Properties m = fx.props.getProps("model");

      m.set("models", strings({"bulk", "disp", "cons"}));

      Properties d = m.makeProps("disp");

      d.set("type",       "Dirichlet");
      d.set("nodeGroups", strings({"right"}));
      d.set("dofs",       strings({"ux"}));
      d.set("factors",    makeVector({1.0}));
      d.set("stepSize",   0.5);

      c.set("constraints", strings({"lr"}));
      tie(c, "lr", "Periodic", "right", "left").set("L", makeVector({0.3, 0.0}));

      fx.init();

      for (int i = 1; i <= 2; i++)
      {
        fx.action(Actions::ADVANCE);
        fx.action(Actions::GET_CONSTRAINTS);
        fx.action(Actions::GET_CONSTRAINTS);   // no change if repeated
        fx.action(Actions::COMMIT);

        check("prescribed slave", rvalue(fx, fx.dof(1, "ux")), 0.5 * i);
        check("its master",       rvalue(fx, fx.dof(0, "ux")), 0.5 * i - 0.3);
        check("other direction",
              jumpOf(fx, fx.dof(2, "uy"), {fx.dof(3, "uy")}, {1.0}), 0.0);
      }

      // a tie in the input file (for mpart) is replaced; others are kept

      Fixture fy;

      c = setup(fy, "PeriodicityConstraints");
      c.set("constraints", strings({"lr"}));
      tie(c, "lr", "Periodic", "right", "left").set("L", makeVector({0.3, 0.0}));
      fy.init();

      constraints(fy)->addConstraint(fy.dof(1, "ux"), fy.dof(0, "ux"), 1.0);
      constraints(fy)->addConstraint(fy.dof(3, "ux"), 0.1, fy.dof(2, "uy"), 2.0);

      for (int i = 0; i < 2; i++)
      {
        fy.action(Actions::GET_CONSTRAINTS);

        check("tie replaced",
              jumpOf(fy, fy.dof(1, "ux"), {fy.dof(0, "ux")}, {1.0}), 0.3);
        check("chained tie",
              jumpOf(fy, fy.dof(2, "ux"), {fy.dof(3, "ux")}, {1.0}), 0.3);
        check("constraint of others",
              jumpOf(fy, fy.dof(3, "ux"), {fy.dof(2, "uy")}, {2.0}), 0.1);
        checkTrue("no chains", isReduced(fy));
      }
    });

    block("PeriodicityConstraints: general H and L", [&]()
    {
      Fixture fx;

      Properties c = setup(fx, "PeriodicityConstraints");

      c.set("constraints", strings({"lr"}));

      Properties t = tie(c, "lr", "Linear", "right", "left");

      t.set("H", makeVector({2.0, 0.5, -1.0, 3.0}));
      t.set("L", makeVector({0.1, -0.2}));

      fx.init();
      fx.action(Actions::GET_CONSTRAINTS);

      for (idx_t a : {1, 2})
      {
        const idx_t b  = 3 * (a - 1);
        const idx_t bx = fx.dof(b, "ux");
        const idx_t by = fx.dof(b, "uy");

        check("L_x", jumpOf(fx, fx.dof(a, "ux"), {bx, by}, { 2.0, 0.5}),  0.1);
        check("L_y", jumpOf(fx, fx.dof(a, "uy"), {bx, by}, {-1.0, 3.0}), -0.2);
      }

      // node pairs upside down: x_a = (x, 1 - y)

      Fixture fy;

      c = setup(fy, "PeriodicityConstraints");
      c.set("constraints", strings({"lr"}));
      t = tie(c, "lr", "Linear", "right", "left");
      t.set("H",           makeVector({-1.0, 0.0, 0.0, -1.0}));
      t.set("positionMap", makeVector({ 1.0, 0.0, 0.0, -1.0}));
      fy.init();
      fy.action(Actions::GET_CONSTRAINTS);

      check("node 2 to node 0",
            jumpOf(fy, fy.dof(2, "ux"), {fy.dof(0, "ux")}, {-1.0}), 0.0);

      // DOFs without a direction

      Fixture fz;

      c = setup(fz, "PeriodicityConstraints");
      c.set("dofs",        StringVector());
      c.set("scalarDofs",  strings({"uy"}));
      c.set("constraints", strings({"lr"}));
      tie(c, "lr", "Periodic", "right", "left");
      fz.init();
      fz.action(Actions::GET_CONSTRAINTS);

      check("scalar dof", (double) constraints(fz)->slaveDofCount(), 2.0);
      check("tied", jumpOf(fz, fz.dof(2, "uy"), {fz.dof(3, "uy")}, {1.0}), 0.0);
    });

    block("PeriodicityConstraints: cyclic sector = full ring", [&]()
    {
      Fixture ring;

      spinSector(ring, 6);
      newSolver(ring)->run(ring.globdat);

      for (idx_t count : {1, 2})
      {
        Fixture fx;

        spinSector(fx, count);
        newSolver(fx)->run(fx.globdat);

        const idx_t columns = 3 * count + 1;

        double err = 0.0, big = 0.0, swirl = 0.0;

        for (idx_t i = 0; i < 3; i++)
        {
          for (idx_t j = 0; j < columns; j++)
          {
            for (const char* d : {"ux", "uy"})
            {
              const double u = fx  .state()[fx  .dof(i * columns + j, d)];
              const double v = ring.state()[ring.dof(i * 18 + j,      d)];

              err = std::max(err, std::abs(u - v));
              big = std::max(big, std::abs(v));
            }
          }

          // tangential displacement of the lower face (angle 0)

          swirl = std::max(swirl,
                           std::abs(fx.state()[fx.dof(i * columns, "uy")]));
        }

        check("largest difference / largest displacement", err / big, 0.0);
        checkTrue("not axisymmetric", swirl > 1.0e-4 * big);
      }
    });

    block("PeriodicityConstraints: 3D, nodes on the axis", [&]()
    {
      // One Tet4, a sector of 60 degrees about the axis z through (5, 0)

      Fixture fx;

      const double c60 = 0.5;
      const double s60 = std::sqrt(0.75);

      fx.addNode({5.0,       0.0, 0.0});
      fx.addNode({5.0,       0.0, 1.0});
      fx.addNode({6.0,       0.0, 0.0});
      fx.addNode({5.0 + c60, s60, 0.0});
      fx.addElem({0, 2, 3, 1});
      fx.elemGroupAll();
      fx.nodeGroup("low", {0, 1, 2});
      fx.nodeGroup("up",  {0, 1, 3});

      Properties m = fx.props.makeProps("model");

      m.set("type",   "Multi");
      m.set("models", strings({"bulk", "cons"}));

      Properties b = m.makeProps("bulk");

      b.set("type",     "SmallStrainContinuum");
      b.set("elements", "all");
      b.makeProps("shape").set("type",      "Tet4");
      b.getProps ("shape").set("intScheme", "Gauss1");

      Properties mat = b.makeProps("material");

      mat.set("type",    "Hooke");
      mat.set("rank",    3);
      mat.set("young",   100.0);
      mat.set("poisson", 0.3);

      Properties c = m.makeProps("cons");

      c.set("type",        "PeriodicityConstraints");
      c.set("constraints", strings({"sector"}));

      Properties t = tie(c, "sector", "Cyclic", "up", "low");

      t.set("sectors", 6);
      t.set("center",  makeVector({5.0, 0.0, 0.0}));

      fx.init();
      fx.action(Actions::GET_CONSTRAINTS);

      check("axis: u_x = 0", rvalue(fx, fx.dof(0, "ux")), 0.0);
      check("axis: u_y = 0", rvalue(fx, fx.dof(1, "uy")), 0.0);
      checkTrue("axis: u_z free", isFree(fx, fx.dof(1, "uz")));

      const idx_t bx = fx.dof(2, "ux");
      const idx_t by = fx.dof(2, "uy");

      check("rotated x",
            jumpOf(fx, fx.dof(3, "ux"), {bx, by}, {c60, -s60}), 0.0);
      check("rotated y",
            jumpOf(fx, fx.dof(3, "uy"), {bx, by}, {s60,  c60}), 0.0);
      check("equal z",
            jumpOf(fx, fx.dof(3, "uz"), {fx.dof(2, "uz")}, {1.0}), 0.0);
    });

    block("PeriodicityConstraints: input rejection", [&]()
    {
      // what: changes the block of a valid periodic constraint

      auto fails = [&](std::function<void(Fixture&, Properties)> what)
      {
        Fixture fx;

        Properties c = setup(fx, "PeriodicityConstraints");

        c.set("constraints", strings({"lr"}));
        what(fx, tie(c, "lr", "Periodic", "right", "left"));

        return throws([&]() { fx.init(); });
      };

      checkTrue("(valid input)", ! fails([](Fixture&, Properties) {}));
      checkTrue("unknown type", fails([](Fixture&, Properties t)
        { t.set("type", "Mirror"); }));
      checkTrue("size of L", fails([](Fixture&, Properties t)
        { t.set("L", makeVector({1.0, 2.0, 3.0})); }));
      checkTrue("Linear without H", fails([](Fixture&, Properties t)
        { t.set("type", "Linear"); }));
      checkTrue("Cyclic without an angle", fails([](Fixture&, Properties t)
        { t.set("type", "Cyclic"); }));
      checkTrue("wrong angle", fails([](Fixture&, Properties t)
        { t.set("type", "Cyclic"); t.set("angle", 30.0); }));
      checkTrue("wrong translation", fails([](Fixture&, Properties t)
        { t.set("translation", makeVector({2.0, 0.0})); }));
      checkTrue("groups of different size", fails([](Fixture& fx, Properties t)
        { fx.nodeGroup("one", {0}); t.set("masterNodes", "one"); }));
      checkTrue("nodes that do not match", fails([](Fixture& fx, Properties t)
        { t.set("masterNodes", "bottom"); }));
    });
  });
}
