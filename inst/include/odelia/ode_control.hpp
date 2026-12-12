#ifndef ODELIA_ODE_CONTROL_HPP_
#define ODELIA_ODE_CONTROL_HPP_

#include <algorithm>
#include <vector>
#include <cstddef>
#include <cmath>
#include <limits>
#include <span>
#include <odelia/ode_util.hpp>

namespace odelia {
namespace ode {

// Which rule turns the error estimate into the next step.
//
//   gsl     GSL's "standard control": accept while the worst error ratio is
//           below 1.1, grow (by 0.9 r^(-1/(ord+1)), at most 5x) only below
//           0.5, and in between keep the step as it is. The dead band means a
//           step that lands near the edge is repeated unchanged and rejected
//           next time, and a step sitting inside the band is never grown, so
//           it rejects and steps many times more than the rule below.
//   hairer  Hairer's rule as dopri5.f has it: the error ratio in the RMS
//           norm over components, accept at or below 1, then rescale after
//           every accepted step by 0.9 r^(-1/ord + 0.75 beta) r_prev^beta,
//           clamped to [0.2, 5], where r_prev is the previous accepted
//           step's ratio and beta is `stabilisation`; no growth on the step
//           right after a rejection. The r_prev term (Lund stabilisation, a
//           PI controller) damps growth while the error is rising, which
//           keeps an explicit stepper off its stability limit: without it
//           (beta = 0, the classical rule and deSolve's rk) the step can grow
//           until the stages cancel and the step returns to where it began
//           with a small error estimate, short of the equilibrium it should
//           reach. One departure from dopri5.f: a rejected step shrinks by
//           0.9 r^(-1/ord), where dopri5.f uses the stabilised exponent
//           -1/ord + 0.75 beta (0.2 against 0.17 for a fifth-order pair at
//           beta = 0.04), so it shrinks slightly harder. The two agree at
//           beta = 0. A state with no components has no error, and reads as
//           r = 0.
//
// The default is hairer with dopri5.f's stabilisation, 0.04. The RMS norm
// averages the error over components, so a caller whose state is large and
// whose error sits in a few components gets a looser per-component bound than
// the same tolerance gives under gsl, and should tighten it. Rejection of a
// non-finite estimate and reject_step() are the same under both. Under either
// rule the solver adjusts a step whose error a substepped subsystem's coupling
// sets with an order and stabilisation of its own
// (SubsystemSubsteps::coupling_error_order).
enum class Controller { gsl, hairer };

struct OdeControl {
  typedef std::vector<double> state_type;

  OdeControl() : OdeControl(1e-8, 1e-8, 1.0, 0.0,
                            1e-8, 10.0, 1e-6)
  {
  }
  
  OdeControl(double tol_abs_, double tol_rel_,
             double a_y_, double a_dydt_,
             double step_size_min_, double step_size_max_,
             double step_size_initial_)
  {
    set_controls(tol_abs_, tol_rel_, a_y_, a_dydt_,
                 step_size_min_, step_size_max_, step_size_initial_);
  }

  void set_controls(double tol_abs_, double tol_rel_,
                    double a_y_, double a_dydt_,
                    double step_size_min_, double step_size_max_,
                    double step_size_initial_) {
    set_tol_rel(tol_rel_);
    set_tol_abs(tol_abs_);
    set_a_y(a_y_);
    set_a_dydt(a_dydt_);
    set_step_size_min(step_size_min_);
    set_step_size_max(step_size_max_);
    set_step_size_initial(step_size_initial_);
    reset_memory();
  }

  // What the rules carry from one step to the next. reset_memory() returns it
  // to a new control's, and the solver calls it from reset(), so a solver
  // reused for a second run steps as a new one does.
  void reset_memory() {
    last_step_size_shrank = false;
    last_rejected = false;
    ratio_prev = 1e-4;
  }

  // The hairer rule's memory of the last accepted step's error ratio. A step
  // the solver refuses after the rule accepted it, or one cut short to land on
  // a requested time, is not a step of the solution, so the solver puts back
  // the ratio from before it.
  double get_ratio_prev() const { return ratio_prev; }
  void set_ratio_prev(double value) { ratio_prev = value; }

  std::vector<double> get_controls() const {
    return {tol_abs, tol_rel, a_y, a_dydt, 
            step_size_min, step_size_max, step_size_initial};
  }

  void set_tol_abs(double value) { tol_abs = value; }
  double get_tol_abs() const { return tol_abs; }

  void set_tol_rel(double value) { tol_rel = value; }
  double get_tol_rel() const { return tol_rel; }

  void set_a_y(double value) { a_y = value; }
  double get_a_y() const { return a_y; }

  void set_a_dydt(double value) { a_dydt = value; }
  double get_a_dydt() const { return a_dydt; }

  void set_step_size_min(double value) { step_size_min = value; }
  double get_step_size_min() const { return step_size_min; }

  void set_step_size_max(double value) { step_size_max = value; }
  double get_step_size_max() const { return step_size_max; }

  void set_step_size_initial(double value) { step_size_initial = value; }
  double get_step_size_initial() const { return step_size_initial; }

  // The most accepted steps one interval of an adaptive advance may take: an
  // interval between two requested times, or one event search. 0 is no
  // limit. A step the tolerance would shrink below step_size_min is taken at
  // the floor and accepted, so a problem too stiff for an explicit stepper
  // crawls rather than failing; this is what bounds its cost.
  void set_max_steps(std::size_t value) { max_steps = value; }
  std::size_t get_max_steps() const { return max_steps; }

  // The most steps one Jacobian may serve under the Rosenbrock-W stepper
  // (ode_step_rosw.hpp), which forms a new one sooner where a step from a
  // point after the one it was formed at is rejected. 1
  // forms one at every step; 0 is no limit. RODAS forms one at every step
  // whatever this says.
  void set_jacobian_max_age(std::size_t value) { jacobian_max_age = value; }
  std::size_t get_jacobian_max_age() const { return jacobian_max_age; }

  void set_controller(Controller value) { controller = value; }
  Controller get_controller() const { return controller; }

  // dopri5.f's beta; 0 is the classical rule. Read by the hairer rule only.
  void set_stabilisation(double value) { stabilisation = value; }
  double get_stabilisation() const { return stabilisation; }

  // A step's error as this rule reads it, in units of the tolerance: the largest
  // |yerr| / errlevel over components under gsl, their RMS under hairer, and
  // infinite where any component's ratio is not finite. `tolerance_scales`, one
  // per component where given, multiply each component's errlevel (see
  // ScalesTolerances); empty scales none.
  double error_ratio(size_t dim, double step_size,
                     const state_type &y,
                     const state_type &yerr,
                     const state_type &dydt,
                     std::span<const double> tolerance_scales = {}) const
  {
    double rmax = std::numeric_limits<double>::min();
    const auto level = [&](size_t i) {
      const double D0 = errlevel(y[i], dydt[i], step_size);
      return tolerance_scales.empty() ? D0 : D0 * tolerance_scales[i];
    };

    for (size_t i = 0; i < dim; i++)
    {
      const double D0 = level(i);
      using std::abs;
      const double r = abs(yerr[i]) / abs(D0);
      // A non-finite ratio means the step left the model's valid domain: yerr
      // or y is NaN (a NaN y poisons D0, so it arrives here too). Such a step
      // must be rejected, and it has to be caught here rather than left to the
      // comparisons below, because the reduction does not propagate
      // non-finiteness. `std::max(a, b)` is `(a < b) ? b : a` and NaN compares
      // false against everything, so it yields NaN for a = NaN -- but on the
      // next element a finite a yields that instead, *wiping* the NaN. The NaN
      // component is then never accounted for at all, and the step is accepted
      // one of two ways:
      //
      //   (a) the NaN survives to the end of the loop (last element, or all of
      //       them): rmax stays NaN, both `rmax > 1.1` and `rmax < 0.5` are
      //       false, and control falls through to the final else, reporting no
      //       shrink;
      //   (b) the NaN is wiped by finite elements whose own ratios are small:
      //       rmax is finite and passes, so the step is accepted *carrying* a
      //       NaN.
      //
      // The caller branches solely on step_size_shrank(), so either way the
      // diverging step is committed. Breaking on the first non-finite ratio
      // removes the dependence on position.
      //
      // Inf already rejected via `> 1.1`; folding it in costs nothing and
      // states the intent once.
      if (!std::isfinite(r))
      {
        return std::numeric_limits<double>::infinity();
      }
      rmax = std::max(r, rmax);
    }

    if (controller == Controller::hairer)
    {
      // Hairer's rule reads the error in the RMS norm, as dopri5.f and deSolve
      // do; the max norm above is the gsl rule's.
      double ss = 0.0;
      for (size_t i = 0; i < dim; i++)
      {
        // std::abs, not abs: with libstdc++ an unqualified abs on a double is
        // C's int abs(int), and the ratio becomes an integer division by zero.
        const double rr = std::abs(yerr[i]) / std::abs(level(i));
        ss += rr * rr;
      }
      // With no components, 0 / 0 would make the ratio NaN, and NaN would
      // become ratio_prev and then every later step size.
      return dim > 0 ? std::sqrt(ss / dim) : 0.0;
    }
    return rmax;
  }

  double adjust_step_size(size_t dim, size_t ord,
                          double step_size,
                          const state_type &y,
                          const state_type &yerr,
                          const state_type &dydt,
                          std::span<const double> tolerance_scales = {})
  {
    return adjust_step_size_at(ord, stabilisation, step_size,
                               error_ratio(dim, step_size, y, yerr, dydt,
                                           tolerance_scales));
  }

  // The rule on a step whose error ratio error_ratio() gave as `rmax`, for an
  // estimate of order `ord`, with `beta` in place of `stabilisation`.
  double adjust_step_size_at(size_t ord, double beta, double step_size,
                             double rmax)
  {
    const double S = 0.9;

    if (!std::isfinite(rmax))
    {
      step_size = reject_step(step_size);
    }
    else if (controller == Controller::hairer)
    {
      step_size = adjust_step_size_hairer(ord, beta, step_size, rmax);
    }
    else if (rmax > 1.1)
    {
      // decrease step, no more than factor of 5
      double r = S / pow(rmax, 1.0 / ord);
      if (r < 0.2)
      {
        r = 0.2;
      }
      double new_step = step_size * r;
      if (new_step < step_size_min)
      {
        new_step = step_size_min;
      }

      if (new_step < step_size)
      {
        step_size = new_step;
        last_step_size_shrank = true;
      }
    }
    else if (rmax < 0.5)
    {
      // increase step, no more than factor of 5
      double r = S / pow(rmax, 1.0 / (ord + 1.0));
      if (r > 5.0)
      {
        r = 5.0;
      }
      else if (r < 1.0)
      {
        r = 1.0;
      }
      step_size *= r;
      if (step_size > step_size_max)
      {
        step_size = step_size_max;
      }
      last_step_size_shrank = false;
    }
    else
    {
      last_step_size_shrank = false;
    }

    return step_size;
  }

  // Hairer's rule, see Controller, with stabilisation `beta`. `last_rejected`
  // and `ratio_prev` carry its memory from one call to the next.
  double adjust_step_size_hairer(size_t ord, double beta, double step_size,
                                 double rmax)
  {
    const double S = 0.9;
    double r = rmax > 0.0 ? S / pow(rmax, 1.0 / ord) : 5.0;
    if (rmax > 1.0)
    {
      // Reject and shrink, by at most a factor of 5; at the floor the step
      // goes through, as the gsl rule lets it (accuracy, not validity).
      if (r < 0.2) r = 0.2;
      double new_step = step_size * r;
      if (new_step < step_size_min) new_step = step_size_min;
      if (new_step < step_size)
      {
        step_size = new_step;
        last_step_size_shrank = true;
      }
      else
      {
        last_step_size_shrank = false;
      }
      last_rejected = true;
      return step_size;
    }
    if (beta > 0.0 && rmax > 0.0)
    {
      r = S * pow(rmax, -(1.0 / ord - 0.75 * beta)) * pow(ratio_prev, beta);
    }
    ratio_prev = std::max(rmax, 1e-4);
    if (r > 5.0) r = 5.0;
    if (r < 0.2) r = 0.2;
    if (last_rejected && r > 1.0) r = 1.0;
    // An accepted step can shrink (r is at least 0.9 r_prev^beta, about 0.62),
    // but not past step_size_min; a step already below it is not raised.
    const double lowest = std::min(step_size, step_size_min);
    step_size *= r;
    if (step_size < lowest) step_size = lowest;
    if (step_size > step_size_max) step_size = step_size_max;
    last_step_size_shrank = false;
    last_rejected = false;
    return step_size;
  }

  // Reject the current step outright: not merely inaccurate but *invalid* -- a
  // non-finite error estimate, or a state the system refuses.
  //
  // Shrink hardest (the same floor the accuracy branch clamps to) and always
  // report the shrink, even when already at step_size_min and so unable to
  // decrease. That makes the caller raise rather than commit the state, and it is
  // deliberately unlike the `rmax > 1.1` branch above, which reports no shrink
  // once it cannot decrease further and so lets an inaccurate step through at the
  // floor. That trade is defensible for accuracy and never for validity.
  double reject_step(double step_size)
  {
    double new_step = step_size * 0.2;
    if (new_step < step_size_min)
    {
      new_step = step_size_min;
    }
    last_step_size_shrank = true;
    last_rejected = true;
    return new_step;
  }

  double errlevel(double y, double dydt, double h) const
  {
    using std::abs;
    const double errlev = tol_rel * (a_y * abs(y) +
                                    a_dydt * abs(h * dydt)) +
                          tol_abs;
    if (errlev <= 0.0)
    {
      util::stop("errlev <= zero");
    }
    return errlev;
  }

  bool step_size_shrank() const
  {
    return last_step_size_shrank;
  }
  
  double tol_abs, tol_rel, a_y, a_dydt;
  double step_size_min, step_size_max, step_size_initial;
  std::size_t max_steps = 0;
  std::size_t jacobian_max_age = 20;
  bool last_step_size_shrank;
  Controller controller = Controller::hairer;
  double stabilisation = 0.04;
  // Whether an explicit step that spans no knot of a System's subsystem's
  // forcing may substep it (see SolverInternal::substeps_subsystem).
  bool substep_subsystem = true;
  // The relative tolerance that chooses a subsystem's substeps; the absolute is
  // 1e-4 of it. Loosening it saves little: substeps evaluate only its rates.
  double substep_tol = 1e-9;
  bool last_rejected = false; // hairer: no growth on the step after a rejection
  double ratio_prev = 1e-4;   // hairer: the last accepted step's error ratio
};

}
}
#endif