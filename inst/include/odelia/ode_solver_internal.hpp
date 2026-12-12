// -*-c++-*-
#ifndef ODELIA_ODE_SOLVER_INTERNAL_HPP_
#define ODELIA_ODE_SOLVER_INTERNAL_HPP_

#include <array>
#include <odelia/ode_interface.hpp>
#include <odelia/ode_control.hpp>
#include <odelia/ode_step_rkck.hpp>
#include <odelia/ode_step_rodas.hpp>
#include <odelia/ode_step_rosw.hpp>
#include <odelia/ode_step_dopri.hpp>
#include <odelia/root_find.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <span>
#include <vector>
#include <cstddef>

namespace odelia {
namespace ode {

template <class System>
class SolverInternal {
public:
  // Extract scalar type from System using traits
  using value_type = typename System::value_type;
  using state_type = std::vector<value_type>;

  // The system is taken by mutable reference throughout: reading its rates may
  // require it to compute them for the state it currently holds. See
  // set_state_from_system.
  SolverInternal(System &system, OdeControl control_,
                 Method method_ = Method::rkck);
  void reset(System& system);
  void set_state_from_system(System& system);

  state_type get_state() const {return y;}
  double get_time() const {return time;}
  std::vector<double> get_times() const;
  std::vector<double> get_step_sizes() const;

  void advance_adaptive(System &system, double time_max_);
  void advance_fixed(System& system, const std::vector<double>& times);
  void advance_euler(System& system, const std::vector<double>& times);

  void step(System& system);

  // The adjoint of one step, from the state that step started at, for several
  // outputs at once. The two explicit steppers only: the Rosenbrock steppers
  // record no stages, so they carry no reverse counterpart.
  // `substeps` holds the row's substeps where the step substepped the System's
  // subsystem.
  void step_adjoint(adjoint_system<System>& active,
                    const solved_row<System>& solved,
                    const carried_rates<System>* k1, double time,
                    double step_size, const state_type& y,
                    const adjoint_batch& lambda_out, adjoint_batch& lambda_in,
                    adjoint_batch& parameter_adjoint,
                    const subsystem_substeps* substeps = nullptr) {
    if (is_rosenbrock(method)) {
      util::stop(std::string("method='") + method_name(method) +
                 "' has no adjoint; use method='rkck' or method='dopri'.");
    }
    // The System can be a different width from the one the forward pass left,
    // because a caller sweeping a segment narrows it between segments. Every
    // output adjoint carries that same width, and the stage buffers are sized to
    // it here. A sweep is the end of the solver's forward state either way.
    resize(lambda_out.width());
    if (method == Method::dopri) {
      dopri_stepper.step_adjoint(active, solved, k1, time, step_size, y,
                                 lambda_out, lambda_in, parameter_adjoint,
                                 substeps);
    } else {
      stepper.step_adjoint(active, solved, k1, time, step_size, y,
                           lambda_out, lambda_in, parameter_adjoint, substeps);
    }
  }

  // Rate evaluations the selected stepper's sweeps recorded since the count was
  // last cleared.
  std::size_t recorded_rates() const {
    return method == Method::dopri ? dopri_stepper.recorded_rates
                                   : stepper.recorded_rates;
  }
  void clear_recorded_rates() {
    stepper.recorded_rates = 0;
    dopri_stepper.recorded_rates = 0;
  }


  // Keep the state at each accepted step as well as the time and the size. The
  // caller's decision: a run whose gradient will be taken needs the states, and a
  // run that is only integrating does not.
  //
  // Set before the first step. The row the run starts from is already in the
  // schedule by then (reset() put it there), so turning this on fills that row's
  // state from the state the solver holds, and the record covers every step.
  void set_keep_states(bool keep) {
    keep_states_ = keep;
    if (keep && taken.size() == 1 && recorded.empty()) {
      step_record<System> row{taken.front(), state_type()};
      row.state.assign(y.begin(), y.end());
      recorded.push_back(std::move(row));
      first_row_unfilled_ = false;
    }
  }
  // The record itself, which is what a sweep reads. One row per accepted step,
  // carrying the time, the size that reached it and the state there -- so a
  // caller cannot pair one run's state with another run's size, and cannot be
  // handed a time without the state it belongs to.
  //
  // Refused where the run was not asked to keep states, because a row without
  // one is not a row a sweep can use and returning it would move the check to
  // every caller.
  std::span<const step_record<System>> recording() const {
    if (!keep_states_) {
      util::stop("recording(): this run was not asked to keep its states, so "
                 "there is no record to sweep -- set_keep_states(true) before "
                 "the run");
    }
    if (recorded.size() != taken.size()) {
      util::stop("recording(): keep_states was turned on after the run had "
                 "stepped, so the record does not cover every step -- "
                 "set_keep_states(true) before the first step");
    }
    return {recorded.data(), recorded.size()};
  }

  // The steps this run took: each time it reached and the size that reached it,
  // paired as the run paired them. Available whether or not states were kept,
  // because what the run decided is not what it held.
  //
  // Insertion rows are left out, and this is the one place that decides so. An
  // insertion shares its time with the row below it, so a caller pinning these
  // times would be handed one twice -- and the two callers that pin them
  // (a schedule written back into Parameters, and a run pinned interval by
  // interval) both apply their own insertions. get_times and get_step_sizes are
  // this list split in two rather than two more walks that could disagree.
  std::vector<schedule_row> steps_taken() const {
    std::vector<schedule_row> ret;
    ret.reserve(taken.size());
    for (const schedule_row& s : taken) {
      if (!s.insertion) {
        ret.push_back(s);
      }
    }
    return ret;
  }

  // One accepted step, into the record: the time it reached, the size that
  // reached it and any substeps, and the state there where the run was asked to
  // keep states. `subdivided` marks a pinned interval crossed in more than one
  // sub-step.
  void push_step(System& system, schedule_row step, bool subdivided = false);
  // The insertion the caller just applied, as a row of its own: it holds the state
  // the map produced, at the time the row below it holds. Only steps_taken() has to
  // know that two rows share a time, and it drops these.
  void push_insertion(System& system);
  void step(System& system, double time_max_);
  void step_to(System& system, double time_max_);
  // A step of `row`'s size, over its substeps where it has them, to the time a
  // recording says it ended at (a NaN time accumulates). `replay`, where a
  // recording is being walked, is that step's own solved row.
  void step_by(System& system, const schedule_row& row,
               const solved_row<System>* replay = nullptr);
  void step_euler(System& system, double time_max_);

  void set_time_max(double time_max_);

  // The step the controller will try next: the size of the last accepted step
  // as adjusted by its error estimate, or the control's initial size after a
  // reset. A consumer that resets the state through set_state(), which resets
  // this, may put a step it knows to be good back with set_step_size().
  double get_step_size() const { return step_size_last; }
  void set_step_size(double h) {
    if (!util::is_finite(h) || h <= 0.0) {
      util::stop("step size must be positive and finite");
    }
    step_size_last = h;
  }
  // Attempts the adaptive and pinned paths rejected and retried smaller, since
  // construction. A diagnostic: with the system's own count of right-hand-side
  // evaluations it says what a solve cost and why.
  size_t get_n_rejections() const { return n_rejections; }
  // Refuse the next step of an interval that has already taken the most the
  // control allows (OdeControl::max_steps). Each loop that owns an interval
  // counts its own accepted steps and asks before each one.
  void check_max_steps(size_t taken, double from, double to) const {
    if (control.max_steps > 0 && taken >= control.max_steps) {
      util::stop("Took " + util::to_string(taken) +
                 " steps, the most allowed (max_steps), from t = " +
                 util::format_double(from) + " without reaching t = " +
                 util::format_double(to) + "; at t = " +
                 util::format_double(time));
    }
  }
  // True while an attempt is in progress, and therefore afterwards if one was
  // abandoned by an exception that escaped step(): y and the system then hold
  // a half-finished attempt and must be reset (reset()) before stepping
  // again. A consumer whose right-hand side can raise -- an R callback -- reads
  // this rather than guessing from where the error came from.
  bool mid_step() const { return in_step; }

  // Dense output: the state at any t inside the last accepted adaptive
  // step, at no further evaluation. Under Dormand-Prince it is the method's
  // own order-4 continuous extension, from the step's stages, with an error of
  // the step's own order. Under the other steppers it is cubic Hermite on the
  // step's endpoints and the derivatives there, whose error is fourth order:
  // one order below the step under RKCK and RODAS, so a consumer that wants
  // dense output within tolerance uses Method::dopri, and the step's own order
  // under ROS34PW2, a third-order method. Refuses a t outside [previous time, current time], and is
  // unavailable until a step has been accepted since the last reset.
  bool can_interpolate() const { return have_prev; }
  double previous_time() const { return time_prev; }
  Method get_method() const { return method; }
  void interpolate(double t, state_type& out) const;

  // The state the solver holds, by reference, for a caller reading it after
  // every step without a copy.
  const state_type& state_ref() const { return y; }

  // Where, inside the last accepted adaptive step, g(t, y(t)) crosses zero,
  // with y(t) read off the interpolant (above), so the search evaluates no
  // rates. `g_start` and `g_end` are g at the step's two ends, of opposite
  // signs. TOMS748 on [previous_time(), current time] to `tol` (root_find.hpp):
  // the midpoint of the final bracket. Allocates nothing once the solver has
  // interpolated at its current width.
  template <class G>
  double locate(G&& g, double g_start, double g_end, const root::tolerance& tol);

  // Taking the last adaptive step back, for a caller that finds it crossed
  // something it wants to stop at. hold_step_start(), before the step, keeps
  // what the step changes beyond y and the record: the control's memory, the
  // suggested size, the derivative's carry, and the subsystem's trend.
  // retract_step(), after it, puts all of it back, drops the step's row, and
  // puts the System back on the step's start, so a step from there to time t
  // is the one a run that took the same steps and then asked to land on t
  // would have taken: same size, same control, same result, to the bit. Refused unless the last thing the
  // solver did was one adaptive step after hold_step_start(). The count of
  // rejections is a diagnostic of the work done and keeps the step's.
  void hold_step_start();
  void retract_step(System& system);

private:
  // Whether a step from the current time to `step_end` substeps the System's
  // subsystem: under an explicit stepper, where the step spans a knot of its
  // forcing, or, where the control allows, where it is past the stepper's
  // stability limit on it or follows a step whose size the stepper's error on
  // it set.
  bool substeps_subsystem(const System& system, double step_end) const;
  // Whether the stepper's error on the subsystem set the size of the step just
  // accepted: in the control's norm, the subsystem's part of the error exceeds
  // the rest's, and would have been smaller as the coupling error of
  // substepping -- the one the step measured where it substepped, and otherwise
  // half the step times how far the inputs at t + h missed the line along the
  // input slope. That is the gap where the subsystem moves with its inputs one
  // for one, unweighed: it stands in for the larger of the weighed gap and the
  // defect, which it does not estimate, so a step substeps only where the
  // stepper's own error clears the most substepping could carry. Under the gsl
  // rule's max norm that is the stepper's error on the subsystem exceeding both
  // the rest's and the coupling error; under the hairer rule's RMS, the sums of
  // squares compare, so a subsystem of a few components among many sets the
  // step only where its error is large enough to. Each part is read at the
  // levels the step's `tolerance_scales` scaled. False under the implicit
  // steppers, which measure none of these.
  bool subsystem_error_sets_step(const System& system, const state_type& u0,
                                 const std::vector<double>& input_slope,
                                 double h, bool substepped,
                                 std::span<const double> tolerance_scales) const;
  // The order and the stabilisation the step-size rule adjusts the attempt of
  // size h just taken with: the stepper's and the control's, or, where the
  // attempt substepped the subsystem and its coupling error, in the control's
  // norm, exceeds the rest's error, coupling_error_order and the larger of the
  // control's stabilisation and coupling_error_stabilisation. The rule's memory
  // of the last accepted ratio is the whole step's either way.
  std::pair<size_t, double>
  step_size_rule(const System& system, double h, bool substepped,
                 std::span<const double> tolerance_scales) const;
  // The control's error ratios for the attempt of size h just taken, at the
  // levels `tolerance_scales` scale, of its error off the subsystem's rows, and
  // of `part(q)` on the subsystem's row q: each part on its own, the other's
  // rows zero, as a zero row is nothing to a max and nothing to a sum of
  // squares.
  template <class Part>
  std::pair<double, double>
  subsystem_error_ratios(const System& system, double h, Part&& part,
                         std::span<const double> tolerance_scales) const;
  bool spans_subsystem_knot(const System& system, double step_end) const;
  void refuse_substeps_under_rosenbrock(const subsystem_substeps* substeps) const {
    if (substeps != nullptr && is_rosenbrock(method)) {
      util::stop(std::string("A step that substepped a System's subsystem is "
                             "taken only by method='rkck' or method='dopri', "
                             "not method='") + method_name(method) + "'");
    }
  }
  // What both explicit steppers answer alike, asked of the one the method
  // names; Cash-Karp's where the method is neither, which no caller reaches.
  template <class F>
  decltype(auto) explicit_stepper(F&& f) const {
    if (method == Method::dopri) {
      return f(dopri_stepper);
    }
    return f(stepper);
  }
  void resize(size_t size_);
  void setup_dydt_in(System& system);
  void save_dydt_out_as_in();
  void set_time(double t);

  // Stepper dispatch: SolverInternal holds all four steppers and forwards to
  // the one selected at construction. The adaptive controller (see step()) is
  // otherwise stepper-agnostic.
  // The step index the stages are addressed by is this object's own count of
  // accepted steps, which is the step about to be taken -- read here rather than
  // passed, so no caller can disagree with it.
  //
  // `replay` is the row an earlier run wrote, where a caller is replaying one:
  // the stages then load it instead of solving again, and nothing is cleared
  // because nothing is written.
  //
  // `substeps`, the explicit steppers' only, are the step's substeps of the
  // System's subsystem, and `inputs` the subsystem's inputs at the step's start.
  void stepper_step(System& system, double time_, double step_size,
                    state_type& y_, state_type& yerr_,
                    const state_type& dydt_in_, state_type& dydt_out_,
                    const solved_row<System>* replay = nullptr,
                    const subsystem_substeps* substeps = nullptr,
                    const state_type& inputs = {}) {
    refuse_substeps_under_rosenbrock(substeps);
    // Each stepper's last evaluation is at the state the step ends at, at this
    // time, which is what first-same-as-last carries on with dydt_out.
    dydt_out_time = time_ + step_size;
    // The two explicit steppers take a row the same way.
    auto with_row = [&](auto& explicit_stepper, const auto&... extra) -> void {
      // Into scratch, because a step that is rejected and retried writes here twice
      // and only the one that is accepted is committed -- which is what makes
      // "a rejected attempt writes the same slot as its retry" nothing anyone has
      // to arrange.
      if (replay != nullptr) {
        explicit_stepper.step(system, *replay, time_, step_size, y_, yerr_,
                              dydt_in_, dydt_out_, extra...);
        // A replay that keeps its states keeps the rows it loaded too, so its
        // own recording can be swept with the same loads: a sweep of it then
        // hands each stage the value the replay stood in, exogenous and
        // carrying no derivative, rather than solving for one of its own.
        // Copied rather than pointed at, so the recording stands alone: the one
        // it was loaded from can be re-recorded or freed while this is swept.
        // That costs a second copy of the loaded rows, and only a replay asked to
        // keep its states -- one whose gradient will be taken -- pays it.
        if (keep_states_) {
          solved_scratch_ = *replay;
        }
      } else {
        for (solved_values_t<System>& row : solved_scratch_) { row = {}; }
        explicit_stepper.step(system, solved_scratch_, time_, step_size, y_,
                              yerr_, dydt_in_, dydt_out_, extra...);
      }
    };
    if (method == Method::dopri) {
      with_row(dopri_stepper, substeps, inputs);
    } else if (is_rosenbrock(method)) {
      if (replay != nullptr) {
        // A Rosenbrock step takes no row at all, so it has nowhere to put one.
        // Said here rather than dropped silently, which would replay a run's
        // choices by re-deriving them.
        util::stop(std::string("method='") + method_name(method) +
                   "' cannot replay what a run solved for: the Rosenbrock "
                   "steppers keep no per-stage row; use method='rkck' or "
                   "method='dopri'.");
      }
      if constexpr (RodasStep<System>::supported) {
        if (method == Method::rodas) {
          rodas_stepper.step(system, time_, step_size, y_, yerr_, dydt_in_,
                             dydt_out_);
        } else {
          rosw_stepper.step(system, time_, step_size, y_, yerr_, dydt_in_,
                            dydt_out_, control.get_jacobian_max_age());
        }
      } else {
        // No Jacobian for this System at this scalar: see Jacobian::supported.
        util::stop(std::string("method='") + method_name(method) +
                   "' has no Jacobian for this System at this "
                   "scalar: it needs an ode_jacobian() hook, or a rebind() for "
                   "the AD Jacobian, which is closed at a scalar carrying an "
                   "adjoint and open at a tangent scalar only where the System "
                   "declares `static constexpr bool nests_tangents = true`; "
                   "use method='rkck' or method='dopri'.");
      }
    } else {
      with_row(stepper, substeps, inputs);
    }
  }
  size_t stepper_order() const {
    switch (method) {
    case Method::rodas: return rodas_stepper.order();
    case Method::ros34pw2: return rosw_stepper.order();
    case Method::dopri: return dopri_stepper.order();
    default: return stepper.order();
    }
  }
  bool stepper_can_use_dydt_in() const {
    switch (method) {
    case Method::rodas: return RodasStep<System>::can_use_dydt_in;
    case Method::ros34pw2: return RosWStep<System>::can_use_dydt_in;
    case Method::dopri: return DopriStep<System>::can_use_dydt_in;
    default: return Step<System>::can_use_dydt_in;
    }
  }
  bool stepper_first_same_as_last() const {
    switch (method) {
    case Method::rodas: return RodasStep<System>::first_same_as_last;
    case Method::ros34pw2: return RosWStep<System>::first_same_as_last;
    case Method::dopri: return DopriStep<System>::first_same_as_last;
    default: return Step<System>::first_same_as_last;
    }
  }

  OdeControl control;
  Method method;
  Step<System> stepper;
  RodasStep<System> rodas_stepper;
  RosWStep<System> rosw_stepper;
  DopriStep<System> dopri_stepper;

  double step_size_last; // Size of last successful step (or suggestion)
  size_t n_rejections = 0; // Rejected attempts, cumulative (not reset)
  bool in_step = false;    // An attempt is in progress (see mid_step())

  // The last accepted adaptive step: its start state and derivative, for the
  // interpolant and for restoring y on a rejected attempt.
  state_type y_prev;
  state_type dydt_prev;
  double time_prev = 0.0;
  bool have_prev = false;

  double time;     // Current time
  double time_max; // Time we will not go past
  // Each accepted step: the time it reached and the size it took, both recorded
  // (see schedule_row). One entry per accepted step, the first being the state
  // the run started from, which no step reached and which therefore has no size.
  //
  // The state is kept BESIDE the size that reached it because the two are one
  // record: in separate stores a walk could pair a state with a size from a
  // different run, and nothing would say so.
  std::vector<step_record<System>> recorded;
  // What every run keeps, recording or not: the time each step reached, the
  // size that reached it, where the state widened, and any substeps. Separate
  // from the records so a run that is only integrating stores a schedule row a
  // step rather than a record with a state and a row of solved values. The two
  // are written together, row for row, and recording() refuses if they differ.
  std::vector<schedule_row> taken;
  // Whether to keep the states. The caller's: a run whose gradient will be taken
  // needs them and a run that is only integrating does not. The same flag decides
  // whether what a step solves for is kept, because those are one recording.
  bool keep_states_ = false;
  // The run's first row is pushed by set_time with no state and filled by the
  // next set_state_from_system; this says which of the two has happened.
  // ⚠️ A FLAG, NOT THE ROW'S LENGTH. A System can start with no state at all, so
  // its first row is empty after being filled too; testing emptiness would fill
  // it again from the next load, the first insertion's, and record the run's
  // start at the inserted width.
  bool first_row_unfilled_ = false;

  // The step being attempted writes what it solves for here, and an accepted step
  // moves it onto its row.
  solved_row<System> solved_scratch_;

  state_type y;        // Vector of current system state
  state_type yerr;     // Vector of error estimates
  state_type dydt_in;  // Vector of dydt at beginning of step
  state_type dydt_out; // Vector of dydt during step

  bool dydt_in_is_clean;
  // Where dydt_in came from, in the form step_record::k1_time keeps it. The time
  // of dydt_out's evaluation is held beside it for the carry, and where dydt_in
  // came from when the step being taken started is held for its row.
  double dydt_out_time = 0.0;
  double dydt_in_carried_at = std::numeric_limits<double>::quiet_NaN();
  double k1_carried_at = std::numeric_limits<double>::quiet_NaN();

  // The subsystem's inputs at the start of the last accepted step, and its size,
  // where that step was adaptive: what the next step's input slope is taken
  // from. Any other step, and any reset, empties it.
  struct last_inputs {
    state_type inputs;
    double step_size;
  };
  std::optional<last_inputs> last_inputs_;
  // subsystem_error_sets_step for the last accepted adaptive step.
  bool subsystem_error_set_step_ = false;

  // What hold_step_start() keeps. Assigned into, not rebuilt, so holding a
  // step allocates nothing once the subsystem's inputs have been held once.
  struct held_step {
    bool valid = false;
    std::size_t rows = 0; // taken.size() when held
    OdeControl control;
    double step_size_last = 0.0;
    bool dydt_in_is_clean = false;
    double dydt_in_carried_at = 0.0;
    bool has_last_inputs = false;
    state_type last_inputs;
    double last_inputs_step_size = 0.0;
    bool subsystem_error_set_step = false;
    double rkck_stiffness = 0.0;
    double dopri_stiffness = 0.0;
    typename RosWStep<System>::kept_jacobian rosw_jacobian;
  };
  held_step held_;

  // The state locate() reads the interpolant into.
  state_type dense_scratch_;
};

template <class System>
SolverInternal<System>::SolverInternal(System &system, OdeControl control_,
                                       Method method_)
  : control(control_), method(method_) {
  reset(system);
}

// NOTE: This resets *everything* to basically a recreated object.
template <class System>
void SolverInternal<System>::reset(System& system) {
  recorded.clear();
  taken.clear();
  step_size_last = control.step_size_initial;
  control.reset_memory();
  stepper.subsystem_stiffness = 0.0;
  dopri_stepper.subsystem_stiffness = 0.0;
  subsystem_error_set_step_ = false;
  time_max = std::numeric_limits<double>::infinity();
  in_step = false;
  have_prev = false;
  set_state_from_system(system);
}

// Load y and dydt_in from whatever state the system currently holds. The system
// is mutable because `ode_rates` is allowed to compute: a system that reaches a
// state by a route of its own (widening it, reloading it) can then hand back the
// derivative *of that state* rather than a cached one belonging to an earlier
// one. Marking dydt_in clean here is only sound because of that -- with a const
// system the rates were whatever the system last happened to store, and under
// first-same-as-last they became k1 of the next step.
template <class System>
void SolverInternal<System>::set_state_from_system(System& system) {
  set_time(ode::ode_time(system));
  resize(system.ode_size());
  system.ode_state(y.begin());
  system.ode_rates(dydt_in.begin());
  last_inputs_.reset();
  dydt_in_is_clean = true;
  dydt_in_carried_at = std::numeric_limits<double>::quiet_NaN();
  // A step held before this load is not one a retraction may undo: the state
  // it would restore is not the one the System was just given.
  held_.valid = false;
  // The state the run starts from, into the record set_time just opened, once
  // (see first_row_unfilled_). Kept here rather than by the caller because this
  // is the one place that knows the System has been read.
  if (keep_states_ && first_row_unfilled_ && recorded.size() == 1) {
    recorded.back().state.assign(y.begin(), y.end());
    first_row_unfilled_ = false;
  }
}

// One accepted step, recorded. The state comes off the System rather than out of
// `y`, so a System that reaches a state by a route of its own is recorded at the
// state it holds.
template <class System>
void SolverInternal<System>::push_step(System& system, schedule_row step,
                                       bool subdivided) {
  // An adaptive step sets these again once it is pushed.
  last_inputs_.reset();
  taken.push_back(step);
  if (keep_states_) {
    step_record<System> record{std::move(step), state_type()};
    record.state.resize(system.ode_size());
    system.ode_state(record.state.begin());
    record.solved = std::move(solved_scratch_);
    record.subdivided = subdivided;
    record.k1_time = k1_carried_at;
    record.method = method;
    recorded.push_back(std::move(record));
  }
}

// The row goes in on every run, because where a run widened is what it decided;
// its state is filled only where states are kept, because nothing but a sweep
// reads one.
template <class System>
void SolverInternal<System>::push_insertion(System& system) {
  if (taken.empty()) {
    util::stop("push_insertion: no recorded step for an insertion to follow");
  }
  const schedule_row row{taken.back().time,
                        std::numeric_limits<double>::quiet_NaN(), true};
  taken.push_back(row);
  if (keep_states_) {
    step_record<System> record{row, state_type()};
    record.state.resize(system.ode_size());
    system.ode_state(record.state.begin());
    record.method = method;
    recorded.push_back(std::move(record));
  }
}

template <class System>
std::vector<double> SolverInternal<System>::get_times() const {
  const std::vector<schedule_row> steps = steps_taken();
  std::vector<double> ret;
  ret.reserve(steps.size());
  for (const schedule_row& s : steps) {
    ret.push_back(s.time);
  }
  return ret;
}

// The size of the step that reached each recorded time; NaN for the initial
// time, which no step reached.
template <class System>
std::vector<double> SolverInternal<System>::get_step_sizes() const {
  const std::vector<schedule_row> steps = steps_taken();
  std::vector<double> ret;
  ret.reserve(steps.size());
  for (const schedule_row& s : steps) {
    ret.push_back(s.step_size);
  }
  return ret;
}

template <class System>
void SolverInternal<System>::advance_adaptive(System &system, double time_max_)
{
  set_time_max(time_max_);
  const double from = time;
  for (size_t taken = 0; time < time_max; ++taken) {
    check_max_steps(taken, from, time_max);
    step(system);
  }
}

// NOTE: We take a vector of times {t_0, t_1, ...}.  This vector
// *must* contain a starting time, but can otherwise be empty.  We
// will step exactly to t_1, then to t_2 up to the end point.  No step
// size adjustments will be done.
//
// NOTE: Careful here: exact floating point comparison in determining
// that we're starting from the right place.  However, because we take
// care to return and add end points exactly, this should actually be
// the correct move.
template <class System>
void SolverInternal<System>::advance_fixed(System& system,
                                   const std::vector<double>& times) {
  if (times.empty()) {
    util::stop("'times' must be vector of at least length 1");
  }
  std::vector<double>::const_iterator t = times.begin();
  if (!util::identical(*t++, time))
  {
    util::stop("First element in 'times' must be same as current time");
  }
  while (t != times.end()) {
    step_to(system, *t++);
  }
}

// Plain forward (explicit) Euler integration over a supplied grid
// {t_0, t_1, ...}.  Unlike advance_fixed (which still drives the selected
// multi-stage stepper at each interval), this does ONE derivative evaluation per
// interval: derivatives at the current state, then y <- y + h * dydt, advancing
// the time exactly to each grid point.  The stepper machinery is bypassed
// entirely, so there is no error estimate and no step-size control.  Used to run
// systems the way fixed-step DGVMs do (e.g. a daily step).
template <class System>
void SolverInternal<System>::advance_euler(System& system,
                                   const std::vector<double>& times) {
  if (times.empty()) {
    util::stop("'times' must be vector of at least length 1");
  }
  std::vector<double>::const_iterator t = times.begin();
  if (!util::identical(*t++, time)) {
    util::stop("First element in 'times' must be same as current time");
  }
  while (t != times.end()) {
    step_euler(system, *t++);
  }
}

// A single forward-Euler step from the current time up to time_max_.  One
// derivative evaluation; no error estimate.  Leaves the system synchronised with
// the new state (like step_to, whose final RK derivs settles the system at y) so
// that collected history / record_step reflect the post-step values.
template <class System>
void SolverInternal<System>::step_euler(System& system, double time_max_) {
  set_time_max(time_max_);
  const double h = time_max - time;
  // Derivatives at the current state (also sets the system to y at this time).
  ode::derivs(system, y, dydt_in, time);
  dydt_in_carried_at = std::numeric_limits<double>::quiet_NaN();
  k1_carried_at = dydt_in_carried_at;
  const size_t size = y.size();
  for (size_t i = 0; i < size; ++i) {
    y[i] += h * dydt_in[i];
  }
  time = time_max;
  have_prev = false; // no interpolant: a forward-Euler step keeps no stages
  // Settle the system onto the new state at the new time.
  ode::internal::set_ode_state(system, y, time);
  push_step(system, {time, h});
  dydt_in_is_clean = false;
}

// After `stepper.step()`, the GSL checks to see if the step succeeded
// (some steppers look like they fail for non-user function error),
// and the divides the step size by 2.  If it fails with `EFAULT` or
// `EBADFUNC`, then it aborts.  The only place that errors are
// actually checked in the user function, and the two errors that
// cause abort are the only two that should be thrown there.
//
// There are several different logical step sizes:
//
// 1. this->step_size_last: Size of the last successful step last
//    time, or a suggestion of one.  This will get updated as leave
//    the function only if (1) the step is successful and (2) if we're
//    not in the final step.  It's not actually quite the size of the
//    last step, either -- it's the size that the controller suggested
//    updating the step size too after the last current step.
//
// 2. step_size: The size that the current iteration actually advanced
//    the system (or will) via `stepper.step`.
//
// 3. step_size_next: The size of the proposed next step (or retry of
//    the current step).
template <class System>
void SolverInternal<System>::step(System& system) {
  const double time_orig = time, time_remaining = time_max - time;
  double step_size = step_size_last;
  // The step-size rule's memory of the last step of the solution, put back if
  // this step turns out not to be one (see OdeControl::get_ratio_prev).
  const double ratio_prev_orig = control.get_ratio_prev();

  // The step the loop below takes first; its retries only shrink it, and one
  // longer than time_remaining ends at time_max. Unbounded by step_size_max or
  // time_max, a step that keeps an error estimate of zero grows by up to 5x a
  // step until it overflows, and no shrink of an infinite step is finite.
  if (!(step_size > time_remaining) && !util::is_finite(time + step_size)) {
    util::stop("Cannot take a step of size " + util::format_double(step_size) +
               " from t = " + util::format_double(time_orig) +
               ": it would not end at a finite time. While the error estimate "
               "is near zero each accepted step grows the next, and "
               "step_size_max = " +
               util::format_double(control.get_step_size_max()) +
               " does not bound the growth");
  }

  // Save y in case of failure in a step (recall that stepper.step
  // changes 'y'). Kept as a member: it is also the start of the step the
  // interpolant reads, once the step is accepted.
  y_prev = y;
  const state_type& y_orig = y_prev;
  const size_t size = y.size();

  in_step = true;
  // Compute the derivatives at the beginning.
  setup_dydt_in(system);
  dydt_prev = dydt_in;

  // Whether this step substeps the subsystem is decided here and held across
  // its retries, which only shrink it. Its input slope is the trend since the
  // last adaptive step, zero where there is none.
  state_type u0;
  std::vector<double> input_slope;
  bool substep_subsystem = false;
  if constexpr (HasSubsystem<System>) {
    system.subsystem_inputs(u0);
    substep_subsystem =
      substeps_subsystem(system, std::min(time + step_size, time_max));
    input_slope.assign(u0.size(), 0.0);
    if (last_inputs_ && last_inputs_->inputs.size() == u0.size()) {
      for (size_t q = 0; q < u0.size(); ++q) {
        input_slope[q] =
          (u0[q] - last_inputs_->inputs[q]) / last_inputs_->step_size;
      }
    }
  }
  std::optional<subsystem_substeps> substeps;

  // The System's multiplier on each component's tolerance, read at the step's
  // start and held across its retries; empty where it declares none. An
  // infinite scale is refused too: on a component whose error level is zero it
  // makes the level NaN, and every retry of the step is rejected.
  state_type tolerance_scales;
  if constexpr (ScalesTolerances<System>) {
    system.tolerance_scales(time_orig, tolerance_scales);
    util::check_length(tolerance_scales.size(), size);
    for (const double s : tolerance_scales) {
      if (!(s > 0.0 && std::isfinite(s))) {
        util::stop("tolerance_scales: every scale must be positive and finite");
      }
    }
  }

  while (true) {
    // Does this appear to be the last step before reaching `time_max`?
    const bool final_step = step_size > time_remaining;
    if (final_step) {
      step_size = time_remaining;
    }

    // Beyond being inaccurate, a step can be *invalid* in two ways, and both are
    // rejections rather than failures: y_orig is right here, and a smaller step
    // usually lands inside the domain.
    //
    //   1. A stage throws util::DomainError, which is how a model reports an
    //      out-of-domain state.
    //   2. The completed step lands on a state the system's optional
    //      ode_state_valid() refuses.
    //
    // Only DomainError is caught. Anything else -- util::stop(), std::bad_alloc,
    // a logic error -- still propagates, so a bug stays a bug instead of becoming
    // "Cannot achieve the desired accuracy".
    bool invalid = false;
    std::string invalid_reason;
    try {
      // A step that substeps the subsystem chooses its substeps, then takes them
      // as a pinned run does.
      if constexpr (HasSubsystem<System>) {
        if (substep_subsystem) {
          substeps = explicit_stepper([&](const auto& s) {
            return s.choose_substeps(system, time, step_size, y, dydt_in, u0,
                                     input_slope, control);
          });
        }
      }
      stepper_step(system, time, step_size, y, yerr, dydt_in, dydt_out, nullptr,
                   substeps ? &*substeps : nullptr, u0);
    } catch (const util::DomainError& e) {
      invalid = true;
      invalid_reason = e.what();
    }

    double step_size_next;
    if (invalid) {
      // yerr and dydt_out were never completed, so there is no error estimate to
      // form: reject on the strength of the throw alone.
      step_size_next = control.reject_step(step_size);
    } else {
      const auto [order, stabilisation] =
        step_size_rule(system, step_size, substeps.has_value(),
                       tolerance_scales);
      step_size_next = control.adjust_step_size_at(
        order, stabilisation, step_size,
        control.error_ratio(size, step_size, y, yerr, dydt_out,
                            tolerance_scales));
      if (!state_valid(system, y)) {
        invalid = true;
        invalid_reason = "ode_state_valid() refused the state after the step";
        // Overrides whatever the error estimate concluded, including "accept".
        step_size_next = control.reject_step(step_size);
        control.set_ratio_prev(ratio_prev_orig);
      }
    }

    if (control.step_size_shrank()) {
        // GSL checks that the step size is actually decreased.
        // Probably we can do this by comparing against hmin?  There are
        // probably loops that this will not catch, but require that
        // hmin << t
         const double time_next = time + step_size_next;
      if (step_size_next < step_size && time_next > time_orig) {
      	// Step was decreased. Undo step (resetting the state y and
        // time), and try again with the new step_size.
      	y         = y_orig;
      	time      = time_orig;
      	step_size = step_size_next;
        ++n_rejections;
        if (invalid) {
          // Put the system back on the restored state explicitly. After a caught
          // DomainError it is left holding whichever intermediate stage threw, and
          // if the retry goes on to raise at the minimum step size we would exit
          // with the system and y disagreeing.
          //
          // Deliberately not done on an accuracy rejection: there the system sits
          // on the completed step's final state and the retry's stage 2 overwrites
          // it before anything reads it, so a state-set -- which can be costly for
          // a System -- would buy nothing.
          internal::set_ode_state(system, y, time);
        }
      } else {
      	// We've reached limits of machine accuracy in differences of
      	// step sizes or time (or both).
        if (invalid) {
          // Not an accuracy problem: the smallest step we are allowed to take
          // still leaves the domain. Name the reason, because it came from the
          // system and is the only description of what is actually wrong.
          util::stop("Cannot leave an invalid state at t = " +
                     util::format_double(time_orig) + ": " + invalid_reason +
                     " (step size " + util::format_double(step_size) +
                     " is already at the minimum)");
        }
        util::stop("Cannot achieve the desired accuracy");
      }
    } else {
      // We have successfully taken a step and will return.  Update
      // time to reflect this, ensuring that if we're on the last step
      // we will end up exactly at time_max.
      //
      // Suggest step size for next time-step. Change of step size is not
      //  suggested in the final step, because that step can be very
      //  small compared to previous step, to reach time_max.
      if (final_step) {
	      time = time_max;
	      control.set_ratio_prev(ratio_prev_orig);
      } else {
	      time += step_size;
	      step_size_last = step_size_next;
      }
      time_prev = time_orig;
      have_prev = true;
      save_dydt_out_as_in();
      if constexpr (HasSubsystem<System>) {
        subsystem_error_set_step_ = subsystem_error_sets_step(
            system, u0, input_slope, step_size, substeps.has_value(),
            tolerance_scales);
      }
      push_step(system, {time, step_size, false, std::move(substeps)});
      if constexpr (HasSubsystem<System>) {
        last_inputs_ = last_inputs{std::move(u0), step_size};
      }
      in_step = false;
      return; // This exits the infinite loop.
    }
  }
}

// One adaptive step that will not pass time_max_: the single-step form of
// advance_adaptive(), for a caller that drives the integration itself and may
// change the state between steps. An infinite time_max_ removes the bound,
// which is what a solver has after reset(). Stepping from time_max_ itself is
// refused: a zero-length step is not a step, and the implicit stepper divides by
// h.
template <class System>
void SolverInternal<System>::step(System& system, double time_max_) {
  if (util::is_finite(time_max_)) {
    set_time_max(time_max_);
    if (!(time < time_max)) {
      util::stop("step(): already at time_max = " + util::format_double(time_max));
    }
  } else {
    time_max = std::numeric_limits<double>::infinity();
  }
  step(system);
}

// This takes a step up to time "time_max_", regardless of what the
// integration error says.  This is used by advance_fixed
//
// The step is not error-controlled, but it can still be *invalid*, in the two
// ways step() refuses one: a stage throws util::DomainError, or the completed
// step lands on a state ode_state_valid() refuses. step() answers either by
// rejecting the step and retrying it smaller. Here the endpoint is given by the
// caller and cannot be moved, so the interval is subdivided instead -- shrink the
// sub-step and walk to the same endpoint in several. The endpoint is still hit
// exactly, so the times the caller records are unchanged, and an interval that
// raises neither objection takes exactly one step. Without it, a pinned run of a
// System that refuses states routinely could not complete.
//
// A subdivided interval is still one row of the record, holding the last
// sub-step's solved values, and the row says so (step_record::subdivided): a
// sweep or a replay refuses it rather than treating the interval as one step.
template <class System>
void SolverInternal<System>::step_to(System& system, double time_max_) {
  set_time_max(time_max_);
  in_step = true;
  have_prev = false; // a pinned step may be subdivided; no single interpolant
  // The interval, which is what the recording holds however many sub-steps the
  // retry below takes to cross it: a pinned run reproduces the caller's times from
  // this row, and a shrunken sub-step is a detail of how this run got there.
  const double step_size = time_max - time;
  setup_dydt_in(system);
  // A grid holds no substeps, and a step across this interval with the
  // subsystem taken with the rest can run past its stability limit, finitely.
  if constexpr (HasSubsystem<System>) {
    if (substeps_subsystem(system, time_max)) {
      util::stop("A step to t = " + util::format_double(time_max) +
                 " from t = " + util::format_double(time) + " would substep "
                 "the System's subsystem, which a grid of times cannot; step "
                 "the run's schedule, its sizes and substeps with its times");
    }
  }

  // The sub-step, named apart from the interval above because the retry
  // shrinks it. Starts as the whole interval, so the common case is one step.
  double sub_step_size = time_max - time;
  // Held across iterations so a retry reuses the buffer rather than allocating.
  state_type y_orig;
  // Sub-steps accepted; more than one marks the row (step_record::subdivided).
  size_t sub_steps = 0;

  while (true) {
    // Take the endpoint from time_max rather than accumulating sub_step_size,
    // so the caller's time is reproduced bit-for-bit however the interval was
    // cut. A zero-length interval lands here immediately and steps once.
    //
    // ⚠️ A SUB-STEP AS WIDE AS WHAT REMAINS IS FINAL WHATEVER ITS SUM ROUNDS TO.
    // fl(t + (t1 - t)) can fall an ulp short of t1 -- 0.2 + (0.9 - 0.2) is
    // 0.8999999999999999 -- and asked of the sum alone, the whole interval
    // would be crossed as a step short of t1 and an ulp-wide one onto it, a
    // row marked subdivided that no step refused, and one no sweep or replay
    // accepts.
    const bool final_sub_step = !(sub_step_size < time_max - time) ||
                                !(time + sub_step_size < time_max);
    const double time_next = final_sub_step ? time_max : time + sub_step_size;

    y_orig = y;
    bool invalid = false;
    std::string invalid_reason;
    try {
      // dydt_in is read, not written, so only y needs saving to retry.
      stepper_step(system, time, time_next - time, y, yerr, dydt_in, dydt_out);
    } catch (const util::DomainError& e) {
      invalid = true;
      invalid_reason = e.what();
    }
    // Both ways of refusing a state apply here, as on the adaptive path;
    // honouring only the throw would leave the predicate silently unenforced
    // whenever the integration happens to be pinned.
    if (!invalid && !state_valid(system, y)) {
      invalid = true;
      invalid_reason = "ode_state_valid() refused the state after the step";
    }

    if (!invalid) {
      save_dydt_out_as_in();
      time = time_next;
      ++sub_steps;
      if (final_sub_step) {
        break;
      }
      continue;
    }

    // Undo the failed sub-step. The system is left holding whichever stage threw,
    // so put it back on the restored state explicitly -- otherwise a give-up below
    // would exit with the system and y disagreeing.
    y = y_orig;
    internal::set_ode_state(system, y, time);

    // Shrink the same way an invalid step shrinks on the adaptive path, and stop
    // at the same floor: one rule for how hard the solver retries a state a system
    // refused, and one knob (step_size_min) controlling it.
    const double step_size_next = control.reject_step(sub_step_size);
    if (!(step_size_next < sub_step_size) || !(time + step_size_next > time)) {
      // The smallest sub-step we are allowed to take still leaves the domain (or
      // is too small to advance the clock at all). Name the reason, because it came
      // from the system and is the only description of what is actually wrong.
      util::stop("Cannot leave an invalid state at t = " +
                 util::format_double(time) + " stepping to " +
                 util::format_double(time_max) + ": " + invalid_reason +
                 " (sub-step size " + util::format_double(sub_step_size) +
                 " is already at the minimum)");
    }
    sub_step_size = step_size_next;
    ++n_rejections;
  }

  time = time_max;
  push_step(system, {time, step_size}, sub_steps > 1);
  in_step = false;
}

// This takes a step of the given size, regardless of what the integration error
// says. advance_schedule() and replay() drive it, one row each.
template <class System>
void SolverInternal<System>::step_by(System& system, const schedule_row& row,
                                     const solved_row<System>* replay) {
  const double step_size = row.step_size;
  if (!util::is_finite(step_size)) {
    util::stop("step_size must be finite!");
  }
  if (step_size < 0.0) {
    util::stop("step_size must be greater than (or equal to) zero");
  }
  in_step = true;
  have_prev = false; // a fixed step leaves no adaptive step to interpolate in
  setup_dydt_in(system);
  // A recorded step that substepped the subsystem takes the run's substeps on
  // its own inputs. One that spans a knot was substepped by the run whatever the
  // System said, so a row without its substeps there lost them.
  state_type u0;
  if constexpr (HasSubsystem<System>) {
    if (row.subsystem) {
      system.subsystem_inputs(u0);
    } else if (spans_subsystem_knot(system, util::is_finite(row.time)
                                                 ? row.time
                                                 : time + step_size)) {
      util::stop("The step from t = " + util::format_double(time) + " of size " +
                 util::format_double(step_size) + " spans a knot of the "
                 "subsystem's forcing, so the run substepped it, and this row "
                 "carries no substeps; step the run's schedule with them");
    }
  }
  stepper_step(system, time, step_size, y, yerr, dydt_in, dydt_out, replay,
               row.subsystem ? &*row.subsystem : nullptr, u0);
  save_dydt_out_as_in();

  // The time the run reached, where a recording says what it was, rather than
  // this time plus this size (see schedule_row).
  time = util::is_finite(row.time) ? row.time : time + step_size;
  time_max = time;
  push_step(system, {time, step_size, false, row.subsystem});
  in_step = false;
}

template <class System>
bool SolverInternal<System>::substeps_subsystem(const System& system,
                                                double step_end) const {
  if constexpr (HasSubsystem<System>) {
    if (is_rosenbrock(method)) {
      return false;
    }
    return spans_subsystem_knot(system, step_end) ||
      (control.substep_subsystem &&
       (subsystem_error_set_step_ ||
        explicit_stepper([&](const auto& s) {
          return (step_end - time) * s.subsystem_stiffness > s.stability_limit;
        })));
  } else {
    return false;
  }
}

template <class System>
bool SolverInternal<System>::subsystem_error_sets_step(
    const System& system, const state_type& u0,
    const std::vector<double>& input_slope, double h, bool substepped,
    std::span<const double> tolerance_scales) const {
  if (is_rosenbrock(method)) {
    return false;
  }
  const size_t first = system.subsystem().first;
  return explicit_stepper([&](const auto& s) {
    const auto [rest, own] = subsystem_error_ratios(
      system, h, [&](size_t q) { return s.subsystem_own_error[q]; },
      tolerance_scales);
    const double coupling = subsystem_error_ratios(
      system, h, [&](size_t q) {
        return substepped ? yerr[first + q] : 0.5 * h *
          (s.inputs_at_last_stage[q] - u0[q] - h * input_slope[q]);
      }, tolerance_scales).second;
    return own > rest && own > coupling;
  });
}

template <class System>
std::pair<size_t, double> SolverInternal<System>::step_size_rule(
    const System& system, double h, bool substepped,
    std::span<const double> tolerance_scales) const {
  if constexpr (HasSubsystem<System>) {
    if (substepped) {
      const size_t first = system.subsystem().first;
      const auto [rest, coupling] = subsystem_error_ratios(
        system, h, [&](size_t q) { return yerr[first + q]; }, tolerance_scales);
      if (coupling > rest) {
        return explicit_stepper([&](const auto& s) {
          return std::pair<size_t, double>(
            s.coupling_error_order,
            std::max(control.get_stabilisation(),
                     s.coupling_error_stabilisation));
        });
      }
    }
  }
  return {stepper_order(), control.get_stabilisation()};
}

template <class System>
template <class Part>
std::pair<double, double> SolverInternal<System>::subsystem_error_ratios(
    const System& system, double h, Part&& part,
    std::span<const double> tolerance_scales) const {
  const auto [first, n] = system.subsystem();
  state_type rest = yerr, on_subsystem(y.size(), 0.0);
  for (size_t q = 0; q < n; ++q) {
    rest[first + q] = 0.0;
    on_subsystem[first + q] = part(q);
  }
  const auto ratio = [&](const state_type& err) {
    return control.error_ratio(y.size(), h, y, err, dydt_out, tolerance_scales);
  };
  return {ratio(rest), ratio(on_subsystem)};
}

template <class System>
bool SolverInternal<System>::spans_subsystem_knot(const System& system,
                                                  double step_end) const {
  if constexpr (HasSubsystem<System>) {
    return !is_rosenbrock(method) &&
      !system.subsystem_knots(time, step_end).empty();
  } else {
    return false;
  }
}


template <class System>
void SolverInternal<System>::interpolate(double t, state_type& out) const {
  if (!have_prev) {
    util::stop("interpolate(): no accepted step to interpolate within");
  }
  if (!(t >= time_prev && t <= time)) {
    util::stop("interpolate(): t = " + util::format_double(t) +
               " is outside the last step [" + util::format_double(time_prev) +
               ", " + util::format_double(time) + "]");
  }
  const size_t n = y.size();
  out.resize(n);
  const double h = time - time_prev;
  if (!(h > 0.0)) {
    out = y;
    return;
  }
  const double s = (t - time_prev) / h;
  if (method == Method::dopri) {
    dopri_stepper.dense(s, y, out);
    return;
  }
  const double s2 = s * s, s3 = s2 * s;
  const double h00 = 2.0 * s3 - 3.0 * s2 + 1.0;
  const double h10 = (s3 - 2.0 * s2 + s) * h;
  const double h01 = -2.0 * s3 + 3.0 * s2;
  const double h11 = (s3 - s2) * h;
  // dydt_in is f at the current y: FSAL carried it, or the next step's
  // setup will compute it. Only the carried case can be read here.
  const state_type& dydt_now = dydt_in_is_clean ? dydt_in : dydt_out;
  for (size_t i = 0; i < n; ++i) {
    out[i] = h00 * y_prev[i] + h10 * dydt_prev[i] + h01 * y[i] + h11 * dydt_now[i];
  }
}

template <class System>
template <class G>
double SolverInternal<System>::locate(G&& g, double g_start, double g_end,
                                      const root::tolerance& tol) {
  const auto target = [&](double t) {
    interpolate(t, dense_scratch_);
    return g(t, std::as_const(dense_scratch_));
  };
  return root::toms748(target, time_prev, time, g_start, g_end, tol);
}

template <class System>
void SolverInternal<System>::hold_step_start() {
  held_.valid = true;
  held_.rows = taken.size();
  held_.control = control;
  held_.step_size_last = step_size_last;
  held_.dydt_in_is_clean = dydt_in_is_clean;
  held_.dydt_in_carried_at = dydt_in_carried_at;
  held_.has_last_inputs = last_inputs_.has_value();
  if (last_inputs_) {
    held_.last_inputs.assign(last_inputs_->inputs.begin(),
                             last_inputs_->inputs.end());
    held_.last_inputs_step_size = last_inputs_->step_size;
  }
  held_.subsystem_error_set_step = subsystem_error_set_step_;
  held_.rkck_stiffness = stepper.subsystem_stiffness;
  held_.dopri_stiffness = dopri_stepper.subsystem_stiffness;
  if (method == Method::ros34pw2) {
    held_.rosw_jacobian = rosw_stepper.jacobian_state();
  }
}

template <class System>
void SolverInternal<System>::retract_step(System& system) {
  if (!(held_.valid && have_prev && taken.size() == held_.rows + 1 &&
        !taken.back().insertion)) {
    util::stop("retract_step(): the last thing this solver did was not one "
               "adaptive step taken after hold_step_start()");
  }
  // y_prev and dydt_prev are the step's start and the derivative there, which
  // step() keeps for the interpolant.
  y = y_prev;
  dydt_in = dydt_prev;
  dydt_in_is_clean = held_.dydt_in_is_clean;
  dydt_in_carried_at = held_.dydt_in_carried_at;
  time = time_prev;
  control = held_.control;
  step_size_last = held_.step_size_last;
  if (held_.has_last_inputs) {
    if (!last_inputs_) {
      last_inputs_.emplace();
    }
    last_inputs_->inputs.assign(held_.last_inputs.begin(),
                                held_.last_inputs.end());
    last_inputs_->step_size = held_.last_inputs_step_size;
  } else {
    last_inputs_.reset();
  }
  subsystem_error_set_step_ = held_.subsystem_error_set_step;
  stepper.subsystem_stiffness = held_.rkck_stiffness;
  dopri_stepper.subsystem_stiffness = held_.dopri_stiffness;
  if (method == Method::ros34pw2) {
    rosw_stepper.set_jacobian_state(held_.rosw_jacobian);
  }
  taken.pop_back();
  if (keep_states_) {
    recorded.pop_back();
  }
  // The System is left as the step's start found it, because the next step
  // reads what an evaluation leaves on it (the subsystem's inputs, its
  // tolerance scales) before evaluating anything itself. A carried derivative
  // was the last evaluation, at y, at the time it was carried from, or at this
  // time where the state was loaded; an uncarried one is evaluated again by
  // the next step's setup_dydt_in, which sets the System itself. Evaluated
  // into scratch, so dydt_in keeps the bits the step started with.
  if (dydt_in_is_clean) {
    const double t_eval = std::isnan(dydt_in_carried_at) ? time : dydt_in_carried_at;
    ode::derivs(system, y, dense_scratch_, t_eval);
  } else {
    internal::set_ode_state(system, y, time);
  }
  have_prev = false;
  held_.valid = false;
}

template <class System>
void SolverInternal<System>::resize(size_t size_) {
  y.resize(size_);
  yerr.resize(size_);
  dydt_in.resize(size_);
  dydt_out.resize(size_);
  // Only the stepper that will run. `method` is fixed at construction and there
  // is no setter, so the others' scratch is never read -- and the Rosenbrock
  // scratch is two size x size matrices, which a sweep would otherwise zero once
  // per recorded step.
  if (method == Method::rodas) {
    rodas_stepper.resize(size_);
  } else if (method == Method::ros34pw2) {
    rosw_stepper.resize(size_);
  } else if (method == Method::dopri) {
    dopri_stepper.resize(size_);
  } else {
    stepper.resize(size_);
  }
}

template <class System>
void SolverInternal<System>::setup_dydt_in(System& system) {
  if (stepper_can_use_dydt_in() && !dydt_in_is_clean) {
    // The full derivs() -- set the state, then read the rates -- rather than
    // reading the rates alone. y is the solver's own state and need not be the
    // one the system currently holds, so the state has to be re-established
    // before the rates mean anything.
    ode::derivs(system, y, dydt_in, time);
    dydt_in_is_clean = true;
    dydt_in_carried_at = std::numeric_limits<double>::quiet_NaN();
  }
  // Every step starts here, so this is where the step learns what its k1 is.
  k1_carried_at = dydt_in_carried_at;
}

template <class System>
void SolverInternal<System>::save_dydt_out_as_in() {
  if (stepper_first_same_as_last()) {
    dydt_in = dydt_out;
    dydt_in_is_clean = true;
    dydt_in_carried_at = dydt_out_time;
  } else {
    dydt_in_is_clean = false;
    dydt_in_carried_at = std::numeric_limits<double>::quiet_NaN();
  }
}

template <typename System>
void SolverInternal<System>::set_time(double t) {
  const int ulp = 2; // units in the last place (accuracy)
  if (taken.size() > 0 &&
      !util::almost_equal(taken.back().time, t, ulp))
  {
    util::stop("Time does not match previous (delta = " +
               util::format_double(taken.back().time - t) +
               "). Reset solver first.");
  }
  time = t;
  if (taken.empty()) { // only if first time (avoids duplicate times)
    // No step reached the initial time, so it records no size. The state is
    // recorded by set_state_from_system, which calls this and then holds it.
    const schedule_row row{time, std::numeric_limits<double>::quiet_NaN()};
    taken.push_back(row);
    if (keep_states_) {
      recorded.push_back(step_record<System>{row, state_type()});
      recorded.back().method = method;
      first_row_unfilled_ = true;
    }
  }
}

template <class System>
void SolverInternal<System>::set_time_max(double time_max_) {
  if (!util::is_finite(time_max_)) {
    util::stop("time_max must be finite!");
  }
  if (time_max_ < time) {
    util::stop("time_max must be greater than (or equal to) current time");
  }
  time_max = time_max_;
}

}
}

#endif